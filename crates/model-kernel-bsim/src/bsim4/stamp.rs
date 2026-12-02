//! Scatter local physical derivatives directly into coefficient-major output.
//! No circuit-wide jet or intermediate dense Taylor matrix is constructed.

use super::structure::{DerivativeSlots, Slots};
use model_compact_intrinsic::Jet;
use model_kernel_api::{
    Error, Point, Result,
    ac::AcPoint,
    residual::Incidence,
    taylor::{TaylorPoint, arithmetic::Scalar},
};

pub(super) type Axis = (usize, Option<usize>);

#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum Kind {
    Current,
    Charge,
}

#[derive(Clone, Copy)]
struct Frequency {
    omega: f64,
    current: [f64; 2],
    charge: [f64; 2],
}

impl Frequency {
    const fn new(omega: f64) -> Self {
        Self {
            omega,
            current: [1., 0.],
            charge: [0., omega],
        }
    }

    fn delay(&mut self, rate: Option<f64>) {
        let omega = self.omega;
        let Some(rate) = rate else {
            *self = Self::new(omega);
            return;
        };
        // At high frequencies form the inverse ratio. Computing omega/rate
        // and squaring it first would lose a finite high-frequency charge
        // admittance through overflow.
        if omega <= rate {
            let ratio = omega / rate;
            let factor = ratio.mul_add(ratio, 1.).recip();
            self.current = [factor, -ratio * factor];
            self.charge = [omega * ratio * factor, omega * factor];
        } else {
            let ratio = rate / omega;
            let factor = ratio.mul_add(ratio, 1.).recip();
            self.current = [ratio * ratio * factor, -ratio * factor];
            self.charge = [rate * factor, rate * ratio * factor];
        }
    }
}

// Only the immutable structural address map is square. The numerical
// arrays use the declared independent G/C/Y strides at every order.
struct Matrix<'a> {
    slots: &'a Slots,
    values: &'a mut [f64],
}

impl<'a> Matrix<'a> {
    fn new(slots: &'a Slots, values: &'a mut [f64]) -> Self {
        values.fill(0.);
        Self { slots, values }
    }

    fn columns(&self, row: usize, axis: Axis) -> ColumnSlots {
        ColumnSlots {
            positive: self.slots.slot(row, axis.0),
            negative: axis.1.and_then(|column| self.slots.slot(row, column)),
            has_reference: axis.1.is_some(),
        }
    }

    fn scatter(&mut self, columns: ColumnSlots, offset: usize, contribution: f64) -> Result<()> {
        self.accumulate(columns.positive, offset, contribution)?;
        if columns.has_reference {
            self.accumulate(columns.negative, offset, -contribution)?;
        }
        Ok(())
    }

    fn accumulate(&mut self, slot: Option<usize>, offset: usize, contribution: f64) -> Result<()> {
        if let Some(slot) = slot {
            self.values[offset + slot] += contribution;
        } else if contribution != 0. {
            return Err(Error::Schema("undeclared BSIM4 derivative"));
        }
        Ok(())
    }
}

#[derive(Clone, Copy)]
struct ColumnSlots {
    positive: Option<usize>,
    negative: Option<usize>,
    // Distinguish an independent axis from an undeclared reference slot.
    has_reference: bool,
}

pub(super) struct Stamp<'a> {
    width: usize,
    order: usize,
    factor: f64,
    multiplier: f64,
    current: &'a mut [f64],
    charge: &'a mut [f64],
    conductance: Matrix<'a>,
    capacitance: Matrix<'a>,
    residual: Option<&'a mut [f64]>,
    cursor: usize,
    frequency: Option<Frequency>,
    write_values: bool,
}

impl<'a> Stamp<'a> {
    pub(super) fn scalar(
        out: &'a mut Point<'_>,
        width: usize,
        slots: &'a DerivativeSlots,
        sign: f64,
        multiplier: f64,
    ) -> Self {
        out.residual.electrical();
        Self::new(
            width,
            0,
            sign,
            multiplier,
            [out.current, out.charge],
            [
                Matrix::new(&slots.conductance, out.conductance),
                Matrix::new(&slots.capacitance, out.capacitance),
            ],
            Some(out.residual.values),
        )
    }

    pub(super) fn taylor(
        out: &'a mut TaylorPoint<'_>,
        width: usize,
        slots: &'a DerivativeSlots,
        order: usize,
        sign: f64,
        multiplier: f64,
    ) -> Self {
        Self::new(
            width,
            order,
            sign,
            multiplier,
            [out.current, out.charge],
            [
                Matrix::new(&slots.conductance, out.conductance),
                Matrix::new(&slots.capacitance, out.capacitance),
            ],
            None,
        )
    }

    pub(super) fn ac(
        out: &'a mut AcPoint<'_>,
        width: usize,
        slots: &'a DerivativeSlots,
        omega: f64,
        multiplier: f64,
    ) -> Self {
        Self {
            width,
            order: 0,
            factor: multiplier,
            multiplier,
            current: &mut [],
            charge: &mut [],
            conductance: Matrix::new(&slots.admittance, out.real),
            capacitance: Matrix::new(&slots.admittance, out.imaginary),
            residual: None,
            cursor: 0,
            frequency: Some(Frequency::new(omega)),
            write_values: false,
        }
    }

    pub(super) const fn derivatives_only(&mut self) {
        self.write_values = false;
    }

    pub(super) const fn is_ac(&self) -> bool {
        self.frequency.is_some()
    }

    pub(super) fn delay(&mut self, rate: Option<f64>) {
        if let Some(frequency) = &mut self.frequency {
            frequency.delay(rate);
        }
    }

    pub(super) fn tie_ac_deficit(&mut self, row: usize) -> Result<()> {
        let slot = self.conductance.slots.index(row, row)?;
        self.conductance.values[slot] = self.multiplier;
        Ok(())
    }

    fn new(
        width: usize,
        order: usize,
        sign: f64,
        multiplier: f64,
        [current, charge]: [&'a mut [f64]; 2],
        [conductance, capacitance]: [Matrix<'a>; 2],
        residual: Option<&'a mut [f64]>,
    ) -> Self {
        current.fill(0.);
        charge.fill(0.);
        Self {
            width,
            order,
            factor: sign * multiplier,
            multiplier,
            current,
            charge,
            conductance,
            capacitance,
            residual,
            cursor: 0,
            frequency: None,
            write_values: true,
        }
    }

    pub(super) fn finish(self) -> Result<()> {
        if self
            .residual
            .is_some_and(|values| values.len() != self.cursor)
        {
            return Err(Error::Shape("BSIM4 residual term order"));
        }
        Ok(())
    }

    const fn rows(incidence: Incidence) -> [(Option<usize>, f64); 2] {
        match incidence {
            Incidence::Branch { positive, negative } => {
                [(Some(positive), 1.), (Some(negative), -1.)]
            }
            Incidence::Owned { row } => [(Some(row), 1.), (None, 0.)],
        }
    }

    pub(super) fn value<S: Scalar>(
        &mut self,
        kind: Kind,
        incidence: Incidence,
        value: S,
    ) -> Result<()> {
        if !self.write_values
            || matches!(incidence, Incidence::Branch { positive, negative } if positive == negative)
        {
            return Ok(());
        }
        if kind == Kind::Current {
            if let Some(values) = self.residual.as_deref_mut() {
                *values
                    .get_mut(self.cursor)
                    .ok_or(Error::Shape("BSIM4 residual term"))? = value.value() * self.factor;
            }
            self.cursor += 1;
        }
        let values = if kind == Kind::Current {
            &mut self.current
        } else {
            &mut self.charge
        };
        let series = value.into_series();
        for degree in 0..=self.order {
            let physical = series.coefficient(degree) * self.factor;
            for (row, sign) in Self::rows(incidence) {
                if let Some(row) = row {
                    let slot = &mut values[degree * self.width + row];
                    *slot = sign.mul_add(physical, *slot);
                }
            }
        }
        Ok(())
    }

    pub(super) fn partial<S: Scalar>(
        &mut self,
        kind: Kind,
        incidence: Incidence,
        axis: Axis,
        derivative: S,
    ) -> Result<()> {
        if matches!(incidence, Incidence::Branch { positive, negative } if positive == negative) {
            return Ok(());
        }
        if let Some(frequency) = self.frequency {
            let weight = if kind == Kind::Current {
                frequency.current
            } else {
                frequency.charge
            };
            let physical = derivative.value() * self.multiplier;
            for (matrix, weight) in [
                (&mut self.conductance, weight[0]),
                (&mut self.capacitance, weight[1]),
            ] {
                for (row, sign) in Self::rows(incidence) {
                    if let Some(row) = row {
                        let columns = matrix.columns(row, axis);
                        matrix.scatter(columns, 0, sign * physical * weight)?;
                    }
                }
            }
            return Ok(());
        }
        let matrix = if kind == Kind::Current {
            &mut self.conductance
        } else {
            &mut self.capacitance
        };
        let series = derivative.into_series();
        let stride = matrix.slots.slots();
        // Resolve physical addresses once per derivative germ, not once
        // per Taylor coefficient. Each numerical slot keeps the original
        // physical contribution order.
        for (row, sign) in Self::rows(incidence) {
            if let Some(row) = row {
                let columns = matrix.columns(row, axis);
                for degree in 0..=self.order {
                    let physical = series.coefficient(degree) * self.multiplier;
                    matrix.scatter(columns, degree * stride, sign * physical)?;
                }
            }
        }
        Ok(())
    }

    pub(super) fn jet<S: Scalar, const N: usize>(
        &mut self,
        kind: Kind,
        incidence: Incidence,
        axes: [Axis; N],
        jet: Jet<S, N>,
    ) -> Result<()> {
        self.value(kind, incidence, jet.value)?;
        for (axis, derivative) in axes.into_iter().zip(jet.gradient) {
            self.partial(kind, incidence, axis, derivative)?;
        }
        Ok(())
    }

    pub(super) fn branch<S: Scalar>(
        &mut self,
        kind: Kind,
        a: usize,
        b: usize,
        value: S,
        slope: S,
    ) -> Result<()> {
        let incidence = Incidence::branch(a, b);
        self.value(kind, incidence, value)?;
        self.partial(kind, incidence, (a, Some(b)), slope)
    }
}
