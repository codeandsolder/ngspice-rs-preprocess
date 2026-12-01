//! Scatter local physical derivatives directly into coefficient-major output.
//! No circuit-wide jet or intermediate dense Taylor matrix is constructed.

use model_compact_intrinsic::Jet;
use model_kernel_api::{
    Error, Point, Result,
    ac::AcPoint,
    derivative::SmallSlots,
    residual::{Incidence, Layout},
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

const MAX_WIDTH: usize = 12;
type Slots = SmallSlots<MAX_WIDTH>;

#[derive(Debug)]
pub(super) struct DerivativeSlots {
    current: Slots,
    charge: Slots,
    ac: Slots,
}

impl DerivativeSlots {
    pub(super) fn bind(layout: &Layout) -> Result<Self> {
        Ok(Self {
            current: Slots::bind(layout.conductance())?,
            charge: Slots::bind(layout.capacitance())?,
            ac: Slots::bind(
                layout
                    .admittance()
                    .ok_or(Error::Schema("BSIM4 AC pattern"))?,
            )?,
        })
    }
}

pub(super) struct Stamp<'a> {
    width: usize,
    current_slots: &'a Slots,
    charge_slots: &'a Slots,
    order: usize,
    factor: f64,
    multiplier: f64,
    current: &'a mut [f64],
    charge: &'a mut [f64],
    conductance: &'a mut [f64],
    capacitance: &'a mut [f64],
    residual: Option<&'a mut [f64]>,
    cursor: usize,
    frequency: Option<Frequency>,
    write_values: bool,
}

impl<'a> Stamp<'a> {
    pub(super) fn scalar(
        out: &'a mut Point<'_>,
        slots: &'a DerivativeSlots,
        sign: f64,
        multiplier: f64,
    ) -> Self {
        out.residual.electrical();
        Self::new(
            slots,
            0,
            sign,
            multiplier,
            out.current,
            out.charge,
            out.conductance,
            out.capacitance,
            Some(out.residual.values),
        )
    }

    pub(super) fn taylor(
        out: &'a mut TaylorPoint<'_>,
        slots: &'a DerivativeSlots,
        order: usize,
        sign: f64,
        multiplier: f64,
    ) -> Self {
        Self::new(
            slots,
            order,
            sign,
            multiplier,
            out.current,
            out.charge,
            out.conductance,
            out.capacitance,
            None,
        )
    }

    pub(super) fn ac(
        out: &'a mut AcPoint<'_>,
        slots: &'a DerivativeSlots,
        omega: f64,
        multiplier: f64,
    ) -> Self {
        out.real.fill(0.);
        out.imaginary.fill(0.);
        Self {
            width: slots.ac.width(),
            current_slots: &slots.ac,
            charge_slots: &slots.ac,
            order: 0,
            factor: multiplier,
            multiplier,
            current: &mut [],
            charge: &mut [],
            conductance: out.real,
            capacitance: out.imaginary,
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
        self.conductance[self.current_slots.index(row, row)?] = self.multiplier;
        Ok(())
    }

    #[expect(
        clippy::too_many_arguments,
        reason = "borrow all four caller-owned coefficient arrays without allocation"
    )]
    fn new(
        slots: &'a DerivativeSlots,
        order: usize,
        sign: f64,
        multiplier: f64,
        current: &'a mut [f64],
        charge: &'a mut [f64],
        conductance: &'a mut [f64],
        capacitance: &'a mut [f64],
        residual: Option<&'a mut [f64]>,
    ) -> Self {
        current.fill(0.);
        charge.fill(0.);
        conductance.fill(0.);
        capacitance.fill(0.);
        Self {
            width: slots.current.width(),
            current_slots: &slots.current,
            charge_slots: &slots.charge,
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

    fn add(
        slots: &Slots,
        matrix: &mut [f64],
        degree: usize,
        row: usize,
        column: usize,
        value: f64,
    ) -> Result<()> {
        if let Some(slot) = slots.slot(row, column) {
            matrix[degree * slots.slots() + slot] += value;
        } else if value != 0. {
            return Err(Error::Schema("undeclared BSIM4 physical derivative"));
        }
        Ok(())
    }

    fn scatter(
        slots: &Slots,
        matrix: &mut [f64],
        degree: usize,
        incidence: Incidence,
        axis: Axis,
        value: f64,
    ) -> Result<()> {
        for (row, sign) in Self::rows(incidence) {
            if let Some(row) = row {
                let contribution = sign * value;
                Self::add(slots, matrix, degree, row, axis.0, contribution)?;
                if let Some(column) = axis.1 {
                    Self::add(slots, matrix, degree, row, column, -contribution)?;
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
            Self::scatter(
                self.current_slots,
                self.conductance,
                0,
                incidence,
                axis,
                physical * weight[0],
            )?;
            Self::scatter(
                self.charge_slots,
                self.capacitance,
                0,
                incidence,
                axis,
                physical * weight[1],
            )?;
        } else {
            let (slots, matrix) = if kind == Kind::Current {
                (self.current_slots, &mut self.conductance)
            } else {
                (self.charge_slots, &mut self.capacitance)
            };
            let series = derivative.into_series();
            for degree in 0..=self.order {
                let physical = series.coefficient(degree) * self.multiplier;
                Self::scatter(slots, matrix, degree, incidence, axis, physical)?;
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
        self.partial(kind, incidence, (a, Some(b)), slope)?;
        Ok(())
    }
}
