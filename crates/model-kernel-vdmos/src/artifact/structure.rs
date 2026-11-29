//! Compile physical Jacobian support through the same assembly program.
//! Symbolic support is a Boolean semiring: it tracks potential nonzero
//! derivatives, never samples an operating point or infers support from zero.
use std::ops::{Add, Mul, Sub};

use model_kernel_api::{
    Error, Result,
    layout::{JacobianStructure, MatrixStructure},
    taylor::arithmetic::Scalar,
};

use super::{Differential, Layout, MAX_ROWS, OperatingPoint, Stamp};
use crate::{
    Charge, ChargeCurrent, Conductance, Current, DiodeEvaluation, Evaluation, Heat, Recovery,
    SeriesEvaluation,
};

/// Only the operations required for the affine/analytic assembly, separate
/// from the full constitutive arithmetic used by the physical evaluator.
pub(super) trait AssemblyScalar:
    Copy + Add<Output = Self> + Sub<Output = Self> + Mul<Output = Self>
{
    fn literal(value: f64) -> Self;
    fn fused(self, multiplier: Self, addend: Self) -> Self;
}

impl<S: Scalar> AssemblyScalar for S {
    fn literal(value: f64) -> Self {
        Self::constant(value)
    }

    fn fused(self, multiplier: Self, addend: Self) -> Self {
        self.mul_add(multiplier, addend)
    }
}

#[derive(Clone, Copy, Default)]
struct Support(bool);

impl Add for Support {
    type Output = Self;

    fn add(self, rhs: Self) -> Self {
        Self(self.0 || rhs.0)
    }
}

impl Sub for Support {
    type Output = Self;

    fn sub(self, rhs: Self) -> Self {
        Self(self.0 || rhs.0)
    }
}

impl Mul for Support {
    type Output = Self;

    fn mul(self, rhs: Self) -> Self {
        Self(self.0 && rhs.0)
    }
}

impl AssemblyScalar for Support {
    fn literal(value: f64) -> Self {
        Self(value != 0.)
    }

    fn fused(self, multiplier: Self, addend: Self) -> Self {
        self * multiplier + addend
    }
}

// The constitutive law's coordinate domains are invariant over all modes.
// In particular, only drain quasi-saturation can depend on external Vds.
// An absent optional branch/state is represented by None, exactly as it is
// during physical evaluation.
fn evaluation(layout: Layout, quasi_saturation: bool) -> Evaluation<Support> {
    let v = Support(true);
    let [de, ge, se] = layout.external;
    let [d, g, s] = layout.intrinsic;
    let conductance = |external, intrinsic, external_bias| Conductance {
        value: (external != intrinsic).then_some(v),
        d_vds_external: Support(external_bias),
        d_temperature: v,
    };
    let charge = Charge {
        value: v,
        d_voltage: v,
        d_temperature: v,
    };
    Evaluation {
        temperature: v,
        channel: Current {
            value: v,
            d_vgs: v,
            d_vds: v,
            d_temperature: v,
        },
        qgs: charge,
        qgd: charge,
        diode: DiodeEvaluation {
            current: ChargeCurrent {
                value: v,
                d_voltage: v,
                d_temperature: v,
            },
            depletion: charge,
            diffusion: charge,
            recovery: layout.recovery.map(|_| Recovery {
                residual: v,
                d_node: v,
                d_voltage: v,
                d_temperature: v,
                stored_charge: charge,
                diode_charge_rate_gain: v,
                d_gain_d_temperature: v,
            }),
        },
        heat: Heat {
            channel: v,
            diode: v,
            intrinsic: v,
            d_vgs: v,
            d_vds: v,
            d_vdiode: v,
            d_temperature: v,
            junction_capacitance: v,
            junction_to_case: v,
            case_to_ambient: v,
        },
        series: SeriesEvaluation {
            drain: conductance(de, d, quasi_saturation),
            source: conductance(se, s, false),
            gate: conductance(ge, g, false),
            body: conductance(se, layout.diode, false),
            shunt: v,
        },
    }
}

#[derive(Default)]
struct Pattern {
    conductance: [u16; MAX_ROWS],
    capacitance: [u16; MAX_ROWS],
}

impl Stamp<Support> for Pattern {
    fn add(&mut self, row: usize, term: Differential<Support>, storage: bool) -> Result<()> {
        let target = if storage {
            &mut self.capacitance
        } else {
            &mut self.conductance
        };
        for (column, derivative) in term.derivative.iter().enumerate() {
            if derivative.0 {
                target[row] |= 1 << column;
            }
        }
        Ok(())
    }
}

pub(super) fn bind(
    layout: Layout,
    quasi_saturation: bool,
) -> Result<(JacobianStructure, BoundRows)> {
    let x = [Support(true); MAX_ROWS];
    let point = OperatingPoint::new(layout, &x[..layout.width], 300.);
    let evaluation = evaluation(layout, quasi_saturation);
    let mut pattern = Pattern::default();
    layout.intrinsic(&point, &evaluation, &mut pattern)?;
    layout.series_and_heat(&point, &evaluation, 300., &mut pattern)?;
    let (conductance, static_rows) = MatrixRows::bind(layout.width, pattern.conductance);
    let (capacitance, storage_rows) = MatrixRows::bind(layout.width, pattern.capacitance);
    Ok((
        JacobianStructure {
            conductance,
            capacitance,
        },
        BoundRows {
            static_rows,
            storage_rows,
        },
    ))
}

#[derive(Debug)]
pub(super) struct BoundRows {
    static_rows: MatrixRows,
    storage_rows: MatrixRows,
}

impl BoundRows {
    pub(super) const fn matrix(&self, storage: bool) -> &MatrixRows {
        if storage {
            &self.storage_rows
        } else {
            &self.static_rows
        }
    }
}

#[derive(Debug)]
pub(super) enum MatrixRows {
    Dense { width: usize },
    Packed(PackedRows),
}

#[derive(Debug)]
pub(super) struct PackedRows {
    offsets: [usize; MAX_ROWS + 1],
    columns: Vec<usize>,
    omitted: [u16; MAX_ROWS],
}

impl MatrixRows {
    fn bind(width: usize, rows: [u16; MAX_ROWS]) -> (MatrixStructure, Self) {
        let all = (1_u16 << width) - 1;
        if rows[..width].iter().all(|&row| row == all) {
            return (MatrixStructure::Dense, Self::Dense { width });
        }
        let mut offsets = [0; MAX_ROWS + 1];
        let mut columns = Vec::new();
        let mut coordinates = Vec::new();
        let mut omitted = [0; MAX_ROWS];
        for (row, &mask) in rows[..width].iter().enumerate() {
            for column in 0..width {
                if mask & (1 << column) != 0 {
                    columns.push(column);
                    coordinates.push([row, column]);
                }
            }
            offsets[row + 1] = columns.len();
            omitted[row] = all & !mask;
        }
        (
            MatrixStructure::Packed(coordinates),
            Self::Packed(PackedRows {
                offsets,
                columns,
                omitted,
            }),
        )
    }

    pub(super) const fn entries(&self) -> usize {
        match self {
            Self::Dense { width } => *width * *width,
            Self::Packed(rows) => rows.columns.len(),
        }
    }

    pub(super) fn check_omitted<S: Scalar>(
        &self,
        row: usize,
        derivatives: &[S; MAX_ROWS],
    ) -> Result<()> {
        if let Self::Packed(rows) = self {
            let mut omitted = rows.omitted[row];
            while omitted != 0 {
                let col = omitted.trailing_zeros() as usize;
                if !derivatives[col].is_zero() {
                    return Err(Error::Domain("nonzero undeclared VDMOS derivative".into()));
                }
                omitted &= omitted - 1;
            }
        }
        Ok(())
    }

    pub(super) fn accumulate<S>(
        &self,
        row: usize,
        values: &mut [f64],
        derivatives: &[S; MAX_ROWS],
        value: impl Fn(&S) -> f64,
    ) {
        match self {
            Self::Dense { width } => {
                let start = row * width;
                for (entry, derivative) in values[start..start + width].iter_mut().zip(derivatives)
                {
                    *entry += value(derivative);
                }
            }
            Self::Packed(rows) => {
                let range = rows.offsets[row]..rows.offsets[row + 1];
                for (entry, &col) in values[range.clone()].iter_mut().zip(&rows.columns[range]) {
                    *entry += value(&derivatives[col]);
                }
            }
        }
    }

    pub(super) fn add<S: Scalar>(
        &self,
        row: usize,
        values: &mut [f64],
        derivatives: &[S; MAX_ROWS],
        value: impl Fn(&S) -> f64,
    ) -> Result<()> {
        self.check_omitted(row, derivatives)?;
        self.accumulate(row, values, derivatives, value);
        Ok(())
    }
}
