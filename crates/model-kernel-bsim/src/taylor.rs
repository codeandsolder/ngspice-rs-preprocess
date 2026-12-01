//! Shared coefficient-wise BSIM terminal stamping.
use super::branch;
use model_kernel_api::{
    Error, Result,
    taylor::{TaylorInput, TaylorPoint, arithmetic::Series},
};

use model_compact_intrinsic::bsim3v33::{NqsPoint, TerminalPoint, TerminalStorage};

/// Bind the four intrinsic voltage germs and check the caller's
/// coefficient-major output layout before scattering physical equations.
pub fn terminal_germ(
    input: TaylorInput<'_>,
    out: &TaylorPoint<'_>,
    width: usize,
    [drain, gate, source, bulk]: [usize; 4],
) -> Result<[Series; 4]> {
    let voltage = [
        input.coordinate(width, drain)?,
        input.coordinate(width, gate)?,
        input.coordinate(width, source)?,
        input.coordinate(width, bulk)?,
    ];
    let vectors = width
        .checked_mul(input.order + 1)
        .ok_or(Error::Shape("BSIM3 Taylor point"))?;
    let matrices = vectors
        .checked_mul(width)
        .ok_or(Error::Shape("BSIM3 Taylor point"))?;
    if out.current.len() != vectors
        || out.charge.len() != vectors
        || out.conductance.len() != matrices
        || out.capacitance.len() != matrices
    {
        return Err(Error::Shape("BSIM3 Taylor point"));
    }
    Ok(voltage)
}

/// Disjoint numeric output borrow; the guard trace is owned by the
/// constitutive evaluator until its series are ready to scatter.
pub struct TaylorArrays<'a> {
    pub current: &'a mut [f64],
    pub charge: &'a mut [f64],
    pub conductance: &'a mut [f64],
    pub capacitance: &'a mut [f64],
}

impl<'a> From<&'a mut TaylorPoint<'_>> for TaylorArrays<'a> {
    fn from(out: &'a mut TaylorPoint<'_>) -> Self {
        Self {
            current: out.current,
            charge: out.charge,
            conductance: out.conductance,
            capacitance: out.capacitance,
        }
    }
}

/// A borrowed physical germ, of its actual equation width.
pub struct TaylorFields<'a, const N: usize> {
    pub current: &'a [Series; N],
    pub charge: &'a [Series; N],
    pub conductance: &'a [[Series; N]; N],
    pub capacitance: &'a [[Series; N]; N],
}

impl<'a> From<&'a NqsPoint<Series>> for TaylorFields<'a, 5> {
    fn from(point: &'a NqsPoint<Series>) -> Self {
        Self {
            current: &point.current,
            charge: &point.charge,
            conductance: &point.conductance,
            capacitance: &point.capacitance,
        }
    }
}

impl<'a> TaylorFields<'a, 4> {
    pub const fn terminal(
        point: &'a TerminalPoint<Series>,
        storage: &'a TerminalStorage<Series>,
    ) -> Self {
        Self {
            current: &point.current,
            charge: &storage.charge,
            conductance: &point.conductance,
            capacitance: &storage.capacitance,
        }
    }
}

pub fn stamp_taylor_output<const N: usize>(
    out: &mut TaylorArrays<'_>,
    rows: &[usize],
    width: usize,
    order: usize,
    physical: &TaylorFields<'_, N>,
    series: &[(usize, usize, Series, f64)],
) {
    out.current.fill(0.);
    out.conductance.fill(0.);
    out.charge.fill(0.);
    out.capacitance.fill(0.);
    for degree in 0..=order {
        let row_offset = degree * width;
        let matrix_offset = row_offset * width;
        let current = &mut out.current[row_offset..row_offset + width];
        let charge = &mut out.charge[row_offset..row_offset + width];
        let conductance = &mut out.conductance[matrix_offset..matrix_offset + width * width];
        let capacitance = &mut out.capacitance[matrix_offset..matrix_offset + width * width];
        for (i, &row) in rows.iter().enumerate() {
            current[row] = physical.current[i].coefficient(degree);
            charge[row] = physical.charge[i].coefficient(degree);
            for (j, &column) in rows.iter().enumerate() {
                conductance[row * width + column] = physical.conductance[i][j].coefficient(degree);
                capacitance[row * width + column] = physical.capacitance[i][j].coefficient(degree);
            }
        }
        for &(external, inner, ref value, g) in series {
            branch(
                current,
                conductance,
                external,
                inner,
                value.coefficient(degree),
                if degree == 0 { g } else { 0. },
            );
        }
    }
}

/// Complete the exact charge-conservation and reference-invariance
/// constraints using a well-scaled dependent row and column. The nine
/// remaining four-terminal partials are independent. Choosing the largest
/// coefficient as the common pivot bounds rounding error relative to both
/// its row and its column, even when a high-order coefficient nearly
/// cancels in a particular terminal. The external series nodes have no
/// storage; the independent NQS equation is not part of electrical KCL.
pub fn complete_terminal_storage(charge: &mut [f64], capacitance: &mut [f64], rows: [usize; 4]) {
    let width = charge.len();
    let mut dependent_charge = rows[0];
    let mut pivot = (rows[0], rows[0]);
    for row in rows {
        if charge[row].abs() > charge[dependent_charge].abs() {
            dependent_charge = row;
        }
        for col in rows {
            if capacitance[row * width + col].abs() > capacitance[pivot.0 * width + pivot.1].abs() {
                pivot = (row, col);
            }
        }
    }
    charge[dependent_charge] = -rows
        .iter()
        .filter(|&&r| r != dependent_charge)
        .map(|&r| charge[r])
        .sum::<f64>();
    let (dependent_row, dependent_col) = pivot;
    for row in rows.into_iter().filter(|&r| r != dependent_row) {
        capacitance[row * width + dependent_col] = -rows
            .iter()
            .filter(|&&c| c != dependent_col)
            .map(|&c| capacitance[row * width + c])
            .sum::<f64>();
    }
    for col in rows.into_iter().filter(|&c| c != dependent_col) {
        capacitance[dependent_row * width + col] = -rows
            .iter()
            .filter(|&&r| r != dependent_row)
            .map(|&r| capacitance[r * width + col])
            .sum::<f64>();
    }
    capacitance[dependent_row * width + dependent_col] = -rows
        .iter()
        .filter(|&&c| c != dependent_col)
        .map(|&c| capacitance[dependent_row * width + c])
        .sum::<f64>();
}
