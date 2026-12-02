//! Shared coefficient-wise BSIM terminal stamping.
use super::structure::{DynamicSlots, Slots};
use model_kernel_api::Result;
use model_kernel_api::taylor::{TaylorPoint, arithmetic::Series};

// Borrow the already evaluated germ rather than introduce another by-value
// return frame around the large constitutive series in a debug build.
pub fn stamp_taylor_output(
    slots: &DynamicSlots,
    out: &mut TaylorPoint<'_>,
    rows: &[usize],
    width: usize,
    order: usize,
    physical: &model_compact_intrinsic::bsim3v33::NqsPoint<Series>,
    series: &[(usize, usize, Series, f64)],
) -> Result<()> {
    out.current.fill(0.);
    out.conductance.fill(0.);
    out.charge.fill(0.);
    out.capacitance.fill(0.);
    for degree in 0..=order {
        let row_offset = degree * width;
        let g = slots.conductance.len();
        let c = slots.capacitance.len();
        let current = &mut out.current[row_offset..row_offset + width];
        let charge = &mut out.charge[row_offset..row_offset + width];
        let conductance = &mut out.conductance[degree * g..(degree + 1) * g];
        let capacitance = &mut out.capacitance[degree * c..(degree + 1) * c];
        for (i, &row) in rows.iter().enumerate() {
            current[row] = physical.current[i].coefficient(degree);
            charge[row] = physical.charge[i].coefficient(degree);
            for (j, &column) in rows.iter().enumerate() {
                slots.conductance.set(
                    conductance,
                    row,
                    column,
                    physical.conductance[i][j].coefficient(degree),
                )?;
                slots.capacitance.set(
                    capacitance,
                    row,
                    column,
                    physical.capacitance[i][j].coefficient(degree),
                )?;
            }
        }
        for &(external, inner, ref value, g) in series {
            slots.conductance.branch(
                current,
                conductance,
                external,
                inner,
                value.coefficient(degree),
                if degree == 0 { g } else { 0. },
            )?;
        }
    }
    Ok(())
}

/// Complete the exact charge-conservation and reference-invariance
/// constraints using a well-scaled dependent row and column. The nine
/// remaining four-terminal partials are independent. Choosing the largest
/// coefficient as the common pivot bounds rounding error relative to both
/// its row and its column, even when a high-order coefficient nearly
/// cancels in a particular terminal. The external series nodes have no
/// storage; the independent NQS equation is not part of electrical KCL.
pub fn complete_terminal_storage(
    slots: &Slots,
    charge: &mut [f64],
    capacitance: &mut [f64],
    rows: [usize; 4],
) -> Result<()> {
    let mut dependent_charge = rows[0];
    let mut pivot = (rows[0], rows[0]);
    for row in rows {
        if charge[row].abs() > charge[dependent_charge].abs() {
            dependent_charge = row;
        }
        for col in rows {
            if slots.get(capacitance, row, col).abs()
                > slots.get(capacitance, pivot.0, pivot.1).abs()
            {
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
        let value = -rows
            .iter()
            .filter(|&&c| c != dependent_col)
            .map(|&c| slots.get(capacitance, row, c))
            .sum::<f64>();
        slots.set(capacitance, row, dependent_col, value)?;
    }
    for col in rows.into_iter().filter(|&c| c != dependent_col) {
        let value = -rows
            .iter()
            .filter(|&&r| r != dependent_row)
            .map(|&r| slots.get(capacitance, r, col))
            .sum::<f64>();
        slots.set(capacitance, dependent_row, col, value)?;
    }
    let value = -rows
        .iter()
        .filter(|&&c| c != dependent_col)
        .map(|&c| slots.get(capacitance, dependent_row, c))
        .sum::<f64>();
    slots.set(capacitance, dependent_row, dependent_col, value)
}
