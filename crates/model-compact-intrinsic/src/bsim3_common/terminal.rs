//! Shared conservative MOS terminal equations and assembly.
use model_kernel_api::taylor::arithmetic::Scalar;

/// Static currents, stored charges and their voltage Jacobians.
///
/// All values include instance multiplicity. Rows and columns use the physical
/// intrinsic drain, gate, source, bulk order, regardless of conduction mode.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct TerminalPoint<S = f64> {
    pub current: [S; 4],
    pub conductance: [[S; 4]; 4],
    pub storage: Option<TerminalStorage<S>>,
}

/// Terminal charge and its voltage derivatives, absent for unported storage.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct TerminalStorage<S = f64> {
    pub charge: [S; 4],
    pub capacitance: [[S; 4]; 4],
}

pub fn branch<S: Scalar>(
    rows: &mut [S; 4],
    matrix: &mut [[S; 4]; 4],
    a: usize,
    b: usize,
    value: S,
    gradient: [S; 4],
) {
    rows[a] = rows[a] + value;
    rows[b] = rows[b] - value;
    for (column, derivative) in gradient.into_iter().enumerate() {
        matrix[a][column] = matrix[a][column] + derivative;
        matrix[b][column] = matrix[b][column] - derivative;
    }
}

pub fn oriented_gradient<S: Scalar>([high, low]: [usize; 2], drain: S, gate: S, bulk: S) -> [S; 4] {
    let mut result = [S::constant(0.); 4];
    result[high] = drain;
    result[1] = gate;
    result[3] = bulk;
    result[low] = -(drain + gate + bulk);
    result
}
