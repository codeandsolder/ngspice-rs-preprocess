//! Matrix storage for the single physical nodal reduction algorithm.

use super::MAX_UNKNOWN;
use crate::EvaluationError;

/// Separate static and storage contributions.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Kind {
    Static,
    Storage,
}

/// Caller-selected storage for physical nodal assembly. Raw source
/// experiments may supply arbitrary derivatives; a bound production
/// artifact supplies a structural plan and borrowed packed slices.
pub trait Matrices {
    /// Clear and validate output dimensions.
    /// # Errors
    /// Incompatible storage dimensions.
    fn clear(&mut self, width: usize) -> Result<(), EvaluationError>;
    /// Apply a single ordered derivative contribution.
    /// # Errors
    /// A nonzero contribution violates the declared physical structure.
    fn update(
        &mut self,
        kind: Kind,
        row: usize,
        column: usize,
        op: impl FnOnce(f64) -> f64,
    ) -> Result<(), EvaluationError>;
    fn is_finite(&self, width: usize) -> bool;
}

/// Explicit full matrices for arbitrary caller-supplied source laws.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DenseMatrices {
    pub conductance: [[f64; MAX_UNKNOWN]; MAX_UNKNOWN],
    pub capacitance: [[f64; MAX_UNKNOWN]; MAX_UNKNOWN],
}

impl Default for DenseMatrices {
    fn default() -> Self {
        Self {
            conductance: [[0.; MAX_UNKNOWN]; MAX_UNKNOWN],
            capacitance: [[0.; MAX_UNKNOWN]; MAX_UNKNOWN],
        }
    }
}

impl Matrices for DenseMatrices {
    fn clear(&mut self, width: usize) -> Result<(), EvaluationError> {
        if width > MAX_UNKNOWN {
            return Err(EvaluationError::LengthMismatch);
        }
        *self = Self::default();
        Ok(())
    }

    fn update(
        &mut self,
        kind: Kind,
        row: usize,
        column: usize,
        op: impl FnOnce(f64) -> f64,
    ) -> Result<(), EvaluationError> {
        let matrix = match kind {
            Kind::Static => &mut self.conductance,
            Kind::Storage => &mut self.capacitance,
        };
        let value = &mut matrix[row][column];
        *value = op(*value);
        Ok(())
    }

    fn is_finite(&self, width: usize) -> bool {
        [&self.conductance, &self.capacitance].iter().all(|matrix| {
            matrix[..width]
                .iter()
                .all(|row| row[..width].iter().all(|v| v.is_finite()))
        })
    }
}
