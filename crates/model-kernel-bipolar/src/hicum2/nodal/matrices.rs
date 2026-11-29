//! Matrix storage for the single physical nodal reduction algorithm.

use super::{Layout, MAX_UNKNOWN, stamps, topology::Node};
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
    /// Accumulate the named source-node and NQS partials in source order.
    /// # Errors
    /// Invalid or undeclared derivative.
    fn add_gradient(
        &mut self,
        layout: Layout,
        kind: Kind,
        row: usize,
        gradient: stamps::Gradient,
        scale: f64,
    ) -> Result<(), EvaluationError> {
        self.add_named(layout, kind, row, &gradient.nodes, scale)?;
        let states = [
            gradient.states.current_first,
            gradient.states.current_second,
            gradient.states.stored_charge,
        ];
        for (position, value) in states.into_iter().enumerate() {
            if let Some(column) = layout.nqs_slot(position) {
                self.update(kind, row, column, |v| scale.mul_add(value, v))?;
            } else if value != 0. {
                return Err(EvaluationError::InvalidPhysicalDomain);
            }
        }
        Ok(())
    }

    /// Accumulate only the electrical named-node gradient, preserving alias
    /// accumulation order. Used for both source and transit-time partials.
    /// # Errors
    /// Invalid or undeclared derivative.
    fn add_named(
        &mut self,
        layout: Layout,
        kind: Kind,
        row: usize,
        gradient: &[f64; Node::COUNT],
        scale: f64,
    ) -> Result<(), EvaluationError> {
        for node in Node::ALL {
            self.update(kind, row, layout.node(node), |v| {
                scale.mul_add(gradient[node.index()], v)
            })?;
        }
        Ok(())
    }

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
