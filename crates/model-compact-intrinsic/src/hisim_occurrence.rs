//! Shared immutable occurrence storage for the `HiSIM` family.
//!
//! The physical model retains its own geometry, material and topology
//! types. Only the canonical parameter block, original-card presence and
//! sparse size-binned coefficients have a common representation.

use crate::BoundParameters;

/// Prepared source occurrence with a family-specific geometry and material.
#[derive(Clone, Debug, PartialEq)]
pub struct PreparedHiSimOccurrence<G, M> {
    parameters: BoundParameters,
    given: Box<[bool]>,
    geometry: G,
    binned: Box<[Option<f64>]>,
    pub(crate) material: M,
}

impl<G: Copy, M> PreparedHiSimOccurrence<G, M> {
    pub(crate) fn new(
        parameters: BoundParameters,
        original: &BoundParameters,
        geometry: G,
        binned: Box<[Option<f64>]>,
        material: M,
    ) -> Self {
        Self {
            parameters,
            given: original.values.iter().map(Option::is_some).collect(),
            geometry,
            binned,
            material,
        }
    }

    /// All occurrence-card inputs and resolved defaults in source units.
    #[must_use = "the parameter block contains the resolved occurrence"]
    pub const fn parameters(&self) -> &BoundParameters {
        &self.parameters
    }

    /// Whether the original instance card supplied this canonical slot.
    #[must_use = "given bits distinguish inherited values from explicit overrides"]
    pub fn explicitly_given(&self, slot: u16) -> bool {
        self.given.get(usize::from(slot)).copied().unwrap_or(false)
    }

    /// Source-specific size-dependent geometry.
    #[must_use = "the dimensions determine the constitutive laws"]
    pub const fn geometry(&self) -> G {
        self.geometry
    }

    /// Size-binned model coefficient after the family's unit conversions.
    #[must_use = "the lookup distinguishes binned from non-binned parameters"]
    pub fn binned_model_slot(&self, slot: u16) -> Option<f64> {
        self.binned.get(usize::from(slot)).copied().flatten()
    }
}
