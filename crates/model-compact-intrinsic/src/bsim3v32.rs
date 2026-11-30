//! Physical preparation specific to the four BSIM3v3.2 release modes in
//! ngspice 47. Channel and charge kernel availability is independent of
//! revision selection and the junction-temperature preparation below.

use crate::{
    BoundParameters, Bsim3JunctionTemperature, ModelError, ModelVariant,
    MosDepletionTemperatureCoefficients, MosJunctionDepletion, ParameterScope, ParameterValue,
};

/// Exact physical revision selected within the BSIM3v3.2 source family.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Revision {
    V320,
    V322,
    V323,
    V324,
}

impl Revision {
    /// Resolve documented release spellings, not arbitrary version prefixes.
    ///
    /// # Errors
    /// The release is not one of the four physical modes.
    pub fn select(version: &str) -> Result<Self, ModelError> {
        match version {
            "3.2" | "3.20" | "3.2.0" => Ok(Self::V320),
            "3.22" | "3.2.2" => Ok(Self::V322),
            "3.23" | "3.2.3" => Ok(Self::V323),
            "3.24" | "3.2.4" => Ok(Self::V324),
            _ => Err(ModelError::UnknownBsim3Version(version.to_owned())),
        }
    }

    /// Resolve the final VERSION assignment after source-family dispatch.
    /// The default in the already selected 3.2 family is 3.2.4.
    ///
    /// # Errors
    /// Wrong binding scope/family or an unrecognized final revision.
    pub fn from_bound(source: &BoundParameters) -> Result<Self, ModelError> {
        if source.variant() != ModelVariant::Bsim3V32 || source.scope() != ParameterScope::Model {
            return Err(ModelError::WrongModelScope);
        }
        let slot = ModelVariant::Bsim3V32
            .parameter(ParameterScope::Model, "version")
            .ok_or_else(|| ModelError::UnknownParameter("version".to_owned()))?
            .slot;
        match source.get_slot(slot) {
            None => Ok(Self::V324),
            Some(ParameterValue::Text(version)) => Self::select(version),
            Some(_) => Err(ModelError::WrongModelScope),
        }
    }

    /// Before 3.2.3 the temperature pass writes corrected capacitance
    /// densities back into model storage (b3v32temp.c).
    #[must_use = "determines whether accepted preparation advances model state"]
    pub const fn accumulates_depletion_temperature(self) -> bool {
        matches!(self, Self::V320 | Self::V322)
    }
}

/// Model-owned junction density state across accepted temperature passes.
///
/// Only capacitance densities accumulate in 3.2/3.2.2; junction potentials
/// always derive from the original model values. A fresh model starts with
/// its nominal densities. Instances at a given preparation share the same
/// operating coefficients rather than advancing this state individually.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DepletionState {
    revision: Revision,
    stored: MosJunctionDepletion,
}

/// A candidate temperature pass. Publish `next` only after the entire model
/// preparation succeeds; rejected/speculative preparations have no effect.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DepletionPreparation {
    pub operating: MosJunctionDepletion,
    pub next: DepletionState,
}

impl DepletionState {
    /// Start a new independent model preparation sequence.
    #[must_use = "the state must be retained for later accepted temperature passes"]
    pub const fn new(revision: Revision, nominal: MosJunctionDepletion) -> Self {
        Self {
            revision,
            stored: nominal,
        }
    }

    /// Model-card density readback at the current accepted preparation.
    #[must_use = "these are model storage values, not operating coefficients"]
    pub const fn stored(self) -> MosJunctionDepletion {
        self.stored
    }

    /// Compute operating junction coefficients using the common Berkeley
    /// depletion law. Older releases advance only the three stored densities.
    ///
    /// # Errors
    /// Invalid or nonrepresentable thermal corrections.
    pub fn prepare(
        self,
        thermal: Bsim3JunctionTemperature,
        coefficients: [MosDepletionTemperatureCoefficients; 3],
    ) -> Result<DepletionPreparation, ModelError> {
        let operating = thermal.depletion(self.stored, coefficients)?;
        let next = if self.revision.accumulates_depletion_temperature() {
            Self {
                stored: MosJunctionDepletion {
                    bottom: operating.bottom,
                    sidewall_f_per_m: operating.sidewall_f_per_m,
                    gate_edge_f_per_m: operating.gate_edge_f_per_m,
                    ..self.stored
                },
                ..self
            }
        } else {
            self
        };
        Ok(DepletionPreparation { operating, next })
    }
}
