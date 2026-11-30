//! Physical preparation specific to the four BSIM3v3.2 release modes in
//! ngspice 47.
//!
//! Channel and charge kernel availability is independent of
//! revision selection and the junction-temperature preparation below.

use crate::{
    BoundParameters, Bsim3JunctionModel, ModelError, ModelVariant, MosJunctionDepletion,
    ParameterScope, ParameterValue, PreparedBsim3JunctionModel,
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

/// Native occurrence state across accepted device setup passes.
///
/// In v3.2,
/// LMLT mutates the drawn length at every setup, not every temperature pass
/// or Newton load. Retaining the source separately allows a deck reset.
#[derive(Clone, Debug, PartialEq)]
pub struct OccurrenceState {
    source: std::sync::Arc<BoundParameters>,
    length: f64,
    setup_done: bool,
}

impl OccurrenceState {
    /// Bind an unelaborated occurrence. The default drawn length is 5 µm.
    ///
    /// # Errors
    /// Wrong schema/scope or wrong typed length slot.
    pub fn from_bound(source: BoundParameters) -> Result<Self, ModelError> {
        if source.variant() != ModelVariant::Bsim3V32 || source.scope() != ParameterScope::Instance
        {
            return Err(ModelError::WrongModelScope);
        }
        let length_slot = ModelVariant::Bsim3V32
            .parameter(ParameterScope::Instance, "l")
            .ok_or_else(|| ModelError::UnknownParameter("l".to_owned()))?
            .slot;
        let length = match source.get_slot(length_slot) {
            Some(ParameterValue::Real(value)) => *value,
            None => 5e-6,
            _ => return Err(ModelError::WrongModelScope),
        };
        Ok(Self {
            source: std::sync::Arc::new(source),
            length,
            setup_done: false,
        })
    }

    /// The original typed card; rebuilding from this resets setup history.
    #[must_use = "the source card remains distinct from mutated native state"]
    pub fn source(&self) -> &BoundParameters {
        &self.source
    }

    /// Current drawn length after the accepted setup passes.
    #[must_use = "this is the actual drawn length at the current setup"]
    pub const fn length(&self) -> f64 {
        self.length
    }

    pub(crate) const fn prepared_length(&self) -> Option<f64> {
        if self.setup_done {
            Some(self.length)
        } else {
            None
        }
    }

    /// Stage one native setup pass, without advancing this occurrence.
    /// Native parameter readback applies LMLT again; it is not the geometry.
    ///
    /// # Errors
    /// Wrong physical family or nonpositive/nonrepresentable scaled length.
    pub fn next_setup(&self, model: &crate::bsim3v33::ModelDefaults) -> Result<Self, ModelError> {
        if !matches!(model.revision(), crate::Bsim3Revision::V32(_)) {
            return Err(ModelError::WrongModelScope);
        }
        let length = model.scale_length(self.length);
        if !length.is_finite() || length <= 0. {
            return Err(ModelError::InvalidPhysicalParameter(
                "BSIM3 v3.2 drawn length",
            ));
        }
        Ok(Self {
            source: std::sync::Arc::clone(&self.source),
            length,
            setup_done: true,
        })
    }
}

/// Model-owned junction density state across accepted temperature passes.
///
/// Only capacitance densities accumulate in 3.2/3.2.2; junction potentials
/// always derive from the original model values. A fresh model starts with
/// its nominal densities. Instances at a given preparation share the same
/// operating coefficients rather than advancing this state individually.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct JunctionState {
    revision: Revision,
    model: Bsim3JunctionModel,
}

/// A candidate temperature pass. Publish `next` only after the entire model
/// preparation succeeds; rejected/speculative preparations have no effect.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct JunctionPreparation {
    pub operating: PreparedBsim3JunctionModel,
    pub next: JunctionState,
}

impl JunctionState {
    /// Start a new independent model preparation sequence.
    #[must_use = "the state must be retained for later accepted temperature passes"]
    pub const fn new(revision: Revision, model: Bsim3JunctionModel) -> Self {
        Self { revision, model }
    }

    /// Model-card density readback at the current accepted preparation.
    #[must_use = "these are model storage values, not operating coefficients"]
    pub const fn stored(self) -> MosJunctionDepletion {
        self.model.depletion
    }

    /// Compute operating junction coefficients using the common Berkeley
    /// depletion law. Older releases advance only the three stored densities.
    ///
    /// # Errors
    /// Invalid or nonrepresentable thermal corrections.
    pub fn prepare(self, operating_temperature_k: f64) -> Result<JunctionPreparation, ModelError> {
        let operating = self.model.at_temperature(operating_temperature_k)?;
        let depletion = operating.depletion();
        let next = if self.revision.accumulates_depletion_temperature() {
            Self {
                model: Bsim3JunctionModel {
                    depletion: MosJunctionDepletion {
                        bottom: depletion.bottom,
                        sidewall_f_per_m: depletion.sidewall_f_per_m,
                        gate_edge_f_per_m: depletion.gate_edge_f_per_m,
                        ..self.model.depletion
                    },
                    ..self.model
                },
                ..self
            }
        } else {
            self
        };
        Ok(JunctionPreparation { operating, next })
    }
}
