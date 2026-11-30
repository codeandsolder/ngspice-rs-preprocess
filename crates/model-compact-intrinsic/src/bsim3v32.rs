//! Physical preparation specific to the four BSIM3v3.2 release modes in
//! ngspice 47.
//!
//! Channel and charge kernel availability is independent of
//! revision selection and the junction-temperature preparation below.

use crate::{
    BoundParameters, Bsim3JunctionModel, ModelError, ModelVariant, MosBottomDensity,
    MosDepletionShape, MosDepletionTemperatureCoefficients, MosJunctionDepletion,
    MosJunctionSaturation, MosSaturationFallback, ParameterScope, ParameterValue,
    PreparedBsim3JunctionModel,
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

    /// Bind native v3.2 junction defaults and explicit model-card setters.
    ///
    /// The circuit nominal temperature is absolute Kelvin; explicit TNOM is
    /// Celsius. Gate-side defaults inherit the corresponding sidewall value.
    /// Geometry and series resistance are selected separately by the caller.
    ///
    /// # Errors
    /// Wrong family, unrecognized release or invalid nominal temperature.
    pub fn from_bound(
        source: &BoundParameters,
        circuit_nominal_k: f64,
    ) -> Result<Self, ModelError> {
        let revision = Revision::from_bound(source)?;
        let lookup = |name: &str| -> Result<Option<f64>, ModelError> {
            let slot = source
                .variant()
                .parameter(ParameterScope::Model, name)
                .ok_or_else(|| ModelError::UnknownParameter(name.to_owned()))?
                .slot;
            match source.get_slot(slot) {
                None => Ok(None),
                Some(ParameterValue::Real(value)) => Ok(Some(*value)),
                Some(_) => Err(ModelError::WrongModelScope),
            }
        };
        let real = |name, default| Ok::<_, ModelError>(lookup(name)?.unwrap_or(default));
        let nominal_temperature_k =
            lookup("tnom")?.map_or(circuit_nominal_k, |celsius| celsius + 273.15);
        if !nominal_temperature_k.is_finite() || nominal_temperature_k <= 0. {
            return Err(ModelError::InvalidNominalTemperature);
        }
        let sidewall_f_per_m = real("cjsw", 5e-10)?;
        let sidewall_shape = MosDepletionShape {
            potential_v: real("pbsw", 1.)?,
            grading: real("mjsw", 0.33)?,
        };
        let coefficients = |capacitance, potential| {
            Ok::<_, ModelError>(MosDepletionTemperatureCoefficients {
                capacitance_per_k: real(capacitance, 0.)?,
                potential_v_per_k: real(potential, 0.)?,
            })
        };
        let model = Bsim3JunctionModel {
            saturation: MosJunctionSaturation {
                // The native temperature pass clamps negative saturation densities to zero.
                bottom: MosBottomDensity::PerSquareMetre(real("js", 1e-4)?.max(0.)),
                sidewall_a_per_m: real("jsw", 0.)?.max(0.),
                fallback: MosSaturationFallback::ZeroGeometry(1e-14),
            },
            depletion: MosJunctionDepletion {
                bottom: MosBottomDensity::PerSquareMetre(real("cj", 5e-4)?),
                bottom_shape: MosDepletionShape {
                    potential_v: real("pb", 1.)?,
                    grading: real("mj", 0.5)?,
                },
                sidewall_f_per_m,
                sidewall_shape,
                gate_edge_f_per_m: real("cjswg", sidewall_f_per_m)?,
                gate_edge_shape: MosDepletionShape {
                    potential_v: real("pbswg", sidewall_shape.potential_v)?,
                    grading: real("mjswg", sidewall_shape.grading)?,
                },
                fallback_f: 0.,
            },
            depletion_temperature: [
                coefficients("tcj", "tpb")?,
                coefficients("tcjsw", "tpbsw")?,
                coefficients("tcjswg", "tpbswg")?,
            ],
            nominal_temperature_k,
            emission_coefficient: real("nj", 1.)?,
            saturation_temperature_exponent: real("xti", 3.)?,
            limiting_current_a: real("ijth", 0.1)?,
        };
        Ok(Self::new(revision, model))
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
