// BSIM3v3.3.0 numerical extraction from codeandsolder/ngspice-rs-fast
// revision 439ea0903380e7f5e2a651653f595150bad61e9e. See package LICENSE.
//! Model-only default processing from `b3set.c::BSIM3setup`, before instance
//! geometry, state/node allocation, temperature scaling or effective-size
//! `b3check.c` diagnostics. Keep this phase distinct from raw explicit inputs.
use super::{Error, Result, TemperatureModel, defaults_data};
use crate::{
    BoundParameters, Bsim3JunctionModel, Bsim3Revision, ModelError, ModelVariant, MosBottomDensity,
    MosDepletionShape, MosDepletionTemperatureCoefficients, MosJunctionDepletion,
    MosJunctionSaturation, MosPolarity, MosSaturationFallback, ParameterScope, ParameterValue,
    bsim3v32::{JunctionState, Revision},
};

use model_kernel_api::taylor::arithmetic::Scalar;
use std::{cmp::Ordering, sync::Arc};

const EPS_OXIDE: f64 = 3.453_133e-11;
// b3set.c uses this rounded constant, not the platform's full-precision pi.
// Preserve the exact binary64 value of b3set.c's deliberately rounded PI.
const SETUP_PI: f64 = f64::from_bits(0x4009_21fb_5452_4550);

/// One actual C model value and its given bit. Numeric zero initialization
/// is the `GENmodel` allocation rule, not a fallback for a missing parameter.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub(crate) struct ModelField<T> {
    pub(crate) value: T,
    pub(crate) given: bool,
}

impl<T> ModelField<T> {
    fn apply_default(&mut self, value: T) {
        if !self.given {
            self.value = value;
        }
    }
}

impl<S: Scalar> ModelField<S> {
    fn apply_literal(&mut self, value: f64) {
        self.apply_default(S::constant(value));
    }
}

// Numeric names and types come from the generated schema. Every canonical
// numeric parameter is present by construction; aliases are resolved only by
// the public keyword boundary. Integer selectors never inhabit f64 storage.
macro_rules! define_model_values {
    (real { $(($real_name:literal, $real:ident),)* } integer { $(($integer_name:literal, $integer:ident),)* }) => {
        #[derive(Debug, Clone, PartialEq, Eq, Default)]
        pub(crate) struct ModelValues<S = f64> {
            $(pub(crate) $real: ModelField<S>,)*
            $(pub(crate) $integer: ModelField<i32>,)*
        }

        impl ModelValues {
            pub(crate) fn integer(&self, canonical: &str) -> Option<i32> {
                match canonical {
                    $($integer_name => Some(self.$integer.value),)*
                    _ => None,
                }
            }

            pub(crate) fn given(&self, canonical: &str) -> bool {
                match canonical {
                    $($real_name => self.$real.given,)*
                    $($integer_name => self.$integer.given,)*
                    _ => false,
                }
            }

            // Aliases share a catalog slot. Canonical field names are generated
            // from the existing typed native model, not an independent map.
            pub(crate) fn canonical(variant: ModelVariant, name: &str) -> Option<&'static str> {
                let slot = variant.parameter(ParameterScope::Model, name)?.slot;
                [ $($real_name,)* $($integer_name,)* "version", "nmos", "pmos" ]
                    .into_iter()
                    .find(|canonical| variant.parameter(ParameterScope::Model, canonical)
                        .is_some_and(|p| p.slot == slot))
            }

        }

        impl<S: Scalar> ModelValues<S> {
            pub(crate) fn get(&self, canonical: &str) -> Option<S> {
                match canonical {
                    $($real_name => Some(self.$real.value),)*
                    $($integer_name => Some(S::constant(f64::from(self.$integer.value))),)*
                    _ => None,
                }
            }

            pub(crate) fn from_bound(source: &BoundParameters, seed: &mut impl FnMut(&'static str, f64) -> S) -> Result<Self> {
                let mut values = Self::default();
                $(
                    if let Some(value) = bound(source, $real_name)? {
                        let ParameterValue::Real(raw) = value else {
                            return Err(ModelError::WrongModelScope.into());
                        };
                        values.$real = ModelField { value: native_real($real_name, seed($real_name, *raw))?, given: true };
                    }
                )*
                $(
                    if let Some(value) = bound(source, $integer_name)? {
                        let ParameterValue::Integer(raw) = value else {
                            return Err(ModelError::WrongModelScope.into());
                        };
                        values.$integer = ModelField { value: *raw, given: true };
                    }
                )*
                Ok(values)
            }

        }
    };
}

defaults_data::model_fields!(define_model_values);

fn bound<'a>(source: &'a BoundParameters, name: &str) -> Result<Option<&'a ParameterValue>> {
    let Some(spec) = source.variant().parameter(source.scope(), name) else {
        // These two fields were introduced in the v3.3 schema. Their zero
        // defaults are never source-visible in v3.2 and their laws are disabled.
        if source.variant() == ModelVariant::Bsim3V1
            || (source.variant() == ModelVariant::Bsim3V32
                && matches!(name, "acnqsmod" | "lintnoi"))
        {
            return Ok(None);
        }
        return Err(ModelError::UnknownParameter(name.to_owned()).into());
    };
    Ok(source.get_slot(spec.slot))
}

fn native_real<S: Scalar>(name: &str, raw: S) -> Result<S> {
    let threshold = match name {
        "nch" | "lnch" | "wnch" | "pnch" => 1e20,
        "ngate" => 1.000_001e24,
        "lngate" | "wngate" | "pngate" => 1e23,
        _ => f64::INFINITY,
    };
    if name == "tnom" {
        let kelvin = raw.offset(273.15);
        if kelvin.is_finite() && kelvin.value() > 0. {
            Ok(kelvin)
        } else {
            Err(ModelError::InvalidNominalTemperature.into())
        }
    } else {
        if raw.value().partial_cmp(&threshold) == Some(Ordering::Equal)
            && raw.compare(threshold) == Some(Ordering::Greater)
        {
            return Err(Error::Domain(format!(
                "BSIM3 {name} sensitivity crosses a discontinuous input-unit conversion"
            )));
        }
        Ok(if raw.value() > threshold {
            raw.scale(1e-6)
        } else {
            raw
        })
    }
}

/// A model selector reset performed by `b3set.c`, with the given flag retained.
/// Device-layer code returns diagnostics rather than printing them.
#[derive(Debug, Clone, PartialEq)]
pub struct ModelWarning {
    /// Canonical input keyword.
    pub parameter: &'static str,
    /// The value supplied to setup, after integer setter conversion.
    pub supplied: f64,
    /// The default selected by C's recovery rule.
    pub replacement: f64,
    /// Upstream behavior reference.
    pub c_reference: &'static str,
}

/// Explicit witness that source dispatch selected the v3.3 physical family.
/// VERSION's later setter values are diagnostic data, not another dispatch.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SelectedVersion(());

impl SelectedVersion {
    /// Select the native directory from the first source VERSION token.
    ///
    /// # Errors
    /// The source selected a distinct, unqualified physical revision.
    pub fn select(first: Option<&str>) -> Result<Self> {
        if !matches!(
            ModelVariant::from_level_version(8, first),
            Ok(ModelVariant::Bsim3V33)
        ) {
            return Err(Error::unsupported(
                format!(
                    "BSIM3 v3.3 kernel cannot evaluate selected VERSION={}",
                    first.unwrap_or("default")
                ),
                "src/spicelib/parser/inpfindv.c (model revision)",
            ));
        }
        Ok(Self(()))
    }
}

/// BSIM3 model defaults before geometry or temperature processing.
///
/// Model fields as the model-only part of `b3set.c` leaves them, not a
/// temperature- or geometry-processed transistor. Zero-initialized but ungiven
/// fields (such as K1/K2) remain distinguishable through [`Self::is_given`].
#[derive(Debug, Clone, PartialEq)]
pub struct ModelDefaults<S = f64> {
    pub(super) values: ModelValues<S>,
    pub(super) source: Arc<BoundParameters>,
    pub(super) nominal_temperature_input: S,
    pub(super) overlap_defaults: OverlapDefaults,
    version_given: bool,
    revision: Bsim3Revision,
    length_multiplier: Option<ModelField<S>>,
    /// Effective NMOS (+1) or PMOS (-1), after ordered type flags.
    pub polarity: i8,
    /// VERSION's last string setter, or C's setup default `3.3.0`.
    pub version: String,
    /// C's `BSIM3cox`, calculated from TOX (F/m²).
    pub oxide_capacitance: S,
    /// C's NQS selector reset warnings, in setup order.
    pub warnings: Vec<ModelWarning>,
}

/// Default overlap-capacitance policy. Explicit model coefficients retain
/// their values under either rule; only omitted coefficients differ.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum OverlapDefaults {
    /// Berkeley v3.3 native default: derive the bulk overlap from DWC.
    Berkeley,
    /// Zero bulk overlap and nonnegative inferred source/drain overlap.
    ZeroBulkNonnegative,
}

impl ModelDefaults {
    /// C's given-bit state, not whether the final number differs from a
    /// default. Aliases (and the two type flags) share their actual C bit.
    #[must_use = "the result distinguishes explicitly supplied parameters from setup defaults even when their values coincide"]
    pub fn is_given(&self, name: &str) -> bool {
        if name.eq_ignore_ascii_case("lmlt") {
            return self.length_multiplier.is_some_and(|field| field.given);
        }
        ModelValues::canonical(self.revision.variant(), name).is_some_and(|canonical| {
            match canonical {
                "nmos" | "pmos" => true,
                "version" => self.version_given,
                field => self.values.given(field),
            }
        })
    }

    pub(crate) fn scale_length(&self, length: f64) -> f64 {
        self.length_multiplier
            .map_or(length, |field| length * field.value)
    }

    /// Initialize revision-specific native junction state from the already
    /// resolved model defaults. Only v3.2 uses this temperature history.
    #[must_use = "retain the returned state for accepted model temperature passes"]
    pub fn junction_state(&self) -> Option<JunctionState> {
        let Bsim3Revision::V32(revision) = self.revision else {
            return None;
        };
        let v = &self.values;
        let depletion = MosJunctionDepletion {
            bottom: MosBottomDensity::PerSquareMetre(v.cj.value),
            bottom_shape: MosDepletionShape {
                potential_v: v.pb.value,
                grading: v.mj.value,
            },
            sidewall_f_per_m: v.cjsw.value,
            sidewall_shape: MosDepletionShape {
                potential_v: v.pbsw.value,
                grading: v.mjsw.value,
            },
            gate_edge_f_per_m: v.cjswg.value,
            gate_edge_shape: MosDepletionShape {
                potential_v: v.pbswg.value,
                grading: v.mjswg.value,
            },
            fallback_f: 0.,
        };
        let coefficients =
            |capacitance_per_k, potential_v_per_k| MosDepletionTemperatureCoefficients {
                capacitance_per_k,
                potential_v_per_k,
            };
        Some(JunctionState::new(
            revision,
            Bsim3JunctionModel {
                saturation: MosJunctionSaturation {
                    bottom: MosBottomDensity::PerSquareMetre(v.js.value.max(0.)),
                    sidewall_a_per_m: v.jsw.value.max(0.),
                    fallback: MosSaturationFallback::ZeroGeometry(1e-14),
                },
                depletion,
                depletion_temperature: [
                    coefficients(v.tcj.value, v.tpb.value),
                    coefficients(v.tcjsw.value, v.tpbsw.value),
                    coefficients(v.tcjswg.value, v.tpbswg.value),
                ],
                nominal_temperature_k: v.tnom.value,
                emission_coefficient: v.nj.value,
                saturation_temperature_exponent: v.xti.value,
                limiting_current_a: v.ijth.value,
            },
        ))
    }

    /// Prepare a model selected by the native v3.2 source schema. The final
    /// ordered VERSION assignment resolves the exact supported physical mode.
    ///
    /// # Errors
    /// Invalid binding, unsupported revision or invalid nominal temperature.
    pub fn prepare_v32(
        source: &BoundParameters,
        polarity: MosPolarity,
        nominal_temperature_k: f64,
    ) -> Result<Self> {
        Self::prepare_v32_with_overlap(
            source,
            polarity,
            nominal_temperature_k,
            OverlapDefaults::Berkeley,
        )
    }

    /// Prepare an exact v3.2 release with independently selected physical
    /// overlap defaults. Source-specific junctions are prepared separately.
    ///
    /// # Errors
    /// Wrong schema/scope, unsupported revision or invalid temperature.
    pub fn prepare_v32_with_overlap(
        source: &BoundParameters,
        polarity: MosPolarity,
        nominal_temperature_k: f64,
        overlap_defaults: OverlapDefaults,
    ) -> Result<Self> {
        let revision = Bsim3Revision::V32(Revision::from_bound(source)?);
        Self::prepare_revision(
            source,
            polarity,
            nominal_temperature_k,
            revision,
            overlap_defaults,
        )
    }

    /// Apply the model-level temperature pass, using absolute Kelvin.
    /// # Errors
    /// Invalid temperature or nonfinite derived quantity.
    pub fn at_temperature(&self, temperature_k: f64) -> Result<TemperatureModel> {
        TemperatureModel::new(self, temperature_k)
    }

    /// Prepare a selected v3.3 model from raw, typed model-card coefficients.
    /// The caller resolves the ordered NMOS/PMOS setters against the model
    /// family before this call; their result is the physical polarity.
    /// Explicit TNOM is in native deck Celsius, default nominal temperature
    /// is absolute Kelvin. The already selected variant determines equations,
    /// while the last VERSION setter is retained for parameter diagnostics.
    ///
    /// # Errors
    /// Wrong variant/scope, invalid nominal temperature, or inconsistent schema.
    pub fn prepare(
        source: &BoundParameters,
        polarity: MosPolarity,
        nominal_temperature_k: f64,
        selected: SelectedVersion,
    ) -> Result<Self> {
        Self::prepare_with_overlap(
            source,
            polarity,
            nominal_temperature_k,
            selected,
            OverlapDefaults::Berkeley,
        )
    }

    /// Prepare a model with a separately selected physical overlap-default law.
    ///
    /// # Errors
    /// Wrong variant/scope, invalid nominal temperature, or inconsistent schema.
    pub fn prepare_with_overlap(
        source: &BoundParameters,
        polarity: MosPolarity,
        nominal_temperature_k: f64,
        _selected: SelectedVersion,
        overlap_defaults: OverlapDefaults,
    ) -> Result<Self> {
        Self::prepare_revision(
            source,
            polarity,
            nominal_temperature_k,
            Bsim3Revision::V33,
            overlap_defaults,
        )
    }

    fn prepare_revision(
        source: &BoundParameters,
        polarity: MosPolarity,
        nominal_temperature_k: f64,
        revision: Bsim3Revision,
        overlap_defaults: OverlapDefaults,
    ) -> Result<Self> {
        Self::prepare_revision_with(
            source,
            polarity,
            nominal_temperature_k,
            revision,
            overlap_defaults,
            |_, value| value,
        )
    }
}

impl<S: Scalar> ModelDefaults<S> {
    /// Native physical revision retained from the source binding.
    #[must_use = "the physical release selects constitutive equations"]
    pub const fn revision(&self) -> Bsim3Revision {
        self.revision
    }

    /// A numeric model field, including setup defaults and zero initialization.
    /// Flags and VERSION are exposed separately; aliases use the same C ID.
    #[must_use = "the returned option distinguishes a resolved numeric model field from an unknown or nonnumeric parameter"]
    pub fn get(&self, name: &str) -> Option<S> {
        if name.eq_ignore_ascii_case("lmlt") {
            return self.length_multiplier.map(|field| field.value);
        }
        self.values.get(ModelValues::<f64>::canonical(
            self.revision.variant(),
            name,
        )?)
    }

    pub(super) fn prepare_revision_with(
        source: &BoundParameters,
        polarity: MosPolarity,
        nominal_temperature_k: S,
        revision: Bsim3Revision,
        overlap_defaults: OverlapDefaults,
        mut seed: impl FnMut(&'static str, f64) -> S,
    ) -> Result<Self> {
        if revision == Bsim3Revision::V31 {
            return Err(ModelError::WrongModelScope.into());
        }
        if source.variant() != revision.variant() || source.scope() != ParameterScope::Model {
            return Err(ModelError::WrongModelScope.into());
        }
        if !nominal_temperature_k.is_finite() || nominal_temperature_k.value() <= 0. {
            return Err(ModelError::InvalidNominalTemperature.into());
        }
        let version = bound(source, "version")?;
        let length_multiplier = if matches!(revision, Bsim3Revision::V32(_)) {
            Some(match bound(source, "lmlt")? {
                Some(ParameterValue::Real(value)) => ModelField {
                    value: seed("lmlt", *value),
                    given: true,
                },
                None => ModelField {
                    value: S::constant(1.),
                    given: false,
                },
                _ => return Err(ModelError::WrongModelScope.into()),
            })
        } else {
            None
        };
        let mut result = Self {
            revision,
            source: Arc::new(source.clone()),
            nominal_temperature_input: nominal_temperature_k,
            overlap_defaults,
            length_multiplier,
            values: ModelValues::from_bound(source, &mut seed)?,
            version_given: version.is_some(),
            polarity: match polarity {
                MosPolarity::Nmos => 1,
                MosPolarity::Pmos => -1,
            },
            version: match version {
                Some(ParameterValue::Text(value)) => value.clone(),
                None => match revision {
                    Bsim3Revision::V31 => return Err(ModelError::WrongModelScope.into()),
                    Bsim3Revision::V32(_) => "3.2.4",
                    Bsim3Revision::V33 => "3.3.0",
                }
                .into(),
                _ => return Err(ModelError::WrongModelScope.into()),
            },
            oxide_capacitance: S::constant(0.),
            warnings: Vec::new(),
        };
        let values = &mut result.values;
        apply_revision_literals(values, 3);
        for (name, field) in [
            ("nqsmod", &mut result.values.nqsmod),
            ("acnqsmod", &mut result.values.acnqsmod),
        ] {
            let selector = field.value;
            if !matches!(selector, 0 | 1) {
                field.value = 0;
                result.warnings.push(ModelWarning {
                    parameter: name,
                    supplied: f64::from(selector),
                    replacement: 0.,
                    c_reference: "src/spicelib/devices/bsim3/b3set.c (NQS selector reset)",
                });
            }
        }
        let values = &mut result.values;
        apply_common_defaults(values, result.polarity > 0, nominal_temperature_k);
        values.toxm.apply_default(values.tox.value);
        values.llc.apply_default(values.ll.value);
        values.lwc.apply_default(values.lw.value);
        values.lwlc.apply_default(values.lwl.value);
        values.wlc.apply_default(values.wl.value);
        values.wwc.apply_default(values.ww.value);
        values.wwlc.apply_default(values.wwl.value);
        result.derive_capacitances(overlap_defaults);
        Ok(result)
    }

    fn derive_capacitances(&mut self, policy: OverlapDefaults) {
        self.oxide_capacitance = derive_capacitances(&mut self.values, policy);
    }
}

/// Common model-only rules from the Berkeley v3.1 and v3.3 setup routines.
/// The revision's caller applies distinct selectors and later-only rules.
pub(crate) fn apply_common_defaults<S: Scalar>(
    values: &mut ModelValues<S>,
    nmos: bool,
    nominal_temperature_k: S,
) {
    values.vth0.apply_literal(if nmos { 0.7 } else { -0.7 });
    values.u0.apply_literal(if nmos { 0.067 } else { 0.025 });
    values.noia.apply_literal(if nmos { 1e20 } else { 9.9e18 });
    values.noib.apply_literal(if nmos { 5e4 } else { 2.4e3 });
    values
        .noic
        .apply_literal(if nmos { -1.4e-12 } else { 1.4e-12 });
    let mobility_three = values.mobmod.value == 3;
    values
        .uc
        .apply_literal(if mobility_three { -0.0465 } else { -0.0465e-9 });
    values
        .uc1
        .apply_literal(if mobility_three { -0.056 } else { -0.056e-9 });
    values.tnom.apply_default(nominal_temperature_k);

    values.dsub.apply_default(values.drout.value);
    values.dwc.apply_default(values.wint.value);
    values.dlc.apply_default(values.lint.value);
    values.cjswg.apply_default(values.cjsw.value);
    values.pbswg.apply_default(values.pbsw.value);
    values.mjswg.apply_default(values.mjsw.value);
}

pub(crate) fn derive_capacitances<S: Scalar>(
    values: &mut ModelValues<S>,
    policy: OverlapDefaults,
) -> S {
    // A nonpositive TOX/TOXM or negative IJTH is reported by
    // `b3check.c` in the instance phase, with C's own message.
    let tox = values.tox.value;
    let cox = S::constant(EPS_OXIDE) / tox;
    if !values.cf.given {
        let fringe_ratio = S::constant(0.4e-6) / tox;
        let fringe_argument = fringe_ratio.offset(1.);
        let fringe = fringe_argument.ln().scale(2. * EPS_OXIDE / SETUP_PI);
        values.cf.value = fringe;
    }
    let overlap_length = values.dlc.value;
    for (overlap, fringe) in [
        (&mut values.cgdo, values.cgdl.value),
        (&mut values.cgso, values.cgsl.value),
    ] {
        if !overlap.given {
            let value = if values.dlc.given && overlap_length.compare(0.) == Some(Ordering::Greater)
            {
                let overlap_capacitance = overlap_length * cox;
                overlap_capacitance - fringe
            } else {
                values.xj.value.scale(0.6) * cox
            };
            overlap.value = match policy {
                OverlapDefaults::Berkeley => value,
                OverlapDefaults::ZeroBulkNonnegative => {
                    if value.compare(0.) == Some(Ordering::Less) {
                        S::constant(0.)
                    } else {
                        value
                    }
                }
            };
        }
    }
    if !values.cgbo.given {
        values.cgbo.value = match policy {
            OverlapDefaults::Berkeley => values.dwc.value.scale(2.) * cox,
            OverlapDefaults::ZeroBulkNonnegative => S::constant(0.),
        };
    }
    cox
}

pub(crate) fn apply_revision_literals<S: Scalar>(values: &mut ModelValues<S>, capmod: i32) {
    defaults_data::apply_literal_defaults!(values, capmod);
}

#[cfg(test)]
mod parameter_tests {
    use super::*;
    use crate::ParameterType;
    use model_kernel_api::taylor::arithmetic::Tangent;

    #[test]
    fn every_real_model_slot_accepts_a_source_tangent()
    -> std::result::Result<(), Box<dyn std::error::Error>> {
        let baseline = BoundParameters::bind(ModelVariant::Bsim3V33, ParameterScope::Model, [])?;
        let defaults = ModelDefaults::prepare(
            &baseline,
            MosPolarity::Nmos,
            300.15,
            SelectedVersion::select(None)?,
        )?;
        let mut seen = std::collections::BTreeSet::new();
        for spec in ModelVariant::Bsim3V33.parameters(ParameterScope::Model) {
            if spec.kind != ParameterType::Real || !seen.insert(spec.slot) {
                continue;
            }
            let raw = match spec.name {
                "tnom" => 27.,
                "nch" | "lnch" | "wnch" | "pnch" => 1.7e23,
                "ngate" | "lngate" | "wngate" | "pngate" => 2e25,
                name => defaults.get(name).ok_or("missing numeric default")?,
            };
            let source = BoundParameters::bind(
                ModelVariant::Bsim3V33,
                ParameterScope::Model,
                [(spec.name, ParameterValue::Real(raw))],
            )?;
            let germ = Tangent::from_coefficients([raw, 1.])?;
            let model = ModelDefaults::prepare_revision_with(
                &source,
                MosPolarity::Nmos,
                Tangent::constant(300.15),
                Bsim3Revision::V33,
                OverlapDefaults::Berkeley,
                |_, _| germ,
            )?;
            let scalar = ModelDefaults::prepare(
                &source,
                MosPolarity::Nmos,
                300.15,
                SelectedVersion::select(None)?,
            )?;
            let actual = model.get(spec.name).ok_or("missing germ")?;
            assert_eq!(
                actual.value().to_bits(),
                scalar.get(spec.name).ok_or("missing scalar")?.to_bits(),
                "{}",
                spec.name
            );
            let slope: f64 = if matches!(
                spec.name,
                "nch" | "lnch" | "wnch" | "pnch" | "ngate" | "lngate" | "wngate" | "pngate"
            ) {
                1e-6
            } else {
                1.
            };
            assert_eq!(
                actual.coefficient(1).to_bits(),
                slope.to_bits(),
                "{}",
                spec.name
            );
        }
        assert!(seen.len() > 400, "{}", seen.len());
        Ok(())
    }

    #[test]
    fn unit_conversion_discontinuity_is_not_a_derivative()
    -> std::result::Result<(), Box<dyn std::error::Error>> {
        let upward = Tangent::from_coefficients([1e20, 1.])?;
        assert!(native_real("nch", upward).is_err());
        let downward = Tangent::from_coefficients([1e20, -1.])?;
        assert_eq!(
            native_real("nch", downward)?.coefficient(1).to_bits(),
            (-1_f64).to_bits()
        );
        Ok(())
    }
}
