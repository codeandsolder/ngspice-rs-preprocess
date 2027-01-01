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

const EPS_OXIDE: f64 = 3.453_133e-11;
// b3set.c uses this rounded constant, not the platform's full-precision pi.
// Preserve the exact binary64 value of b3set.c's deliberately rounded PI.
const SETUP_PI: f64 = f64::from_bits(0x4009_21fb_5452_4550);

/// One actual C model value and its given bit. Numeric zero initialization
/// is the `GENmodel` allocation rule, not a fallback for a missing parameter.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub(super) struct ModelField<T> {
    pub(super) value: T,
    pub(super) given: bool,
}

impl<T> ModelField<T> {
    fn apply_default(&mut self, value: T) {
        if !self.given {
            self.value = value;
        }
    }
}

// Numeric names and types come from the generated schema. Every canonical
// numeric parameter is present by construction; aliases are resolved only by
// the public keyword boundary. Integer selectors never inhabit f64 storage.
macro_rules! define_model_values {
    (real { $(($real_name:literal, $real:ident),)* } integer { $(($integer_name:literal, $integer:ident),)* }) => {
        #[derive(Debug, Clone, PartialEq, Default)]
        pub(super) struct ModelValues {
            $(pub(super) $real: ModelField<f64>,)*
            $(pub(super) $integer: ModelField<i32>,)*
        }

        impl ModelValues {
            fn get(&self, canonical: &str) -> Option<f64> {
                match canonical {
                    $($real_name => Some(self.$real.value),)*
                    $($integer_name => Some(f64::from(self.$integer.value)),)*
                    _ => None,
                }
            }

            fn given(&self, canonical: &str) -> bool {
                match canonical {
                    $($real_name => self.$real.given,)*
                    $($integer_name => self.$integer.given,)*
                    _ => false,
                }
            }

            fn from_bound(source: &BoundParameters) -> Result<Self> {
                let mut values = Self::default();
                $(
                    if let Some(value) = bound(source, $real_name)? {
                        let ParameterValue::Real(raw) = value else {
                            return Err(ModelError::WrongModelScope.into());
                        };
                        values.$real = ModelField { value: native_real($real_name, *raw)?, given: true };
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

            // Aliases share a catalog slot. Canonical field names are generated
            // from the existing typed native model, not an independent map.
            fn canonical(variant: ModelVariant, name: &str) -> Option<&'static str> {
                let slot = variant.parameter(ParameterScope::Model, name)?.slot;
                [ $($real_name,)* $($integer_name,)* "version", "nmos", "pmos" ]
                    .into_iter()
                    .find(|canonical| variant.parameter(ParameterScope::Model, canonical)
                        .is_some_and(|p| p.slot == slot))
            }

        }
    };
}

defaults_data::model_fields!(define_model_values);

fn bound<'a>(source: &'a BoundParameters, name: &str) -> Result<Option<&'a ParameterValue>> {
    let Some(spec) = source.variant().parameter(source.scope(), name) else {
        // These two fields were introduced in the v3.3 schema. Their zero
        // defaults are never source-visible in v3.2 and their laws are disabled.
        if source.variant() == ModelVariant::Bsim3V32 && matches!(name, "acnqsmod" | "lintnoi") {
            return Ok(None);
        }
        return Err(ModelError::UnknownParameter(name.to_owned()).into());
    };
    Ok(source.get_slot(spec.slot))
}

fn native_real(name: &str, raw: f64) -> Result<f64> {
    let threshold = match name {
        "nch" | "lnch" | "wnch" | "pnch" => 1e20,
        "ngate" => 1.000_001e24,
        "lngate" | "wngate" | "pngate" => 1e23,
        _ => f64::INFINITY,
    };
    if name == "tnom" {
        let kelvin = raw + 273.15;
        if kelvin.is_finite() && kelvin > 0. {
            Ok(kelvin)
        } else {
            Err(ModelError::InvalidNominalTemperature.into())
        }
    } else {
        Ok(if raw > threshold { raw * 1e-6 } else { raw })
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
pub struct ModelDefaults {
    pub(super) values: ModelValues,
    version_given: bool,
    revision: Bsim3Revision,
    pub(super) explicit_resistance: ExplicitSeriesResistance,
    pub(super) nqs_drift_geometry: NqsDriftGeometry,
    length_multiplier: Option<ModelField<f64>>,
    /// Effective NMOS (+1) or PMOS (-1), after ordered type flags.
    pub polarity: i8,
    /// VERSION's last string setter, or C's setup default `3.3.0`.
    pub version: String,
    /// C's `BSIM3cox`, calculated from TOX (F/m²).
    pub oxide_capacitance: f64,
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

/// Physical series resistance law for explicit drain/source diffusion geometry.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum ExplicitSeriesResistance {
    /// Use sheet resistance times diffusion squares.
    SheetOnly,
    /// Use the explicit terminal resistance when the sheet contribution is zero.
    SheetOrTerminal,
}

/// Geometry factor in the drift contribution to the BSIM3 charge-relaxation pole.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum NqsDriftGeometry {
    /// Historical native instance recomputation with the short-channel factor.
    NativeRecomputed,
    /// Physical effective CV length squared, as used in the size law.
    EffectiveCvLengthSquared,
}

impl ModelDefaults {
    /// Select the physical series-resistance rule independently of the
    /// channel and depletion models.
    #[must_use = "the returned model retains the selected physical series resistance rule"]
    pub const fn with_explicit_resistance(mut self, rule: ExplicitSeriesResistance) -> Self {
        self.explicit_resistance = rule;
        self
    }

    /// Select the physical drift geometry without changing the charge or
    /// relaxation equations.
    #[must_use = "the returned model retains the selected drift geometry"]
    pub const fn with_nqs_drift_geometry(mut self, geometry: NqsDriftGeometry) -> Self {
        self.nqs_drift_geometry = geometry;
        self
    }

    /// A numeric model field, including setup defaults and zero initialization.
    /// Flags and VERSION are exposed separately; aliases use the same C ID.
    #[must_use = "the returned option distinguishes a resolved numeric model field from an unknown or nonnumeric parameter"]
    pub fn get(&self, name: &str) -> Option<f64> {
        if name.eq_ignore_ascii_case("lmlt") {
            return self.length_multiplier.map(|field| field.value);
        }
        self.values
            .get(ModelValues::canonical(self.revision.variant(), name)?)
    }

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

    /// Native physical revision retained from the source binding.
    #[must_use = "the physical release selects constitutive equations"]
    pub const fn revision(&self) -> Bsim3Revision {
        self.revision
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
        if source.variant() != revision.variant() || source.scope() != ParameterScope::Model {
            return Err(ModelError::WrongModelScope.into());
        }
        if !nominal_temperature_k.is_finite() || nominal_temperature_k <= 0. {
            return Err(ModelError::InvalidNominalTemperature.into());
        }
        let version = bound(source, "version")?;
        let length_multiplier = if matches!(revision, Bsim3Revision::V32(_)) {
            Some(match bound(source, "lmlt")? {
                Some(ParameterValue::Real(value)) => ModelField {
                    value: *value,
                    given: true,
                },
                None => ModelField {
                    value: 1.,
                    given: false,
                },
                _ => return Err(ModelError::WrongModelScope.into()),
            })
        } else {
            None
        };
        let mut result = Self {
            revision,
            explicit_resistance: ExplicitSeriesResistance::SheetOnly,
            nqs_drift_geometry: NqsDriftGeometry::NativeRecomputed,
            length_multiplier,
            values: ModelValues::from_bound(source)?,
            version_given: version.is_some(),
            polarity: match polarity {
                MosPolarity::Nmos => 1,
                MosPolarity::Pmos => -1,
            },
            version: match version {
                Some(ParameterValue::Text(value)) => value.clone(),
                None => match revision {
                    Bsim3Revision::V32(_) => "3.2.4",
                    Bsim3Revision::V33 => "3.3.0",
                }
                .into(),
                _ => return Err(ModelError::WrongModelScope.into()),
            },
            oxide_capacitance: 0.,
            warnings: Vec::new(),
        };
        let values = &mut result.values;
        defaults_data::apply_literal_defaults!(values);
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
        let nmos = result.polarity > 0;
        let values = &mut result.values;
        values.vth0.apply_default(if nmos { 0.7 } else { -0.7 });
        values.u0.apply_default(if nmos { 0.067 } else { 0.025 });
        values.noia.apply_default(if nmos { 1e20 } else { 9.9e18 });
        values.noib.apply_default(if nmos { 5e4 } else { 2.4e3 });
        values
            .noic
            .apply_default(if nmos { -1.4e-12 } else { 1.4e-12 });
        let mobility_three = values.mobmod.value == 3;
        values
            .uc
            .apply_default(if mobility_three { -0.0465 } else { -0.0465e-9 });
        values
            .uc1
            .apply_default(if mobility_three { -0.056 } else { -0.056e-9 });
        values.tnom.apply_default(nominal_temperature_k);

        values.toxm.apply_default(values.tox.value);
        values.dsub.apply_default(values.drout.value);
        values.llc.apply_default(values.ll.value);
        values.lwc.apply_default(values.lw.value);
        values.lwlc.apply_default(values.lwl.value);
        values.wlc.apply_default(values.wl.value);
        values.wwc.apply_default(values.ww.value);
        values.wwlc.apply_default(values.wwl.value);
        values.dwc.apply_default(values.wint.value);
        values.dlc.apply_default(values.lint.value);
        values.cjswg.apply_default(values.cjsw.value);
        values.pbswg.apply_default(values.pbsw.value);
        values.mjswg.apply_default(values.mjsw.value);
        result.derive_capacitances(overlap_defaults);
        Ok(result)
    }

    // Retain the C rounding order in fringe and overlap calculations.
    fn derive_capacitances(&mut self, policy: OverlapDefaults) {
        // A nonpositive TOX/TOXM or negative IJTH is reported by
        // `b3check.c` in the instance phase, with C's own message.
        let tox = self.values.tox.value;
        self.oxide_capacitance = EPS_OXIDE / tox;
        if !self.values.cf.given {
            let fringe_ratio = 0.4e-6 / tox;
            let fringe_argument = 1. + fringe_ratio;
            let fringe = 2. * EPS_OXIDE / SETUP_PI * fringe_argument.ln();
            self.values.cf.value = fringe;
        }
        let overlap_length = self.values.dlc.value;
        let cox = self.oxide_capacitance;
        for (overlap, fringe) in [
            (&mut self.values.cgdo, self.values.cgdl.value),
            (&mut self.values.cgso, self.values.cgsl.value),
        ] {
            if !overlap.given {
                let value = if self.values.dlc.given && overlap_length > 0. {
                    let overlap_capacitance = overlap_length * cox;
                    overlap_capacitance - fringe
                } else {
                    0.6 * self.values.xj.value * cox
                };
                overlap.value = match policy {
                    OverlapDefaults::Berkeley => value,
                    OverlapDefaults::ZeroBulkNonnegative => value.max(0.),
                };
            }
        }
        if !self.values.cgbo.given {
            self.values.cgbo.value = match policy {
                OverlapDefaults::Berkeley => 2. * self.values.dwc.value * cox,
                OverlapDefaults::ZeroBulkNonnegative => 0.,
            };
        }
    }
}
