// BSIM3v3.3.0 numerical extraction from codeandsolder/ngspice-rs-fast
// revision 439ea0903380e7f5e2a651653f595150bad61e9e. See package LICENSE.
//! BSIM3 instance setup and parameter validation.
//!
//! Instance setup: `b3set.c`'s instance defaulting, `b3temp.c`'s
//! size-dependent and temperature-dependent parameters, and `b3check.c`'s
//! model/instance diagnostics. This is geometry and parameter setup only: no
//! nodes are interned, no states are allocated and no load equations run.
#![expect(
    clippy::similar_names,
    reason = "C-translated equation symbols keep their original distinct names for source-level audit"
)]
#![expect(
    clippy::float_cmp,
    reason = "C device branches compare floating-point values exactly, including nonfinite cases"
)]
#![expect(
    clippy::too_many_lines,
    reason = "a complete translated C numerical routine remains contiguous for equation parity review"
)]

use super::defaults::{ModelDefaults, ModelValues};
use super::temperature::{METER2MICRON, TemperatureModel};
use super::{Diagnostic, Error, Result};
use crate::bsim3_common::BinningFactors;
use crate::{
    BoundParameters, Bsim3BerkeleyJunction, Bsim3JunctionRules, Bsim3KneeReference, Bsim3Revision,
    ModelError, MosBottomDensity, MosBottomMeasure, MosDepletionShape, MosDiffusionDimensions,
    MosDiffusionGeometry, MosDiffusionRule, MosDiffusionTerminal, MosJunctionDepletion,
    MosJunctionOccurrence, MosJunctionSaturation, MosSaturationFallback, MosSeriesResistance,
    MosSeriesResistanceRule, MosSidewallRule, ParameterScope, ParameterValue,
    PreparedBsim3Junction, PreparedBsim3JunctionModel, PreparedMosJunction,
    bsim3v32::{JunctionPreparation, OccurrenceState},
    mos_junction::NativeBsim3Acm,
};
use model_kernel_api::taylor::arithmetic::{Scalar, Tangent};
use std::{cmp::Ordering, sync::Arc};

const EXP_THRESHOLD: f64 = 34.0;
const MIN_EXP: f64 = 1.713_908_431e-15;

/// A C printf `%g` spelling for `b3check.c` messages.
fn c_g<S: Scalar>(value: S) -> String {
    let value = value.value();
    if value == 0.0 {
        return if value.is_sign_negative() {
            "-0".into()
        } else {
            "0".into()
        };
    }
    if !value.is_finite() {
        return if value.is_nan() {
            if value.is_sign_negative() {
                "-nan"
            } else {
                "nan"
            }
            .into()
        } else if value.is_sign_negative() {
            "-inf".into()
        } else {
            "inf".into()
        };
    }
    let scientific = format!("{value:.5e}");
    let Some((mantissa, exponent)) = scientific.split_once('e') else {
        return scientific;
    };
    let Ok(exponent) = exponent.parse::<i32>() else {
        return scientific;
    };
    if (-4..6).contains(&exponent) {
        let decimals = usize::try_from(5 - exponent).unwrap_or(0);
        let fixed = format!("{value:.decimals$}");
        // In fixed format only fractional trailing zeros are insignificant.
        if decimals == 0 {
            fixed
        } else {
            fixed.trim_end_matches('0').trim_end_matches('.').to_owned()
        }
    } else {
        let mantissa = mantissa.trim_end_matches('0').trim_end_matches('.');
        format!(
            "{mantissa}e{}{:02}",
            if exponent < 0 { '-' } else { '+' },
            exponent.unsigned_abs()
        )
    }
}

/// Effective geometry, size-dependent parameters and instance-level setup
/// results. Every `pparam` entry is a `b3temp.c` `pParam` field by keyword.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct InstanceSetup<S = f64, J = PreparedMosJunction> {
    /// Scaled deck L (C `here->BSIM3l`), after the 5 µm default.
    pub length: S,
    /// Scaled deck W (C `here->BSIM3w`), after the 5 µm default.
    pub width: S,
    /// Effective length (C `pParam->BSIM3leff`).
    pub leff: S,
    /// Effective width (C `pParam->BSIM3weff`).
    pub weff: S,
    /// Effective length for C-V.
    pub leff_cv: S,
    /// Effective width for C-V.
    pub weff_cv: S,
    /// Model polarity (+1 NMOS, -1 PMOS).
    pub polarity: i8,
    /// Instance multiplicity (C `here->BSIM3m`).
    pub multiplier: S,
    /// NQS selector after instance/model resolution.
    pub nqs_mod: i32,
    /// AC NQS selector after instance/model resolution.
    pub acnqs_mod: i32,
    /// Geometry selector (C `here->BSIM3geo`).
    pub geo: i32,
    /// Drain/source junction areas (m²).
    pub drain_area: S,
    /// Source junction area (m²).
    pub source_area: S,
    /// Drain junction perimeter (m).
    pub drain_perimeter: S,
    /// Source junction perimeter (m).
    pub source_perimeter: S,
    /// Drain squares (ACM off: C defaults to 1).
    pub drain_squares: S,
    /// Source squares (ACM off: C defaults to 1).
    pub source_squares: S,
    /// Instance threshold shift (V).
    pub delvto: S,
    /// Instance mobility multiplier.
    pub mulu0: S,
    /// Initial VBS.
    pub ic_vbs: S,
    /// Initial VDS.
    pub ic_vds: S,
    /// Initial VGS.
    pub ic_vgs: S,
    /// Instance threshold after `delvto` (C `here->BSIM3vth0`).
    pub vth0: S,
    /// Instance flat-band voltage after `delvto`.
    pub vfb: S,
    /// Instance zero-bias flat-band voltage after `delvto`.
    pub vfbzb: S,
    /// Temperature-adjusted mobility times `mulu0`.
    pub u0temp: S,
    /// C's recomputed `tconst` (see `InstanceSetup::new` for its quirk).
    pub tconst: S,
    /// Gate-source overlap capacitance (F).
    pub cgso: S,
    /// Gate-drain overlap capacitance (F).
    pub cgdo: S,
    /// Drain series conductance (S).
    pub drain_conductance: S,
    /// Source series conductance (S).
    pub source_conductance: S,
    /// Prepared drain and source junction laws, respectively.
    pub(super) junctions: [J; 2],
    /// Geometry deltas, distinct from the public effective dimensions.
    dl: S,
    dw: S,
    dlc: S,
    dwc: S,
    /// Complete binning/temperature/derivation records for numerical load.
    pub(super) binned: BinnedParameters<S>,
    pub(super) thermal: ThermalParameters<S>,
    pub(super) derived: DerivedParameters<S>,
    /// Nonfatal `b3temp.c`/`b3check.c` messages in C order.
    pub warnings: Vec<Diagnostic>,
}

// The generated coefficient relation supplies the field declarations,
// binning equations and introspection names from a single source.
macro_rules! define_binned_parameters {
    ($(($base:ident, $l:ident, $w:ident, $area:ident),)*) => {
        #[derive(Debug, Clone, PartialEq, Eq)]
        pub(crate) struct BinnedParameters<S = f64> {
            $(pub(crate) $base: S,)*
        }

        impl<S: Scalar> BinnedParameters<S> {
            fn new(model: &ModelValues<S>, factors: BinningFactors<S>) -> Self {
                Self {
                    $($base: factors.apply(model.$base.value, model.$l.value, model.$w.value, model.$area.value),)*
                }
            }

            pub(crate) fn is_finite(&self) -> bool {
                $(self.$base.is_finite() &&)* true
            }

            pub(crate) fn get(&self, name: &str) -> Option<S> {
                match name {
                    $(stringify!($base) => Some(self.$base),)*
                    _ => None,
                }
            }
        }

        const BINNED_NAMES: &[&str] = &[$(stringify!($base),)*];
    };
}

super::size_data::binned_fields!(define_binned_parameters);

/// Revision-specific geometry and size-temperature laws, sharing coefficient
/// storage and the native binning polynomial.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum SizeRevision {
    V31,
    V33,
}

/// Validated geometry before any binning or parameter check.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Geometry<S = f64> {
    dl: S,
    dw: S,
    dlc: S,
    dwc: S,
    pub(crate) leff: S,
    pub(crate) weff: S,
    pub(crate) leff_cv: S,
    pub(crate) weff_cv: S,
}

impl<S: Scalar> Geometry<S> {
    pub(crate) fn new(
        values: &ModelValues<S>,
        length: S,
        width: S,
        revision: SizeRevision,
    ) -> Result<Self> {
        // Size-dependent geometry (b3v1temp.c / b3temp.c).
        let t0 = length.pow(values.lln.value);
        let t1 = width.pow(values.lwn.value);
        let t2 = length.pow(values.wln.value);
        let t3 = width.pow(values.wwn.value);
        let terms = |a: S, b: S, c: S, t_left: S, t_right: S| {
            [a / t_left, b / t_right, c / (t_left * t_right)]
        };
        let add_terms = |offset: S, [a, b, c]: [S; 3]| match revision {
            SizeRevision::V31 => offset + (a + b + c),
            SizeRevision::V33 => offset + a + b + c,
        };
        let length_terms = terms(values.ll.value, values.lw.value, values.lwl.value, t0, t1);
        let width_terms = terms(values.wl.value, values.ww.value, values.wwl.value, t2, t3);
        let (cv_length_terms, cv_width_terms) = match revision {
            SizeRevision::V31 => (length_terms, width_terms),
            SizeRevision::V33 => (
                terms(
                    values.llc.value,
                    values.lwc.value,
                    values.lwlc.value,
                    t0,
                    t1,
                ),
                terms(
                    values.wlc.value,
                    values.wwc.value,
                    values.wwlc.value,
                    t2,
                    t3,
                ),
            ),
        };
        let dl = add_terms(values.lint.value, length_terms);
        let dw = add_terms(values.wint.value, width_terms);
        let dlc = add_terms(values.dlc.value, cv_length_terms);
        let dwc = add_terms(values.dwc.value, cv_width_terms);
        let (drawn_l, drawn_w) = match revision {
            SizeRevision::V31 => (length, width),
            SizeRevision::V33 => (length + values.xl.value, width + values.xw.value),
        };
        let leff = S::constant(2.).mul_add(-dl, drawn_l);
        let weff = S::constant(2.).mul_add(-dw, drawn_w);
        let leff_cv = S::constant(2.).mul_add(-dlc, drawn_l);
        let weff_cv = S::constant(2.).mul_add(-dwc, drawn_w);
        for (name, value, message) in [
            ("Leff", leff, "Effective channel length <= 0"),
            ("Weff", weff, "Effective channel width <= 0"),
            ("LeffCV", leff_cv, "Effective channel length for C-V <= 0"),
            ("WeffCV", weff_cv, "Effective channel width for C-V <= 0"),
        ] {
            if !(value.is_finite() && value.value() > 0.0) {
                return Err(Error::Domain(format!(
                    "BSIM3: {message} ({name} = {})",
                    c_g(value.value())
                )));
            }
        }
        Ok(Self {
            dl,
            dw,
            dlc,
            dwc,
            leff,
            weff,
            leff_cv,
            weff_cv,
        })
    }

    fn binning_factors(self, bin_unit: i32) -> BinningFactors<S> {
        BinningFactors::new(self.leff, self.weff, bin_unit)
    }
}

/// Additional quantities calculated by the temperature pass before checks.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct ThermalParameters<S = f64> {
    pub(crate) abulkcvfactor: S,
    pub(crate) u0temp: S,
    pub(crate) vsattemp: S,
    pub(crate) rds0: S,
}

/// Model-bound threshold, charge and depletion values derived only after
/// geometry and temperature-dependent parameter checks have succeeded.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) struct DerivedParameters<S = f64> {
    pub(super) npeak: S,
    pub(super) phi: S,
    pub(super) sqrtphi: S,
    pub(super) phis3: S,
    pub(super) xdep0: S,
    pub(super) sqrtxdep0: S,
    pub(super) litl: S,
    pub(super) vbi: S,
    pub(super) cdep0: S,
    pub(super) ldeb: S,
    pub(super) vbsc: S,
    pub(super) k1ox: S,
    pub(super) k2ox: S,
    pub(super) theta0vb0: S,
    pub(super) thetarout: S,
    pub(super) vfbzb: S,
    pub(super) cgbo: S,
}

/// Binning and temperature scaling produce exactly these quantities before
/// the model-check pass is allowed to change any of them.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct AdjustedSize<S = f64> {
    pub(crate) geometry: Geometry<S>,
    pub(crate) binned: BinnedParameters<S>,
    pub(crate) thermal: ThermalParameters<S>,
    ratio: S,
}

impl<S: Scalar> AdjustedSize<S> {
    pub(crate) fn new(
        values: &ModelValues<S>,
        temp: S,
        tnom: S,
        geometry: Geometry<S>,
        revision: SizeRevision,
    ) -> Result<Self> {
        let factors = geometry.binning_factors(values.binunit.value);
        let mut binned = BinnedParameters::new(values, factors);
        let charge_length = match revision {
            SizeRevision::V31 => geometry.leff,
            SizeRevision::V33 => geometry.leff_cv,
        };
        let abulkcvfactor = (binned.clc / charge_length).pow(binned.cle).offset(1.);
        let ratio = temp / tnom;
        let t0 = ratio.offset(-1.);
        // v3.1 uses binned temperature coefficients; v3.3 uses the
        // unbinned model coefficients in the corresponding stage.
        let (ua1, ub1, uc1) = match revision {
            SizeRevision::V31 => (binned.ua1, binned.ub1, binned.uc1),
            SizeRevision::V33 => (values.ua1.value, values.ub1.value, values.uc1.value),
        };
        binned.ua = ua1.mul_add(t0, binned.ua);
        binned.ub = ub1.mul_add(t0, binned.ub);
        binned.uc = uc1.mul_add(t0, binned.uc);
        if binned.u0.value() == 1. && binned.u0.compare(1.) == Some(Ordering::Greater) {
            return Err(Error::Domain(
                "BSIM3 U0 sensitivity crosses a discontinuous input-unit conversion".into(),
            ));
        }
        if binned.u0.value() > 1.0 {
            binned.u0 = binned.u0 / S::constant(1.0e4);
        }
        let u0temp = binned.u0 * ratio.pow(binned.ute);
        let vsattemp = binned.at.mul_add(-t0, binned.vsat);
        let rds0 =
            binned.prt.mul_add(t0, binned.rdsw) / geometry.weff.scale(METER2MICRON).pow(binned.wr);
        Ok(Self {
            geometry,
            binned,
            ratio,
            thermal: ThermalParameters {
                abulkcvfactor,
                u0temp,
                vsattemp,
                rds0,
            },
        })
    }
}

/// Defaulted, typed instance input, before geometry can be computed.
#[derive(Clone, Copy)]
struct InstanceInputs<S = f64> {
    length: S,
    width: S,
    drain_area: S,
    source_area: S,
    drain_perimeter: S,
    source_perimeter: S,
    drain_squares: S,
    source_squares: S,
    delvto: S,
    mulu0: S,
    ic_vbs: S,
    ic_vds: S,
    ic_vgs: S,
    multiplier: S,
    geo: i32,
    nqs_mod: i32,
    acnqs_mod: i32,
}

impl<S: Scalar> InstanceInputs<S> {
    fn new(
        instance: &BoundParameters,
        model: &ModelDefaults<S>,

        warnings: &mut Vec<Diagnostic>,
        effective_length: Option<S>,
        seed: impl Fn(&str, f64) -> S,
    ) -> Result<Self> {
        // `b3set.c` instance defaults, in C order.
        let given = |name: &str| instance_value(instance, name).is_some();
        let real = |name: &str| instance_real(instance, name).map(|value| seed(name, value));
        let length = if let Some(length) = effective_length {
            length
        } else if given("l") {
            real("l")?
        } else {
            S::constant(5e-6)
        };
        let width = if given("w") {
            real("w")?
        } else {
            S::constant(5e-6)
        };
        let drain_area = if given("ad") {
            real("ad")?
        } else {
            S::constant(0.)
        };
        let source_area = if given("as") {
            real("as")?
        } else {
            S::constant(0.)
        };
        let drain_perimeter = if given("pd") {
            real("pd")?
        } else {
            S::constant(0.)
        };
        let source_perimeter = if given("ps") {
            real("ps")?
        } else {
            S::constant(0.)
        };
        let default_squares = if model.values.acm.value == 0 {
            S::constant(1.)
        } else {
            S::constant(0.)
        };
        let drain_squares = if given("nrd") {
            real("nrd")?
        } else {
            default_squares
        };
        let source_squares = if given("nrs") {
            real("nrs")?
        } else {
            default_squares
        };
        let delvto = if given("delvto") {
            real("delvto")?
        } else {
            S::constant(0.)
        };
        let mulu0 = if given("mulu0") {
            real("mulu0")?
        } else {
            S::constant(1.)
        };
        let [ic_vds, ic_vgs, ic_vbs] = if matches!(model.revision(), Bsim3Revision::V32(_)) {
            let mut initial = [S::constant(0.); 3];
            if let Some(value) = instance_value(instance, "ic") {
                let ParameterValue::RealVector(values) = value else {
                    return Err(ModelError::WrongModelScope.into());
                };
                if !(1..=3).contains(&values.len()) {
                    return Err(ModelError::InvalidInitialConditions(values.len()).into());
                }
                for (slot, value) in initial.iter_mut().zip(values) {
                    *slot = S::constant(*value);
                }
            }
            initial
        } else {
            [
                if given("icvds") {
                    real("icvds")?
                } else {
                    S::constant(0.)
                },
                if given("icvgs") {
                    real("icvgs")?
                } else {
                    S::constant(0.)
                },
                if given("icvbs") {
                    real("icvbs")?
                } else {
                    S::constant(0.)
                },
            ]
        };
        let multiplier = if given("m") {
            real("m")?
        } else {
            S::constant(1.)
        };
        if !(multiplier.is_finite() && multiplier.value() > 0.) {
            return Err(Error::Domain(
                "BSIM3 instance multiplier must be finite and positive".into(),
            ));
        }
        let geo = if given("geo") {
            integer(instance, "geo")?
        } else {
            0
        };
        let model_nqs = model.values.nqsmod.value;
        let model_acnqs = model.values.acnqsmod.value;
        let resolve_selector = |name: &str,
                                model_value: i32,
                                label: &str,
                                warnings: &mut Vec<Diagnostic>|
         -> Result<i32> {
            if !given(name) {
                return Ok(model_value);
            }
            let value = integer(instance, name)?;
            if value == 0 || value == 1 {
                return Ok(value);
            }
            warnings.push(Diagnostic::warning(
                format!("Warning: {label} has been set to its global value {model_value}."),
                "src/spicelib/devices/bsim3/b3set.c",
            ));
            Ok(model_value)
        };
        let nqs_mod = resolve_selector("nqsmod", model_nqs, "nqsMod", warnings)?;
        let acnqs_mod = resolve_selector("acnqsmod", model_acnqs, "acnqsMod", warnings)?;
        Ok(Self {
            length,
            width,
            drain_area,
            source_area,
            drain_perimeter,
            source_perimeter,
            drain_squares,
            source_squares,
            delvto,
            mulu0,
            ic_vbs,
            ic_vds,
            ic_vgs,
            multiplier,
            geo,
            nqs_mod,
            acnqs_mod,
        })
    }
    fn size(
        &self,
        model: &ModelDefaults<S>,
        temperature: &TemperatureModel<S>,
        checks: &mut ModelChecks<S>,
        modifiers: OccurrenceModifiers,
        native_junctions: bool,
        warnings: &mut Vec<Diagnostic>,
    ) -> Result<DerivedSize<S>> {
        let geometry = Geometry::new(&model.values, self.length, self.width, SizeRevision::V33)?;
        let mut adjusted = AdjustedSize::new(
            &model.values,
            temperature.temp,
            temperature.tnom,
            geometry,
            SizeRevision::V33,
        )?;
        adjusted.binned.ua = adjusted.binned.ua.scale(modifiers.ua_multiplier);
        adjusted.binned.ub = adjusted.binned.ub.scale(modifiers.ub_multiplier);
        adjusted
            .check(
                model,
                checks,
                [self.drain_perimeter, self.source_perimeter],
                native_junctions,
                warnings,
            )?
            .derive(model, temperature, checks, warnings)
    }

    fn native_junctions(
        &self,
        model: &ModelDefaults<S>,
        temperature: &TemperatureModel<S>,
        weff: S,
    ) -> Result<[PreparedBsim3Junction<S>; 2]> {
        Ok([
            native_junction(
                model,
                temperature,
                weff,
                self.drain_area,
                self.drain_perimeter,
                self.drain_squares,
            )?,
            native_junction(
                model,
                temperature,
                weff,
                self.source_area,
                self.source_perimeter,
                self.source_squares,
            )?,
        ])
    }
}

/// Revision and occurrence data needed by the common parameter checks.
#[derive(Clone, Copy)]
pub(crate) struct CheckContext<S = f64> {
    pub(crate) version_warning: bool,
    pub(crate) revision: SizeRevision,
    pub(crate) native_junctions: bool,
    pub(crate) perimeters: [S; 2],
}

/// Only this stage may enter threshold derivation.
pub(crate) struct CheckedSize<S = f64>(pub(crate) AdjustedSize<S>);

impl<S: Scalar> AdjustedSize<S> {
    fn check(
        self,
        model: &ModelDefaults<S>,
        checks: &mut ModelChecks<S>,
        perimeters: [S; 2],
        native_junctions: bool,
        warnings: &mut Vec<Diagnostic>,
    ) -> Result<CheckedSize<S>> {
        self.check_common(
            &model.values,
            checks,
            CheckContext {
                version_warning: model.revision() == Bsim3Revision::V33
                    && !model.version.starts_with("3.3"),
                revision: SizeRevision::V33,
                native_junctions,
                perimeters,
            },
            warnings,
        )
    }

    pub(crate) fn check_common(
        mut self,
        values: &ModelValues<S>,
        checks: &mut ModelChecks<S>,
        context: CheckContext<S>,
        warnings: &mut Vec<Diagnostic>,
    ) -> Result<CheckedSize<S>> {
        let Self {
            geometry,
            binned,
            thermal,
            ..
        } = &mut self;
        let Geometry {
            leff,
            weff,
            leff_cv,
            weff_cv,
            ..
        } = *geometry;
        let ModelChecks {
            cgdo: model_cgdo,
            cgso: model_cgso,
            cgbo: model_cgbo,
            ..
        } = checks;
        let [drain_perimeter, source_perimeter] = context.perimeters;
        let native_junctions = context.native_junctions;
        let early = context.revision == SizeRevision::V31;
        let reference = if early {
            "src/spicelib/devices/bsim3v1/b3v1check.c"
        } else {
            "src/spicelib/devices/bsim3/b3check.c"
        };
        // `b3check.c`, in C order. Fatal checks accumulate before failing.
        let mut diagnostics = Vec::new();
        let mut fatal = false;
        {
            let fail = |diagnostics: &mut Vec<Diagnostic>, message: String, fatal: &mut bool| {
                *fatal = true;
                diagnostics.push(Diagnostic::fatal(message, reference));
            };
            let check_scalar = |diagnostics: &mut Vec<Diagnostic>,
                                fatal: &mut bool,
                                checks: &[(&str, S, bool, &str)]| {
                for &(name, value, invalid, description) in checks {
                    if invalid {
                        fail(
                            diagnostics,
                            format!("Fatal: {name} = {} {description}.", c_g(value)),
                            fatal,
                        );
                    }
                }
            };
            if context.version_warning {
                diagnostics.push(Diagnostic::warning(
                    "Warning: This model is BSIM3v3.3.0; you specified a wrong version number.",
                    reference,
                ));
            }
            if binned.nlx.value() < -leff.value() {
                fail(
                    &mut diagnostics,
                    format!("Fatal: Nlx = {} is less than -Leff.", c_g(binned.nlx)),
                    &mut fatal,
                );
            }
            if values.tox.value.value() <= 0.0 {
                fail(
                    &mut diagnostics,
                    format!("Fatal: Tox = {} is not positive.", c_g(values.tox.value)),
                    &mut fatal,
                );
            }
            if !early && values.toxm.value.value() <= 0.0 {
                fail(
                    &mut diagnostics,
                    format!("Fatal: Toxm = {} is not positive.", c_g(values.toxm.value)),
                    &mut fatal,
                );
            }
            if !early && values.lintnoi.value.value() > leff.value() / 2.0 {
                fail(
                    &mut diagnostics,
                    format!(
                        "Fatal: Lintnoi = {} is too large - Leff for noise is negative.",
                        c_g(values.lintnoi.value)
                    ),
                    &mut fatal,
                );
            }
            check_scalar(
                &mut diagnostics,
                &mut fatal,
                &[
                    (
                        "Nch",
                        binned.nch,
                        binned.nch.value() <= 0.,
                        "is not positive",
                    ),
                    (
                        "Nsub",
                        binned.nsub,
                        binned.nsub.value() <= 0.,
                        "is not positive",
                    ),
                    (
                        "Ngate",
                        binned.ngate,
                        binned.ngate.value() < 0.,
                        "is not positive",
                    ),
                    (
                        "Ngate",
                        binned.ngate,
                        binned.ngate.value() > 1e25,
                        "is too high",
                    ),
                    ("Xj", binned.xj, binned.xj.value() <= 0., "is not positive"),
                    ("Dvt1", binned.dvt1, binned.dvt1.value() < 0., "is negative"),
                    (
                        "Dvt1w",
                        binned.dvt1w,
                        binned.dvt1w.value() < 0.,
                        "is negative",
                    ),
                ],
            );
            if binned.w0.value() == -weff.value() {
                fail(
                    &mut diagnostics,
                    "Fatal: (W0 + Weff) = 0 causing divided-by-zero.".into(),
                    &mut fatal,
                );
            }
            if binned.dsub.value() < 0.0 {
                fail(
                    &mut diagnostics,
                    format!("Fatal: Dsub = {} is negative.", c_g(binned.dsub)),
                    &mut fatal,
                );
            }
            if binned.b1.value() == -weff.value() {
                fail(
                    &mut diagnostics,
                    "Fatal: (B1 + Weff) = 0 causing divided-by-zero.".into(),
                    &mut fatal,
                );
            }
            check_scalar(
                &mut diagnostics,
                &mut fatal,
                &[
                    (
                        "u0 at current temperature",
                        thermal.u0temp,
                        thermal.u0temp.value() <= 0.,
                        "is not positive",
                    ),
                    (
                        "Delta",
                        binned.delta,
                        binned.delta.value() < 0.,
                        "is less than zero",
                    ),
                    (
                        "Vsat at current temperature",
                        thermal.vsattemp,
                        thermal.vsattemp.value() <= 0.,
                        "is not positive",
                    ),
                    (
                        "Pclm",
                        binned.pclm,
                        binned.pclm.value() <= 0.,
                        "is not positive",
                    ),
                    (
                        "Drout",
                        binned.drout,
                        binned.drout.value() < 0.,
                        "is negative",
                    ),
                ],
            );
            if !early && binned.pscbe2.value() <= 0.0 {
                diagnostics.push(Diagnostic::warning(
                    format!("Warning: Pscbe2 = {} is not positive.", c_g(binned.pscbe2)),
                    reference,
                ));
            }
            if native_junctions
                && values.acm.value == 0
                && (values.cjsw.value.value() > 0.0 || values.cjswg.value.value() > 0.0)
            {
                if drain_perimeter.value() < weff.value() {
                    diagnostics.push(Diagnostic::warning(
                        format!("Warning: Pd = {} is less than W.", c_g(drain_perimeter)),
                        reference,
                    ));
                }
                if source_perimeter.value() < weff.value() {
                    diagnostics.push(Diagnostic::warning(
                        format!("Warning: Ps = {} is less than W.", c_g(source_perimeter)),
                        reference,
                    ));
                }
            }
            if !early && binned.noff.value() < 0.1 {
                diagnostics.push(Diagnostic::warning(
                    format!("Warning: Noff = {} is too small.", c_g(binned.noff)),
                    reference,
                ));
            }
            if !early && binned.noff.value() > 4.0 {
                diagnostics.push(Diagnostic::warning(
                    format!("Warning: Noff = {} is too large.", c_g(binned.noff)),
                    reference,
                ));
            }
            if !early && binned.voffcv.value() < -0.5 {
                diagnostics.push(Diagnostic::warning(
                    format!("Warning: Voffcv = {} is too small.", c_g(binned.voffcv)),
                    reference,
                ));
            }
            if !early && binned.voffcv.value() > 0.5 {
                diagnostics.push(Diagnostic::warning(
                    format!("Warning: Voffcv = {} is too large.", c_g(binned.voffcv)),
                    reference,
                ));
            }
            if !early && native_junctions && values.ijth.value.value() < 0.0 {
                fail(
                    &mut diagnostics,
                    format!(
                        "Fatal: Ijth = {} cannot be negative.",
                        c_g(values.ijth.value)
                    ),
                    &mut fatal,
                );
            }
            if binned.clc.value() < 0.0 {
                fail(
                    &mut diagnostics,
                    format!("Fatal: Clc = {} is negative.", c_g(binned.clc)),
                    &mut fatal,
                );
            }
            if !early && binned.moin.value() < 5.0 {
                diagnostics.push(Diagnostic::warning(
                    format!("Warning: Moin = {} is too small.", c_g(binned.moin)),
                    reference,
                ));
            }
            if !early && binned.moin.value() > 25.0 {
                diagnostics.push(Diagnostic::warning(
                    format!("Warning: Moin = {} is too large.", c_g(binned.moin)),
                    reference,
                ));
            }
            if !early && values.capmod.value == 3 {
                if binned.acde.value() < 0.4 {
                    diagnostics.push(Diagnostic::warning(
                        format!("Warning:  Acde = {} is too small.", c_g(binned.acde)),
                        reference,
                    ));
                }
                if binned.acde.value() > 1.6 {
                    diagnostics.push(Diagnostic::warning(
                        format!("Warning:  Acde = {} is too large.", c_g(binned.acde)),
                        reference,
                    ));
                }
            }
            if values.paramchk.value == 1 {
                if leff.value() <= 5.0e-8 {
                    diagnostics.push(Diagnostic::warning(
                        format!("Warning: Leff = {} may be too small.", c_g(leff)),
                        reference,
                    ));
                }
                if leff_cv.value() <= 5.0e-8 {
                    diagnostics.push(Diagnostic::warning(
                        format!("Warning: Leff for CV = {} may be too small.", c_g(leff_cv)),
                        reference,
                    ));
                }
                if weff.value() <= 1.0e-7 {
                    diagnostics.push(Diagnostic::warning(
                        format!("Warning: Weff = {} may be too small.", c_g(weff)),
                        reference,
                    ));
                }
                if weff_cv.value() <= 1.0e-7 {
                    diagnostics.push(Diagnostic::warning(
                        format!("Warning: Weff for CV = {} may be too small.", c_g(weff_cv)),
                        reference,
                    ));
                }
                if binned.nlx.value() < 0.0 {
                    diagnostics.push(Diagnostic::warning(
                        format!("Warning: Nlx = {} is negative.", c_g(binned.nlx)),
                        reference,
                    ));
                }
                if values.tox.value.value() < 1.0e-9 {
                    diagnostics.push(Diagnostic::warning(
                        format!("Warning: Tox = {} is less than 10A.", c_g(values.tox.value)),
                        reference,
                    ));
                }
                let npeak = binned.nch;
                if npeak.value() <= 1.0e15 {
                    diagnostics.push(Diagnostic::warning(
                        format!("Warning: Nch = {} may be too small.", c_g(npeak)),
                        reference,
                    ));
                } else if npeak.value() >= 1.0e21 {
                    diagnostics.push(Diagnostic::warning(
                        format!("Warning: Nch = {} may be too large.", c_g(npeak)),
                        reference,
                    ));
                }
                let nsub = binned.nsub;
                if nsub.value() <= 1.0e14 {
                    diagnostics.push(Diagnostic::warning(
                        format!("Warning: Nsub = {} may be too small.", c_g(nsub)),
                        reference,
                    ));
                } else if nsub.value() >= 1.0e21 {
                    diagnostics.push(Diagnostic::warning(
                        format!("Warning: Nsub = {} may be too large.", c_g(nsub)),
                        reference,
                    ));
                }
                let ngate = binned.ngate;
                if ngate.value() > 0.0 && ngate.value() <= 1.0e18 {
                    diagnostics.push(Diagnostic::warning(
                        format!("Warning: Ngate = {} is less than 1.E18cm^-3.", c_g(ngate)),
                        reference,
                    ));
                }
                if binned.dvt0.value() < 0.0 {
                    diagnostics.push(Diagnostic::warning(
                        format!("Warning: Dvt0 = {} is negative.", c_g(binned.dvt0)),
                        reference,
                    ));
                }
                if (1.0e-6 / (binned.w0 + weff).value()).abs() > 10.0 {
                    diagnostics.push(Diagnostic::warning(
                        "Warning: (W0 + Weff) may be too small.",
                        reference,
                    ));
                }
                if binned.nfactor.value() < 0.0 {
                    diagnostics.push(Diagnostic::warning(
                        format!("Warning: Nfactor = {} is negative.", c_g(binned.nfactor)),
                        reference,
                    ));
                }
                if binned.cdsc.value() < 0.0 {
                    diagnostics.push(Diagnostic::warning(
                        format!("Warning: Cdsc = {} is negative.", c_g(binned.cdsc)),
                        reference,
                    ));
                }
                if binned.cdscd.value() < 0.0 {
                    diagnostics.push(Diagnostic::warning(
                        format!("Warning: Cdscd = {} is negative.", c_g(binned.cdscd)),
                        reference,
                    ));
                }
                if binned.eta0.value() < 0.0 {
                    diagnostics.push(Diagnostic::warning(
                        format!("Warning: Eta0 = {} is negative.", c_g(binned.eta0)),
                        reference,
                    ));
                }
                if (1.0e-6 / (binned.b1 + weff).value()).abs() > 10.0 {
                    diagnostics.push(Diagnostic::warning(
                        "Warning: (B1 + Weff) may be too small.",
                        reference,
                    ));
                }
                let a2 = binned.a2;
                if a2.compare(0.01) == Some(Ordering::Less) {
                    diagnostics.push(Diagnostic::warning(
                        format!("Warning: A2 = {} is too small. Set to 0.01.", c_g(a2)),
                        reference,
                    ));
                    binned.a2 = S::constant(0.01);
                } else if a2.compare(1.) == Some(Ordering::Greater) {
                    if a2.value() == 1. && binned.a1.value() != 0. {
                        return Err(Error::Domain(
                            "BSIM3 A2 sensitivity crosses the A1 reset".into(),
                        ));
                    }
                    diagnostics.push(Diagnostic::warning(
                        format!(
                            "Warning: A2 = {} is larger than 1. A2 is set to 1 and A1 is set to 0.",
                            c_g(a2)
                        ),
                        reference,
                    ));
                    binned.a2 = S::constant(1.0);
                    binned.a1 = S::constant(0.0);
                }
                let rdsw = binned.rdsw;
                if rdsw.compare(0.) == Some(Ordering::Less) {
                    if rdsw.value() == 0. && thermal.rds0.value() != 0. {
                        return Err(Error::Domain(
                            "BSIM3 RDSW sensitivity crosses a resistance reset".into(),
                        ));
                    }
                    diagnostics.push(Diagnostic::warning(
                        format!("Warning: Rdsw = {} is negative. Set to zero.", c_g(rdsw)),
                        reference,
                    ));
                    binned.rdsw = S::constant(0.0);
                    thermal.rds0 = S::constant(0.0);
                } else if thermal.rds0.compare(0.) == Some(Ordering::Greater)
                    && thermal.rds0.compare(0.001) == Some(Ordering::Less)
                {
                    if thermal.rds0.value() == 0.001 {
                        return Err(Error::Domain(
                            "BSIM3 sensitivity crosses the RDS0 cutoff".into(),
                        ));
                    }
                    diagnostics.push(Diagnostic::warning(format!("Warning: Rds at current temperature = {} is less than 0.001 ohm. Set to zero.", c_g(thermal.rds0)), reference));
                    thermal.rds0 = S::constant(0.0);
                }
                if thermal.vsattemp.value() < 1.0e3 {
                    diagnostics.push(Diagnostic::warning(
                        format!(
                            "Warning: Vsat at current temperature = {} may be too small.",
                            c_g(thermal.vsattemp)
                        ),
                        reference,
                    ));
                }
                if binned.pdiblc1.value() < 0.0 {
                    diagnostics.push(Diagnostic::warning(
                        format!("Warning: Pdibl1 = {} is negative.", c_g(binned.pdiblc1)),
                        reference,
                    ));
                }
                if binned.pdiblc2.value() < 0.0 {
                    diagnostics.push(Diagnostic::warning(
                        format!("Warning: Pdibl2 = {} is negative.", c_g(binned.pdiblc2)),
                        reference,
                    ));
                }
            }
        }
        // The CGDO/CGSO/CGBO resets belong to the `paramchk` block in C and
        // persist in the shared model.
        if values.paramchk.value == 1 {
            let reset = |value: &mut S, name: &str, diagnostics: &mut Vec<Diagnostic>| {
                if value.compare(0.) == Some(Ordering::Less) {
                    diagnostics.push(Diagnostic::warning(
                        format!(
                            "Warning: {name} = {} is negative. Set to zero.",
                            c_g(*value)
                        ),
                        reference,
                    ));
                    *value = S::constant(0.);
                }
            };
            reset(model_cgdo, "cgdo", &mut diagnostics);
            reset(model_cgso, "cgso", &mut diagnostics);
            reset(model_cgbo, "cgbo", &mut diagnostics);
        }
        if fatal {
            return Err(Error::Checks(diagnostics));
        }
        warnings.append(&mut diagnostics);
        Ok(CheckedSize(self))
    }
}

/// The validated size state, with all derived values initialized, ready to
/// receive per-instance adjustments. C's final tconst calculation consumes
/// the surviving square-root temporary from threshold derivation.
struct DerivedSize<S = f64> {
    geometry: Geometry<S>,
    binned: BinnedParameters<S>,
    thermal: ThermalParameters<S>,
    derived: DerivedParameters<S>,
    cgdo: S,
    cgso: S,
    sqrt_length_factor: S,
}

impl<S: Scalar> CheckedSize<S> {
    fn derive(
        self,
        model: &ModelDefaults<S>,
        temperature: &TemperatureModel<S>,
        checks: &ModelChecks<S>,
        warnings: &mut Vec<Diagnostic>,
    ) -> Result<DerivedSize<S>> {
        let AdjustedSize {
            geometry,
            mut binned,
            thermal,
            ratio,
        } = self.0;
        let Geometry {
            leff,
            weff,
            leff_cv,
            weff_cv,
            ..
        } = geometry;
        // Overlap capacitances and C's `tconst` (see the quirk note above).
        let cox = model.oxide_capacitance;
        let cf = binned.cf;
        let cgdo = (checks.cgdo + cf) * weff_cv;
        let cgso = (checks.cgso + cf) * weff_cv;
        let cgbo = checks.cgbo * leff_cv;
        let elm = binned.elm;
        let tconst_quirk = thermal.u0temp * elm / (cox * weff_cv * leff_cv * (leff_cv * leff_cv));

        let Electrostatics {
            npeak,
            phi,
            sqrt_phi,
            phis3,
            xdep0,
            sqrtxdep0,
            litl,
            vbi,
            cdep0,
            vbsc,
            theta0vb0,
            thetarout,
        } = derive_electrostatics(
            ElectrostaticModel {
                values: &model.values,
                polarity: f64::from(model.polarity),
                cox,
                revision: SizeRevision::V33,
            },
            &mut binned,
            geometry,
            temperature,
            warnings,
        );
        let eps_si = 1.035_94e-10;
        let charge_q = 1.602_19e-19;
        let vtm0 = temperature.vtm0;
        let ldeb = (vtm0.scale(eps_si) / npeak.scale(charge_q).scale(1e6)).sqrt() / S::constant(3.);
        let acde = binned.acde * (npeak / S::constant(2e16)).powf(-0.25);
        binned.acde = acde;

        let k1 = binned.k1;
        let k2 = binned.k2;
        let polarity = f64::from(model.polarity);
        let k1ox = k1 * model.values.tox.value / model.values.toxm.value;
        let k2ox = k2 * model.values.tox.value / model.values.toxm.value;

        let factor1 = temperature.factor1;

        let tmp = xdep0.sqrt();
        let tmp1 = vbi - phi;
        let tmp2 = factor1 * tmp;
        let t0 = binned.dvt1w.scale(-0.5) * weff * leff / tmp2;
        let t2 = if t0.compare(-EXP_THRESHOLD) == Some(Ordering::Greater) {
            let e = t0.exp();
            e * S::constant(2.).mul_add(e, S::constant(1.))
        } else {
            S::constant(MIN_EXP * 2.0f64.mul_add(MIN_EXP, 1.0))
        };
        let t0 = binned.dvt0w * t2;
        let t2w = t0 * tmp1;
        let t0 = binned.dvt1.scale(-0.5) * leff / tmp2;
        let t3 = if t0.compare(-EXP_THRESHOLD) == Some(Ordering::Greater) {
            let e = t0.exp();
            e * S::constant(2.).mul_add(e, S::constant(1.))
        } else {
            S::constant(MIN_EXP * 2.0f64.mul_add(MIN_EXP, 1.0))
        };
        let t3 = binned.dvt0 * t3 * tmp1;
        let t4 = model.values.tox.value * phi / (weff + binned.w0);
        let nlx = binned.nlx;
        let length_ratio = nlx / leff;
        let root_offset = length_ratio / length_ratio.offset(1.).sqrt().offset(1.);
        let t5 = (binned.kt1 + binned.kt1l / leff)
            .mul_add(ratio.offset(-1.), k1ox * root_offset * sqrt_phi);
        let tmp3 = binned
            .k3
            .mul_add(t4, S::constant(polarity).mul_add(binned.vth0, -t2w) - t3)
            + t5;
        let vfbzb = k1.mul_add(-sqrt_phi, tmp3 - phi);
        let derived = DerivedParameters {
            npeak,
            phi,
            sqrtphi: sqrt_phi,
            phis3,
            xdep0,
            sqrtxdep0,
            litl,
            vbi,
            cdep0,
            ldeb,
            vbsc,
            k1ox,
            k2ox,
            theta0vb0,
            thetarout,
            vfbzb,
            cgbo,
        };

        for (name, value) in [
            ("phi", derived.phi),
            ("sqrtphi", derived.sqrtphi),
            ("phis3", derived.phis3),
            ("xdep0", derived.xdep0),
            ("sqrtxdep0", derived.sqrtxdep0),
            ("litl", derived.litl),
            ("vbi", derived.vbi),
            ("cdep0", derived.cdep0),
            ("ldeb", derived.ldeb),
            ("acde", binned.acde),
            ("k1", binned.k1),
            ("k2", binned.k2),
            ("k1ox", derived.k1ox),
            ("k2ox", derived.k2ox),
            ("vbsc", derived.vbsc),
            ("vfb", binned.vfb),
            ("vth0", binned.vth0),
            ("vfbzb", derived.vfbzb),
            ("theta0vb0", derived.theta0vb0),
            ("thetarout", derived.thetarout),
            ("u0temp", thermal.u0temp),
            ("vsattemp", thermal.vsattemp),
            ("rds0", thermal.rds0),
            ("cgdo", cgdo),
            ("cgso", cgso),
            ("cgbo", derived.cgbo),
            ("tconst", tconst_quirk),
            ("abulkcvfactor", thermal.abulkcvfactor),
        ] {
            if !value.is_finite() {
                return Err(Error::Numerical {
                    context: "BSIM3 size-dependent setup (bsim3/b3temp.c)".into(),
                    message: format!("{name} is not finite"),
                });
            }
        }
        Ok(DerivedSize {
            geometry,
            binned,
            thermal,
            derived,
            cgdo,
            cgso,
            sqrt_length_factor: t0,
        })
    }
}

fn clamp_germ<S: Scalar>(value: S, minimum: f64, maximum: f64) -> S {
    if value.compare(minimum) == Some(Ordering::Less) {
        S::constant(minimum)
    } else if value.compare(maximum) == Some(Ordering::Greater) {
        S::constant(maximum)
    } else {
        value
    }
}

/// Common electrostatic setup, excluding later-only centroid corrections.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Electrostatics<S = f64> {
    pub(crate) npeak: S,
    pub(crate) phi: S,
    pub(crate) sqrt_phi: S,
    pub(crate) phis3: S,
    pub(crate) xdep0: S,
    pub(crate) sqrtxdep0: S,
    pub(crate) litl: S,
    pub(crate) vbi: S,
    pub(crate) cdep0: S,
    pub(crate) vbsc: S,
    pub(crate) theta0vb0: S,
    pub(crate) thetarout: S,
}

#[derive(Clone, Copy)]
pub(crate) struct ElectrostaticModel<'a, S = f64> {
    pub(crate) values: &'a ModelValues<S>,
    pub(crate) polarity: f64,
    pub(crate) cox: S,
    pub(crate) revision: SizeRevision,
}

pub(crate) fn derive_electrostatics<S: Scalar>(
    model: ElectrostaticModel<'_, S>,
    binned: &mut BinnedParameters<S>,
    geometry: Geometry<S>,
    temperature: &TemperatureModel<S>,
    warnings: &mut Vec<Diagnostic>,
) -> Electrostatics<S> {
    let ElectrostaticModel {
        values,
        polarity,
        cox,
        revision,
    } = model;
    let leff = geometry.leff;
    let early = revision == SizeRevision::V31;
    let reference = if early {
        "src/spicelib/devices/bsim3v1/b3v1temp.c"
    } else {
        "src/spicelib/devices/bsim3/b3temp.c"
    };
    // Potential and threshold derivations.
    let vtm0 = temperature.vtm0;
    let ni = temperature.ni;
    let npeak = if !values.nch.given && values.gamma1.given {
        let gamma1 = binned.gamma1;
        let t0 = gamma1 * cox;
        t0.scale(3.021e22) * t0
    } else {
        binned.nch
    };
    let phi = vtm0.scale(2.) * (npeak / ni).ln();
    let sqrt_phi = phi.sqrt();
    let phis3 = sqrt_phi * phi;
    let eps_si = 1.035_94e-10;
    let charge_q = 1.602_19e-19;
    let xdep0 = (S::constant(2. * eps_si) / npeak.scale(charge_q).scale(1e6)).sqrt() * sqrt_phi;
    let sqrtxdep0 = xdep0.sqrt();
    let litl = (binned.xj.scale(3.) * values.tox.value).sqrt();
    let vbi = vtm0 * (npeak.scale(1e20) / (ni * ni)).ln();
    let cdep0 = (npeak.scale(charge_q * eps_si).scale(1e6) / S::constant(2.) / phi).sqrt();
    // K1/K2: explicit pair, or derived from doping and flat-band data.
    let warn = |message: String, warnings: &mut Vec<Diagnostic>| {
        warnings.push(Diagnostic::warning(message, reference));
    };
    if values.k1.given || values.k2.given {
        if !values.k1.given {
            warn("Warning: k1 should be specified with k2.".into(), warnings);
            binned.k1 = S::constant(0.53);
        }
        if !values.k2.given {
            warn("Warning: k2 should be specified with k1.".into(), warnings);
            binned.k2 = S::constant(-0.0186);
        }
        for (name, given) in [
            ("nsub", values.nsub.given),
            ("xt", values.xt.given),
            ("vbx", values.vbx.given),
            ("vbm", early && values.vbm.given),
            ("gamma1", values.gamma1.given),
            ("gamma2", values.gamma2.given),
        ] {
            if given {
                warn(
                    format!("Warning: {name} is ignored because k1 or k2 is given."),
                    warnings,
                );
            }
        }
    } else {
        if !values.vbx.given {
            let vbx = npeak
                .scale(7.7348e-4)
                .mul_add(-(binned.xt * binned.xt), phi);
            binned.vbx = vbx;
        }
        if binned.vbx.compare(0.) == Some(Ordering::Greater) {
            let value = -binned.vbx;
            binned.vbx = value;
        }
        if binned.vbm.compare(0.) == Some(Ordering::Greater) {
            let value = -binned.vbm;
            binned.vbm = value;
        }
        if !values.gamma1.given {
            binned.gamma1 = npeak.sqrt().scale(5.753e-12) / cox;
        }
        if !values.gamma2.given {
            binned.gamma2 = binned.nsub.sqrt().scale(5.753e-12) / cox;
        }
        let gamma1 = binned.gamma1;
        let gamma2 = binned.gamma2;
        let vbx = binned.vbx;
        let vbm = binned.vbm;
        let t0 = gamma1 - gamma2;
        let t1 = (phi - vbx).sqrt() - sqrt_phi;
        let t2 = (phi * (phi - vbm)).sqrt() - phi;
        let k2 = t0 * t1 / S::constant(2.).mul_add(t2, vbm);
        let k1 = k2.scale(2.).mul_add(-(phi - vbm).sqrt(), gamma2);
        binned.k2 = k2;
        binned.k1 = k1;
    }

    let k1 = binned.k1;
    let k2 = binned.k2;
    let vbm = binned.vbm;
    let vbsc = if k2.value() < 0. {
        let t0 = k1.scale(0.5) / k2;
        // `b3temp.c` clamps to [-30, -3]; endpoint values are unchanged.
        clamp_germ(t0.mul_add(-t0, phi).scale(0.9), -30., -3.)
    } else {
        S::constant(-30.)
    };
    let vbsc = if vbsc.compare_to(vbm) == Some(Ordering::Greater) {
        vbm
    } else {
        vbsc
    };

    if !values.vfb.given {
        let vfb = if values.vth0.given {
            k1.mul_add(-sqrt_phi, S::constant(polarity).mul_add(binned.vth0, -phi))
        } else {
            S::constant(-1.)
        };
        binned.vfb = vfb;
    }
    if !values.vth0.given {
        let vfb = binned.vfb;
        binned.vth0 = k1.mul_add(sqrt_phi, vfb + phi).scale(polarity);
    }
    let dsub = binned.dsub;
    let t1 = (values.tox.value.scale(eps_si / 3.453_133e-11) * xdep0).sqrt();
    let t0 = (dsub.scale(-0.5) * leff / t1).exp();
    let theta0vb0 = t0.scale(2.).mul_add(t0, t0);
    let t0 = (binned.drout.scale(-0.5) * leff / t1).exp();
    let t2 = t0.scale(2.).mul_add(t0, t0);
    let thetarout = binned.pdiblc1.mul_add(t2, binned.pdiblc2);
    Electrostatics {
        npeak,
        phi,
        sqrt_phi,
        phis3,
        xdep0,
        sqrtxdep0,
        litl,
        vbi,
        cdep0,
        vbsc,
        theta0vb0,
        thetarout,
    }
}

/// Mutable model state that C keeps in one `BSIM3model` struct and that
/// `b3check.c` can reset while setting up an instance. Reuse one value for
/// every instance of a model: the resets persist, as they do in C.
#[derive(Debug, Clone, PartialEq)]
pub struct ModelSetup {
    defaults: Arc<ModelDefaults>,
    temperature: Arc<TemperatureModel>,
    checks: ModelChecks,
    v32_junction: Option<JunctionPreparation>,
}

/// Only these four model fields are mutated by the instance check pass.
/// A standalone instance needs its own copy of these scalars, not a clone
/// of the immutable defaulted model and temperature tables.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct ModelChecks<S = f64> {
    pub(crate) cgdo: S,
    pub(crate) cgso: S,
    pub(crate) cgbo: S,
    calcacm: i32,
}

impl<S: Scalar> ModelChecks<S> {
    const fn new(defaults: &ModelDefaults<S>) -> Self {
        Self::from_values(&defaults.values)
    }

    pub(crate) const fn from_values(values: &ModelValues<S>) -> Self {
        Self {
            cgdo: values.cgdo.value,
            cgso: values.cgso.value,
            cgbo: values.cgbo.value,
            calcacm: values.calcacm.value,
        }
    }

    fn prepare(&mut self, model: &ModelDefaults<S>, warnings: &mut Vec<Diagnostic>) -> Result<()> {
        let acm = model.values.acm.value;
        if acm != 0 && model.revision() == Bsim3Revision::V33 {
            return Err(Error::unsupported(
                format!("model BSIM3 ACM={acm}: the ACM source/drain geometry model is not ported"),
                "src/spicelib/devices/bsim3/b3set.c (ACM_SourceDrainResistances), b3temp.c",
            ));
        }
        let calcacm_value = self.calcacm;
        if calcacm_value > 0 && acm != 12 {
            warnings.push(Diagnostic::warning(
                format!("Warning: CALCACM = {calcacm_value} is wrong. Set back to 0."),
                "src/spicelib/devices/bsim3/b3check.c",
            ));
            // C leaves the model field at zero, so later instances stay quiet.
            self.calcacm = 0;
        }
        Ok(())
    }
}

impl ModelSetup {
    /// Compute model-level temperature state from the selected defaults.
    /// # Errors
    /// Invalid operating temperature or nonfinite model quantities.
    pub fn new(defaults: ModelDefaults, temperature_k: f64) -> Result<Self> {
        let v32_junction = defaults
            .junction_state()
            .map(|state| state.prepare(temperature_k))
            .transpose()?;
        Self::from_defaults(defaults, temperature_k, v32_junction.as_ref())
    }

    /// Prepare the channel for a separately supplied occurrence policy.
    /// Geometry is already resolved in physical units; native v3.2
    /// mutable junction and LMLT setup history must not be applied.
    ///
    /// # Errors
    /// Invalid operating temperature or channel quantities.
    pub fn new_with_policy(defaults: ModelDefaults, temperature_k: f64) -> Result<Self> {
        Self::from_defaults(defaults, temperature_k, None)
    }

    fn from_defaults(
        defaults: ModelDefaults,
        temperature_k: f64,
        v32_junction: Option<&JunctionPreparation>,
    ) -> Result<Self> {
        let mut temperature = defaults.at_temperature(temperature_k)?;
        if let Some(junction) = v32_junction {
            temperature.set_v32_depletion(junction.operating.depletion())?;
        }
        Ok(Self {
            v32_junction: v32_junction.copied(),
            checks: ModelChecks::new(&defaults),
            defaults: Arc::new(defaults),
            temperature: Arc::new(temperature),
        })
    }

    /// Stage an actual native v3.2 model setup, followed by its temperature
    /// pass. Supply newly resolved source defaults (including circuit TNOM).
    /// Unlike a temperature-only event, setup reruns every omitted setter.
    /// Unchanged explicit source fields retain native model mutations.
    /// Candidate preparation must not call this method.
    ///
    /// # Errors
    /// Incompatible physical family or invalid temperature/model state.
    pub fn next_v32_setup(&self, defaults: ModelDefaults, temperature_k: f64) -> Result<Self> {
        if self.defaults.revision() != defaults.revision()
            || self.defaults.polarity != defaults.polarity
        {
            return Err(ModelError::MismatchedPreparedContext.into());
        }
        let previous = self
            .v32_junction
            .ok_or(ModelError::MismatchedPreparedContext)?;
        let junction = defaults
            .junction_state()
            .ok_or(ModelError::MismatchedPreparedContext)?
            .next_setup(previous.next, &self.defaults, &defaults)
            .prepare(temperature_k)?;
        let retain = |name| {
            defaults.is_given(name)
                && self.defaults.is_given(name)
                && defaults.get(name).map(f64::to_bits) == self.defaults.get(name).map(f64::to_bits)
        };
        let mut checks = ModelChecks::new(&defaults);
        if retain("cgdo") {
            checks.cgdo = self.checks.cgdo;
        }
        if retain("cgso") {
            checks.cgso = self.checks.cgso;
        }
        if retain("cgbo") {
            checks.cgbo = self.checks.cgbo;
        }
        if retain("calcacm") {
            checks.calcacm = self.checks.calcacm;
        }
        let mut temperature = defaults.at_temperature(temperature_k)?;
        temperature.set_v32_depletion(junction.operating.depletion())?;
        Ok(Self {
            defaults: Arc::new(defaults),
            temperature: Arc::new(temperature),
            checks,
            v32_junction: Some(junction),
        })
    }

    /// Reprepare model temperature without editing another candidate.
    ///
    /// The occurrence-order model checks already resolved by this context
    /// retain their values; only the temperature-dependent data is rebuilt.
    ///
    /// # Errors
    /// Invalid operating temperature or nonfinite model quantities.
    pub fn at_temperature(&self, temperature_k: f64) -> Result<Self> {
        if temperature_k.to_bits() == self.temperature.temp.to_bits() && self.v32_junction.is_none()
        {
            return Ok(self.clone());
        }
        let v32_junction = self
            .v32_junction
            .map(|state| state.next.prepare(temperature_k))
            .transpose()?;
        let mut temperature = self.defaults.at_temperature(temperature_k)?;
        if let Some(junction) = v32_junction {
            temperature.set_v32_depletion(junction.operating.depletion())?;
        }
        Ok(Self {
            defaults: Arc::clone(&self.defaults),
            temperature: Arc::new(temperature),
            checks: self.checks,
            v32_junction,
        })
    }

    /// Prepare a numerical candidate from an accepted model-temperature
    /// snapshot. At its existing temperature no new native pass occurs;
    /// at a new temperature stage one independent pass on the clone.
    ///
    /// # Errors
    /// Invalid candidate operating temperature or physical preparation.
    pub fn candidate_at_temperature(&self, temperature_k: f64) -> Result<Self> {
        if temperature_k.to_bits() == self.temperature.temp.to_bits() {
            Ok(self.clone())
        } else {
            self.at_temperature(temperature_k)
        }
    }

    /// The model fields this state was built from.
    #[must_use = "the returned defaults identify the model fields underlying this instance setup context"]
    pub fn defaults(&self) -> &ModelDefaults {
        &self.defaults
    }

    /// Absolute reference temperature of this model-check snapshot.
    #[must_use = "the reference temperature is needed to bind an already prepared occurrence"]
    pub fn temperature_kelvin(&self) -> f64 {
        self.temperature.temp
    }

    /// The model-level temperature pass.
    #[must_use = "the returned temperature pass supplies model-level quantities used for instance setup"]
    pub fn temperature(&self) -> &TemperatureModel {
        &self.temperature
    }

    /// Prepare one immutable physical occurrence in model-check order.
    /// Input dimensions are already SI. IC vectors must be expanded to
    /// their ordered scalar components by the binding entry point.
    ///
    /// # Errors
    /// Wrong instance family/scope, unsupported physical mode or invalid
    /// geometry/coefficients. The model check state is committed only on success.
    pub fn prepare_instance(
        &mut self,
        instance: &BoundParameters,
    ) -> Result<super::PreparedInstance> {
        self.prepare_with(instance, None, None)
    }

    /// Compose a channel with independently prepared drain/source junction laws.
    /// The callback sees the validated channel geometry and temperature. Source
    /// parameter binding must have selected the matching channel revision.
    ///
    /// # Errors
    /// Invalid channel parameters or failure to prepare either junction.
    pub fn prepare_instance_with_policy(
        &mut self,
        instance: &BoundParameters,
        prepare: &dyn OccurrencePreparation,
    ) -> Result<super::PreparedInstance> {
        self.prepare_with(instance, Some(prepare), None)
    }

    /// Prepare a staged native v3.2 occurrence at this model temperature.
    /// The caller stages setup via `OccurrenceState::next_setup`; repeated
    /// preparation or a pure temperature pass never scales its length again.
    ///
    /// # Errors
    /// Wrong model family, missing setup pass or invalid physical preparation.
    pub fn prepare_v32_instance(
        &mut self,
        state: &OccurrenceState,
    ) -> Result<super::PreparedInstance> {
        let length = state.prepared_length().ok_or_else(|| {
            Error::Domain(
                "BSIM3 v3.2 occurrence must undergo native setup before physical preparation"
                    .into(),
            )
        })?;
        self.prepare_with(state.source(), None, Some(length))
    }

    /// Prepare a unit derivative of an explicitly bound real input or
    /// absolute operating temperature. Source presence and integer selectors
    /// are immutable; the germ does not alter accepted model-check state.
    ///
    /// # Errors
    /// Non-real or absent source coordinate, invalid parameter germ, topology
    /// change, or a revision requiring separate historical preparation.
    pub fn prepare_parameter(
        &self,
        instance: &BoundParameters,
        direction: super::ParameterDirection,
    ) -> Result<super::ParameterInstance> {
        use super::ParameterDirection as D;
        if self.defaults.revision() != Bsim3Revision::V33
            || instance.variant() != Bsim3Revision::V33.variant()
            || instance.scope() != ParameterScope::Instance
        {
            return Err(ModelError::WrongModelScope.into());
        }
        if instance_value(instance, "ic").is_some() {
            return Err(
                ModelError::UnsupportedInstanceParameter("unexpanded BSIM3 IC vector").into(),
            );
        }
        let source = &self.defaults.source;
        match direction {
            D::Model(slot) if !matches!(source.get_slot(slot), Some(ParameterValue::Real(_))) => {
                return Err(Error::Domain(
                    "BSIM3 parameter derivative requires an explicitly bound real model slot"
                        .into(),
                ));
            }
            D::Instance(slot)
                if !matches!(instance.get_slot(slot), Some(ParameterValue::Real(_))) =>
            {
                return Err(Error::Domain(
                    "BSIM3 parameter derivative requires an explicitly bound real instance slot"
                        .into(),
                ));
            }
            _ => {}
        }
        let unit = Tangent::from_coefficients([0., 1.])
            .map_err(|error| Error::Domain(error.to_string()))?;
        let seed = |scope: ParameterScope, name: &str, value: f64| {
            let selected = match direction {
                D::Model(slot) if scope == ParameterScope::Model => Some(slot),
                D::Instance(slot) if scope == ParameterScope::Instance => Some(slot),
                _ => None,
            };
            if selected.is_some_and(|slot| {
                source
                    .variant()
                    .parameter(scope, name)
                    .is_some_and(|spec| spec.slot == slot)
            }) {
                unit.with_value(value)
            } else {
                Tangent::constant(value)
            }
        };
        let polarity = if self.defaults.polarity > 0 {
            crate::MosPolarity::Nmos
        } else {
            crate::MosPolarity::Pmos
        };
        let defaults = ModelDefaults::prepare_revision_with(
            source,
            polarity,
            Tangent::constant(self.defaults.nominal_temperature_input),
            self.defaults.revision(),
            self.defaults.overlap_defaults,
            |name, value| seed(ParameterScope::Model, name, value),
        )?;
        let xpart = defaults.values.xpart.value;
        if xpart.value() == 0.5 && !xpart.offset(-0.5).is_zero() {
            return Err(Error::Domain(
                "BSIM3 XPART derivative crosses a discrete partition selector".into(),
            ));
        }
        if xpart.value() == 0. && xpart.compare(0.) == Some(Ordering::Less) {
            return Err(Error::Domain(
                "BSIM3 XPART derivative changes storage capability".into(),
            ));
        }
        let temperature = TemperatureModel::new(
            &defaults,
            if direction == D::Temperature {
                unit.with_value(self.temperature.temp)
            } else {
                Tangent::constant(self.temperature.temp)
            },
        )?;
        let mut warnings = Vec::new();
        let mut checks = ModelChecks::new(&defaults);
        for (old, original, current) in [
            (
                self.checks.cgdo,
                self.defaults.values.cgdo.value,
                &mut checks.cgdo,
            ),
            (
                self.checks.cgso,
                self.defaults.values.cgso.value,
                &mut checks.cgso,
            ),
            (
                self.checks.cgbo,
                self.defaults.values.cgbo.value,
                &mut checks.cgbo,
            ),
        ] {
            if old.to_bits() != original.to_bits() {
                *current = Tangent::constant(old);
            }
        }
        checks.calcacm = self.checks.calcacm;
        checks.prepare(&defaults, &mut warnings)?;
        let inputs =
            InstanceInputs::new(instance, &defaults, &mut warnings, None, |name, value| {
                seed(ParameterScope::Instance, name, value)
            })?;
        let size = inputs.size(
            &defaults,
            &temperature,
            &mut checks,
            OccurrenceModifiers::IDENTITY,
            true,
            &mut warnings,
        )?;
        let junctions = inputs.native_junctions(&defaults, &temperature, size.geometry.weff)?;
        let resistance = junctions.map(|junction| junction.resistance_ohm());
        let setup =
            InstanceSetup::finish(&defaults, inputs, size, junctions, resistance, warnings)?;
        Ok(super::PreparedInstance {
            model: Arc::new(defaults),
            temperature: Arc::new(temperature),
            setup,
            junction_noise_compatible: true,
        })
    }

    fn prepare_with(
        &mut self,
        instance: &BoundParameters,
        prepare: Option<&dyn OccurrencePreparation>,
        effective_length: Option<f64>,
    ) -> Result<super::PreparedInstance> {
        if instance.variant() != self.defaults.revision().variant()
            || instance.scope() != ParameterScope::Instance
        {
            return Err(ModelError::WrongModelScope.into());
        }
        if self.defaults.revision() == Bsim3Revision::V33
            && instance_value(instance, "ic").is_some()
        {
            return Err(
                ModelError::UnsupportedInstanceParameter("unexpanded BSIM3 IC vector").into(),
            );
        }
        let v32 = match (
            self.defaults.revision(),
            self.v32_junction,
            effective_length,
            prepare.is_some(),
        ) {
            (Bsim3Revision::V32(_), Some(junction), Some(length), false) => {
                Some(NativeV32Occurrence {
                    junction: junction.operating,
                    length,
                })
            }
            (Bsim3Revision::V33, None, None, _) | (Bsim3Revision::V32(_), None, None, true) => None,
            _ => {
                return Err(Error::Domain(
                    "BSIM3 occurrence preparation does not match model setup policy".into(),
                ));
            }
        };
        let modifiers = prepare.map_or(
            OccurrenceModifiers::IDENTITY,
            OccurrencePreparation::modifiers,
        );
        modifiers.validate()?;
        let effective_temperature = self.temperature.temp + modifiers.temperature_offset_k;
        let temperature = if modifiers.temperature_offset_k == 0. {
            Arc::clone(&self.temperature)
        } else {
            Arc::new(self.defaults.at_temperature(effective_temperature)?)
        };
        let mut checks = self.checks;
        let setup = InstanceSetup::with_model(
            &self.defaults,
            &temperature,
            &mut checks,
            instance,
            prepare,
            modifiers,
            v32,
        )?;
        self.checks = checks;
        Ok(super::PreparedInstance {
            model: Arc::clone(&self.defaults),
            temperature,
            setup,
            junction_noise_compatible: prepare.is_none_or(OccurrencePreparation::noise_compatible),
        })
    }
}

/// Channel geometry supplied to a separate junction preparation law.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct JunctionGeometry {
    pub drawn_width_m: f64,
    pub effective_width_m: f64,
    pub temperature_k: f64,
}

/// Physical occurrence-local modifiers, independent of source syntax.
///
/// Multipliers act on the temperature-adjusted, size-binned mobility terms.
/// Temperature is a delta from the circuit's candidate ambient temperature.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OccurrenceModifiers {
    pub temperature_offset_k: f64,
    pub ua_multiplier: f64,
    pub ub_multiplier: f64,
}

impl OccurrenceModifiers {
    pub const IDENTITY: Self = Self {
        temperature_offset_k: 0.,
        ua_multiplier: 1.,
        ub_multiplier: 1.,
    };

    fn validate(self) -> Result<()> {
        if ![
            self.temperature_offset_k,
            self.ua_multiplier,
            self.ub_multiplier,
        ]
        .into_iter()
        .all(f64::is_finite)
        {
            return Err(Error::Domain("nonfinite BSIM3 occurrence modifier".into()));
        }
        Ok(())
    }
}

/// Candidate-local physical occurrence preparation, independent of source syntax.
pub trait OccurrencePreparation: std::fmt::Debug + Send + Sync {
    /// Prepare both junctions in physical drain/source order. Bound instance
    /// values are in SI; absent fields remain absent. The effective device
    /// temperature includes any occurrence offset resolved by the caller.
    ///
    /// # Errors
    /// Invalid candidate geometry or junction coefficients.
    fn prepare_junctions(
        &self,
        instance: &BoundParameters,
        geometry: JunctionGeometry,
    ) -> Result<[PreparedMosJunction; 2]>;

    /// Resolved physical modifiers for this occurrence.
    fn modifiers(&self) -> OccurrenceModifiers;

    /// Whether this occurrence policy is qualified for the channel's noise law.
    fn noise_compatible(&self) -> bool;
}

fn native_junction<S: Scalar>(
    model: &ModelDefaults<S>,
    temperature: &TemperatureModel<S>,
    effective_width_m: S,
    area: S,
    perimeter: S,
    squares: S,
) -> Result<PreparedBsim3Junction<S>> {
    let geometry = MosDiffusionGeometry {
        bottom: MosBottomMeasure::AreaM2(area),
        perimeter_m: perimeter,
    };
    let saturation = MosJunctionSaturation {
        bottom: MosBottomDensity::PerSquareMetre(temperature.jct_temp_sat_cur_density),
        sidewall_a_per_m: temperature.jct_sidewall_temp_sat_cur_density,
        fallback: MosSaturationFallback::ZeroGeometry(S::constant(1e-14)),
    }
    .prepare(geometry)?;
    let depletion = MosJunctionDepletion {
        bottom: MosBottomDensity::PerSquareMetre(temperature.unit_area_temp_jct_cap),
        bottom_shape: MosDepletionShape {
            potential_v: temperature.phi_b,
            grading: model.values.mj.value,
        },
        sidewall_f_per_m: temperature.unit_length_sidewall_temp_jct_cap,
        sidewall_shape: MosDepletionShape {
            potential_v: temperature.phi_bsw,
            grading: model.values.mjsw.value,
        },
        gate_edge_f_per_m: temperature.unit_length_gate_sidewall_temp_jct_cap,
        gate_edge_shape: MosDepletionShape {
            potential_v: temperature.phi_bswg,
            grading: model.values.mjswg.value,
        },
        fallback_f: S::constant(0.),
    }
    .prepare(geometry, MosSidewallRule::SplitPerimeter, effective_width_m)?;
    let conduction = Bsim3BerkeleyJunction::new(
        saturation,
        temperature.vtm * model.values.nj.value,
        model.values.ijth.value,
        saturation,
    )?;
    let resistance = model.values.rsh.value * squares;
    let resistance = if resistance.compare(0.) == Some(Ordering::Less) {
        S::constant(0.)
    } else {
        resistance
    };
    Ok(PreparedBsim3Junction::from_coefficients(
        conduction, depletion, resistance,
    )?)
}

/// Every `b3temp.c` size-dependent parameter keyword, in C order.
#[must_use = "the returned ordered keywords identify the reference size-dependent parameter set"]
pub fn size_dependent_names() -> Vec<&'static str> {
    BINNED_NAMES.to_vec()
}

#[derive(Clone, Copy)]
struct NativeV32Occurrence {
    junction: PreparedBsim3JunctionModel,
    length: f64,
}

impl NativeV32Occurrence {
    fn junctions(
        self,
        model: &ModelDefaults,
        temperature: &TemperatureModel,
        instance: &BoundParameters,
        inputs: &InstanceInputs,
        effective_width: f64,
        calcacm: i32,
    ) -> Result<[PreparedMosJunction; 2]> {
        let v = &model.values;
        let mode = NativeBsim3Acm::select(v.acm.value, calcacm)?;
        let [drain, source] = [
            (inputs.drain_area, inputs.drain_perimeter, inputs.drain_squares, v.rd.value, v.rdc.value, ["ad", "pd", "nrd"], !matches!(inputs.geo, 0 | 2)),
            (inputs.source_area, inputs.source_perimeter, inputs.source_squares, v.rs.value, v.rsc.value, ["as", "ps", "nrs"], !matches!(inputs.geo, 0 | 1)),
        ].map(|(area, perimeter, squares, resistance, contact, names, shared)| -> Result<PreparedMosJunction> {
            let present = |name, value| instance_value(instance, name).is_some().then_some(value);
            let occurrence = if mode.is_some() {
                MosJunctionOccurrence {
                    dimensions: MosDiffusionDimensions {
                        width_m: inputs.width,
                        width_multiplier: v.wmlt.value,
                        width_offset_m: v.xw.value,
                        heavy_diffusion_m: v.hdif.value,
                    },
                    terminal: MosDiffusionTerminal {
                        area_m2: present(names[0], area),
                        perimeter_m: present(names[1], perimeter),
                        shared,
                    },
                    gate_width_m: effective_width,
                    series: MosSeriesResistance {
                        terminal_resistance: resistance,
                        sheet_resistance_ohm_per_square: v.rsh.value,
                        contact_resistance_ohm: contact,
                        squares: present(names[2], squares),
                        default_squares: 0.,
                        light_path_m: v.ld.value + v.ldif.value,
                    },
                    resistance_temperature_per_k: 0.,
                    operating_temperature_k: temperature.temp,
                }
            } else {
                MosJunctionOccurrence {
                    dimensions: MosDiffusionDimensions {
                        width_m: inputs.width,
                        width_multiplier: 1.,
                        width_offset_m: 0.,
                        heavy_diffusion_m: 0.,
                    },
                    terminal: MosDiffusionTerminal {
                        area_m2: Some(area),
                        perimeter_m: Some(perimeter),
                        shared: false,
                    },
                    gate_width_m: effective_width,
                    series: MosSeriesResistance {
                        terminal_resistance: 0.,
                        sheet_resistance_ohm_per_square: (v.rsh.value * squares).max(0.),
                        contact_resistance_ohm: 0.,
                        squares: Some(1.),
                        default_squares: 1.,
                        light_path_m: 0.,
                    },
                    resistance_temperature_per_k: 0.,
                    operating_temperature_k: temperature.temp,
                }
            };
            let prepared = if let Some(mode) = mode {
                self.junction.prepare_native_acm(mode, occurrence)?
            } else {
                self.junction.prepare(Bsim3JunctionRules {
                    diffusion: MosDiffusionRule::ExplicitPhysical,
                    sidewall: MosSidewallRule::SplitPerimeter,
                    resistance: MosSeriesResistanceRule::SheetOnly,
                    knee_reference: Bsim3KneeReference::Resolved,
                }, occurrence)?
            };
            Ok(PreparedMosJunction::BerkeleyBsim3(prepared))
        });
        Ok([drain?, source?])
    }
}

impl InstanceSetup {
    /// Actual prepared drain/source junction laws (no solver regularization).
    #[must_use = "the returned junction laws identify the physical preparation"]
    pub const fn junctions(&self) -> &[PreparedMosJunction; 2] {
        &self.junctions
    }

    /// A size-dependent/derived parameter by keyword, e.g. `phi` or `rdsw`.
    #[must_use = "the returned option distinguishes a derived instance parameter from an unsupported keyword"]
    pub fn pparam(&self, name: &str) -> Option<f64> {
        match name {
            "dl" => Some(self.dl),
            "dw" => Some(self.dw),
            "dlc" => Some(self.dlc),
            "dwc" => Some(self.dwc),
            "leff" => Some(self.leff),
            "weff" => Some(self.weff),
            "leffcv" => Some(self.leff_cv),
            "weffcv" => Some(self.weff_cv),
            "abulkcvfactor" => Some(self.thermal.abulkcvfactor),
            "u0temp" => Some(self.thermal.u0temp),
            "vsattemp" => Some(self.thermal.vsattemp),
            "rds0" => Some(self.thermal.rds0),
            "npeak" => Some(self.derived.npeak),
            "phi" => Some(self.derived.phi),
            "sqrtphi" => Some(self.derived.sqrtphi),
            "phis3" => Some(self.derived.phis3),
            "xdep0" => Some(self.derived.xdep0),
            "sqrtxdep0" => Some(self.derived.sqrtxdep0),
            "litl" => Some(self.derived.litl),
            "vbi" => Some(self.derived.vbi),
            "cdep0" => Some(self.derived.cdep0),
            "ldeb" => Some(self.derived.ldeb),
            "vbsc" => Some(self.derived.vbsc),
            "k1ox" => Some(self.derived.k1ox),
            "k2ox" => Some(self.derived.k2ox),
            "theta0vb0" => Some(self.derived.theta0vb0),
            "thetarout" => Some(self.derived.thetarout),
            "vfbzb" => Some(self.derived.vfbzb),
            "cgbo" => Some(self.derived.cgbo),
            "pdibl1" => Some(self.binned.pdiblc1),
            "pdibl2" => Some(self.binned.pdiblc2),
            "pdiblb" => Some(self.binned.pdiblcb),
            "cgdo" => Some(self.cgdo),
            "cgso" => Some(self.cgso),
            "tconst" => Some(self.tconst),
            _ => self.binned.get(name),
        }
    }

    fn with_model(
        model: &ModelDefaults,
        temperature: &TemperatureModel,
        checks: &mut ModelChecks,
        instance: &BoundParameters,
        prepare: Option<&dyn OccurrencePreparation>,
        modifiers: OccurrenceModifiers,
        v32: Option<NativeV32Occurrence>,
    ) -> Result<Self> {
        let mut warnings = Vec::new();
        if prepare.is_none() {
            checks.prepare(model, &mut warnings)?;
        }
        let inputs = InstanceInputs::new(
            instance,
            model,
            &mut warnings,
            v32.map(|context| context.length),
            |_, value| value,
        )?;
        let size = inputs.size(
            model,
            temperature,
            checks,
            modifiers,
            prepare.is_none(),
            &mut warnings,
        )?;
        let weff = size.geometry.weff;
        let v32_junctions = v32
            .map(|context| {
                context.junctions(model, temperature, instance, &inputs, weff, checks.calcacm)
            })
            .transpose()?;
        let junctions = if let Some(prepare) = prepare {
            prepare.prepare_junctions(
                instance,
                JunctionGeometry {
                    drawn_width_m: inputs.width,
                    effective_width_m: weff,
                    temperature_k: temperature.temp,
                },
            )?
        } else if let Some(junctions) = v32_junctions {
            junctions
        } else {
            inputs
                .native_junctions(model, temperature, weff)?
                .map(PreparedMosJunction::BerkeleyBsim3)
        };
        let resistance = junctions.map(|junction| junction.resistance_ohm());
        Self::finish(model, inputs, size, junctions, resistance, warnings)
    }
}

impl<S: Scalar, J> InstanceSetup<S, J> {
    fn finish(
        model: &ModelDefaults<S>,
        inputs: InstanceInputs<S>,
        size: DerivedSize<S>,
        junctions: [J; 2],
        resistance: [S; 2],
        warnings: Vec<Diagnostic>,
    ) -> Result<Self> {
        let DerivedSize {
            geometry,
            binned,
            thermal,
            derived,
            cgdo,
            cgso,
            sqrt_length_factor,
        } = size;
        let Geometry {
            dl,
            dw,
            dlc,
            dwc,
            leff,
            weff,
            leff_cv,
            weff_cv,
        } = geometry;
        let InstanceInputs {
            length,
            width,
            drain_area,
            source_area,
            drain_perimeter,
            source_perimeter,
            drain_squares,
            source_squares,
            delvto,
            mulu0,
            ic_vbs,
            ic_vds,
            ic_vgs,
            multiplier,
            geo,
            nqs_mod,
            acnqs_mod,
        } = inputs;
        let polarity = S::constant(f64::from(model.polarity));

        // Instance-level adjustments: DELVTO and MULU0.
        let vth0 = binned.vth0 + delvto;
        let vfb = polarity.mul_add(delvto, binned.vfb);
        let vfbzb = polarity.mul_add(delvto, derived.vfbzb);
        let u0temp_instance = thermal.u0temp * mulu0;
        // C recomputes `tconst` here with `T0 = sqrt(1 + nlx/leff)` from above.
        let tconst_quirk = u0temp_instance * binned.elm
            / (model.oxide_capacitance * weff_cv * leff_cv * sqrt_length_factor);

        let conductance = |resistance: S| {
            if resistance.value() > 0. {
                Ok(resistance.recip())
            } else if resistance.is_zero() {
                Ok(S::constant(0.))
            } else {
                Err(Error::Domain(
                    "BSIM3 series resistance changes the equation layout".into(),
                ))
            }
        };
        let [drain_conductance, source_conductance] = resistance.map(conductance);
        let drain_conductance = drain_conductance?;
        let source_conductance = source_conductance?;
        Ok(Self {
            length,
            width,
            leff,
            weff,
            leff_cv,
            weff_cv,
            polarity: model.polarity,
            multiplier,
            nqs_mod,
            acnqs_mod,
            geo,
            drain_area,
            source_area,
            drain_perimeter,
            source_perimeter,
            drain_squares,
            source_squares,
            delvto,
            mulu0,
            ic_vbs,
            ic_vds,
            ic_vgs,
            vth0,
            vfb,
            vfbzb,
            u0temp: u0temp_instance,
            tconst: tconst_quirk,
            cgso,
            cgdo,
            drain_conductance,
            source_conductance,
            junctions,
            dl,
            dw,
            dlc,
            dwc,
            binned,
            thermal,
            derived,
            warnings,
        })
    }
}

fn instance_value<'a>(inputs: &'a BoundParameters, name: &str) -> Option<&'a ParameterValue> {
    let slot = inputs
        .variant()
        .parameter(ParameterScope::Instance, name)?
        .slot;
    inputs.get_slot(slot)
}

fn integer(inputs: &BoundParameters, name: &str) -> Result<i32> {
    match instance_value(inputs, name) {
        Some(ParameterValue::Integer(value)) => Ok(*value),
        _ => Err(Error::Domain(format!(
            "BSIM3 setup expected integer {name}"
        ))),
    }
}

fn instance_real(inputs: &BoundParameters, name: &str) -> Result<f64> {
    match instance_value(inputs, name) {
        Some(ParameterValue::Real(value)) => Ok(*value),
        _ => Err(Error::Domain(format!("BSIM3 setup expected real {name}"))),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn c_g_preserves_integer_zeros_and_c_exponent_boundaries() {
        for (value, expected) in [
            (100_000., "100000"),
            (-120_000., "-120000"),
            (999_999.4, "999999"),
            (999_999.6, "1e+06"),
            (0.000_01, "1e-05"),
            (0.0001, "0.0001"),
            (-0., "-0"),
            (f64::NAN, "nan"),
            (f64::INFINITY, "inf"),
            (f64::NEG_INFINITY, "-inf"),
        ] {
            assert_eq!(c_g(value), expected);
        }
    }
}

#[cfg(test)]
mod parameter_tests {
    use super::*;
    use crate::{ModelVariant, MosPolarity};
    use model_kernel_api::taylor::arithmetic::Tangent;

    type TestResult<T = ()> = std::result::Result<T, Box<dyn std::error::Error>>;

    fn prepare_size<S: Scalar>(
        model: &ModelDefaults<S>,
        temperature: S,
        instance: &BoundParameters,
        seed: impl Fn(&str, f64) -> S,
    ) -> Result<DerivedSize<S>> {
        let thermal = TemperatureModel::new(model, temperature)?;
        let mut warnings = Vec::new();
        let mut checks = ModelChecks::new(model);
        checks.prepare(model, &mut warnings)?;
        let inputs = InstanceInputs::new(instance, model, &mut warnings, None, seed)?;
        inputs.size(
            model,
            &thermal,
            &mut checks,
            OccurrenceModifiers::IDENTITY,
            true,
            &mut warnings,
        )
    }

    fn values<S: Scalar>(p: &DerivedSize<S>) -> [S; 20] {
        [
            p.geometry.leff,
            p.geometry.weff,
            p.geometry.leff_cv,
            p.geometry.weff_cv,
            p.binned.vth0,
            p.binned.k1,
            p.binned.k2,
            p.binned.vfb,
            p.binned.acde,
            p.thermal.u0temp,
            p.thermal.vsattemp,
            p.thermal.rds0,
            p.thermal.abulkcvfactor,
            p.derived.phi,
            p.derived.xdep0,
            p.derived.vfbzb,
            p.derived.thetarout,
            p.cgdo,
            p.cgso,
            p.derived.cgbo,
        ]
    }

    const MODEL: [(&str, f64); 12] = [
        ("tox", 8e-9),
        ("nch", 1.7e17),
        ("vth0", 0.6),
        ("lvth0", 0.03),
        ("wvth0", -0.02),
        ("lint", 1e-8),
        ("ll", 2e-15),
        ("lln", 1.),
        ("wint", 2e-8),
        ("u0", 0.06),
        ("ute", -1.5),
        ("rdsw", 50.),
    ];

    const INSTANCE: [(&str, f64); 6] = [
        ("l", 1e-6),
        ("w", 3e-6),
        ("ad", 2e-12),
        ("as", 3e-12),
        ("pd", 7e-6),
        ("ps", 9e-6),
    ];

    fn card(
        scope: ParameterScope,
        parameters: &[(&str, f64)],
        selected: &str,
        change: f64,
    ) -> TestResult<BoundParameters> {
        Ok(BoundParameters::bind(
            ModelVariant::Bsim3V33,
            scope,
            parameters.iter().map(|&(name, value)| {
                (
                    name,
                    ParameterValue::Real(if name == selected {
                        value * change.mul_add(1., 1.)
                    } else {
                        value
                    }),
                )
            }),
        )?)
    }

    fn sample(
        model_name: &str,
        instance_name: &str,
        offset: f64,
        polarity: MosPolarity,
    ) -> TestResult<[f64; 20]> {
        let source = card(ParameterScope::Model, &MODEL, model_name, offset)?;
        let instance = card(ParameterScope::Instance, &INSTANCE, instance_name, offset)?;
        let defaults = ModelDefaults::prepare_revision_with(
            &source,
            polarity,
            300.15,
            Bsim3Revision::V33,
            super::super::defaults::OverlapDefaults::Berkeley,
            |_, value| value,
        )?;
        Ok(values(&prepare_size(
            &defaults,
            345.15,
            &instance,
            |_, value| value,
        )?))
    }

    #[test]
    fn exact_size_and_temperature_germs_match_reprepared_scalar_cards() -> TestResult {
        let source = card(ParameterScope::Model, &MODEL, "", 0.)?;
        let instance = card(ParameterScope::Instance, &INSTANCE, "", 0.)?;
        let h = 2e-5;
        for polarity in [MosPolarity::Nmos, MosPolarity::Pmos] {
            for (model_name, instance_name) in MODEL
                .iter()
                .map(|&(name, _)| (name, ""))
                .chain(INSTANCE.iter().map(|&(name, _)| ("", name)))
            {
                let seed = |name: &str, value: f64, selected: &str| {
                    let rate = if name == selected { value } else { 0. };
                    Tangent::from_coefficients([value, rate]).expect("finite witness seed")
                };
                let defaults = ModelDefaults::prepare_revision_with(
                    &source,
                    polarity,
                    Tangent::constant(300.15),
                    Bsim3Revision::V33,
                    super::super::defaults::OverlapDefaults::Berkeley,
                    |name, value| seed(name, value, model_name),
                )?;
                let germ = values(&prepare_size(
                    &defaults,
                    Tangent::constant(345.15),
                    &instance,
                    |name, value| seed(name, value, instance_name),
                )?);
                let base = sample(model_name, instance_name, 0., polarity)?;
                let plus = sample(model_name, instance_name, h, polarity)?;
                let minus = sample(model_name, instance_name, -h, polarity)?;
                for (i, (((germ, base), plus), minus)) in
                    germ.into_iter().zip(base).zip(plus).zip(minus).enumerate()
                {
                    let scale = base.abs().max(plus.abs()).max(minus.abs());
                    let actual = germ.coefficient(1);
                    let expected = (plus - minus) / (2. * h);
                    assert!(
                        (germ.value() - base).abs() <= 8. * f64::EPSILON * scale,
                        "base {i} {model_name} {instance_name}"
                    );
                    let tolerance = 2e-6_f64.mul_add(
                        actual.abs().max(expected.abs()),
                        64. * f64::EPSILON * scale / h,
                    );
                    assert!(
                        (actual - expected).abs() <= tolerance,
                        "{i} {model_name} {instance_name}: {actual:.17e} != {expected:.17e} tol={tolerance:.3e}"
                    );
                }
            }
        }
        Ok(())
    }
}
