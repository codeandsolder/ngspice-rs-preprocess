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
use std::sync::Arc;

const EXP_THRESHOLD: f64 = 34.0;
const MIN_EXP: f64 = 1.713_908_431e-15;

/// A C printf `%g` spelling for `b3check.c` messages.
fn c_g(value: f64) -> String {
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
#[derive(Debug, Clone, PartialEq)]
pub struct InstanceSetup {
    /// Scaled deck L (C `here->BSIM3l`), after the 5 µm default.
    pub length: f64,
    /// Scaled deck W (C `here->BSIM3w`), after the 5 µm default.
    pub width: f64,
    /// Effective length (C `pParam->BSIM3leff`).
    pub leff: f64,
    /// Effective width (C `pParam->BSIM3weff`).
    pub weff: f64,
    /// Effective length for C-V.
    pub leff_cv: f64,
    /// Effective width for C-V.
    pub weff_cv: f64,
    /// Model polarity (+1 NMOS, -1 PMOS).
    pub polarity: i8,
    /// Instance multiplicity (C `here->BSIM3m`).
    pub multiplier: f64,
    /// NQS selector after instance/model resolution.
    pub nqs_mod: i32,
    /// AC NQS selector after instance/model resolution.
    pub acnqs_mod: i32,
    /// Geometry selector (C `here->BSIM3geo`).
    pub geo: i32,
    /// Drain/source junction areas (m²).
    pub drain_area: f64,
    /// Source junction area (m²).
    pub source_area: f64,
    /// Drain junction perimeter (m).
    pub drain_perimeter: f64,
    /// Source junction perimeter (m).
    pub source_perimeter: f64,
    /// Drain squares (ACM off: C defaults to 1).
    pub drain_squares: f64,
    /// Source squares (ACM off: C defaults to 1).
    pub source_squares: f64,
    /// Instance threshold shift (V).
    pub delvto: f64,
    /// Instance mobility multiplier.
    pub mulu0: f64,
    /// Initial VBS.
    pub ic_vbs: f64,
    /// Initial VDS.
    pub ic_vds: f64,
    /// Initial VGS.
    pub ic_vgs: f64,
    /// Instance threshold after `delvto` (C `here->BSIM3vth0`).
    pub vth0: f64,
    /// Instance flat-band voltage after `delvto`.
    pub vfb: f64,
    /// Instance zero-bias flat-band voltage after `delvto`.
    pub vfbzb: f64,
    /// Temperature-adjusted mobility times `mulu0`.
    pub u0temp: f64,
    /// C's recomputed `tconst` (see `InstanceSetup::new` for its quirk).
    pub tconst: f64,
    /// Gate-source overlap capacitance (F).
    pub cgso: f64,
    /// Gate-drain overlap capacitance (F).
    pub cgdo: f64,
    /// Drain series conductance (S).
    pub drain_conductance: f64,
    /// Source series conductance (S).
    pub source_conductance: f64,
    /// Prepared drain and source junction laws, respectively.
    pub(super) junctions: [PreparedMosJunction; 2],
    /// Geometry deltas, distinct from the public effective dimensions.
    dl: f64,
    dw: f64,
    dlc: f64,
    dwc: f64,
    /// Complete binning/temperature/derivation records for numerical load.
    pub(super) binned: BinnedParameters,
    pub(super) thermal: ThermalParameters,
    pub(super) derived: DerivedParameters,
    /// Nonfatal `b3temp.c`/`b3check.c` messages in C order.
    pub warnings: Vec<Diagnostic>,
}

// The generated coefficient relation supplies the field declarations,
// binning equations and introspection names from a single source.
macro_rules! define_binned_parameters {
    ($(($base:ident, $l:ident, $w:ident, $area:ident),)*) => {
        #[derive(Debug, Clone, PartialEq)]
        pub struct BinnedParameters {
            $(pub(crate) $base: f64,)*
        }

        impl BinnedParameters {
            const fn new(model: &ModelValues, factors: BinningFactors) -> Self {
                Self {
                    $($base: factors.apply(model.$base.value, model.$l.value, model.$w.value, model.$area.value),)*
                }
            }

            pub(crate) const fn is_finite(&self) -> bool {
                $(self.$base.is_finite() &&)* true
            }

            pub(crate) fn get(&self, name: &str) -> Option<f64> {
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
pub struct Geometry {
    dl: f64,
    dw: f64,
    dlc: f64,
    dwc: f64,
    pub(crate) leff: f64,
    pub(crate) weff: f64,
    pub(crate) leff_cv: f64,
    pub(crate) weff_cv: f64,
}

impl Geometry {
    pub(crate) fn new(
        values: &ModelValues,
        length: f64,
        width: f64,
        revision: SizeRevision,
    ) -> Result<Self> {
        // Size-dependent geometry (b3v1temp.c / b3temp.c).
        let t0 = length.powf(values.lln.value);
        let t1 = width.powf(values.lwn.value);
        let t2 = length.powf(values.wln.value);
        let t3 = width.powf(values.wwn.value);
        let terms = |a: f64, b: f64, c: f64, t_left: f64, t_right: f64| {
            [a / t_left, b / t_right, c / (t_left * t_right)]
        };
        let add_terms = |offset: f64, [a, b, c]: [f64; 3]| match revision {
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
        let leff = 2.0f64.mul_add(-dl, drawn_l);
        let weff = 2.0f64.mul_add(-dw, drawn_w);
        let leff_cv = 2.0f64.mul_add(-dlc, drawn_l);
        let weff_cv = 2.0f64.mul_add(-dwc, drawn_w);
        for (name, value, message) in [
            ("Leff", leff, "Effective channel length <= 0"),
            ("Weff", weff, "Effective channel width <= 0"),
            ("LeffCV", leff_cv, "Effective channel length for C-V <= 0"),
            ("WeffCV", weff_cv, "Effective channel width for C-V <= 0"),
        ] {
            if !(value.is_finite() && value > 0.0) {
                return Err(Error::Domain(format!(
                    "BSIM3: {message} ({name} = {})",
                    c_g(value)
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

    const fn binning_factors(self, bin_unit: i32) -> BinningFactors {
        BinningFactors::new(self.leff, self.weff, bin_unit)
    }
}

/// Additional quantities calculated by the temperature pass before checks.
#[derive(Debug, Clone, PartialEq)]
pub struct ThermalParameters {
    pub(crate) abulkcvfactor: f64,
    pub(crate) u0temp: f64,
    pub(crate) vsattemp: f64,
    pub(crate) rds0: f64,
}

/// Model-bound threshold, charge and depletion values derived only after
/// geometry and temperature-dependent parameter checks have succeeded.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct DerivedParameters {
    pub(super) npeak: f64,
    pub(super) phi: f64,
    pub(super) sqrtphi: f64,
    pub(super) phis3: f64,
    pub(super) xdep0: f64,
    pub(super) sqrtxdep0: f64,
    pub(super) litl: f64,
    pub(super) vbi: f64,
    pub(super) cdep0: f64,
    pub(super) ldeb: f64,
    pub(super) vbsc: f64,
    pub(super) k1ox: f64,
    pub(super) k2ox: f64,
    pub(super) theta0vb0: f64,
    pub(super) thetarout: f64,
    pub(super) vfbzb: f64,
    pub(super) cgbo: f64,
}

/// Binning and temperature scaling produce exactly these quantities before
/// the model-check pass is allowed to change any of them.
#[derive(Debug, Clone, PartialEq)]
pub struct AdjustedSize {
    pub(crate) geometry: Geometry,
    pub(crate) binned: BinnedParameters,
    pub(crate) thermal: ThermalParameters,
    ratio: f64,
}

impl AdjustedSize {
    pub(crate) fn new(
        values: &ModelValues,
        temp: f64,
        tnom: f64,
        geometry: Geometry,
        revision: SizeRevision,
    ) -> Self {
        let factors = geometry.binning_factors(values.binunit.value);
        let mut binned = BinnedParameters::new(values, factors);
        let charge_length = match revision {
            SizeRevision::V31 => geometry.leff,
            SizeRevision::V33 => geometry.leff_cv,
        };
        let abulkcvfactor = 1.0 + (binned.clc / charge_length).powf(binned.cle);
        let ratio = temp / tnom;
        let t0 = ratio - 1.0;
        // v3.1 uses binned temperature coefficients; v3.3 uses the
        // unbinned model coefficients in the corresponding stage.
        let (ua1, ub1, uc1) = match revision {
            SizeRevision::V31 => (binned.ua1, binned.ub1, binned.uc1),
            SizeRevision::V33 => (values.ua1.value, values.ub1.value, values.uc1.value),
        };
        binned.ua = ua1.mul_add(t0, binned.ua);
        binned.ub = ub1.mul_add(t0, binned.ub);
        binned.uc = uc1.mul_add(t0, binned.uc);
        if binned.u0 > 1.0 {
            binned.u0 /= 1.0e4;
        }
        let u0temp = binned.u0 * ratio.powf(binned.ute);
        let vsattemp = binned.at.mul_add(-t0, binned.vsat);
        let rds0 =
            binned.prt.mul_add(t0, binned.rdsw) / (geometry.weff * METER2MICRON).powf(binned.wr);
        Self {
            geometry,
            binned,
            ratio,
            thermal: ThermalParameters {
                abulkcvfactor,
                u0temp,
                vsattemp,
                rds0,
            },
        }
    }
}

/// Defaulted, typed instance input, before geometry can be computed.
struct InstanceInputs {
    length: f64,
    width: f64,
    drain_area: f64,
    source_area: f64,
    drain_perimeter: f64,
    source_perimeter: f64,
    drain_squares: f64,
    source_squares: f64,
    delvto: f64,
    mulu0: f64,
    ic_vbs: f64,
    ic_vds: f64,
    ic_vgs: f64,
    multiplier: f64,
    geo: i32,
    nqs_mod: i32,
    acnqs_mod: i32,
}

impl InstanceInputs {
    fn new(
        instance: &BoundParameters,
        model: &ModelDefaults,

        warnings: &mut Vec<Diagnostic>,
        effective_length: Option<f64>,
    ) -> Result<Self> {
        // `b3set.c` instance defaults, in C order.
        let given = |name: &str| instance_value(instance, name).is_some();
        let real = |name: &str| instance_real(instance, name);
        let length = if let Some(length) = effective_length {
            length
        } else if given("l") {
            real("l")?
        } else {
            5e-6
        };
        let width = if given("w") { real("w")? } else { 5.0e-6 };
        let drain_area = if given("ad") { real("ad")? } else { 0.0 };
        let source_area = if given("as") { real("as")? } else { 0.0 };
        let drain_perimeter = if given("pd") { real("pd")? } else { 0.0 };
        let source_perimeter = if given("ps") { real("ps")? } else { 0.0 };
        let default_squares = if model.values.acm.value == 0 { 1. } else { 0. };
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
            0.0
        };
        let mulu0 = if given("mulu0") { real("mulu0")? } else { 1.0 };
        let [ic_vds, ic_vgs, ic_vbs] = if matches!(model.revision(), Bsim3Revision::V32(_)) {
            let mut initial = [0.; 3];
            if let Some(value) = instance_value(instance, "ic") {
                let ParameterValue::RealVector(values) = value else {
                    return Err(ModelError::WrongModelScope.into());
                };
                if !(1..=3).contains(&values.len()) {
                    return Err(ModelError::InvalidInitialConditions(values.len()).into());
                }
                for (slot, value) in initial.iter_mut().zip(values) {
                    *slot = *value;
                }
            }
            initial
        } else {
            [
                if given("icvds") { real("icvds")? } else { 0. },
                if given("icvgs") { real("icvgs")? } else { 0. },
                if given("icvbs") { real("icvbs")? } else { 0. },
            ]
        };
        let multiplier = if given("m") { real("m")? } else { 1.0 };
        if !(multiplier.is_finite() && multiplier > 0.0) {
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
}

/// Revision and occurrence data needed by the common parameter checks.
#[derive(Clone, Copy)]
pub struct CheckContext {
    pub(crate) version_warning: bool,
    pub(crate) revision: SizeRevision,
    pub(crate) native_junctions: bool,
    pub(crate) perimeters: [f64; 2],
}

/// Only this stage may enter threshold derivation.
pub struct CheckedSize(pub(crate) AdjustedSize);

impl AdjustedSize {
    fn check(
        self,
        model: &ModelDefaults,
        checks: &mut ModelChecks,
        inputs: &InstanceInputs,
        native_junctions: bool,
        warnings: &mut Vec<Diagnostic>,
    ) -> Result<CheckedSize> {
        self.check_common(
            &model.values,
            checks,
            CheckContext {
                version_warning: model.revision() == Bsim3Revision::V33
                    && !model.version.starts_with("3.3"),
                revision: SizeRevision::V33,
                native_junctions,
                perimeters: [inputs.drain_perimeter, inputs.source_perimeter],
            },
            warnings,
        )
    }

    pub(crate) fn check_common(
        mut self,
        values: &ModelValues,
        checks: &mut ModelChecks,
        context: CheckContext,
        warnings: &mut Vec<Diagnostic>,
    ) -> Result<CheckedSize> {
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
            if context.version_warning {
                diagnostics.push(Diagnostic::warning(
                    "Warning: This model is BSIM3v3.3.0; you specified a wrong version number.",
                    reference,
                ));
            }
            if binned.nlx < -leff {
                fail(
                    &mut diagnostics,
                    format!("Fatal: Nlx = {} is less than -Leff.", c_g(binned.nlx)),
                    &mut fatal,
                );
            }
            if values.tox.value <= 0.0 {
                fail(
                    &mut diagnostics,
                    format!("Fatal: Tox = {} is not positive.", c_g(values.tox.value)),
                    &mut fatal,
                );
            }
            if !early && values.toxm.value <= 0.0 {
                fail(
                    &mut diagnostics,
                    format!("Fatal: Toxm = {} is not positive.", c_g(values.toxm.value)),
                    &mut fatal,
                );
            }
            if !early && values.lintnoi.value > leff / 2.0 {
                fail(
                    &mut diagnostics,
                    format!(
                        "Fatal: Lintnoi = {} is too large - Leff for noise is negative.",
                        c_g(values.lintnoi.value)
                    ),
                    &mut fatal,
                );
            }
            if binned.nch <= 0.0 {
                fail(
                    &mut diagnostics,
                    format!("Fatal: Nch = {} is not positive.", c_g(binned.nch)),
                    &mut fatal,
                );
            }
            if binned.nsub <= 0.0 {
                fail(
                    &mut diagnostics,
                    format!("Fatal: Nsub = {} is not positive.", c_g(binned.nsub)),
                    &mut fatal,
                );
            }
            if binned.ngate < 0.0 {
                fail(
                    &mut diagnostics,
                    format!("Fatal: Ngate = {} is not positive.", c_g(binned.ngate)),
                    &mut fatal,
                );
            }
            if binned.ngate > 1.0e25 {
                fail(
                    &mut diagnostics,
                    format!("Fatal: Ngate = {} is too high.", c_g(binned.ngate)),
                    &mut fatal,
                );
            }
            if binned.xj <= 0.0 {
                fail(
                    &mut diagnostics,
                    format!("Fatal: Xj = {} is not positive.", c_g(binned.xj)),
                    &mut fatal,
                );
            }
            if binned.dvt1 < 0.0 {
                fail(
                    &mut diagnostics,
                    format!("Fatal: Dvt1 = {} is negative.", c_g(binned.dvt1)),
                    &mut fatal,
                );
            }
            if binned.dvt1w < 0.0 {
                fail(
                    &mut diagnostics,
                    format!("Fatal: Dvt1w = {} is negative.", c_g(binned.dvt1w)),
                    &mut fatal,
                );
            }
            if binned.w0 == -weff {
                fail(
                    &mut diagnostics,
                    "Fatal: (W0 + Weff) = 0 causing divided-by-zero.".into(),
                    &mut fatal,
                );
            }
            if binned.dsub < 0.0 {
                fail(
                    &mut diagnostics,
                    format!("Fatal: Dsub = {} is negative.", c_g(binned.dsub)),
                    &mut fatal,
                );
            }
            if binned.b1 == -weff {
                fail(
                    &mut diagnostics,
                    "Fatal: (B1 + Weff) = 0 causing divided-by-zero.".into(),
                    &mut fatal,
                );
            }
            if thermal.u0temp <= 0.0 {
                fail(
                    &mut diagnostics,
                    format!(
                        "Fatal: u0 at current temperature = {} is not positive.",
                        c_g(thermal.u0temp)
                    ),
                    &mut fatal,
                );
            }
            if binned.delta < 0.0 {
                fail(
                    &mut diagnostics,
                    format!("Fatal: Delta = {} is less than zero.", c_g(binned.delta)),
                    &mut fatal,
                );
            }
            if thermal.vsattemp <= 0.0 {
                fail(
                    &mut diagnostics,
                    format!(
                        "Fatal: Vsat at current temperature = {} is not positive.",
                        c_g(thermal.vsattemp)
                    ),
                    &mut fatal,
                );
            }
            if binned.pclm <= 0.0 {
                fail(
                    &mut diagnostics,
                    format!("Fatal: Pclm = {} is not positive.", c_g(binned.pclm)),
                    &mut fatal,
                );
            }
            if binned.drout < 0.0 {
                fail(
                    &mut diagnostics,
                    format!("Fatal: Drout = {} is negative.", c_g(binned.drout)),
                    &mut fatal,
                );
            }
            if !early && binned.pscbe2 <= 0.0 {
                diagnostics.push(Diagnostic::warning(
                    format!("Warning: Pscbe2 = {} is not positive.", c_g(binned.pscbe2)),
                    reference,
                ));
            }
            if native_junctions
                && values.acm.value == 0
                && (values.cjsw.value > 0.0 || values.cjswg.value > 0.0)
            {
                if drain_perimeter < weff {
                    diagnostics.push(Diagnostic::warning(
                        format!("Warning: Pd = {} is less than W.", c_g(drain_perimeter)),
                        reference,
                    ));
                }
                if source_perimeter < weff {
                    diagnostics.push(Diagnostic::warning(
                        format!("Warning: Ps = {} is less than W.", c_g(source_perimeter)),
                        reference,
                    ));
                }
            }
            if !early && binned.noff < 0.1 {
                diagnostics.push(Diagnostic::warning(
                    format!("Warning: Noff = {} is too small.", c_g(binned.noff)),
                    reference,
                ));
            }
            if !early && binned.noff > 4.0 {
                diagnostics.push(Diagnostic::warning(
                    format!("Warning: Noff = {} is too large.", c_g(binned.noff)),
                    reference,
                ));
            }
            if !early && binned.voffcv < -0.5 {
                diagnostics.push(Diagnostic::warning(
                    format!("Warning: Voffcv = {} is too small.", c_g(binned.voffcv)),
                    reference,
                ));
            }
            if !early && binned.voffcv > 0.5 {
                diagnostics.push(Diagnostic::warning(
                    format!("Warning: Voffcv = {} is too large.", c_g(binned.voffcv)),
                    reference,
                ));
            }
            if !early && native_junctions && values.ijth.value < 0.0 {
                fail(
                    &mut diagnostics,
                    format!(
                        "Fatal: Ijth = {} cannot be negative.",
                        c_g(values.ijth.value)
                    ),
                    &mut fatal,
                );
            }
            if binned.clc < 0.0 {
                fail(
                    &mut diagnostics,
                    format!("Fatal: Clc = {} is negative.", c_g(binned.clc)),
                    &mut fatal,
                );
            }
            if !early && binned.moin < 5.0 {
                diagnostics.push(Diagnostic::warning(
                    format!("Warning: Moin = {} is too small.", c_g(binned.moin)),
                    reference,
                ));
            }
            if !early && binned.moin > 25.0 {
                diagnostics.push(Diagnostic::warning(
                    format!("Warning: Moin = {} is too large.", c_g(binned.moin)),
                    reference,
                ));
            }
            if !early && values.capmod.value == 3 {
                if binned.acde < 0.4 {
                    diagnostics.push(Diagnostic::warning(
                        format!("Warning:  Acde = {} is too small.", c_g(binned.acde)),
                        reference,
                    ));
                }
                if binned.acde > 1.6 {
                    diagnostics.push(Diagnostic::warning(
                        format!("Warning:  Acde = {} is too large.", c_g(binned.acde)),
                        reference,
                    ));
                }
            }
            if values.paramchk.value == 1 {
                if leff <= 5.0e-8 {
                    diagnostics.push(Diagnostic::warning(
                        format!("Warning: Leff = {} may be too small.", c_g(leff)),
                        reference,
                    ));
                }
                if leff_cv <= 5.0e-8 {
                    diagnostics.push(Diagnostic::warning(
                        format!("Warning: Leff for CV = {} may be too small.", c_g(leff_cv)),
                        reference,
                    ));
                }
                if weff <= 1.0e-7 {
                    diagnostics.push(Diagnostic::warning(
                        format!("Warning: Weff = {} may be too small.", c_g(weff)),
                        reference,
                    ));
                }
                if weff_cv <= 1.0e-7 {
                    diagnostics.push(Diagnostic::warning(
                        format!("Warning: Weff for CV = {} may be too small.", c_g(weff_cv)),
                        reference,
                    ));
                }
                if binned.nlx < 0.0 {
                    diagnostics.push(Diagnostic::warning(
                        format!("Warning: Nlx = {} is negative.", c_g(binned.nlx)),
                        reference,
                    ));
                }
                if values.tox.value < 1.0e-9 {
                    diagnostics.push(Diagnostic::warning(
                        format!("Warning: Tox = {} is less than 10A.", c_g(values.tox.value)),
                        reference,
                    ));
                }
                let npeak = binned.nch;
                if npeak <= 1.0e15 {
                    diagnostics.push(Diagnostic::warning(
                        format!("Warning: Nch = {} may be too small.", c_g(npeak)),
                        reference,
                    ));
                } else if npeak >= 1.0e21 {
                    diagnostics.push(Diagnostic::warning(
                        format!("Warning: Nch = {} may be too large.", c_g(npeak)),
                        reference,
                    ));
                }
                let nsub = binned.nsub;
                if nsub <= 1.0e14 {
                    diagnostics.push(Diagnostic::warning(
                        format!("Warning: Nsub = {} may be too small.", c_g(nsub)),
                        reference,
                    ));
                } else if nsub >= 1.0e21 {
                    diagnostics.push(Diagnostic::warning(
                        format!("Warning: Nsub = {} may be too large.", c_g(nsub)),
                        reference,
                    ));
                }
                let ngate = binned.ngate;
                if ngate > 0.0 && ngate <= 1.0e18 {
                    diagnostics.push(Diagnostic::warning(
                        format!("Warning: Ngate = {} is less than 1.E18cm^-3.", c_g(ngate)),
                        reference,
                    ));
                }
                if binned.dvt0 < 0.0 {
                    diagnostics.push(Diagnostic::warning(
                        format!("Warning: Dvt0 = {} is negative.", c_g(binned.dvt0)),
                        reference,
                    ));
                }
                if (1.0e-6 / (binned.w0 + weff)).abs() > 10.0 {
                    diagnostics.push(Diagnostic::warning(
                        "Warning: (W0 + Weff) may be too small.",
                        reference,
                    ));
                }
                if binned.nfactor < 0.0 {
                    diagnostics.push(Diagnostic::warning(
                        format!("Warning: Nfactor = {} is negative.", c_g(binned.nfactor)),
                        reference,
                    ));
                }
                if binned.cdsc < 0.0 {
                    diagnostics.push(Diagnostic::warning(
                        format!("Warning: Cdsc = {} is negative.", c_g(binned.cdsc)),
                        reference,
                    ));
                }
                if binned.cdscd < 0.0 {
                    diagnostics.push(Diagnostic::warning(
                        format!("Warning: Cdscd = {} is negative.", c_g(binned.cdscd)),
                        reference,
                    ));
                }
                if binned.eta0 < 0.0 {
                    diagnostics.push(Diagnostic::warning(
                        format!("Warning: Eta0 = {} is negative.", c_g(binned.eta0)),
                        reference,
                    ));
                }
                if (1.0e-6 / (binned.b1 + weff)).abs() > 10.0 {
                    diagnostics.push(Diagnostic::warning(
                        "Warning: (B1 + Weff) may be too small.",
                        reference,
                    ));
                }
                let a2 = binned.a2;
                if a2 < 0.01 {
                    diagnostics.push(Diagnostic::warning(
                        format!("Warning: A2 = {} is too small. Set to 0.01.", c_g(a2)),
                        reference,
                    ));
                    binned.a2 = 0.01;
                } else if a2 > 1.0 {
                    diagnostics.push(Diagnostic::warning(
                        format!(
                            "Warning: A2 = {} is larger than 1. A2 is set to 1 and A1 is set to 0.",
                            c_g(a2)
                        ),
                        reference,
                    ));
                    binned.a2 = 1.0;
                    binned.a1 = 0.0;
                }
                let rdsw = binned.rdsw;
                if rdsw < 0.0 {
                    diagnostics.push(Diagnostic::warning(
                        format!("Warning: Rdsw = {} is negative. Set to zero.", c_g(rdsw)),
                        reference,
                    ));
                    binned.rdsw = 0.0;
                    thermal.rds0 = 0.0;
                } else if thermal.rds0 > 0.0 && thermal.rds0 < 0.001 {
                    diagnostics.push(Diagnostic::warning(format!("Warning: Rds at current temperature = {} is less than 0.001 ohm. Set to zero.", c_g(thermal.rds0)), reference));
                    thermal.rds0 = 0.0;
                }
                if thermal.vsattemp < 1.0e3 {
                    diagnostics.push(Diagnostic::warning(
                        format!(
                            "Warning: Vsat at current temperature = {} may be too small.",
                            c_g(thermal.vsattemp)
                        ),
                        reference,
                    ));
                }
                if binned.pdiblc1 < 0.0 {
                    diagnostics.push(Diagnostic::warning(
                        format!("Warning: Pdibl1 = {} is negative.", c_g(binned.pdiblc1)),
                        reference,
                    ));
                }
                if binned.pdiblc2 < 0.0 {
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
            let reset = |value: &mut f64, name: &str, diagnostics: &mut Vec<Diagnostic>| {
                if *value < 0.0 {
                    diagnostics.push(Diagnostic::warning(
                        format!(
                            "Warning: {name} = {} is negative. Set to zero.",
                            c_g(*value)
                        ),
                        reference,
                    ));
                    *value = 0.0;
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
struct DerivedSize {
    geometry: Geometry,
    binned: BinnedParameters,
    thermal: ThermalParameters,
    derived: DerivedParameters,
    cgdo: f64,
    cgso: f64,
    sqrt_length_factor: f64,
}

impl CheckedSize {
    fn derive(
        self,
        model: &ModelDefaults,
        temperature: &TemperatureModel,
        checks: &ModelChecks,
        warnings: &mut Vec<Diagnostic>,
    ) -> Result<DerivedSize> {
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
        let ldeb = (eps_si * vtm0 / (charge_q * npeak * 1.0e6)).sqrt() / 3.0;
        let acde = binned.acde * (npeak / 2.0e16).powf(-0.25);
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
        let t0 = -0.5 * binned.dvt1w * weff * leff / tmp2;
        let t2 = if t0 > -EXP_THRESHOLD {
            let e = t0.exp();
            e * 2.0f64.mul_add(e, 1.0)
        } else {
            MIN_EXP * 2.0f64.mul_add(MIN_EXP, 1.0)
        };
        let t0 = binned.dvt0w * t2;
        let t2w = t0 * tmp1;
        let t0 = -0.5 * binned.dvt1 * leff / tmp2;
        let t3 = if t0 > -EXP_THRESHOLD {
            let e = t0.exp();
            e * 2.0f64.mul_add(e, 1.0)
        } else {
            MIN_EXP * 2.0f64.mul_add(MIN_EXP, 1.0)
        };
        let t3 = binned.dvt0 * t3 * tmp1;
        let t4 = model.values.tox.value * phi / (weff + binned.w0);
        let nlx = binned.nlx;
        let length_ratio = nlx / leff;
        let root_offset = length_ratio / ((1.0 + length_ratio).sqrt() + 1.0);
        let t5 = f64::mul_add(
            binned.kt1 + binned.kt1l / leff,
            ratio - 1.0,
            k1ox * root_offset * sqrt_phi,
        );
        let tmp3 = f64::mul_add(
            binned.k3,
            t4,
            f64::mul_add(polarity, binned.vth0, -t2w) - t3,
        ) + t5;
        let vfbzb = f64::mul_add(k1, -sqrt_phi, tmp3 - phi);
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

/// Common electrostatic setup, excluding later-only centroid corrections.
#[derive(Clone, Debug, PartialEq)]
pub struct Electrostatics {
    pub(crate) npeak: f64,
    pub(crate) phi: f64,
    pub(crate) sqrt_phi: f64,
    pub(crate) phis3: f64,
    pub(crate) xdep0: f64,
    pub(crate) sqrtxdep0: f64,
    pub(crate) litl: f64,
    pub(crate) vbi: f64,
    pub(crate) cdep0: f64,
    pub(crate) vbsc: f64,
    pub(crate) theta0vb0: f64,
    pub(crate) thetarout: f64,
}

#[derive(Clone, Copy)]
pub struct ElectrostaticModel<'a> {
    pub(crate) values: &'a ModelValues,
    pub(crate) polarity: f64,
    pub(crate) cox: f64,
    pub(crate) revision: SizeRevision,
}

pub fn derive_electrostatics(
    model: ElectrostaticModel<'_>,
    binned: &mut BinnedParameters,
    geometry: Geometry,
    temperature: &TemperatureModel,
    warnings: &mut Vec<Diagnostic>,
) -> Electrostatics {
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
        3.021e22 * t0 * t0
    } else {
        binned.nch
    };
    let phi = 2.0 * vtm0 * (npeak / ni).ln();
    let sqrt_phi = phi.sqrt();
    let phis3 = sqrt_phi * phi;
    let eps_si = 1.035_94e-10;
    let charge_q = 1.602_19e-19;
    let xdep0 = (2.0 * eps_si / (charge_q * npeak * 1.0e6)).sqrt() * sqrt_phi;
    let sqrtxdep0 = xdep0.sqrt();
    let litl = (3.0 * binned.xj * values.tox.value).sqrt();
    let vbi = vtm0 * (1.0e20 * npeak / (ni * ni)).ln();
    let cdep0 = (charge_q * eps_si * npeak * 1.0e6 / 2.0 / phi).sqrt();
    // K1/K2: explicit pair, or derived from doping and flat-band data.
    let warn = |message: String, warnings: &mut Vec<Diagnostic>| {
        warnings.push(Diagnostic::warning(message, reference));
    };
    if values.k1.given || values.k2.given {
        if !values.k1.given {
            warn("Warning: k1 should be specified with k2.".into(), warnings);
            binned.k1 = 0.53;
        }
        if !values.k2.given {
            warn("Warning: k2 should be specified with k1.".into(), warnings);
            binned.k2 = -0.0186;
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
            let vbx = f64::mul_add(7.7348e-4 * npeak, -binned.xt.powi(2), phi);
            binned.vbx = vbx;
        }
        if binned.vbx > 0.0 {
            let value = -binned.vbx;
            binned.vbx = value;
        }
        if binned.vbm > 0.0 {
            let value = -binned.vbm;
            binned.vbm = value;
        }
        if !values.gamma1.given {
            binned.gamma1 = 5.753e-12 * npeak.sqrt() / cox;
        }
        if !values.gamma2.given {
            binned.gamma2 = 5.753e-12 * binned.nsub.sqrt() / cox;
        }
        let gamma1 = binned.gamma1;
        let gamma2 = binned.gamma2;
        let vbx = binned.vbx;
        let vbm = binned.vbm;
        let t0 = gamma1 - gamma2;
        let t1 = (phi - vbx).sqrt() - sqrt_phi;
        let t2 = (phi * (phi - vbm)).sqrt() - phi;
        let k2 = t0 * t1 / 2.0f64.mul_add(t2, vbm);
        let k1 = (2.0 * k2).mul_add(-(phi - vbm).sqrt(), gamma2);
        binned.k2 = k2;
        binned.k1 = k1;
    }

    let k1 = binned.k1;
    let k2 = binned.k2;
    let vbm = binned.vbm;
    let vbsc = if k2 < 0.0 {
        let t0 = 0.5 * k1 / k2;
        // `b3temp.c` clamps to [-30, -3]; endpoint values are unchanged.
        (0.9 * f64::mul_add(t0, -t0, phi)).clamp(-30.0, -3.0)
    } else {
        -30.0
    };
    let vbsc = if vbsc > vbm { vbm } else { vbsc };

    if !values.vfb.given {
        let vfb = if values.vth0.given {
            f64::mul_add(k1, -sqrt_phi, f64::mul_add(polarity, binned.vth0, -phi))
        } else {
            -1.0
        };
        binned.vfb = vfb;
    }
    if !values.vth0.given {
        let vfb = binned.vfb;
        binned.vth0 = polarity * f64::mul_add(k1, sqrt_phi, vfb + phi);
    }
    let dsub = binned.dsub;
    let t1 = (eps_si / 3.453_133e-11 * values.tox.value * xdep0).sqrt();
    let t0 = (-0.5 * dsub * leff / t1).exp();
    let theta0vb0 = (2.0 * t0).mul_add(t0, t0);
    let t0 = (-0.5 * binned.drout * leff / t1).exp();
    let t2 = (2.0 * t0).mul_add(t0, t0);
    let thetarout = f64::mul_add(binned.pdiblc1, t2, binned.pdiblc2);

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
pub struct ModelChecks {
    pub(crate) cgdo: f64,
    pub(crate) cgso: f64,
    pub(crate) cgbo: f64,
    calcacm: i32,
}

impl ModelChecks {
    const fn new(defaults: &ModelDefaults) -> Self {
        Self::from_values(&defaults.values)
    }

    pub(crate) const fn from_values(values: &ModelValues) -> Self {
        Self {
            cgdo: values.cgdo.value,
            cgso: values.cgso.value,
            cgbo: values.cgbo.value,
            calcacm: values.calcacm.value,
        }
    }

    fn prepare(&mut self, model: &ModelDefaults, warnings: &mut Vec<Diagnostic>) -> Result<()> {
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

fn native_junction(
    model: &ModelDefaults,
    temperature: &TemperatureModel,
    effective_width_m: f64,
    area: f64,
    perimeter: f64,
    squares: f64,
) -> Result<PreparedMosJunction> {
    let geometry = MosDiffusionGeometry {
        bottom: MosBottomMeasure::AreaM2(area),
        perimeter_m: perimeter,
    };
    let saturation = MosJunctionSaturation {
        bottom: MosBottomDensity::PerSquareMetre(temperature.jct_temp_sat_cur_density),
        sidewall_a_per_m: temperature.jct_sidewall_temp_sat_cur_density,
        fallback: MosSaturationFallback::ZeroGeometry(1e-14),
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
        fallback_f: 0.,
    }
    .prepare(geometry, MosSidewallRule::SplitPerimeter, effective_width_m)?;
    let conduction = Bsim3BerkeleyJunction::new(
        saturation,
        temperature.vtm * model.values.nj.value,
        model.values.ijth.value,
        saturation,
    )?;
    Ok(PreparedMosJunction::BerkeleyBsim3(
        PreparedBsim3Junction::from_coefficients(
            conduction,
            depletion,
            (model.values.rsh.value * squares).max(0.),
        )?,
    ))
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
        )?;
        let geometry = Geometry::new(
            &model.values,
            inputs.length,
            inputs.width,
            SizeRevision::V33,
        )?;
        let mut adjusted = AdjustedSize::new(
            &model.values,
            temperature.temp,
            temperature.tnom,
            geometry,
            SizeRevision::V33,
        );
        adjusted.binned.ua *= modifiers.ua_multiplier;
        adjusted.binned.ub *= modifiers.ub_multiplier;
        let checked = adjusted.check(model, checks, &inputs, prepare.is_none(), &mut warnings)?;
        let DerivedSize {
            geometry,
            binned,
            thermal,
            derived,
            cgdo,
            cgso,
            sqrt_length_factor,
        } = checked.derive(model, temperature, checks, &mut warnings)?;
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
        let v32_junctions = v32
            .map(|context| {
                context.junctions(model, temperature, instance, &inputs, weff, checks.calcacm)
            })
            .transpose()?;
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
        let polarity = f64::from(model.polarity);

        // Instance-level adjustments: DELVTO and MULU0.
        let vth0 = binned.vth0 + delvto;
        let vfb = f64::mul_add(polarity, delvto, binned.vfb);
        let vfbzb = f64::mul_add(polarity, delvto, derived.vfbzb);
        let u0temp_instance = thermal.u0temp * mulu0;
        // C recomputes `tconst` here with `T0 = sqrt(1 + nlx/leff)` from above.
        let tconst_quirk = u0temp_instance * binned.elm
            / (model.oxide_capacitance * weff_cv * leff_cv * sqrt_length_factor);

        let junctions = if let Some(prepare) = prepare {
            prepare.prepare_junctions(
                instance,
                JunctionGeometry {
                    drawn_width_m: width,
                    effective_width_m: weff,
                    temperature_k: temperature.temp,
                },
            )?
        } else if let Some(junctions) = v32_junctions {
            junctions
        } else {
            [
                native_junction(
                    model,
                    temperature,
                    weff,
                    drain_area,
                    drain_perimeter,
                    drain_squares,
                )?,
                native_junction(
                    model,
                    temperature,
                    weff,
                    source_area,
                    source_perimeter,
                    source_squares,
                )?,
            ]
        };
        let [drain_conductance, source_conductance] = junctions.map(|junction| {
            let resistance = junction.resistance_ohm();
            if resistance > 0. {
                resistance.recip()
            } else {
                0.
            }
        });
        let setup = Self {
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
        };
        Ok(setup)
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
