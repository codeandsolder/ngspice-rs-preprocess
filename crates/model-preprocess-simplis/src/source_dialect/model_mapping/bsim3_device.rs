//! Exact source-card projection onto the common BSIM3 v3.3 physical artifact.
//!
//! The selected source revision, junction family and channel selectors are
//! resolved before compilation. Model expressions and instance expressions
//! have separate evaluators; numerical candidate slots contain physical
//! dimensions, never unresolved source units.

use std::{collections::BTreeSet, sync::Arc};

use anyhow::{Context, Result, bail, ensure};
use model_compact_intrinsic::{
    BoundParameters, ModelVariant, MosPolarity, ParameterScope, ParameterSpec, ParameterType,
    ParameterValue,
    bsim3v33::{
        ModelDefaults, ModelSetup, OccurrenceModifiers, bind_instance, size_dependent_names,
    },
};
use model_kernel_api::Artifact;
use model_kernel_bsim::bsim3v33::{Bsim3V33Kernel, ChargeRequirement, artifact_with_policy};
use model_normalize_ngspice::model_card::{
    ModelParameter, instance_vector_fields, parse_spice_constant,
};

use super::{
    HspiceBsim3Junctions, HspiceBsim3OccurrenceOptions, HspiceJunctionSourceOptions,
    ModelSelection, finite_coefficient,
};

const VARIANT: ModelVariant = ModelVariant::Bsim3V33;

/// Half-open bin axis, expressed in SI before lithography multipliers.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MosBinAxis {
    min: f64,
    max: f64,
    offset: f64,
}

impl MosBinAxis {
    /// Resolve bin coordinates as drawn dimension plus (mask bias - reference).
    ///
    /// # Errors
    /// Nonfinite or unordered geometry bounds.
    pub fn new(min: f64, max: f64, bias: f64, reference: f64) -> Result<Self> {
        let offset = bias - reference;
        ensure!(
            min.is_finite() && max.is_finite() && offset.is_finite() && min >= 0. && max > min,
            "invalid HSPICE MOS bin bounds"
        );
        Ok(Self { min, max, offset })
    }

    /// # Errors
    /// Nonfinite drawn or shifted geometry.
    pub fn contains(self, drawn: f64) -> Result<bool> {
        let coordinate = drawn + self.offset;
        ensure!(
            drawn.is_finite() && drawn > 0. && coordinate.is_finite(),
            "invalid HSPICE MOS bin geometry"
        );
        Ok(self.min <= coordinate && coordinate < self.max)
    }
}

/// Resolved source-card parameters and the ordered physical model context.
#[derive(Debug)]
pub struct HspiceBsim3Model {
    context: ModelSetup,
    junctions: HspiceBsim3Junctions,
    lithography: [f64; 2],
    bins: [MosBinAxis; 2],
}

/// Source occurrence inputs resolved independently of the model scope.
/// The defaults are already in SI; explicit dimensions use element SCALE.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HspiceBsim3CompileOptions {
    pub occurrence: HspiceBsim3OccurrenceOptions,
    pub default_length_m: f64,
    pub gmin: f64,
    pub fingerprint: [u8; 16],
}

/// Complete physical artifact for one source occurrence. The input block
/// also retains the engine-owned startup flags and initial voltage fields.
#[derive(Debug)]
pub struct HspiceBsim3Artifact {
    pub artifact: Arc<Artifact<Bsim3V33Kernel>>,
    pub instance: BoundParameters,
    pub drawn_geometry_m: [f64; 2],
}

fn scalar(fields: &[ModelParameter], names: &[&str], default: f64) -> Result<f64> {
    Ok(finite_coefficient(fields, names, parse_spice_constant)?.unwrap_or(default))
}

fn integer(value: f64, name: &str) -> Result<i32> {
    ensure!(
        value.fract() == 0. && value >= f64::from(i32::MIN) && value <= f64::from(i32::MAX),
        "invalid integer HSPICE BSIM3 parameter {name}: {value}"
    );
    #[expect(
        clippy::cast_possible_truncation,
        reason = "integer range and integrality checked above"
    )]
    let converted = value as i32;
    Ok(converted)
}

fn evaluated_fields(
    fields: &[ModelParameter],
    mut evaluate: impl FnMut(&str) -> Result<f64>,
) -> Result<Vec<ModelParameter>> {
    let mut resolved = Vec::with_capacity(fields.len());
    let mut seen = BTreeSet::new();
    for field in fields {
        let mut field = field.clone();
        field.name.make_ascii_lowercase();
        ensure!(
            seen.insert(field.name.clone()),
            "duplicate BSIM3 field {}",
            field.name
        );
        if !matches!(field.name.as_str(), "version" | "level") {
            if let Some(raw) = &field.expression {
                let value = evaluate(raw)
                    .with_context(|| format!("BSIM3 model coefficient {}", field.name))?;
                ensure!(
                    value.is_finite(),
                    "nonfinite BSIM3 coefficient {}",
                    field.name
                );
                field.expression = Some(format!("{value:e}"));
            }
        }
        resolved.push(field);
    }
    Ok(resolved)
}

fn channel_name(name: &str) -> &str {
    match name {
        "tref" => "tnom",
        "npeak" => "nch",
        "lnpeak" => "lnch",
        "wnpeak" => "wnch",
        "pnpeak" => "pnch",
        _ => name,
    }
}

// Junction coefficients are consumed by the separately qualified physical
// law, including its documented inactive branch fields. Do not copy those
// into the intrinsic channel's native temperature or defaulting pass.
fn junction_field(name: &str) -> bool {
    matches!(
        name,
        "acm"
            | "calcacm"
            | "hdif"
            | "ldif"
            | "ld"
            | "dlat"
            | "latd"
            | "rsh"
            | "rl"
            | "rd"
            | "rs"
            | "rdc"
            | "rsc"
            | "trd"
            | "trs"
            | "js"
            | "jsw"
            | "is"
            | "n"
            | "nj"
            | "xti"
            | "ijth"
            | "jth"
            | "cj"
            | "cdb"
            | "csb"
            | "cja"
            | "cjsw"
            | "cjp"
            | "cjgate"
            | "cjswg"
            | "cbd"
            | "cbs"
            | "pb"
            | "phib"
            | "pha"
            | "phs"
            | "phd"
            | "pbsw"
            | "pbswg"
            | "php"
            | "mj"
            | "exa"
            | "exj"
            | "exs"
            | "exd"
            | "mjsw"
            | "mjswg"
            | "exp"
            | "tcj"
            | "tpb"
            | "tcjsw"
            | "tpbsw"
            | "tcjswg"
            | "tpbswg"
            | "tlev"
            | "tlevc"
            | "eg"
            | "gap1"
            | "gap2"
            | "cta"
            | "pta"
            | "ctp"
            | "ptp"
            | "vnds"
            | "nds"
            | "tt"
    )
}

fn geometry_field(name: &str) -> bool {
    matches!(
        name,
        "scalm" | "lmlt" | "wmlt" | "lmin" | "lmax" | "wmin" | "wmax" | "xlref" | "xwref"
    )
}

fn inactive_source_flag(name: &str, value: f64) -> Result<bool> {
    match name {
        // CAPOP is obsolete for these levels; noise is explicitly
        // unavailable for the source-selected physical policy.
        "capop" | "nlev" | "apwarn" => Ok(true),
        // Non-default source-specific channel laws are not native BSIM3.
        "sfvtflag" | "vfbflag" | "vgslim" | "dtoxcv" => {
            ensure!(value == 0., "unsupported HSPICE BSIM3 {name}={value}");
            Ok(true)
        }
        // The reference-offset interpolation law requires its own
        // qualification; ordinary half-open multiple-cell bins work below.
        "binflag" => {
            ensure!(
                value <= 0.9,
                "unsupported HSPICE BSIM3 reference-offset interpolation"
            );
            Ok(true)
        }
        _ => Ok(false),
    }
}

/// Dimensional conversion of explicit channel coefficients only. Native
/// physical defaults already have SI units. BINUNIT=1 fixes L/W/P terms in
/// micron coordinates; other BINUNIT values use length-valued coordinates.
fn channel_scale_power(
    name: &str,
    fields: &[ModelParameter],
    binned_names: &[&str],
    binunit: f64,
) -> Result<f64> {
    let geometry_power = match name {
        "ll" | "llc" => Some((1., "lln", None)),
        "lw" | "lwc" => Some((1., "lwn", None)),
        "lwl" | "lwlc" => Some((1., "lln", Some("lwn"))),
        "wl" | "wlc" => Some((1., "wln", None)),
        "ww" | "wwc" => Some((1., "wwn", None)),
        "wwl" | "wwlc" => Some((1., "wln", Some("wwn"))),
        _ => None,
    };
    if let Some((base, first, second)) = geometry_power {
        return Ok(base
            + scalar(fields, &[first], 1.)?
            + second.map_or(Ok(0.), |name| scalar(fields, &[name], 1.))?);
    }
    let (base, order) = if let Some(rest) = name.get(1..)
        && binned_names.contains(&rest)
        && matches!(name.as_bytes()[0], b'l' | b'w' | b'p')
    {
        (rest, if name.starts_with('p') { 2. } else { 1. })
    } else {
        (name, 0.)
    };
    let physical = match base {
        "tox" | "toxm" | "xj" | "nlx" | "w0" | "b0" | "b1" | "dwg" | "dwb" | "lint" | "wint"
        | "dlc" | "dwc" | "xl" | "xw" | "clc" | "kt1l" | "alpha0" | "xt" | "lintnoi" | "ua"
        | "ua1" | "vsat" | "at" => 1.,
        "ub" | "ub1" => 2.,
        "cgso" | "cgdo" | "cgbo" | "cgsl" | "cgdl" | "cf" | "dvt0w" | "dvt1w" | "pscbe1" => -1.,
        "cdsc" | "cdscb" | "cdscd" | "cit" => -2.,
        _ => 0.,
    };
    Ok(physical
        + if binunit.to_bits() == 1.0f64.to_bits() {
            0.
        } else {
            order
        })
}

fn model_parameter(
    spec: &ParameterSpec,
    raw: &str,
    fields: &[ModelParameter],
    binned_names: &[&str],
    scale: f64,
    binunit: f64,
) -> Result<ParameterValue> {
    let value = parse_spice_constant(raw)?;
    Ok(match spec.kind {
        ParameterType::Real => {
            let power = channel_scale_power(spec.name, fields, binned_names, binunit)?;
            ParameterValue::Real(value * scale.powf(power))
        }
        ParameterType::Integer => ParameterValue::Integer(integer(value, spec.name)?),
        // Polarity is fixed by the selected model family.
        _ => bail!("unsupported BSIM3 model parameter {}", spec.name),
    })
}

fn channel_parameters(
    fields: &[ModelParameter],
    scale: f64,
    capmod: u8,
    xpart: u8,
) -> Result<BoundParameters> {
    let binunit = scalar(fields, &["binunit"], 1.)?;
    let binned_names = size_dependent_names();
    let mut values = Vec::new();
    let mut slots = BTreeSet::new();
    for field in fields {
        let name = field.name.as_str();
        if matches!(name, "level" | "version") || junction_field(name) || geometry_field(name) {
            continue;
        }
        let raw = field
            .expression
            .as_deref()
            .with_context(|| format!("BSIM3 field {name} requires a value"))?;
        if inactive_source_flag(name, parse_spice_constant(raw)?)? {
            continue;
        }
        let spec = VARIANT
            .parameter(ParameterScope::Model, channel_name(name))
            .with_context(|| format!("unqualified HSPICE BSIM3 model parameter {name}"))?;
        ensure!(
            slots.insert(spec.slot),
            "duplicate BSIM3 model alias {name}"
        );
        let value = model_parameter(spec, raw, fields, &binned_names, scale, binunit)?;
        match (&value, spec.name) {
            (ParameterValue::Integer(3), "capmod")
            | (ParameterValue::Integer(0), "nqsmod" | "acnqsmod") => (),
            (_, "capmod" | "nqsmod" | "acnqsmod") => {
                bail!("unqualified BSIM3 charge mode {name}={raw}")
            }
            (ParameterValue::Integer(1..=3), "mobmod") => (),
            (_, "mobmod") => bail!("unqualified BSIM3 mobility mode {raw}"),
            _ => (),
        }
        values.push((spec.name, value));
    }
    for (name, value) in [
        ("capmod", ParameterValue::Integer(i32::from(capmod))),
        ("xpart", ParameterValue::Real(f64::from(xpart))),
        ("version", ParameterValue::Text("3.3.0".into())),
    ] {
        let spec = VARIANT
            .parameter(ParameterScope::Model, name)
            .context("missing native model schema")?;
        if slots.insert(spec.slot) {
            ensure!(
                name != "capmod" || capmod == 3,
                "unqualified default BSIM3 charge mode {capmod}; specify CAPMOD=3"
            );
            values.push((name, value));
        }
    }
    Ok(BoundParameters::bind(
        VARIANT,
        ParameterScope::Model,
        values,
    )?)
}

fn bin_axis(fields: &[ModelParameter], scale: f64, names: [&str; 4]) -> Result<MosBinAxis> {
    let [min, max, bias, reference] = names;
    let bias = scalar(fields, &[bias], 0.)? * scale;
    let reference = finite_coefficient(fields, &[reference], parse_spice_constant)?
        .map_or(bias, |value| value * scale);
    // Default bounds are physical metres, not scaled raw inputs.
    let bound = |name, default| -> Result<f64> {
        Ok(finite_coefficient(fields, &[name], parse_spice_constant)?
            .map_or(default, |value| value * scale))
    };
    MosBinAxis::new(bound(min, 0.)?, bound(max, 1.)?, bias, reference)
}

impl ModelSelection {
    /// Bind one exact source model in its own lexical/candidate scope.
    ///
    /// # Errors
    /// Wrong revision, duplicate aliases, unsupported source laws,
    /// invalid scale or unrepresentable physical coefficients.
    pub fn bind_hspice_bsim3_model(
        &self,
        options: HspiceJunctionSourceOptions,
        evaluate_model: impl FnMut(&str) -> Result<f64>,
    ) -> Result<HspiceBsim3Model> {
        let defaults = self
            .hspice_bsim3_defaults()
            .context("not an HSPICE BSIM3 source model")?;
        ensure!(
            self.effective_version.as_deref() == Some("3.3"),
            "requires exact BSIM3 v3.3 source revision"
        );
        self.hspice_mos_junction()?
            .context("missing source junction selector")?;
        let mut resolved = self.clone();
        resolved.card.parameters = evaluated_fields(&self.card.parameters, evaluate_model)?;
        let fields = &resolved.card.parameters;
        let scale = scalar(fields, &["scalm"], options.model_scale)?;
        ensure!(scale.is_finite() && scale > 0., "invalid BSIM3 model scale");
        let lithography = [
            scalar(fields, &["lmlt"], 1.)?,
            scalar(fields, &["wmlt"], 1.)?,
        ];
        ensure!(
            lithography
                .iter()
                .all(|value| *value > 0. && value.is_finite()),
            "invalid BSIM3 lithography multiplier"
        );
        let polarity = match self.card.family.to_ascii_lowercase().as_str() {
            "nmos" => MosPolarity::Nmos,
            "pmos" => MosPolarity::Pmos,
            _ => bail!("BSIM3 source model must select NMOS or PMOS"),
        };
        let parameters = channel_parameters(fields, scale, defaults.capmod, defaults.xpart)?;
        let channel = ModelDefaults::prepare(&parameters, polarity, options.nominal_temperature_k)?;
        Ok(HspiceBsim3Model {
            context: ModelSetup::new(channel, options.nominal_temperature_k)?,
            junctions: resolved.bind_hspice_bsim3_junctions(options, parse_spice_constant)?,
            lithography,
            bins: [
                bin_axis(fields, scale, ["lmin", "lmax", "xl", "xlref"])?,
                bin_axis(fields, scale, ["wmin", "wmax", "xw", "xwref"])?,
            ],
        })
    }
}

struct InstanceProjection {
    parameters: BoundParameters,
    modifiers: OccurrenceModifiers,
    drawn: [f64; 2],
}

fn instance_parameter(
    spec: &ParameterSpec,
    expression: Option<&str>,
    scale: f64,
    mut evaluate: impl FnMut(&str) -> Result<f64>,
) -> Result<ParameterValue> {
    if spec.kind == ParameterType::Flag && expression.is_none() {
        return Ok(ParameterValue::Flag(true));
    }
    let raw =
        expression.with_context(|| format!("BSIM3 instance {} requires a value", spec.name))?;
    if spec.kind == ParameterType::RealVector {
        return Ok(ParameterValue::RealVector(
            instance_vector_fields(raw)?
                .into_iter()
                .map(evaluate)
                .collect::<Result<_>>()?,
        ));
    }
    let value = evaluate(raw)?;
    ensure!(
        value.is_finite(),
        "nonfinite BSIM3 occurrence coefficient {}",
        spec.name
    );
    Ok(match spec.kind {
        ParameterType::Real => ParameterValue::Real(match spec.name {
            "l" | "w" | "pd" | "ps" => value * scale,
            "ad" | "as" => value * scale * scale,
            _ => value,
        }),
        ParameterType::Integer => {
            let value = integer(value, spec.name)?;
            ensure!(
                !matches!(spec.name, "nqsmod" | "acnqsmod") || value == 0,
                "unqualified BSIM3 occurrence NQS mode"
            );
            ParameterValue::Integer(value)
        }
        ParameterType::Flag => match value {
            0. => ParameterValue::Flag(false),
            1. => ParameterValue::Flag(true),
            _ => bail!("invalid BSIM3 flag {}", spec.name),
        },
        _ => bail!("unsupported BSIM3 occurrence coefficient {}", spec.name),
    })
}

fn project_instance(
    fields: &[ModelParameter],
    options: HspiceBsim3CompileOptions,
    lithography: [f64; 2],
    mut evaluate: impl FnMut(&str) -> Result<f64>,
) -> Result<InstanceProjection> {
    let scale = options.occurrence.element_scale;
    ensure!(
        scale.is_finite() && scale > 0. && (scale * scale).is_finite() && scale * scale > 0.,
        "invalid BSIM3 element scale"
    );
    let mut seen = BTreeSet::new();
    let mut values = Vec::new();
    let mut drawn = [options.default_length_m, options.occurrence.default_width_m];
    let mut modifiers = OccurrenceModifiers::IDENTITY;
    for field in fields {
        let name = field.name.to_ascii_lowercase();
        let name = if name == "delvt0" {
            "delvto"
        } else {
            name.as_str()
        };
        ensure!(
            seen.insert(name.to_owned()),
            "duplicate BSIM3 occurrence parameter {name}"
        );
        let modifier = match name {
            "dtemp" => Some(&mut modifiers.temperature_offset_k),
            "mulua" => Some(&mut modifiers.ua_multiplier),
            "mulub" => Some(&mut modifiers.ub_multiplier),
            _ => None,
        };
        if let Some(modifier) = modifier {
            *modifier = evaluate(
                field
                    .expression
                    .as_deref()
                    .context("missing BSIM3 occurrence modifier value")?,
            )?;
            ensure!(
                modifier.is_finite(),
                "nonfinite BSIM3 occurrence modifier {name}"
            );
            continue;
        }
        let spec = VARIANT
            .parameter(ParameterScope::Instance, name)
            .with_context(|| format!("unqualified HSPICE BSIM3 occurrence parameter {name}"))?;
        let value = instance_parameter(spec, field.expression.as_deref(), scale, &mut evaluate)?;
        match (spec.name, value) {
            ("l", ParameterValue::Real(length)) => drawn[0] = length,
            ("w", ParameterValue::Real(width)) => drawn[1] = width,
            (_, value) => values.push((spec.name, value)),
        }
    }
    ensure!(
        drawn.iter().all(|value| value.is_finite() && *value > 0.),
        "invalid BSIM3 drawn geometry"
    );
    values.extend([
        ("l", ParameterValue::Real(drawn[0] * lithography[0])),
        ("w", ParameterValue::Real(drawn[1] * lithography[1])),
    ]);
    Ok(InstanceProjection {
        parameters: bind_instance(values)?,
        modifiers,
        drawn,
    })
}

impl HspiceBsim3Model {
    /// Model-only physical defaults, after source default and unit projection.
    #[must_use]
    pub fn defaults(&self) -> &ModelDefaults {
        self.context.defaults()
    }

    /// Check a non-exact model-bin candidate using *drawn* SI dimensions.
    /// Exact model-name references bypass cell matching at the caller.
    ///
    /// # Errors
    /// Invalid drawn geometry.
    pub fn matches_bin(&self, drawn_geometry_m: [f64; 2]) -> Result<bool> {
        Ok(self.bins[0].contains(drawn_geometry_m[0])?
            && self.bins[1].contains(drawn_geometry_m[1])?)
    }

    /// Compile one candidate occurrence, using its own lexical evaluator.
    /// The caller selects the model bin first; the returned artifact consumes
    /// physical numeric slots and a circuit ambient temperature in Kelvin.
    /// The source occurrence offset is applied anew at every preparation.
    ///
    /// # Errors
    /// Invalid occurrence coefficients or physical model preparation.
    pub fn compile_occurrence(
        &mut self,
        fields: &[ModelParameter],
        options: HspiceBsim3CompileOptions,
        evaluate_instance: impl FnMut(&str) -> Result<f64>,
    ) -> Result<HspiceBsim3Artifact> {
        let projected = project_instance(fields, options, self.lithography, evaluate_instance)?;
        let policy = self.junctions.candidate_policy(
            options.occurrence,
            self.lithography[1],
            projected.modifiers,
        )?;
        let mut context = self
            .context
            .at_temperature(options.occurrence.temperature_k)?;
        let artifact = artifact_with_policy(
            &mut context,
            &projected.parameters,
            options.gmin,
            options.fingerprint,
            Arc::new(policy),
            ChargeRequirement::QuasiStatic,
        )?;
        self.context = context;
        Ok(HspiceBsim3Artifact {
            artifact,
            instance: projected.parameters,
            drawn_geometry_m: projected.drawn,
        })
    }
}
