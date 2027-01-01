//! Exact source-card projection onto the exact BSIM3 physical artifact.
//!
//! The selected source revision, junction family and channel selectors are
//! resolved before compilation. Model expressions and instance expressions
//! have separate evaluators; numerical candidate slots contain physical
//! dimensions, never unresolved source units.

use std::{
    collections::{BTreeMap, BTreeSet},
    sync::Arc,
};

use anyhow::{Context, Result, bail, ensure};
use model_compact_intrinsic::{
    BoundParameters, ModelVariant, MosPolarity, ParameterScope, ParameterSpec, ParameterType,
    ParameterValue,
    bsim3v33::{
        ModelDefaults, ModelSetup, OccurrenceModifiers, OverlapDefaults, SelectedVersion,
        bind_instance, size_dependent_names,
    },
};
use model_kernel_api::{Artifact, Prepared};
use model_kernel_bsim::bsim3v33::{
    Bsim3V33Kernel, ChargeRequirement, artifact, artifact_with_policy,
};
use model_normalize_ngspice::model_card::{instance_vector_fields, parse_spice_constant};

use sha2::{Digest, Sha256};

use super::{
    Bsim3Release, HspiceBsim3Junctions, HspiceBsim3OccurrenceOptions, HspiceJunctionSourceOptions,
    HspiceMosKind, HspiceMosModel, MosParameter, SourcePolarity,
};

use super::mos_recipe::{bin_axis, evaluated_fields, integer, scalar};
use super::{HspiceMosCandidateContext, HspiceMosDeck, MosBinAxis};

mod ltspice;

/// Candidate-resolved source selection and diagnostic metadata.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct LtspiceBsim3Source {
    /// Ordered selector result, including the fixed-release version warning.
    pub selection: model_normalize_ngspice::ltspice::bsim3::Bsim3Selection,
    /// Source setters independently observed to produce ignored-parameter
    /// diagnostics. Names retain source spelling and setter order.
    pub ignored_model_parameters: Vec<String>,
}

/// Resolved source-card parameters and the ordered physical model context.
#[derive(Debug)]
pub struct SourceBsim3Model {
    context: ModelSetup,
    junctions: Option<HspiceBsim3Junctions>,
    ltspice_source: Option<LtspiceBsim3Source>,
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
    pub prepared: Prepared<Bsim3V33Kernel>,
    pub instance: BoundParameters,
    pub drawn_geometry_m: [f64; 2],
    /// Resolved source selectors and diagnostics for `LTspice` candidates.
    pub ltspice_source: Option<LtspiceBsim3Source>,
}

fn channel_name(name: &str) -> &str {
    match name {
        "tref" => "tnom",
        "vtho" => "vth0",
        "lvtho" => "lvth0",
        "wvtho" => "wvth0",
        "pvtho" => "pvth0",
        "cgs1" => "cgsl",
        "cgd1" => "cgdl",
        "lcgs1" => "lcgsl",
        "lcgd1" => "lcgdl",
        "wcgs1" => "wcgsl",
        "wcgd1" => "wcgdl",
        "pcgs1" => "pcgsl",
        "pcgd1" => "pcgdl",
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
    fields: &[MosParameter],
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
        | "ua1" | "vsat" | "at" | "pscbe2" => 1.,
        "uc" | "uc1" if scalar(fields, &["mobmod"], 1.)? < 3. => 1.,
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
    fields: &[MosParameter],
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
    release: Bsim3Release,
    fields: &[MosParameter],
    scale: f64,
    capmod: u8,
    xpart: u8,
) -> Result<BoundParameters> {
    let variant = release.revision().variant();
    let binunit = scalar(fields, &["binunit"], 1.)?;
    let binned_names = size_dependent_names();
    let mut values = Vec::new();
    let mut slots = BTreeSet::new();
    for field in fields {
        let name = field.name.as_str();
        if matches!(name, "level" | "vlevel" | "version")
            || junction_field(name)
            || geometry_field(name)
        {
            continue;
        }
        let raw = field
            .expression
            .as_deref()
            .with_context(|| format!("BSIM3 field {name} requires a value"))?;
        if inactive_source_flag(name, parse_spice_constant(raw)?)? {
            continue;
        }
        let spec = variant
            .parameter(ParameterScope::Model, channel_name(name))
            .with_context(|| format!("unqualified HSPICE BSIM3 model parameter {name}"))?;
        ensure!(
            slots.insert(spec.slot),
            "duplicate BSIM3 model alias {name}"
        );
        let value = model_parameter(spec, raw, fields, &binned_names, scale, binunit)?;
        match (&value, spec.name) {
            (ParameterValue::Integer(0..=3), "capmod")
            | (ParameterValue::Integer(0..=1), "nqsmod" | "acnqsmod")
            | (ParameterValue::Integer(1..=3), "mobmod") => (),
            (_, "capmod" | "nqsmod" | "acnqsmod") => {
                bail!("unqualified BSIM3 charge mode {name}={raw}")
            }
            (_, "mobmod") => bail!("unqualified BSIM3 mobility mode {raw}"),
            _ => (),
        }
        values.push((spec.name, value));
    }
    for (name, value) in [
        ("capmod", ParameterValue::Integer(i32::from(capmod))),
        ("xpart", ParameterValue::Real(f64::from(xpart))),
        ("version", ParameterValue::Text(release.version().into())),
    ] {
        let spec = variant
            .parameter(ParameterScope::Model, name)
            .context("missing native model schema")?;
        if slots.insert(spec.slot) {
            values.push((name, value));
        }
    }
    Ok(BoundParameters::bind(
        variant,
        ParameterScope::Model,
        values,
    )?)
}

impl HspiceMosModel {
    /// Bind one exact source model in its own lexical/candidate scope.
    ///
    /// # Errors
    /// Wrong revision, duplicate aliases, unsupported source laws,
    /// invalid scale or unrepresentable physical coefficients.
    pub fn bind_hspice_bsim3_model(
        &self,
        options: HspiceJunctionSourceOptions,
        evaluate_model: impl FnMut(&str) -> Result<f64>,
    ) -> Result<SourceBsim3Model> {
        let defaults = self
            .hspice_bsim3_defaults()
            .context("not an HSPICE BSIM3 source model")?;
        let HspiceMosKind::Bsim3 { release, .. } = self.kind else {
            bail!("not an HSPICE BSIM3 source model");
        };
        self.hspice_mos_junction()?;
        let mut resolved = self.clone();
        resolved.parameters = evaluated_fields(&self.parameters, evaluate_model)?;
        let fields = &resolved.parameters;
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
        let polarity = match self.polarity {
            SourcePolarity::Nmos => MosPolarity::Nmos,
            SourcePolarity::Pmos => MosPolarity::Pmos,
        };
        let parameters =
            channel_parameters(release, fields, scale, defaults.capmod, defaults.xpart)?;
        let channel = match release {
            Bsim3Release::V324 => ModelDefaults::prepare_v32_with_overlap(
                &parameters,
                polarity,
                options.nominal_temperature_k,
                OverlapDefaults::ZeroBulkNonnegative,
            )?,
            Bsim3Release::V33 => ModelDefaults::prepare_with_overlap(
                &parameters,
                polarity,
                options.nominal_temperature_k,
                SelectedVersion::select(Some(release.version()))?,
                OverlapDefaults::ZeroBulkNonnegative,
            )?,
        };
        Ok(SourceBsim3Model {
            context: ModelSetup::new_with_policy(channel, options.nominal_temperature_k)?,
            junctions: Some(resolved.bind_hspice_bsim3_junctions(options, parse_spice_constant)?),
            ltspice_source: None,
            lithography,
            bins: [
                bin_axis(fields, scale, ["lmin", "lmax", "xl", "xlref"])?,
                bin_axis(fields, scale, ["wmin", "wmax", "xw", "xwref"])?,
            ],
        })
    }
}

struct InstanceProjection {
    parameters: Vec<(&'static str, ParameterValue)>,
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
                !matches!(spec.name, "nqsmod" | "acnqsmod") || (0..=1).contains(&value),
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

fn project_drawn_geometry(
    fields: &[MosParameter],
    options: HspiceBsim3CompileOptions,
    ordered: bool,
    mut evaluate: impl FnMut(&str) -> Result<f64>,
) -> Result<[f64; 2]> {
    let scale = options.occurrence.element_scale;
    ensure!(
        scale.is_finite() && scale > 0. && (scale * scale).is_finite() && scale * scale > 0.,
        "invalid BSIM3 element scale"
    );
    let mut drawn = [options.default_length_m, options.occurrence.default_width_m];
    let mut seen = [false; 2];
    for field in fields {
        let index = if field.name.eq_ignore_ascii_case("l") {
            0
        } else if field.name.eq_ignore_ascii_case("w") {
            1
        } else {
            continue;
        };
        ensure!(
            ordered || !seen[index],
            "duplicate BSIM3 occurrence parameter {}",
            field.name
        );
        seen[index] = true;
        drawn[index] = evaluate(
            field
                .expression
                .as_deref()
                .context("missing drawn geometry value")?,
        )? * scale;
    }
    ensure!(
        drawn.iter().all(|value| value.is_finite() && *value > 0.),
        "invalid BSIM3 drawn geometry"
    );
    Ok(drawn)
}

fn project_instance(
    variant: ModelVariant,
    fields: &[MosParameter],
    drawn: [f64; 2],
    options: HspiceBsim3CompileOptions,
    mut evaluate: impl FnMut(&str) -> Result<f64>,
) -> Result<InstanceProjection> {
    let scale = options.occurrence.element_scale;
    let mut seen = BTreeSet::new();
    let mut values = Vec::new();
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
        // The source dimensions were evaluated exactly once before bin selection.
        if matches!(name, "l" | "w") {
            continue;
        }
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
        let spec = variant
            .parameter(ParameterScope::Instance, name)
            .with_context(|| format!("unqualified HSPICE BSIM3 occurrence parameter {name}"))?;
        let value = instance_parameter(spec, field.expression.as_deref(), scale, &mut evaluate)?;
        values.push((spec.name, value));
    }
    Ok(InstanceProjection {
        parameters: values,
        modifiers,
        drawn,
    })
}

impl SourceBsim3Model {
    /// Model-only physical defaults, after source default and unit projection.
    #[must_use = "these defaults identify the physical model behind the artifact"]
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
        fields: &[MosParameter],
        options: HspiceBsim3CompileOptions,
        evaluate_instance: impl FnMut(&str) -> Result<f64>,
    ) -> Result<HspiceBsim3Artifact> {
        let mut evaluate_instance = evaluate_instance;
        let options = if self.junctions.is_none() {
            ltspice::occurrence_options(options)
        } else {
            options
        };
        let drawn = project_drawn_geometry(
            fields,
            options,
            self.junctions.is_none(),
            &mut evaluate_instance,
        )?;
        let projected = self.project_occurrence(fields, drawn, options, evaluate_instance)?;
        self.compile_projected(projected, options)
    }

    fn project_occurrence(
        &self,
        fields: &[MosParameter],
        drawn: [f64; 2],
        options: HspiceBsim3CompileOptions,
        evaluate: impl FnMut(&str) -> Result<f64>,
    ) -> Result<InstanceProjection> {
        if self.junctions.is_none() {
            ltspice::project_instance(fields, drawn, evaluate)
        } else {
            project_instance(
                self.defaults().revision().variant(),
                fields,
                drawn,
                options,
                evaluate,
            )
        }
    }

    fn compile_projected(
        &mut self,
        mut projected: InstanceProjection,
        options: HspiceBsim3CompileOptions,
    ) -> Result<HspiceBsim3Artifact> {
        projected.parameters.extend([
            (
                "l",
                ParameterValue::Real(projected.drawn[0] * self.lithography[0]),
            ),
            (
                "w",
                ParameterValue::Real(projected.drawn[1] * self.lithography[1]),
            ),
        ]);
        let instance = match self.defaults().revision().variant() {
            ModelVariant::Bsim3V32 => BoundParameters::bind(
                ModelVariant::Bsim3V32,
                ParameterScope::Instance,
                projected.parameters,
            )?,
            ModelVariant::Bsim3V33 => bind_instance(projected.parameters)?,
            _ => bail!("invalid BSIM3 physical schema"),
        };
        let mut context = self
            .context
            .at_temperature(options.occurrence.temperature_k)?;
        let (artifact, prepared) = if let Some(junctions) = &self.junctions {
            let policy = junctions.candidate_policy(
                options.occurrence,
                self.lithography[1],
                projected.modifiers,
            )?;
            artifact_with_policy(
                &mut context,
                &instance,
                options.gmin,
                options.fingerprint,
                Arc::new(policy),
                ChargeRequirement::Dynamic,
            )?
        } else {
            artifact(
                &mut context,
                &instance,
                options.gmin,
                options.fingerprint,
                ChargeRequirement::Dynamic,
            )?
        };
        self.context = context;
        Ok(HspiceBsim3Artifact {
            artifact,
            prepared,
            instance,
            drawn_geometry_m: projected.drawn,
            ltspice_source: self.ltspice_source.clone(),
        })
    }
}

impl HspiceMosDeck {
    /// Compile every occurrence in one candidate with shared model contexts.
    ///
    /// The evaluator resolves the elaborated aliases in the deck. Drawn geometry
    /// is evaluated before model-specific lithography. Model coefficients and
    /// global options are resolved once per candidate; occurrence-local physical
    /// checks advance in elaboration order. A failed candidate is discarded.
    ///
    /// # Errors
    /// Inconsistent recipes, invalid expressions, missing bins or unsupported physics.
    pub fn compile_bsim3_candidate(
        &self,
        context: HspiceMosCandidateContext,
        mut evaluate: impl FnMut(&str) -> Result<f64>,
    ) -> Result<BTreeMap<String, (String, HspiceBsim3Artifact)>> {
        let (source, options) = self.resolve_options(context, &mut evaluate)?;
        let mut models = BTreeMap::<&str, SourceBsim3Model>::new();
        let mut result = BTreeMap::new();
        for (anchor, occurrence) in self.ordered()? {
            let mut local_options = options;
            // Distinguish electrical occurrences even when their candidate seed
            // is shared. The seed belongs to the consumer's parameter snapshot.
            let mut digest = Sha256::new();
            digest.update(context.fingerprint);
            digest.update(anchor.as_bytes());
            local_options
                .fingerprint
                .copy_from_slice(&digest.finalize()[..16]);
            let is_ltspice = |candidate: &super::HspiceMosBinCandidate| {
                self.models
                    .get(&candidate.model)
                    .is_some_and(|model| model.kind == HspiceMosKind::LtspiceBsim3)
            };
            let ltspice = occurrence.candidates.first().is_some_and(is_ltspice);
            ensure!(
                occurrence
                    .candidates
                    .iter()
                    .all(|candidate| is_ltspice(candidate) == ltspice),
                "incompatible BSIM3 occurrence source policies"
            );
            if ltspice {
                local_options = ltspice::occurrence_options(local_options);
            }
            let drawn =
                project_drawn_geometry(&occurrence.fields, local_options, ltspice, &mut evaluate)?;
            let selected = occurrence.select(|candidate| {
                let model = match models.entry(candidate.model.as_str()) {
                    std::collections::btree_map::Entry::Occupied(entry) => entry.into_mut(),
                    std::collections::btree_map::Entry::Vacant(entry) => {
                        let selection = self
                            .models
                            .get(&candidate.model)
                            .context("missing prepared BSIM3 model")?;
                        let bound = if ltspice {
                            ltspice::bind_model(
                                selection,
                                source.nominal_temperature_k,
                                &mut evaluate,
                            )?
                        } else {
                            selection.bind_hspice_bsim3_model(source, &mut evaluate)?
                        };
                        entry.insert(bound)
                    }
                };
                Ok((candidate.exact || model.matches_bin(drawn)?).then_some(()))
            })?;
            let model = models
                .get_mut(selected.0.as_str())
                .context("selected MOS model missing")?;
            let projected = model.project_occurrence(
                &occurrence.fields,
                drawn,
                local_options,
                &mut evaluate,
            )?;
            let artifact = model.compile_projected(projected, local_options)?;
            result.insert(anchor.to_owned(), (selected.0, artifact));
        }
        Ok(result)
    }
}
