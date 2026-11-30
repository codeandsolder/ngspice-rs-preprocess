//! Candidate binding for exact-release BSIM4 source recipes.
//!
//! Channel preparation is deliberately not substituted by a different
//! Berkeley release. The selected model, physical dimensions and junction
//! policy are inputs to the exact channel artifact.

use std::{
    collections::{BTreeMap, BTreeSet},
    sync::Arc,
};

use anyhow::{Context, Result, ensure};
use model_compact_intrinsic::{
    Bsim4DiffusionOverrides, Bsim4PrimaryCoefficients, PreparedBsim4PhysicalOccurrence,
};
use model_normalize_ngspice::model_card::{instance_vector_fields, parse_spice_constant};

use super::{
    Bsim4PhysicalOccurrenceInput, Bsim4Release, HspiceBsim3CompileOptions,
    HspiceBsim4PhysicalPolicy, HspiceJunctionSourceOptions, HspiceMosCandidateContext,
    HspiceMosDeck, HspiceMosJunctionMode, HspiceMosKind, HspiceMosModel, MosBinAxis, MosParameter,
    finite_coefficient,
    mos_recipe::{bin_axis, evaluated_fields, scalar},
};

/// Candidate-local exact model selection and physical occurrence inputs.
#[derive(Clone, Debug, PartialEq)]
pub struct BoundBsim4Occurrence {
    /// Resolved source coefficients, retaining the exact revision and polarity.
    pub model: Arc<HspiceMosModel>,
    /// Resolved occurrence coefficients in source units, including startup flags.
    pub fields: Vec<MosParameter>,
    /// Drawn dimensions before lithography.
    pub drawn_geometry_m: [f64; 2],
    /// Dimensions after model lithography scaling, before channel corrections.
    pub channel_geometry_m: [f64; 2],
    pub fingers: f64,
    pub multiplier: f64,
    pub operating_temperature_k: f64,
    pub source_options: HspiceJunctionSourceOptions,
    diffusion: [Bsim4DiffusionOverrides; 2],
    default_squares: [f64; 2],
    shared_diffusion: [bool; 2],
    policy: HspiceBsim4PhysicalPolicy,
}

impl BoundBsim4Occurrence {
    /// Prepare the selected junction and resistance laws after the exact
    /// channel has resolved its binned primary coefficients and effective widths.
    /// The caller must not apply the occurrence modifiers a second time.
    ///
    /// # Errors
    /// Invalid physical geometry, coefficients or junction temperature.
    pub fn prepare_physical(
        &self,
        junction_width_per_finger_m: f64,
        electrical_gate_width_m: f64,
        channel: Bsim4PrimaryCoefficients,
    ) -> Result<PreparedBsim4PhysicalOccurrence> {
        self.policy.prepare(Bsim4PhysicalOccurrenceInput {
            drawn_width_m: self.drawn_geometry_m[1],
            junction_width_per_finger_m,
            electrical_gate_width_m,
            fingers: self.fingers,
            diffusion: self.diffusion,
            shared_diffusion: self.shared_diffusion,
            default_squares: self.default_squares,
            operating_temperature_k: [self.operating_temperature_k; 2],
            channel,
        })
    }

    /// Explicit diffusion overrides after element-scale conversion.
    #[must_use = "the converted diffusion overrides must be used by the physical occurrence"]
    pub const fn diffusion(&self) -> [Bsim4DiffusionOverrides; 2] {
        self.diffusion
    }
}

struct SelectedModel {
    model: Arc<HspiceMosModel>,
    scale: f64,
    bins: [MosBinAxis; 2],
    lithography: [f64; 2],
}

impl SelectedModel {
    fn bind(
        model: &HspiceMosModel,
        options: HspiceJunctionSourceOptions,
        evaluate: &mut impl FnMut(&str) -> Result<f64>,
    ) -> Result<Self> {
        let HspiceMosKind::Bsim4 { release } = model.kind else {
            anyhow::bail!("not an HSPICE BSIM4 model");
        };
        let mut model = model.clone();
        model.parameters = evaluated_fields(&model.parameters, evaluate)?;
        model.hspice_mos_junction()?;
        let fields = &model.parameters;
        for field in fields {
            if field.name == "version" {
                let raw = field
                    .expression
                    .as_deref()
                    .context("missing BSIM4 version")?
                    .trim_matches(['\'', '"']);
                let matches_release = match release {
                    Bsim4Release::V450 => matches!(raw, "4.5" | "4.50" | "4.5.0"),
                    Bsim4Release::V464 => matches!(raw, "4.64" | "4.6.4"),
                    Bsim4Release::V470 => matches!(raw, "4.7" | "4.70" | "4.7.0"),
                };
                ensure!(matches_release, "BSIM4 version contradicts typed release");
            } else if field.name == "level" {
                let raw = field.expression.as_deref().context("missing BSIM4 level")?;
                ensure!(
                    matches!(parse_spice_constant(raw)?, 54.),
                    "BSIM4 source level contradicts typed release"
                );
            }
        }
        let scale = positive(scalar(fields, &["scalm"], options.model_scale)?, "SCALM")?;
        let lithography = ["lmlt", "wmlt"].map(|name| scalar(fields, &[name], 1.));
        let [l, w] = lithography;
        let reset = |value| if value > 0. { value } else { 1. };
        let bins = [
            bin_axis(fields, scale, ["lmin", "lmax", "xl", "xlref"])?,
            bin_axis(fields, scale, ["wmin", "wmax", "xw", "xwref"])?,
        ];
        Ok(Self {
            model: Arc::new(model),
            scale,
            bins,
            lithography: [reset(l?), reset(w?)],
        })
    }

    fn matches(&self, drawn: [f64; 2]) -> Result<bool> {
        Ok(self.bins[0].contains(drawn[0])? && self.bins[1].contains(drawn[1])?)
    }
}

fn positive(value: f64, name: &str) -> Result<f64> {
    ensure!(value.is_finite() && value > 0., "invalid BSIM4 {name}");
    Ok(value)
}

fn flag(value: f64, name: &str) -> Result<bool> {
    match value {
        0. => Ok(false),
        1. => Ok(true),
        _ => anyhow::bail!("invalid BSIM4 {name} selector"),
    }
}

fn evaluate_occurrence(
    fields: &[MosParameter],
    evaluate: &mut impl FnMut(&str) -> Result<f64>,
) -> Result<Vec<MosParameter>> {
    let mut seen = BTreeSet::new();
    let mut resolved = Vec::with_capacity(fields.len());
    for field in fields {
        let mut name = field.name.to_ascii_lowercase();
        if name == "delvt0" {
            "delvto".clone_into(&mut name);
        }
        ensure!(
            seen.insert(name.clone()),
            "duplicate BSIM4 occurrence coefficient {name}"
        );
        let mut number = |raw: &str| {
            let value = evaluate(raw)?;
            ensure!(
                value.is_finite(),
                "nonfinite BSIM4 occurrence coefficient {name}"
            );
            Ok(format!("{value:e}"))
        };
        let expression = match (&field.expression, name.as_str()) {
            (None, "off") => None,
            (Some(raw), "ic") => {
                let parts = instance_vector_fields(raw)?;
                ensure!(
                    (1..=3).contains(&parts.len()),
                    "BSIM4 IC needs one to three voltages"
                );
                Some(
                    parts
                        .iter()
                        .map(|part| number(part))
                        .collect::<Result<Vec<_>>>()?
                        .join(","),
                )
            }
            (Some(raw), _) => Some(number(raw)?),
            _ => anyhow::bail!("missing BSIM4 occurrence coefficient {name}"),
        };
        resolved.push(MosParameter { name, expression });
    }
    Ok(resolved)
}

struct Occurrence {
    fields: Vec<MosParameter>,
    drawn: [f64; 2],
    bin: [f64; 2],
    fingers: f64,
    multiplier: f64,
    temperature: f64,
}

impl Occurrence {
    fn bind(
        fields: Vec<MosParameter>,
        options: HspiceBsim3CompileOptions,
        wnflag: bool,
    ) -> Result<Self> {
        let scale = positive(options.occurrence.element_scale, "SCALE")?;
        let length = |name, default| {
            positive(
                finite_coefficient(&fields, &[name], parse_spice_constant)?
                    .map_or(default, |v| v * scale),
                name,
            )
        };
        let drawn = [
            length("l", options.default_length_m)?,
            length("w", options.occurrence.default_width_m)?,
        ];
        let fingers = positive(scalar(&fields, &["nf"], 1.)?, "NF")?;
        ensure!(
            fingers >= 1. && fingers.trunc() <= f64::from(i32::MAX),
            "invalid BSIM4 finger count"
        );
        let multiplier = positive(scalar(&fields, &["m"], 1.)?, "M")?;
        let per_finger = flag(
            scalar(&fields, &["wnflag"], f64::from(u8::from(wnflag)))?,
            "WNFLAG",
        )?;
        let bin = [
            drawn[0],
            if per_finger {
                drawn[1] / fingers
            } else {
                drawn[1]
            },
        ];
        let temperature = positive(
            options.occurrence.temperature_k + scalar(&fields, &["dtemp"], 0.)?,
            "temperature",
        )?;
        Ok(Self {
            fields,
            drawn,
            bin,
            fingers,
            multiplier,
            temperature,
        })
    }

    fn finish(
        self,
        selected: &SelectedModel,
        options: HspiceBsim3CompileOptions,
        source: HspiceJunctionSourceOptions,
    ) -> Result<BoundBsim4Occurrence> {
        let scale = options.occurrence.element_scale;
        let area_scale = positive(scale * scale, "area scale")?;
        let mode = selected.model.hspice_mos_junction()?.mode;
        let explicit = matches!(
            mode,
            HspiceMosJunctionMode::HspiceExplicit
                | HspiceMosJunctionMode::BerkeleyExplicit
                | HspiceMosJunctionMode::BerkeleyWidthNormalized
                | HspiceMosJunctionMode::BerkeleyStacked
        );
        let geometry = |name: &str, factor: f64, default: Option<f64>| -> Result<Option<f64>> {
            let value = finite_coefficient(&self.fields, &[name], parse_spice_constant)?
                .map(|v| v * factor)
                .or(if explicit { default } else { None });
            ensure!(
                value.is_none_or(|value| value.is_finite() && value >= 0.),
                "nonrepresentable BSIM4 geometry {name}"
            );
            Ok(value)
        };
        let diffusion = |i: usize, names: [&str; 3]| -> Result<Bsim4DiffusionOverrides> {
            Ok(Bsim4DiffusionOverrides {
                area_m2: geometry(names[0], area_scale, options.occurrence.default_area_m2[i])?,
                perimeter_m: geometry(names[1], scale, options.occurrence.default_perimeter_m[i])?,
                squares: geometry(names[2], 1., None)?,
            })
        };
        let diffusion = [
            diffusion(0, ["ad", "pd", "nrd"])?,
            diffusion(1, ["as", "ps", "nrs"])?,
        ];
        let shared_diffusion = if mode == HspiceMosJunctionMode::HspiceStacked {
            match scalar(&self.fields, &["geo"], 0.)? {
                0. => [false, false],
                1. => [true, false],
                2. => [false, true],
                3. => [true, true],
                _ => anyhow::bail!("invalid BSIM4 ACM3 GEO selector"),
            }
        } else {
            [false; 2]
        };
        ensure!(
            options
                .occurrence
                .default_squares
                .iter()
                .all(|value| value.is_finite() && *value >= 0.),
            "invalid BSIM4 default squares"
        );
        let policy = selected.model.bind_hspice_bsim4_physical_policy(
            &self.fields,
            source,
            parse_spice_constant,
            parse_spice_constant,
        )?;
        let channel_geometry_m = [
            positive(self.drawn[0] * selected.lithography[0], "scaled length")?,
            positive(self.drawn[1] * selected.lithography[1], "scaled width")?,
        ];
        Ok(BoundBsim4Occurrence {
            model: Arc::clone(&selected.model),
            fields: self.fields,
            drawn_geometry_m: self.drawn,
            channel_geometry_m,
            fingers: self.fingers,
            multiplier: self.multiplier,
            operating_temperature_k: self.temperature,
            source_options: HspiceJunctionSourceOptions {
                model_scale: selected.scale,
                ..source
            },
            diffusion,
            default_squares: options.occurrence.default_squares,
            shared_diffusion,
            policy,
        })
    }
}

impl HspiceMosDeck {
    /// Bind exact BSIM4 candidate inputs without executing an unqualified
    /// channel implementation. Re-evaluates bins and occurrence-local values
    /// for each candidate; model expressions are resolved once per alias.
    ///
    /// # Errors
    /// Invalid recipe, parameters, selectors, geometry or absent model bin.
    pub fn bind_bsim4_candidate(
        &self,
        context: HspiceMosCandidateContext,
        mut evaluate: impl FnMut(&str) -> Result<f64>,
    ) -> Result<BTreeMap<String, (String, BoundBsim4Occurrence)>> {
        let (source, options) = self.resolve_options(context, &mut evaluate)?;
        let wnflag = flag(
            self.option("WNFLAG", &mut evaluate)?.unwrap_or(1.),
            "WNFLAG",
        )?;
        let mut models = BTreeMap::<&str, SelectedModel>::new();
        let mut result = BTreeMap::new();
        for (anchor, recipe) in self.ordered()? {
            let occurrence = Occurrence::bind(
                evaluate_occurrence(&recipe.fields, &mut evaluate)?,
                options,
                wnflag,
            )?;
            let (alias, ()) = recipe.select(|candidate| {
                let model = match models.entry(candidate.model.as_str()) {
                    std::collections::btree_map::Entry::Occupied(entry) => entry.into_mut(),
                    std::collections::btree_map::Entry::Vacant(entry) => {
                        let model = self
                            .models
                            .get(&candidate.model)
                            .context("missing BSIM4 model")?;
                        entry.insert(SelectedModel::bind(model, source, &mut evaluate)?)
                    }
                };
                Ok((candidate.exact || model.matches(occurrence.bin)?).then_some(()))
            })?;
            let model = models
                .get(alias.as_str())
                .context("selected BSIM4 model missing")?;
            result.insert(
                anchor.to_owned(),
                (alias, occurrence.finish(model, options, source)?),
            );
        }
        Ok(result)
    }
}
