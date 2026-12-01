//! Shared immutable MOS source recipe, scalar binding and bin coordinates.

use std::collections::{BTreeMap, BTreeSet};

use anyhow::{Context, Result, bail, ensure};
use model_normalize_ngspice::model_card::parse_spice_constant;
use serde::{Deserialize, Serialize};

use super::{
    HspiceBsim3CompileOptions, HspiceBsim3OccurrenceOptions, HspiceJunctionSourceOptions,
    HspiceMosModel, MosParameter, finite_coefficient,
};

/// Source-selected bin interval in SI before lithography multipliers.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MosBinAxis {
    min: f64,
    max: f64,
    offset: f64,
    ltspice_bounds: bool,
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
        Ok(Self {
            min,
            max,
            offset,
            ltspice_bounds: false,
        })
    }

    /// `LTspice` drawn-geometry bounds, including single-point bins and
    /// the source simulator’s relative boundary allowance.
    ///
    /// # Errors
    /// Nonfinite or unordered geometry bounds.
    pub fn ltspice(min: f64, max: f64) -> Result<Self> {
        ensure!(
            min.is_finite() && max.is_finite() && min >= 0. && max >= min,
            "invalid LTspice MOS bin bounds"
        );
        Ok(Self {
            min,
            max,
            offset: 0.,
            ltspice_bounds: true,
        })
    }

    /// # Errors
    /// Nonfinite drawn or shifted geometry.
    pub fn contains(self, drawn: f64) -> Result<bool> {
        let coordinate = drawn + self.offset;
        ensure!(
            drawn.is_finite() && drawn > 0. && coordinate.is_finite(),
            "invalid MOS bin geometry"
        );
        if self.ltspice_bounds {
            // LTspice 24.0.12 accepts relative excursions of 9e-15 at the
            // upper boundary and rejects 2e-14 at either boundary. The
            // same allowance covers the direct-literal/substitution roundtrip.
            const RELATIVE_BOUND_ALLOWANCE: f64 = 1e-14;
            return Ok(self.min - coordinate <= self.min * RELATIVE_BOUND_ALLOWANCE
                && coordinate - self.max <= self.max * RELATIVE_BOUND_ALLOWANCE);
        }
        Ok(self.min <= coordinate && coordinate < self.max)
    }
}

pub fn scalar(fields: &[MosParameter], names: &[&str], default: f64) -> Result<f64> {
    Ok(finite_coefficient(fields, names, parse_spice_constant)?.unwrap_or(default))
}

pub fn integer(value: f64, name: &str) -> Result<i32> {
    ensure!(
        value.fract() == 0. && value >= f64::from(i32::MIN) && value <= f64::from(i32::MAX),
        "invalid integer HSPICE MOS parameter {name}: {value}"
    );
    #[expect(
        clippy::cast_possible_truncation,
        reason = "integer range and integrality checked above"
    )]
    let converted = value as i32;
    Ok(converted)
}

pub fn evaluated_fields(
    fields: &[MosParameter],
    mut evaluate: impl FnMut(&str) -> Result<f64>,
) -> Result<Vec<MosParameter>> {
    let mut resolved = Vec::with_capacity(fields.len());
    let mut seen = BTreeSet::new();
    for field in fields {
        let mut field = field.clone();
        field.name.make_ascii_lowercase();
        ensure!(
            seen.insert(field.name.clone()),
            "duplicate MOS field {}",
            field.name
        );
        if !matches!(field.name.as_str(), "version" | "level" | "vlevel")
            && let Some(raw) = &field.expression
        {
            let value =
                evaluate(raw).with_context(|| format!("MOS model coefficient {}", field.name))?;
            ensure!(
                value.is_finite(),
                "nonfinite BSIM3 coefficient {}",
                field.name
            );
            field.expression = Some(format!("{value:e}"));
        }
        resolved.push(field);
    }
    Ok(resolved)
}

pub fn bin_axis(fields: &[MosParameter], scale: f64, names: [&str; 4]) -> Result<MosBinAxis> {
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

/// One lexical model candidate in source lookup order.
#[derive(Clone, Debug, Eq, PartialEq, Deserialize, Serialize)]
pub struct HspiceMosBinCandidate {
    /// Unique elaborated model alias in the deck's model table.
    pub model: String,
    /// Exact model-name references bypass geometry binning.
    pub exact: bool,
}

/// An electrical occurrence's symbolic source preparation recipe.
#[derive(Clone, Debug, Eq, PartialEq, Deserialize, Serialize)]
pub struct HspiceMosOccurrenceRecipe {
    /// Unique prepared-model anchor emitted at this occurrence.
    pub anchor: String,
    /// Original electrical instance name, retained for diagnostics.
    pub instance_name: String,
    /// Source lookup order, including outer lexical fallback.
    pub candidates: Vec<HspiceMosBinCandidate>,
    /// Instance fields after lexical alias rewriting, before unit conversion.
    pub fields: Vec<MosParameter>,
}

/// Transportable source preparation data, indexed by elaborated aliases.
///
/// Expressions refer to the scalar declarations in the accompanying deck.
/// A consumer recompiles the selected physical artifact for each candidate;
/// it must never execute an anchor as a native MOS model.
#[derive(Clone, Debug, Default, Eq, PartialEq, Deserialize, Serialize)]
pub struct HspiceMosDeck {
    /// Global HSPICE MOS options in their elaborated expression scope.
    pub options: BTreeMap<String, String>,
    /// Exact source selections after lexical alias rewriting.
    pub models: BTreeMap<String, HspiceMosModel>,
    /// Occurrences keyed by the unique electrical model anchor.
    pub occurrences: BTreeMap<String, HspiceMosOccurrenceRecipe>,
    /// Elaborated source order, preserving ordered physical model checks.
    pub occurrence_order: Vec<String>,
}

/// Physical context of the simulation candidate, supplied by the consumer.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HspiceMosCandidateContext {
    pub temperature_k: f64,
    pub nominal_temperature_k: f64,
    pub gmin: f64,
    /// Consumer-defined identity of the complete parameter candidate.
    pub fingerprint: [u8; 16],
}

impl HspiceMosOccurrenceRecipe {
    pub(super) fn select<'a, T>(
        &'a self,
        mut prepare: impl FnMut(&'a HspiceMosBinCandidate) -> Result<Option<T>>,
    ) -> Result<(String, T)> {
        for candidate in &self.candidates {
            if let Some(value) = prepare(candidate)? {
                return Ok((candidate.model.clone(), value));
            }
        }
        bail!("no HSPICE MOS model bin covers {}", self.instance_name)
    }
}

impl HspiceMosDeck {
    pub(super) fn ordered(&self) -> Result<Vec<(&str, &HspiceMosOccurrenceRecipe)>> {
        let mut seen = BTreeSet::new();
        let ordered = self
            .occurrence_order
            .iter()
            .map(|anchor| {
                let recipe = self
                    .occurrences
                    .get(anchor)
                    .context("missing ordered MOS occurrence")?;
                ensure!(
                    recipe.anchor == *anchor && seen.insert(anchor),
                    "inconsistent MOS occurrence identity"
                );
                ensure!(
                    !recipe.candidates.is_empty()
                        && recipe
                            .candidates
                            .iter()
                            .all(|candidate| self.models.contains_key(&candidate.model)),
                    "missing MOS candidate model"
                );
                Ok((anchor.as_str(), recipe))
            })
            .collect::<Result<Vec<_>>>()?;
        ensure!(
            ordered.len() == self.occurrences.len(),
            "unordered prepared MOS occurrence"
        );
        Ok(ordered)
    }

    pub(super) fn option(
        &self,
        name: &str,
        evaluate: &mut impl FnMut(&str) -> Result<f64>,
    ) -> Result<Option<f64>> {
        self.options
            .get(name)
            .map(|expression| {
                let value =
                    evaluate(expression).with_context(|| format!("HSPICE option {name}"))?;
                ensure!(value.is_finite(), "nonfinite HSPICE option {name}");
                Ok(value)
            })
            .transpose()
    }

    pub(super) fn resolve_options(
        &self,
        context: HspiceMosCandidateContext,
        evaluate: &mut impl FnMut(&str) -> Result<f64>,
    ) -> Result<(HspiceJunctionSourceOptions, HspiceBsim3CompileOptions)> {
        let mut option = |name| self.option(name, evaluate);
        let aspec = match option("ASPEC")?.unwrap_or(0.) {
            0. => false,
            1. => true,
            value => bail!("invalid HSPICE ASPEC={value}"),
        };
        let update = integer(option("UPDATE")?.unwrap_or(0.), "UPDATE")?;
        ensure!(update >= 0, "negative HSPICE UPDATE");
        let model = HspiceJunctionSourceOptions {
            nominal_temperature_k: context.nominal_temperature_k,
            model_scale: option("SCALM")?.unwrap_or(1.),
            aspec,
            update: u32::try_from(update)?,
        };
        let occurrence = HspiceBsim3CompileOptions {
            occurrence: HspiceBsim3OccurrenceOptions {
                element_scale: option("SCALE")?.unwrap_or(1.),
                default_width_m: option("DEFW")?.unwrap_or(100e-6),
                default_area_m2: [option("DEFAD")?, option("DEFAS")?],
                default_perimeter_m: [option("DEFPD")?, option("DEFPS")?],
                default_squares: [
                    option("DEFNRD")?.unwrap_or(0.),
                    option("DEFNRS")?.unwrap_or(0.),
                ],
                temperature_k: context.temperature_k,
            },
            default_length_m: option("DEFL")?.unwrap_or(100e-6),
            gmin: context.gmin,
            fingerprint: context.fingerprint,
        };
        Ok((model, occurrence))
    }
}
