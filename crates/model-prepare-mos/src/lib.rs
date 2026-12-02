//! Physical MOS occurrence preparation independent of lexical dialect translation.

use anyhow::{Context, Result, bail, ensure};
use model_normalize_ngspice::model_card::{ModelParameter, parse_spice_constant};
use serde::{Deserialize, Serialize};

mod bsim3_device;
mod bsim3_junction;
mod bsim4_occurrence;
mod bsim4_recipe;
pub use bsim4_recipe::BoundBsim4Occurrence;
mod mos_linear_reverse;
mod mos_recipe;
pub use bsim3_device::{
    HspiceBsim3Artifact, HspiceBsim3CompileOptions, LtspiceBsim3Source, SourceBsim3Model,
};
pub use bsim3_junction::{
    HspiceBsim3JunctionInput, HspiceBsim3JunctionPolicy, HspiceBsim3Junctions,
    HspiceBsim3OccurrenceOptions, HspiceJunctionSourceOptions,
};
pub use bsim4_occurrence::{
    Bsim4PhysicalOccurrenceInput, Bsim4SeriesInput, HspiceBsim4Occurrence,
    HspiceBsim4PhysicalPolicy,
};
pub use mos_recipe::{
    HspiceMosBinCandidate, HspiceMosCandidateContext, HspiceMosDeck, HspiceMosOccurrenceRecipe,
    MosBinAxis,
};

/// Source-selected BSIM3 junction defaults (levels 49 and 53).
#[derive(Clone, Copy, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(rename_all = "kebab-case")]
pub enum Bsim3JunctionKind {
    Hspice,
    Berkeley,
}

/// Exact BSIM3 source release selected before physical preparation.
#[derive(Clone, Copy, Debug, Deserialize, Eq, PartialEq, Serialize)]
pub enum Bsim3Release {
    #[serde(rename = "3.24")]
    V324,
    #[serde(rename = "3.3")]
    V33,
}

impl Bsim3Release {
    const fn revision(self) -> model_compact_intrinsic::Bsim3Revision {
        match self {
            Self::V324 => model_compact_intrinsic::Bsim3Revision::V32(
                model_compact_intrinsic::bsim3v32::Revision::V324,
            ),
            Self::V33 => model_compact_intrinsic::Bsim3Revision::V33,
        }
    }

    const fn version(self) -> &'static str {
        match self {
            Self::V324 => "3.2.4",
            Self::V33 => "3.3.0",
        }
    }
}

/// Exact supported BSIM4 revision.
#[derive(Clone, Copy, Debug, Deserialize, Eq, PartialEq, Serialize)]
pub enum Bsim4Release {
    #[serde(rename = "4.5")]
    V450,
    #[serde(rename = "4.64")]
    V464,
    #[serde(rename = "4.70")]
    V470,
}

/// Qualified source model identity. Impossible family/release combinations
/// are unrepresentable, and lexical mapping provenance is not needed.
#[derive(Clone, Copy, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(tag = "family", rename_all = "kebab-case", deny_unknown_fields)]
pub enum HspiceMosKind {
    /// Fixed `LTspice` BSIM3 v3.3.0 source policy.
    LtspiceBsim3,
    Bsim3 {
        junction: Bsim3JunctionKind,
        release: Bsim3Release,
    },
    Bsim4 {
        release: Bsim4Release,
    },
}

/// Model polarity selected by the source compiler.
#[derive(Clone, Copy, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(rename_all = "lowercase")]
pub enum SourcePolarity {
    Nmos,
    Pmos,
}

/// One ordered scalar expression or bare flag. Source spans and mapping
/// context are deliberately absent; duplicates remain available for validation.
#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct MosParameter {
    pub name: String,
    pub expression: Option<String>,
}

impl From<ModelParameter> for MosParameter {
    fn from(field: ModelParameter) -> Self {
        Self {
            name: field.name,
            expression: field.expression,
        }
    }
}

impl From<&ModelParameter> for MosParameter {
    fn from(field: &ModelParameter) -> Self {
        Self {
            name: field.name.clone(),
            expression: field.expression.clone(),
        }
    }
}

/// Selected electrical model recipe, after lexical aliases have been resolved.
#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct HspiceMosModel {
    pub kind: HspiceMosKind,
    pub polarity: SourcePolarity,
    pub parameters: Vec<MosParameter>,
}

fn one<'a>(fields: &'a [MosParameter], name: &str) -> Result<Option<&'a str>> {
    let mut matching = fields.iter().filter(|f| f.name.eq_ignore_ascii_case(name));
    let Some(first) = matching.next() else {
        return Ok(None);
    };
    ensure!(matching.next().is_none(), "duplicate {name} assignment");
    first
        .expression
        .as_deref()
        .map(Some)
        .with_context(|| format!("{name} requires a value"))
}

/// Resolve one coefficient across all of its source aliases. Presence is
/// distinct from an explicit zero and duplicate aliases are errors.
fn finite_coefficient(
    fields: &[MosParameter],
    names: &[&str],
    mut evaluate: impl FnMut(&str) -> Result<f64>,
) -> Result<Option<f64>> {
    let mut selected = None;
    for name in names {
        if let Some(raw) = one(fields, name)? {
            ensure!(
                selected.is_none(),
                "duplicate coefficient aliases {names:?}"
            );
            let value =
                evaluate(raw).with_context(|| format!("model or occurrence coefficient {name}"))?;
            ensure!(value.is_finite(), "nonfinite coefficient {name}");
            selected = Some(value);
        }
    }
    Ok(selected)
}

/// The source junction/series-resistance selector, not a native ACM number.
///
/// Berkeley variants share a junction law but retain distinct extrinsic
/// resistance geometry. Do not equate these with ngspice ACM=10–13.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum HspiceMosJunctionMode {
    HspiceExplicit,
    HspiceWidthNormalized,
    HspiceIsolated,
    HspiceStacked,
    BerkeleyExplicit,
    BerkeleyWidthNormalized,
    BerkeleyIsolated,
    BerkeleyStacked,
}

/// The selected structural junction mode before occurrence preparation.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct HspiceMosJunctionSelection {
    pub mode: HspiceMosJunctionMode,
    /// Automatic area and perimeter calculation applies only to BSIM3 ACM12.
    pub automatic_bsim3_geometry: bool,
}

/// Source defaults for BSIM3 levels 49 and 53. These differ from the native
/// defaults even when the channel release has the same version number.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct HspiceBsim3Defaults {
    pub acm: u8,
    pub capmod: u8,
    pub xpart: u8,
}

impl HspiceBsim3Defaults {
    /// Both source levels use zero default bottom saturation-current density.
    pub const JUNCTION_CURRENT_DENSITY: f64 = 0.;
    /// Source defaults differ from Berkeley for both capacitance densities.
    pub const BOTTOM_CAPACITANCE_DENSITY: f64 = 5.79e-4;
    pub const SIDEWALL_CAPACITANCE_DENSITY: f64 = 0.;
    pub const SIDEWALL_CURRENT_DENSITY: f64 = 0.;
}

impl HspiceMosModel {
    /// Defaults of the source model, before explicit or occurrence-dependent
    /// parameters are applied. This is not a native lowering qualification.
    #[must_use = "source defaults must be applied before explicit parameters"]
    pub const fn hspice_bsim3_defaults(&self) -> Option<HspiceBsim3Defaults> {
        // HSPICE MOSFET Models Manual X-2005.09, pp. 403, 414–415.
        match self.kind {
            HspiceMosKind::Bsim3 {
                junction: Bsim3JunctionKind::Hspice,
                ..
            } => Some(HspiceBsim3Defaults {
                acm: 0,
                capmod: 0,
                xpart: 1,
            }),
            HspiceMosKind::Bsim3 {
                junction: Bsim3JunctionKind::Berkeley,
                ..
            } => Some(HspiceBsim3Defaults {
                acm: 10,
                capmod: 3,
                xpart: 0,
            }),
            _ => None,
        }
    }

    /// Select the source-specific ACM and CALCACM interpretation.
    ///
    /// The caller must be processing an HSPICE model. Literal structural
    /// selectors must be known before choosing the electrical implementation.
    ///
    /// # Errors
    /// Duplicate, nonliteral or unsupported structural selectors.
    pub fn hspice_mos_junction(&self) -> Result<HspiceMosJunctionSelection> {
        let bsim3 = self.hspice_bsim3_defaults();
        let default_acm = bsim3.map_or(12., |defaults| f64::from(defaults.acm));
        let acm = one(&self.parameters, "ACM")?
            .map(parse_spice_constant)
            .transpose()?
            .unwrap_or(default_acm);
        let mode = match acm {
            0. => HspiceMosJunctionMode::HspiceExplicit,
            1. => HspiceMosJunctionMode::HspiceWidthNormalized,
            2. => HspiceMosJunctionMode::HspiceIsolated,
            3. => HspiceMosJunctionMode::HspiceStacked,
            10. => HspiceMosJunctionMode::BerkeleyExplicit,
            11. => HspiceMosJunctionMode::BerkeleyWidthNormalized,
            12. => HspiceMosJunctionMode::BerkeleyIsolated,
            13. => HspiceMosJunctionMode::BerkeleyStacked,
            _ => bail!("unsupported HSPICE ACM selector {acm}"),
        };
        let calculate = match one(&self.parameters, "CALCACM")?
            .map(parse_spice_constant)
            .transpose()?
        {
            Some(0.) => false,
            Some(1.) => true,
            None => bsim3.is_none(),
            Some(value) => bail!("invalid HSPICE CALCACM selector {value}"),
        };
        Ok(HspiceMosJunctionSelection {
            mode,
            automatic_bsim3_geometry: bsim3.is_some()
                && mode == HspiceMosJunctionMode::BerkeleyIsolated
                && calculate,
        })
    }
}
