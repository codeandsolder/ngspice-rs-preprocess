//! Reusable source-selected MOS physical preparation.
//!
//! The translator resolves lexical identity and dialect selection. A consumer
//! recompiles typed occurrence recipes against each scalar candidate, without
//! importing a whole-deck translator or selecting a model by native level.
use anyhow::{Context, Result, bail, ensure};
use model_normalize_ngspice::model_card::{
    ModelCard, ModelParameter, parse_spice_constant, unique_assignment,
};
use serde::{Deserialize, Serialize};

mod bsim3_device;
mod bsim3_junction;
mod bsim4_occurrence;
mod mos_linear_reverse;

pub use bsim3_device::{
    HspiceBsim3Artifact, HspiceBsim3BinCandidate, HspiceBsim3CandidateContext,
    HspiceBsim3CompileOptions, HspiceBsim3Deck, HspiceBsim3Model, HspiceBsim3OccurrenceRecipe,
    MosBinAxis,
};
pub use bsim3_junction::{
    HspiceBsim3JunctionInput, HspiceBsim3JunctionPolicy, HspiceBsim3Junctions,
    HspiceBsim3OccurrenceOptions, HspiceJunctionSourceOptions,
};
pub use bsim4_occurrence::{
    Bsim4PhysicalOccurrenceInput, Bsim4SeriesInput, HspiceBsim4Occurrence,
    HspiceBsim4PhysicalPolicy,
};

/// Selected physical source convention, independent of lexical mappings.
#[derive(Clone, Copy, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(rename_all = "kebab-case")]
pub enum MosSourceKind {
    Bsim3HspiceJunction,
    Bsim3HspiceBerkeleyJunction,
    Bsim4,
}

/// Source-selected coefficients and release identity. The caller has already
/// projected expressions into the candidate's scalar environment.
#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct MosModelRecipe {
    pub kind: MosSourceKind,
    pub card: ModelCard,
    pub declared_version: Option<String>,
    pub effective_version: Option<String>,
}

/// Resolve one coefficient across all of its source aliases. Presence is
/// distinct from an explicit zero and duplicate aliases are errors.
fn finite_coefficient(
    fields: &[ModelParameter],
    names: &[&str],
    mut evaluate: impl FnMut(&str) -> Result<f64>,
) -> Result<Option<f64>> {
    let mut selected = None;
    for name in names {
        if let Some(raw) = unique_assignment(fields, name)? {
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

impl MosModelRecipe {
    /// Defaults of the source model, before explicit or occurrence-dependent
    /// parameters are applied. This is not a native lowering qualification.
    #[must_use = "source defaults must be applied before explicit parameters"]
    pub const fn hspice_bsim3_defaults(&self) -> Option<HspiceBsim3Defaults> {
        // HSPICE MOSFET Models Manual X-2005.09, pp. 403, 414–415.
        match self.kind {
            MosSourceKind::Bsim3HspiceJunction => Some(HspiceBsim3Defaults {
                acm: 0,
                capmod: 0,
                xpart: 1,
            }),
            MosSourceKind::Bsim3HspiceBerkeleyJunction => Some(HspiceBsim3Defaults {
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
        let default_acm = if let Some(defaults) = bsim3 {
            f64::from(defaults.acm)
        } else {
            12.
        };
        let acm = unique_assignment(&self.card.parameters, "ACM")?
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
        let calculate = match unique_assignment(&self.card.parameters, "CALCACM")?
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
