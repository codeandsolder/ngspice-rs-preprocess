//! Source graph declarations and their deferred post-processing contract.
//!
//! Graph expressions are front-end output, not retention or electrical input.
//! A known probe measurement is scoped to the curve's analysis selection;
//! arbitrary post-processing scripts do not inherit that restriction.

mod binding;

pub(crate) use binding::validate;
pub use binding::{BoundProbeMeasurement, bind_probe_measurements, resolve};

use crate::{AnalysisKind, arguments};
use anyhow::{Context, Result, ensure};
use serde::{Deserialize, Serialize};
use std::collections::BTreeSet;

/// The analysis families that can produce a source probe curve.
#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum GraphAnalysis {
    /// Small-signal frequency sweep.
    Ac,
    /// DC sweep, distinct from operating point.
    Dc,
    /// Time-domain transient.
    Tran,
    /// Frequency-domain noise.
    Noise,
    /// Periodic operating point in SIMPLIS.
    Pop,
}

impl GraphAnalysis {
    fn parse(value: &str) -> Result<Self> {
        Ok(match value.to_ascii_lowercase().as_str() {
            "ac" => Self::Ac,
            "dc" => Self::Dc,
            "tran" => Self::Tran,
            "noise" => Self::Noise,
            "pop" => Self::Pop,
            _ => anyhow::bail!("unknown graph analysis {value:?}"),
        })
    }

    const fn mask(self) -> u8 {
        match self {
            Self::Ac => 1,
            Self::Dc => 2,
            Self::Tran => 4,
            Self::Noise => 8,
            Self::Pop => 16,
        }
    }

    const fn for_request(kind: AnalysisKind) -> u8 {
        match kind {
            AnalysisKind::Ac => Self::Ac.mask(),
            AnalysisKind::DcSweep => Self::Dc.mask(),
            AnalysisKind::Transient => Self::Tran.mask(),
            AnalysisKind::Noise => Self::Noise.mask(),
            AnalysisKind::Pop => Self::Pop.mask(),
            _ => 0,
        }
    }
}

const ALL_GRAPH_ANALYSES: u8 = 31;

/// An ordered source graph setting. Presentation-only options retain their
/// names and original value tokens without inventing numerical semantics.
#[derive(Clone, Debug, Eq, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum GraphSetting {
    /// Explicit set of analyses for which the graph is enabled.
    Analysis {
        /// Source selector order.
        analyses: Vec<GraphAnalysis>,
    },
    /// Identifier used by the fixed-probe measurement command.
    UserId {
        /// Source identifier, not the curve label or graph sheet name.
        id: String,
    },
    /// Suppress creation of this curve.
    Disabled {
        /// Whether the source disabled the graph.
        value: bool,
    },
    /// Legacy fixed-probe measurement description, not an execution command.
    MeasureSpec {
        /// Encoded source specification; keep delimiters and escape spelling.
        specification: String,
    },
    /// Inline measurement expression associated with the curve.
    Measure {
        /// Source ordinal, independent of property declaration order.
        index: usize,
        /// Source expression, without surrounding quotes.
        expression: String,
    },
    /// Display label for an inline measurement ordinal.
    MeasureLabel {
        /// Source ordinal.
        index: usize,
        /// Source label, without surrounding quotes.
        label: String,
    },
    /// Other front-end graph property.
    Presentation {
        /// Case-normalized property name.
        name: String,
        /// Original value token, including quotes if supplied.
        value: String,
    },
}

/// A source graph curve with its expression and ordered properties.
#[derive(Clone, Debug, Eq, PartialEq, Serialize, Deserialize)]
pub struct GraphIntent {
    /// Original signal or expression token, including any quotes.
    pub expression: String,
    /// Properties in logical source order.
    pub settings: Vec<GraphSetting>,
}

fn unquote(value: &str) -> &str {
    value
        .strip_prefix('"')
        .and_then(|value| value.strip_suffix('"'))
        .unwrap_or(value)
}

fn nonempty(value: &str) -> Result<String> {
    let value = unquote(value);
    ensure!(!value.is_empty(), "empty graph field");
    Ok(value.to_owned())
}

fn measurement_index(name: &str, prefix: &str) -> Result<usize> {
    name.strip_prefix(prefix)
        .and_then(|value| value.strip_suffix(']'))
        .context("invalid graph measurement index")?
        .parse::<usize>()
        .context("invalid graph measurement index")
}

fn selector(value: &str) -> Result<Vec<GraphAnalysis>> {
    let mut seen = BTreeSet::new();
    unquote(value)
        .split('|')
        .map(|part| {
            let kind = GraphAnalysis::parse(part.trim_ascii())?;
            ensure!(
                seen.insert(kind),
                "duplicate graph analysis selector {part:?}"
            );
            Ok(kind)
        })
        .collect()
}

fn setting(name: &str, value: &str) -> Result<GraphSetting> {
    Ok(match name {
        "analysis" => GraphSetting::Analysis {
            analyses: selector(value)?,
        },
        "userid" => GraphSetting::UserId {
            id: nonempty(value)?,
        },
        "disabled" => GraphSetting::Disabled {
            value: match unquote(value).to_ascii_lowercase().as_str() {
                "true" => true,
                "false" => false,
                _ => anyhow::bail!("invalid graph disabled value {value:?}"),
            },
        },
        "measurespec" => GraphSetting::MeasureSpec {
            specification: unquote(value).to_owned(),
        },
        name if name.starts_with("measure[") => GraphSetting::Measure {
            index: measurement_index(name, "measure[")?,
            expression: nonempty(value)?,
        },
        name if name.starts_with("measurelabel[") => GraphSetting::MeasureLabel {
            index: measurement_index(name, "measurelabel[")?,
            label: unquote(value).to_owned(),
        },
        "measure" | "measurelabel" => anyhow::bail!("graph measurement property requires an index"),
        _ => GraphSetting::Presentation {
            name: name.to_owned(),
            value: value.to_owned(),
        },
    })
}

impl GraphIntent {
    /// Parse the signal and property assignments, without evaluating expressions.
    /// # Errors
    /// Missing expression, malformed assignment, ambiguous property or invalid selector.
    pub fn parse(statement: &str) -> Result<Self> {
        ensure!(
            statement
                .split_ascii_whitespace()
                .next()
                .is_some_and(|command| command.eq_ignore_ascii_case(".GRAPH")),
            "expected .GRAPH declaration"
        );
        let fields = arguments(statement)?;
        let (expression, properties) = fields.split_first().context("missing graph expression")?;
        ensure!(
            !unquote(expression).is_empty() && expression != "=",
            "empty graph expression"
        );
        let (assignments, tail) = properties.as_chunks::<3>();
        ensure!(
            tail.is_empty(),
            "graph properties require name=value assignments"
        );
        let mut seen = BTreeSet::new();
        let mut settings = Vec::new();
        for [name, equals, value] in assignments {
            let name = name.to_ascii_lowercase();
            ensure!(
                equals == "=" && value != "=" && name != "=" && seen.insert(name.clone()),
                "malformed or duplicate graph property {name:?}"
            );
            settings.push(setting(&name, value)?);
        }
        let graph = Self {
            expression: expression.clone(),
            settings,
        };
        graph.validate_measurements()?;
        Ok(graph)
    }

    fn validate_measurements(&self) -> Result<()> {
        let mut measures = BTreeSet::new();
        let mut labels = BTreeSet::new();
        for setting in &self.settings {
            match setting {
                GraphSetting::Measure { index, .. } => ensure!(
                    measures.insert(*index),
                    "duplicate graph measurement index {index}"
                ),
                GraphSetting::MeasureLabel { index, .. } => ensure!(
                    labels.insert(*index),
                    "duplicate graph measurement label index {index}"
                ),
                _ => {}
            }
        }
        ensure!(
            measures.iter().copied().eq(0..measures.len()),
            "graph measurement indices must start at zero and be contiguous"
        );
        ensure!(
            labels.is_subset(&measures),
            "graph measurement label has no corresponding expression"
        );
        Ok(())
    }

    /// Fixed-probe identity, independent of presentation labels.
    #[must_use = "the identifier links post-processing to this curve"]
    pub fn user_id(&self) -> Option<&str> {
        self.settings.iter().find_map(|setting| match setting {
            GraphSetting::UserId { id } => Some(id.as_str()),
            _ => None,
        })
    }

    fn mask(&self) -> u8 {
        if self
            .settings
            .iter()
            .any(|setting| matches!(setting, GraphSetting::Disabled { value: true }))
        {
            return 0;
        }
        self.settings
            .iter()
            .find_map(|setting| match setting {
                GraphSetting::Analysis { analyses } => {
                    Some(analyses.iter().fold(0, |mask, kind| mask | kind.mask()))
                }
                _ => None,
            })
            .unwrap_or(ALL_GRAPH_ANALYSES)
    }

    /// Whether this enabled curve applies to a requested analysis family.
    #[must_use = "the selector controls whether the curve is generated"]
    pub fn applies_to(&self, analysis: AnalysisKind) -> bool {
        self.mask() & GraphAnalysis::for_request(analysis) != 0
    }

    fn measures(&self) -> bool {
        self.settings
            .iter()
            .any(|setting| matches!(setting, GraphSetting::Measure { .. }))
    }
}

/// Post-analysis command, retaining opaque scripts instead of executing them.
#[derive(Clone, Debug, Eq, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum PostProcessIntent {
    /// Known fixed-probe measurement command, linked by user identifier.
    ProbeMeasure {
        /// Graph user identifier.
        user_id: String,
        /// Encoded measurement argument, retaining field order and escaping.
        specification: String,
    },
    /// Arbitrary script. No numerical consumer may silently ignore it.
    Script {
        /// Original script token.
        script: String,
        /// Ordered original arguments.
        arguments: Vec<String>,
    },
}

impl PostProcessIntent {
    /// Parse the command and retain its original operands.
    /// # Errors
    /// Missing script, malformed or incomplete known probe measurement.
    pub fn parse(statement: &str) -> Result<Self> {
        ensure!(
            statement
                .split_ascii_whitespace()
                .next()
                .is_some_and(|command| command.eq_ignore_ascii_case(".POST_PROCESS")),
            "expected .POST_PROCESS declaration"
        );
        let fields = arguments(statement)?;
        let (script, args) = fields
            .split_first()
            .context("missing post-process script")?;
        ensure!(!unquote(script).is_empty(), "empty post-process script");
        if unquote(script).eq_ignore_ascii_case("probe_measure") {
            let [id, specification] = args else {
                anyhow::bail!(
                    "probe_measure requires a graph identifier and one encoded specification"
                );
            };
            let specification = nonempty(specification)?;
            ensure!(
                !specification
                    .split('|')
                    .next()
                    .unwrap_or_default()
                    .is_empty(),
                "missing probe measurement name"
            );
            Ok(Self::ProbeMeasure {
                user_id: nonempty(id)?,
                specification,
            })
        } else {
            Ok(Self::Script {
                script: script.clone(),
                arguments: args.to_vec(),
            })
        }
    }
}
