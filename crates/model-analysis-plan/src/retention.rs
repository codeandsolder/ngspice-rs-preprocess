//! Source retention intent, before resolving electrical occurrence identities.
//!
//! `SIMetrix` .KEEP uses source signal names, not native SPICE expressions.
//! Keep the name intact: the source naming configuration and physical
//! occurrence inventory must determine its voltage or terminal identity.
use anyhow::{Result, ensure};
use serde::{Deserialize, Serialize};

use crate::{AnalysisDialect, AnalysisPlan, Directive, Disposition, arguments};

/// Default retention policy switches shared by .KEEP and .OPTIONS.
#[derive(Clone, Copy, Debug, Eq, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum RetentionSwitch {
    /// Suppress child schematic signals.
    Top,
    /// Include non-hierarchical subcircuit signals.
    AllSubcircuits,
    /// Suppress default voltage retention.
    NoVoltage,
    /// Suppress default current retention.
    NoCurrent,
    /// Suppress default digital retention.
    NoDigital,
    /// Include internal device quantities.
    Internal,
}

/// Quantity class for a scoped group.
#[derive(Clone, Copy, Debug, Eq, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Quantity {
    /// Electrical node voltages.
    Voltage,
    /// Device terminal currents.
    Current,
    /// Digital signals.
    Digital,
}

/// A source-ordered selector. All names remain in the source namespace.
#[derive(Clone, Debug, Eq, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum RetentionSelector {
    /// A default-policy modifier, rather than a signal name.
    Switch {
        /// Original policy operation.
        policy: RetentionSwitch,
    },
    /// A quantity class at the lexical scope or at a relative subcircuit path.
    Group {
        /// Optional source subcircuit reference, not a flattened native name.
        subcircuit: Option<String>,
        /// Include descendant occurrences recursively.
        recursive: bool,
        /// Requested quantity class.
        quantity: Quantity,
    },
    /// Explicit wildcard selection in the source signal namespace.
    Wildcard {
        /// Source wildcard pattern (without the leading caret).
        pattern: String,
    },
    /// An exact source signal name; resolve its quantity and occurrence later.
    Signal {
        /// Unmodified source spelling, including any terminal separator.
        name: String,
    },
}

fn group(name: &str) -> Option<RetentionSelector> {
    let (subcircuit, suffix) = name
        .rsplit_once('.')
        .map_or((None, name), |(prefix, suffix)| {
            (Some(prefix.to_owned()), suffix)
        });
    let (recursive, kind) = suffix.strip_prefix("**").map_or_else(
        || suffix.strip_prefix('*').map(|kind| (false, kind)),
        |kind| Some((true, kind)),
    )?;
    let quantity = match kind.to_ascii_uppercase().as_str() {
        "V" => Quantity::Voltage,
        "I" => Quantity::Current,
        "D" => Quantity::Digital,
        _ => return None,
    };
    Some(RetentionSelector::Group {
        subcircuit,
        recursive,
        quantity,
    })
}

fn selector(name: String) -> Result<RetentionSelector> {
    ensure!(
        !name.is_empty() && name != "=",
        "empty or invalid retention selector"
    );
    if let Some(policy) = name.strip_prefix('/') {
        let policy = match policy.to_ascii_uppercase().as_str() {
            "TOP" => RetentionSwitch::Top,
            "SUBS" => RetentionSwitch::AllSubcircuits,
            "NOV" => RetentionSwitch::NoVoltage,
            "NOI" => RetentionSwitch::NoCurrent,
            "NODIG" => RetentionSwitch::NoDigital,
            "INTERNAL" => RetentionSwitch::Internal,
            _ => anyhow::bail!("unknown retention switch {name:?}"),
        };
        return Ok(RetentionSelector::Switch { policy });
    }
    if let Some(pattern) = name.strip_prefix('^') {
        ensure!(!pattern.is_empty(), "empty retention wildcard");
        return Ok(RetentionSelector::Wildcard {
            pattern: pattern.to_owned(),
        });
    }
    if let Some(group) = group(&name) {
        return Ok(group);
    }
    Ok(RetentionSelector::Signal { name })
}

/// Ordered .KEEP declaration.
#[derive(Clone, Debug, Eq, PartialEq, Serialize, Deserialize)]
pub struct RetentionIntent {
    /// Explicit retention requests in source order.
    pub selectors: Vec<RetentionSelector>,
}

impl RetentionIntent {
    /// Parse documented policy, group, wildcard and exact-name forms.
    /// # Errors
    /// Invalid command, empty selector list, malformed tokens or unknown switch.
    pub fn parse(statement: &str) -> Result<Self> {
        ensure!(
            statement
                .split_ascii_whitespace()
                .next()
                .is_some_and(|command| command.eq_ignore_ascii_case(".KEEP")),
            "expected .KEEP declaration"
        );
        let selectors = arguments(statement)?
            .into_iter()
            .map(selector)
            .collect::<Result<Vec<_>>>()?;
        ensure!(
            !selectors.is_empty(),
            ".KEEP requires a signal specification"
        );
        Ok(Self { selectors })
    }
}

/// Whether a canonical option name controls `SIMetrix` retention.
#[must_use = "retention options must reach the consumer rather than the electrical deck"]
pub fn is_option(name: &str) -> bool {
    matches!(
        name,
        "KEEPNONE"
            | "KEEPNOV"
            | "KEEPNOI"
            | "KEEPNOD"
            | "KEEPALL"
            | "KEEPTOP"
            | "KEEPALLACI"
            | "KEEPINTERNAL"
            | "KEEPSUBCKTDEPTH"
            | "KEEPQUOTAFACTOR"
    )
}

/// Validate that retained declarations cannot forge their source intent.
/// # Errors
/// Mismatched source statement, typed selector or disposition.
pub fn validate(plan: &AnalysisPlan) -> Result<()> {
    for entry in &plan.entries {
        let is_keep = entry.dialect == AnalysisDialect::Simetrix
            && (entry.command == ".KEEP"
                || entry
                    .statement
                    .split_ascii_whitespace()
                    .next()
                    .is_some_and(|command| command.eq_ignore_ascii_case(".KEEP")));
        if let Directive::Retention { intent } = &entry.directive {
            ensure!(
                is_keep
                    && entry.command == ".KEEP"
                    && entry.disposition == Disposition::RequiresBinding
                    && *intent == RetentionIntent::parse(&entry.statement)?,
                "inconsistent typed retention declaration at {:?}",
                entry.origin
            );
        } else {
            ensure!(
                !is_keep,
                "missing typed retention declaration at {:?}",
                entry.origin
            );
        }
        if entry.dialect == AnalysisDialect::Simetrix
            && let Directive::Options { settings } = &entry.directive
        {
            for setting in settings.iter().filter(|setting| is_option(&setting.name)) {
                ensure!(
                    setting.disposition == Disposition::RequiresBinding,
                    "retention option {} requires explicit binding at {:?}",
                    setting.name,
                    entry.origin
                );
            }
        }
    }
    Ok(())
}
