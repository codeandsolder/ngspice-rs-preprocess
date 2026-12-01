//! Preserve source device identity through one-to-many electrical lowering.
//! This is an emission inventory, not a terminal-current formula: a consumer
//! must bind each selected port using the actual elaborated topology.

use anyhow::{Context, Result, ensure};
use model_normalize_ngspice::{expanded_line_origins, linked_source::RootKind, source_statements};
use model_preprocess_command::{Resource, WorkBudget};
use serde::{Deserialize, Serialize};
use std::ops::Range;

/// Native electrical declarations emitted by a single linked source device.
#[derive(Clone, Debug, Eq, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct DeviceEmission {
    /// Actual emitted lexical definition, absent for root devices.
    pub scope: Option<String>,
    /// Source device token after lexical name resolution.
    pub source: String,
    /// Native declaration names in emission order, not inferred aliases.
    pub cards: Vec<String>,
}

struct Pending {
    emission: DeviceEmission,
    bytes: Range<usize>,
}

/// Source emission ranges in the original translation buffer.
#[derive(Default)]
pub(super) struct Capture(Vec<Pending>);

impl Capture {
    pub(super) fn record(
        &mut self,
        statement: &str,
        scope: &[String],
        bytes: Range<usize>,
        budget: &WorkBudget,
    ) -> Result<()> {
        let mut fields = statement.split_whitespace();
        let Some(source) = fields.next() else {
            return Ok(());
        };
        if !is_device(source) || fields.next().is_none() {
            return Ok(());
        }
        ensure!(scope.len() <= 1, "unexpected unflattened emitted scope");
        budget.charge(Resource::GeneratedNodes, 1)?;
        budget.charge(Resource::EmittedBytes, source.len())?;
        if let Some(name) = scope.first() {
            budget.charge(Resource::EmittedBytes, name.len())?;
        }
        self.0.push(Pending {
            emission: DeviceEmission {
                scope: scope.first().cloned(),
                source: source.to_owned(),
                cards: Vec::new(),
            },
            bytes,
        });
        Ok(())
    }

    pub(super) fn finish(
        mut self,
        original: &[u8],
        emitted: &[u8],
        inserted_lines: &[usize],
        prefix: usize,
        budget: &WorkBudget,
    ) -> Result<Vec<DeviceEmission>> {
        if self.0.is_empty() {
            return Ok(Vec::new());
        }
        budget.charge(Resource::ScannedBytes, original.len())?;
        let mut offsets = Vec::new();
        let mut offset = 0usize;
        for line in original.split_inclusive(|byte| *byte == b'\n') {
            budget.charge(Resource::GeneratedNodes, 1)?;
            offsets.push(offset);
            offset += line.len();
        }
        let origins = expanded_line_origins(original, inserted_lines, budget)?;
        let mut groups = self.0.iter_mut().peekable();
        let mut scope = Vec::new();
        let mut control = false;
        for row in source_statements(emitted, RootKind::Include, budget)? {
            let text = std::str::from_utf8(&row.text)?;
            let mut fields = text.split_whitespace();
            let Some(card) = fields.next() else { continue };
            if card.eq_ignore_ascii_case(".control") {
                control = true;
            } else if card.eq_ignore_ascii_case(".endc") {
                control = false;
            } else if !control && card.eq_ignore_ascii_case(".subckt") {
                budget.check_depth(scope.len().saturating_add(1))?;
                let name = fields.next().context("missing emitted definition name")?;
                budget.charge(Resource::EmittedBytes, name.len())?;
                scope.push(name.to_owned());
            } else if !control && card.eq_ignore_ascii_case(".ends") {
                ensure!(scope.pop().is_some(), "unmatched emitted .ends");
            } else if !control && is_device(card) {
                let index = row
                    .first_line
                    .checked_sub(1)
                    .context("invalid source line")?;
                let origin = origins
                    .as_ref()
                    .map_or(Some(row.first_line), |map| map.get(index).copied())
                    .context("missing expanded source line")?;
                let offset = *offsets
                    .get(origin - 1)
                    .context("missing original source line")?;
                let Some(offset) = offset.checked_sub(prefix) else {
                    continue;
                };
                while groups.peek().is_some_and(|group| group.bytes.end <= offset) {
                    groups.next();
                }
                if let Some(group) = groups.peek_mut()
                    && group.bytes.contains(&offset)
                    && scope.len() == usize::from(group.emission.scope.is_some())
                    && scope.last().map(String::as_str) == group.emission.scope.as_deref()
                {
                    budget.charge(Resource::GeneratedNodes, 1)?;
                    budget.charge(Resource::EmittedBytes, card.len())?;
                    group.emission.cards.push(card.to_owned());
                }
            }
        }
        Ok(self
            .0
            .into_iter()
            .map(|pending| pending.emission)
            .filter(|group| !group.cards.is_empty())
            .collect())
    }
}

fn is_device(name: &str) -> bool {
    name.trim_start_matches('!')
        .as_bytes()
        .first()
        .is_some_and(u8::is_ascii_alphabetic)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exact_emission_range_tracks_insertions_and_nested_definitions() -> Result<()> {
        let budget = WorkBudget::default();
        let banner = "* generated\n";
        let a = "Vsen in n 0\nRnative n out 1k\n";
        let b = "Eoriginal out 0 in 0 1\n";
        let original = format!("{banner}{a}{b}.end\n");
        let emitted = format!(
            "{banner}{a}.subckt hidden p n\nRinside p n 1k\n.ends hidden\nXreal out 0 hidden\n.end\n"
        );
        let mut capture = Capture::default();
        capture.record("Rsource in out 1k", &[], 0..a.len(), &budget)?;
        capture.record(
            "Esource out 0 in 0 1",
            &[],
            a.len()..a.len() + b.len(),
            &budget,
        )?;
        let result = capture.finish(
            original.as_bytes(),
            emitted.as_bytes(),
            &[4, 4, 4],
            banner.len(),
            &budget,
        )?;
        assert_eq!(result[0].cards, ["Vsen", "Rnative"]);
        assert_eq!(result[1].cards, ["Xreal"]);
        Ok(())
    }
}
