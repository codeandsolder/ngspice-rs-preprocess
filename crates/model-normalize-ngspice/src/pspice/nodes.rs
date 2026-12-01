//! `PSpice` keeps GND local inside subcircuits; native ngspice reserves it.
//! Only electrical operands are changed, not parameter or model identifiers.

use crate::{lexical, model_card::positional_prefix};
use anyhow::{Context, Result, ensure};
use serde::{Deserialize, Serialize};
use std::ops::Range;

pub(super) fn project_node(
    node: &str,
    generated: &str,
    local: bool,
    hierarchical: impl Fn(&str) -> bool,
) -> Option<String> {
    if local && node.eq_ignore_ascii_case("gnd") {
        Some(generated.to_owned())
    } else if hierarchical(node) {
        node.rsplit_once('.')
            .map(|(path, _)| format!("{path}.{generated}"))
    } else {
        None
    }
}

/// A named node is not necessarily local: explicit global declarations and
/// enclosing formal ports are resolved at occurrence binding.
#[derive(Clone, Copy, Debug, Eq, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum NodeKind {
    /// Ordinary named node, subject to normal hierarchy and port binding.
    Named,
    /// Implicit global reference (zero or a dollar-G-underscore name).
    Global,
    /// Fixed logic zero.
    LogicLow,
    /// Fixed logic one.
    LogicHigh,
    /// Fixed unknown logic value.
    LogicUnknown,
    /// A disconnected terminal; each occurrence is independent, not a net.
    NotConnected,
}

/// Source node reference, with original spelling and explicit special semantics.
#[derive(Clone, Debug, Eq, PartialEq, Serialize, Deserialize)]
pub struct NodeReference {
    /// Original source node spelling.
    pub name: String,
    /// Source naming semantics.
    pub kind: NodeKind,
}

impl NodeReference {
    /// Classify a source node without assigning a numerical voltage or row.
    ///
    /// # Errors
    /// Malformed node or an unqualified reserved digital constant.
    pub fn parse(name: &str) -> Result<Self> {
        ensure!(
            !name.is_empty()
                && !name.bytes().any(|byte| byte.is_ascii_whitespace())
                && !name.contains(['=', '(', ')', '{', '}', ',', '"', '\'']),
            "invalid PSpice node {name}"
        );
        let upper = name.to_ascii_uppercase();
        let kind = match upper.as_str() {
            "$D_HI" => NodeKind::LogicHigh,
            "$D_LO" => NodeKind::LogicLow,
            "$D_X" => NodeKind::LogicUnknown,
            "$D_NC" => NodeKind::NotConnected,
            "0" => NodeKind::Global,
            _ if upper.starts_with("$G_") => NodeKind::Global,
            _ if upper.starts_with("$D_") => {
                anyhow::bail!("unsupported reserved PSpice digital node {name}")
            }
            _ => NodeKind::Named,
        };
        Ok(Self {
            name: name.to_owned(),
            kind,
        })
    }
}

fn replace_nodes(
    text: &str,
    generated: &str,
    positions: impl Iterator<Item = Range<usize>>,
    local: bool,
    hierarchical: impl Fn(&str) -> bool,
    edits: &mut Vec<lexical::Edit>,
) {
    for span in positions {
        let node = &text[span.clone()];
        let replacement = project_node(node, generated, local, &hierarchical);
        if let Some(name) = replacement {
            edits.push((span, name.into_bytes()));
        }
    }
}

fn positional_nodes(text: &str) -> Result<Vec<Range<usize>>> {
    let (fields, _) = positional_prefix(text);
    let Some((first, _)) = fields.first() else {
        return Ok(Vec::new());
    };
    let lower = first.to_ascii_lowercase();
    let (skip, count) = match lower.as_str() {
        ".subckt" => (2, fields.len().saturating_sub(2)),
        _ if lower.starts_with('.') => return Ok(Vec::new()),
        _ => {
            let count = match lower.as_bytes()[0] {
                b'x' => fields.len().saturating_sub(2),
                b'r' | b'c' | b'l' | b'd' | b'v' | b'i' | b'b' | b'f' | b'h' | b'w' => 2,
                b'j' | b'z' | b'q' => 3,
                b'm' | b's' | b't' | b'o' => 4,
                b'e' | b'g' => {
                    let control = fields.get(3).map_or("", |(token, _)| *token);
                    if ["value", "table", "freq", "laplace", "vol", "cur"]
                        .iter()
                        .any(|word| control.eq_ignore_ascii_case(word))
                    {
                        2
                    } else if control.eq_ignore_ascii_case("poly") {
                        // POLY(n) has 2n additional node operands after
                        // the dimension; its outputs are handled separately.
                        let dimensions = fields
                            .get(4)
                            .context("missing PSpice POLY dimension")?
                            .0
                            .parse::<usize>()
                            .context("invalid PSpice POLY dimension")?;
                        let controls = dimensions
                            .checked_mul(2)
                            .context("PSpice POLY node count overflow")?;
                        ensure!(
                            fields.len() >= 5usize.saturating_add(controls),
                            "truncated PSpice POLY controls"
                        );
                        return Ok(fields
                            .iter()
                            .skip(1)
                            .take(2)
                            .chain(fields.iter().skip(5).take(controls))
                            .map(|(word, end)| end - word.len()..*end)
                            .collect());
                    } else {
                        4
                    }
                }
                b'k' => 0,
                _ => {
                    ensure!(
                        !fields
                            .iter()
                            .skip(1)
                            .any(|(word, _)| word.eq_ignore_ascii_case("gnd")),
                        "PSpice GND node on unsupported device {first}"
                    );
                    return Ok(Vec::new());
                }
            };
            (1, count)
        }
    };
    Ok(fields
        .iter()
        .skip(skip)
        .take(count)
        .map(|(word, end)| end - word.len()..*end)
        .collect())
}

fn probe_nodes(text: &str) -> Vec<Range<usize>> {
    let bytes = text.as_bytes();
    let mut result = Vec::new();
    for name in lexical::function_names(bytes, b"v", 0) {
        let rest = &text[name.end..];
        let Some(open) = rest.find('(').map(|offset| name.end + offset + 1) else {
            continue;
        };
        let Some(close) = text[open..].find(')').map(|offset| open + offset) else {
            continue;
        };
        let mut offset = open;
        for operand in text[open..close].split(',') {
            let trimmed = operand.trim();
            let start = offset + operand.len() - operand.trim_start().len();
            if !trimmed.is_empty() {
                result.push(start..start + trimmed.len());
            }
            offset += operand.len() + 1;
        }
    }
    result
}

// The physical projection emits code-model ports with explicit types.
fn code_model_analog_nodes(text: &str) -> Result<Vec<&str>> {
    let spans = lexical::waveform_tokens(text.as_bytes())?;
    ensure!(spans.len() >= 3, "missing code-model terminals");
    let mut fields = spans[1..spans.len() - 1]
        .iter()
        .map(|span| &text[span.clone()]);
    let mut nodes = Vec::new();
    while let Some(field) = fields.next() {
        let marker = field
            .strip_prefix('%')
            .context("unqualified physical code-model port")?;
        let end = marker.find(['(', '[']).unwrap_or(marker.len());
        let kind = &marker[..end];
        let operand = if end == marker.len() {
            fields.next().context("missing typed code-model operand")?
        } else {
            &marker[end..]
        };
        let operands = if let Some(group) = operand
            .strip_prefix('(')
            .and_then(|s| s.strip_suffix(')'))
            .or_else(|| operand.strip_prefix('[').and_then(|s| s.strip_suffix(']')))
        {
            group
        } else {
            operand
        };
        match kind.to_ascii_lowercase().as_str() {
            "d" | "vnam" => {}
            "v" | "vd" | "i" | "id" | "g" | "gd" => {
                for node in operands
                    .split(|c: char| c.is_ascii_whitespace() || c == ',')
                    .filter(|node| !node.is_empty())
                {
                    nodes.push(node.trim_start_matches('~'));
                }
            }
            _ => anyhow::bail!("unqualified code-model port type %{kind}"),
        }
    }
    Ok(nodes)
}

/// Electrical terminal operands and explicit voltage observations.
#[derive(Debug, Default)]
pub struct AnalogOperands<'a> {
    /// Actual physical terminal names, in statement order.
    pub terminals: Vec<&'a str>,
    /// Voltage-probe names; these may address a nested occurrence.
    pub probes: Vec<&'a str>,
}

/// Analog electrical operands of a normalized actual device row.
/// The optional BJT model boundary is supplied by the lexical model
/// resolver, avoiding any guess between a substrate node and a model name.
/// Includes explicit voltage probes in behavioral expressions.
/// X lines are handled by the actual-to-formal connection binder.
///
/// # Errors
/// Malformed card, missing model boundary, or unqualified code-model port.
pub fn analog_node_operands(
    text: &str,
    bjt_model_end: Option<usize>,
) -> Result<AnalogOperands<'_>> {
    let text = text.trim();
    let first = text.split_ascii_whitespace().next().unwrap_or_default();
    if first.is_empty() || first.starts_with('*') || first.starts_with(['x', 'X']) {
        return Ok(AnalogOperands::default());
    }
    if first.starts_with(['a', 'A']) {
        return Ok(AnalogOperands {
            terminals: code_model_analog_nodes(text)?,
            probes: Vec::new(),
        });
    }
    if first.starts_with('.')
        && !first.eq_ignore_ascii_case(".ic")
        && !first.eq_ignore_ascii_case(".nodeset")
    {
        return Ok(AnalogOperands::default());
    }
    let spans = if first.starts_with(['q', 'Q']) {
        let end = bjt_model_end.context("missing bound BJT model boundary")?;
        let (fields, _) = positional_prefix(&text[..end]);
        ensure!(
            matches!(fields.len(), 5 | 6),
            "invalid bound BJT model boundary"
        );
        fields
            .iter()
            .skip(1)
            .take(fields.len() - 2)
            .map(|(node, end)| end - node.len()..*end)
            .collect()
    } else {
        positional_nodes(text)?
    };
    Ok(AnalogOperands {
        terminals: spans.into_iter().map(|span| &text[span]).collect(),
        probes: probe_nodes(text)
            .into_iter()
            .map(|span| &text[span])
            .collect(),
    })
}

pub(super) fn implicit_global(node: &str) -> bool {
    node.get(..3)
        .is_some_and(|prefix| prefix.eq_ignore_ascii_case("$G_"))
}

/// Rewrite only electrical node operands; reserved global names never become
/// native dollar comments or accidental local subcircuit nodes.
pub(super) fn rewrite_globals(
    text: &str,
    control: bool,
    mut resolve: impl FnMut(&str) -> Result<String>,
) -> Result<String> {
    if !text
        .as_bytes()
        .windows(3)
        .any(|w| w.eq_ignore_ascii_case(b"$G_"))
    {
        return Ok(text.to_owned());
    }
    let first = text.split_ascii_whitespace().next().unwrap_or_default();
    let mut spans = if control {
        Vec::new()
    } else if first.eq_ignore_ascii_case(".global") {
        positional_prefix(text)
            .0
            .iter()
            .skip(1)
            .map(|(word, end)| end - word.len()..*end)
            .collect()
    } else {
        positional_nodes(text)?
    };
    spans.extend(probe_nodes(text));
    // Both the positional and voltage-probe scanners can identify the
    // same operand in generated expression syntax.
    spans.sort_unstable_by_key(|span| (span.start, span.end));
    spans.dedup();
    let mut edits = Vec::new();
    for span in spans {
        let node = &text[span.clone()];
        if implicit_global(node) {
            edits.push((span, resolve(node)?.into_bytes()));
        }
    }
    Ok(String::from_utf8(
        lexical::apply_edits(text.as_bytes(), edits).unwrap_or_else(|| text.as_bytes().to_vec()),
    )?)
}

pub(super) fn rewrite(
    text: &str,
    local: bool,
    generated: &str,
    control: bool,
    hierarchical: impl Fn(&str) -> bool,
) -> Result<String> {
    if !text
        .as_bytes()
        .windows(3)
        .any(|w| w.eq_ignore_ascii_case(b"gnd"))
    {
        return Ok(text.to_owned());
    }
    let mut edits = Vec::new();
    if local && !control {
        replace_nodes(
            text,
            generated,
            positional_nodes(text)?.into_iter(),
            local,
            |_| false,
            &mut edits,
        );
    }
    replace_nodes(
        text,
        generated,
        probe_nodes(text).into_iter(),
        local,
        hierarchical,
        &mut edits,
    );
    // Positional syntax and probe syntax are disjoint for supported cards.
    edits.sort_by_key(|(span, _)| span.start);
    ensure!(
        edits
            .windows(2)
            .all(|pair| pair[0].0.end <= pair[1].0.start),
        "overlapping PSpice electrical operand spans"
    );
    Ok(String::from_utf8(
        lexical::apply_edits(text.as_bytes(), edits).unwrap_or_else(|| text.as_bytes().to_vec()),
    )?)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn physical_operands_exclude_model_names_and_branch_references() -> Result<()> {
        let row = "Q1 c b e substrate model AREA=2";
        let operands = analog_node_operands(row, row.find(" AREA"))?;
        assert_eq!(operands.terminals, ["c", "b", "e", "substrate"]);
        let row = "Q1 c b e model AREA=2";
        assert_eq!(
            analog_node_operands(row, row.find(" AREA"))?.terminals,
            ["c", "b", "e"]
        );
        let operands = analog_node_operands("A1 %gd(c 0) %gd(out hi) model", None)?;
        assert_eq!(operands.terminals, ["c", "0", "out", "hi"]);
        let operands = analog_node_operands("A1 %vnam(Vsense) %vd(p n) %d(q) model", None)?;
        assert_eq!(operands.terminals, ["p", "n"]);
        let operands = analog_node_operands("B1 out 0 V={V(X1.internal)-V(p,n)+I(Vsense)}", None)?;
        assert_eq!(operands.terminals, ["out", "0"]);
        assert_eq!(operands.probes, ["X1.internal", "p", "n"]);
        Ok(())
    }
}
