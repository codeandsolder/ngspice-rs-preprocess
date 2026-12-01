//! Locate scalar expressions in source cards before lowering dialect operators.
//!
//! Reuse the parameter-expression parser; never rewrite a positional node,
//! model or device identifier as arithmetic.

use crate::{
    expression_start, lexical,
    model_card::parse_model_card,
    param_expression::{LtspicePhase, lower_ltspice_if_needed, ltspice_runtime_reference},
};
use anyhow::{Context, Result, ensure};
use model_preprocess_command::{Resource, WorkBudget};
use std::{collections::BTreeSet, ops::Range};

pub(super) fn needs_lowering(text: &[u8]) -> bool {
    text.windows(2).any(|pair| matches!(pair, b"**" | b"=="))
        || text.iter().any(|byte| {
            matches!(
                byte,
                b'^' | b'&' | b'|' | b'!' | b'~' | b'%' | b'?' | b'<' | b'>'
            )
        })
}

const fn identifier(byte: u8) -> bool {
    byte.is_ascii_alphanumeric() || matches!(byte, b'_' | b'$' | b'#' | b'.')
}

/// Split a scalar/assignment list at top-level assignment keys, not at
/// comparison operators or '=' within a balanced expression.
fn assignment_ranges(text: &[u8], start: usize, end: usize) -> Result<Vec<Range<usize>>> {
    let mut balanced = lexical::Balanced::default();
    let mut boundaries = Vec::new();
    for index in start..end {
        let byte = text[index];
        if byte == b'='
            && balanced.top_level()
            && !matches!(
                text.get(index.wrapping_sub(1)),
                Some(b'=' | b'!' | b'<' | b'>')
            )
            && text.get(index + 1) != Some(&b'=')
        {
            let prefix = text[start..index].trim_ascii_end();
            let key_end = start + prefix.len();
            let key_start = prefix
                .iter()
                .rposition(|byte| !identifier(*byte))
                .map_or(start, |offset| start + offset + 1);
            ensure!(key_start < key_end, "missing LTspice assignment key");
            boundaries.push((key_start, index + 1));
        }
        balanced.advance(byte)?;
    }
    balanced.finish()?;
    let mut ranges = Vec::new();
    let mut value_start = start;
    for (key, value) in boundaries {
        if key > value_start {
            ranges.push(value_start..key);
        }
        value_start = value;
    }
    if value_start < end {
        ranges.push(value_start..end);
    }
    Ok(ranges)
}

fn trimmed_span(text: &[u8], span: Range<usize>) -> Range<usize> {
    let source = &text[span.clone()];
    let start = span.start + source.len() - source.trim_ascii_start().len();
    let end = start + source.trim_ascii().len();
    start..end
}

/// A source field can contain a native waveform or flags alongside a
/// braced parameter expression. Preserve that outer grammar and rewrite
/// only complete balanced parameter groups where possible.
pub(super) fn braced_ranges(text: &[u8], span: Range<usize>) -> Result<Vec<Range<usize>>> {
    let mut groups = Vec::new();
    let mut balanced = lexical::Balanced::default();
    let mut begin = None;
    for index in span {
        let byte = text[index];
        if balanced.top_level() && matches!(byte, b'{' | b'\'') {
            begin = Some(index);
        }
        balanced.advance(byte)?;
        if balanced.top_level()
            && let Some(start) = begin.take()
        {
            groups.push(start..index + 1);
        }
    }
    balanced.finish()?;
    Ok(groups)
}

fn rewrite_expression(
    statement: &lexical::Statement,
    span: Range<usize>,
    edits: &mut Vec<lexical::Edit>,
    mut runtime: bool,
    mark_runtime: bool,
    target: super::NumericTarget,
    budget: &WorkBudget,
) -> Result<()> {
    let text = &statement.text;
    let mut span = trimmed_span(text, span);
    if span.is_empty()
        || super::functions::is_phase_selection(std::str::from_utf8(&text[span.clone()])?, budget)?
    {
        return Ok(());
    }
    // Preserve outer parameter quoting rather than converting its evaluation
    // phase to ordinary runtime parentheses.
    let prepared_runtime = runtime && target == super::NumericTarget::Prepared;
    if matches!(text[span.start], b'{' | b'\'')
        && braced_ranges(text, span.clone())?.as_slice() == [span.clone()]
        && !prepared_runtime
    {
        span.start += 1;
        span.end -= 1;
        runtime = runtime && ltspice_runtime_reference(&text[span.clone()]);
    }
    let force = needs_lowering(&text[span.clone()]);
    let raw = std::str::from_utf8(&text[span.clone()])?;
    if !(force
        || raw.bytes().any(|byte| byte.is_ascii_digit())
        || prepared_runtime && (mark_runtime || raw.contains('{')))
    {
        return Ok(());
    }
    let phase = if prepared_runtime {
        if mark_runtime {
            LtspicePhase::PreparedRuntime
        } else {
            LtspicePhase::PreparedRuntimeField
        }
    } else if runtime {
        LtspicePhase::Runtime
    } else {
        LtspicePhase::Static
    };
    match lower_ltspice_if_needed(raw, phase, force, budget) {
        Ok(Some(lowered)) => lexical::replace_span(statement, span, lowered.as_bytes(), edits),
        Ok(None) => {}
        Err(error) => {
            budget.check()?;
            if error
                .downcast_ref::<super::numeric::NumericRangeError>()
                .is_some()
            {
                return Err(error);
            }
            if !force {
                // A positional value/flag list is not one expression. Only
                // complete scalar fields can be lowered independently.
                let fields = lexical::tokens(raw.as_bytes())?;
                if fields.len() > 1 {
                    for field in fields {
                        rewrite_expression(
                            statement,
                            span.start + field.start..span.start + field.end,
                            edits,
                            runtime,
                            false,
                            target,
                            budget,
                        )?;
                    }
                }
                return Ok(());
            }
            let groups = braced_ranges(text, span.clone())?;
            let mut outside = span.start;
            for group in &groups {
                ensure!(
                    !needs_lowering(&text[outside..group.start]),
                    "line {}: LTspice scalar expression {raw:?}: {error}",
                    statement.line
                );
                outside = group.end;
            }
            ensure!(
                !groups.is_empty() && !needs_lowering(&text[outside..span.end]),
                "line {}: LTspice scalar expression {raw:?}: {error}",
                statement.line
            );
            for group in groups {
                rewrite_expression(statement, group, edits, false, false, target, budget)?;
            }
        }
    }
    Ok(())
}

fn rewrite_physical_field(
    statement: &lexical::Statement,
    span: Range<usize>,
    edits: &mut Vec<lexical::Edit>,
    target: super::NumericTarget,
    budget: &WorkBudget,
) -> Result<()> {
    let span = trimmed_span(&statement.text, span);
    let raw = std::str::from_utf8(&statement.text[span.clone()])?;
    match super::numeric::physical_field(raw, target, budget)? {
        Some(std::borrow::Cow::Owned(replacement)) => {
            budget.charge(Resource::EmittedBytes, replacement.len())?;
            lexical::replace_span(statement, span, replacement.as_bytes(), edits);
            Ok(())
        }
        Some(std::borrow::Cow::Borrowed(_)) => Ok(()),
        None => rewrite_expression(statement, span, edits, false, false, target, budget),
    }
}

// A macro body has no independent substitution boundary. Both its literals
// and nested grouping braces acquire the phase of the eventual call.
fn rewrite_macro(
    statement: &lexical::Statement,
    start: usize,
    runtime: bool,
    target: super::NumericTarget,
    edits: &mut Vec<lexical::Edit>,
    budget: &WorkBudget,
) -> Result<()> {
    let span = super::functions::body_span(&statement.text, start);
    let raw = std::str::from_utf8(&statement.text[span.clone()])?;
    let phase = if runtime {
        if target == super::NumericTarget::Prepared {
            LtspicePhase::PreparedRuntimeMacro
        } else {
            LtspicePhase::RuntimeMacro
        }
    } else {
        LtspicePhase::StaticMacro
    };
    let force = needs_lowering(raw.as_bytes()) || raw.contains('{');
    let lowered = match lower_ltspice_if_needed(raw, phase, force, budget) {
        Ok(lowered) => lowered,
        Err(error) if target == super::NumericTarget::Prepared => {
            budget.check()?;
            let alternative = if runtime {
                LtspicePhase::StaticMacro
            } else {
                LtspicePhase::RuntimeMacro
            };
            let alternate = crate::param_expression::lower_ltspice(raw, alternative, budget)
                .with_context(|| {
                    format!("invalid macro in both LTspice numeric phases: {error:#}")
                })?;
            Some(format!(
                "{}({alternate})",
                crate::native_scalar::LTSPICE_INVALID_PHASE
            ))
        }
        Err(error) => return Err(error),
    };
    if let Some(lowered) = lowered {
        lexical::replace_span(statement, span, lowered.as_bytes(), edits);
    }
    Ok(())
}

// A controlled-source gain and a B-source multiplicity are scalar fields,
// not runtime laws. Preserve their original physical-field grammar.
fn behavioural_law(keyword: &[u8], text: &[u8], span: &Range<usize>) -> bool {
    let before = text[..span.start].trim_ascii_end();
    let key = before.strip_suffix(b"=").map(|prefix| {
        let prefix = prefix.trim_ascii_end();
        let start = prefix
            .iter()
            .rposition(|byte| !identifier(*byte))
            .map_or(0, |i| i + 1);
        &prefix[start..]
    });
    let named = |names: &[&[u8]]| {
        key.is_some_and(|key| names.iter().any(|name| key.eq_ignore_ascii_case(name)))
    };
    match keyword.first() {
        Some(b'b') => named(&[b"v", b"i"]),
        Some(b'e'..=b'h') => named(&[b"value", b"vol", b"cur"]),
        Some(b'r' | b'c' | b'l') => {
            named(&[b"charge"]) || ltspice_runtime_reference(&text[span.clone()])
        }
        _ => false,
    }
}

fn rewrite_card(
    statement: &lexical::Statement,
    first: &[u8],
    static_macros: &BTreeSet<Vec<u8>>,
    target: super::NumericTarget,
    edits: &mut Vec<lexical::Edit>,
    budget: &WorkBudget,
) -> Result<()> {
    let text = &statement.text;
    let Some(start) = expression_start(text, first)? else {
        return Ok(());
    };
    let lower = first.to_ascii_lowercase();
    match lower.as_slice() {
        b".func" => {
            let runtime =
                !static_macros.contains(&text[super::functions::name(text)?].to_ascii_uppercase());
            rewrite_macro(statement, start, runtime, target, edits, budget)
        }
        b".if" | b".elseif" => rewrite_expression(
            statement,
            start..text.len(),
            edits,
            false,
            false,
            target,
            budget,
        ),
        b".model" => {
            let model = parse_model_card(std::str::from_utf8(text)?, statement.line, &[])?;
            for field in model.parameters {
                if let Some(span) = field.span.value {
                    rewrite_physical_field(statement, span, edits, target, budget)?;
                }
            }
            Ok(())
        }
        _ => {
            for span in assignment_ranges(text, start, text.len())? {
                let physical = lower.first().is_some_and(|byte| {
                    matches!(
                        byte,
                        b'r' | b'c'
                            | b'l'
                            | b'd'
                            | b'j'
                            | b'q'
                            | b'm'
                            | b's'
                            | b'w'
                            | b't'
                            | b'o'
                            | b'u'
                            | b'k'
                            | b'z'
                    )
                });
                if physical {
                    let span = trimmed_span(text, span.clone());
                    let fields = lexical::tokens(&text[span.clone()])?;
                    if !fields.is_empty()
                        && fields.iter().all(|field| {
                            let raw = &text[span.start + field.start..span.start + field.end];
                            !ltspice_runtime_reference(raw)
                                && (fields.len() == 1
                                    || raw
                                        .first()
                                        .is_some_and(|byte| matches!(byte, b'{' | b'\'' | b'"'))
                                    || raw.iter().all(|byte| identifier(*byte))
                                    || std::str::from_utf8(raw).is_ok_and(|word| {
                                        crate::param_expression::parse_ltspice_numeric_field(word)
                                            .is_ok()
                                    }))
                        })
                    {
                        for field in fields {
                            rewrite_physical_field(
                                statement,
                                span.start + field.start..span.start + field.end,
                                edits,
                                target,
                                budget,
                            )?;
                        }
                        continue;
                    }
                }
                let mark_runtime = behavioural_law(&lower, text, &span);
                rewrite_expression(
                    statement,
                    span,
                    edits,
                    !matches!(lower.first(), Some(b'.' | b'x' | b'v' | b'i')),
                    mark_runtime,
                    target,
                    budget,
                )?;
            }
            Ok(())
        }
    }
}

const fn delimited_value(text: &[u8]) -> bool {
    matches!(text.first(), Some(b'{' | b'\''))
}

/// Return the position of a VALUE keyword and whether it lacks its separator.
/// The lexer keeps adjacent balanced expressions in the keyword's token.
fn value_keyword(
    text: &[u8],
    fields: &[Range<usize>],
    index: usize,
) -> Option<(Range<usize>, bool)> {
    let field = fields.get(index)?;
    let raw = &text[field.clone()];
    let key = raw.get(..b"VALUE".len())?;
    if !key.eq_ignore_ascii_case(b"VALUE") {
        return None;
    }
    let keyword = field.start..field.start + key.len();
    let tail = &raw[key.len()..];
    if delimited_value(tail) {
        return Some((keyword, true));
    }
    if !tail.is_empty() {
        return None;
    }
    let next = &text[fields.get(index + 1)?.clone()];
    if delimited_value(next) {
        Some((keyword, true))
    } else if next == b"=" && delimited_value(&text[fields.get(index + 2)?.clone()]) {
        Some((keyword, false))
    } else {
        None
    }
}

fn grouped_output(text: &[u8], fields: &[Range<usize>]) -> Result<Option<Range<usize>>> {
    let Some(field) = fields.get(1) else {
        return Ok(None);
    };
    let raw = &text[field.clone()];
    let Some(inner) = raw
        .strip_prefix(b"(")
        .and_then(|tail| tail.strip_suffix(b")"))
    else {
        return Ok(None);
    };
    // Parenthesized output terminals are whitespace-separated in LTspice.
    // Do not admit malformed pairs or reinterpret a general expression.
    if lexical::tokens(inner)?.len() == 2
        && !inner
            .iter()
            .any(|byte| matches!(byte, b',' | b'=' | b'(' | b')' | b'{' | b'}' | b'\'' | b'"'))
    {
        Ok(Some(field.clone()))
    } else {
        Ok(None)
    }
}

/// Canonicalize a qualified VALUE law without interpreting ordinary linear
/// control nodes named VALUE as nonlinear forms. Grouped output terminals
/// must be flattened before the native controlled-source grammar sees them.
pub(super) fn normalize_value_forms(
    body: &[u8],
    origins: &[usize],
    dialects: crate::SourceDialects<'_>,
    budget: &WorkBudget,
) -> Result<Option<Vec<u8>>> {
    budget.charge(Resource::ScannedBytes, body.len())?;
    let mut edits = Vec::new();
    let mut control = false;
    for statement in lexical::statements(body)? {
        budget.charge(Resource::Statements, 1)?;
        let text = &statement.text;
        let first = text
            .split(u8::is_ascii_whitespace)
            .next()
            .unwrap_or_default();
        if first.eq_ignore_ascii_case(b".control") {
            control = true;
        } else if first.eq_ignore_ascii_case(b".endc") {
            control = false;
        }
        if control
            || !first
                .first()
                .is_some_and(|byte| matches!(byte.to_ascii_lowercase(), b'e' | b'g'))
            || dialects.at_mapped(origins, statement.line)?
                != crate::linked_source::SourceDialect::Ltspice
        {
            continue;
        }
        let fields = lexical::tokens(text)?;
        let grouped = grouped_output(text, &fields)?;
        let index = if grouped.is_some() { 2 } else { 3 };
        if let Some((keyword, assignmentless)) = value_keyword(text, &fields, index) {
            let mut replacements = Vec::new();
            if assignmentless {
                replacements.push((keyword, b"VALUE=".to_vec()));
            }
            if let Some(group) = grouped {
                replacements.extend([
                    (group.start..group.start + 1, Vec::new()),
                    (group.end - 1..group.end, Vec::new()),
                ]);
            }
            if !replacements.is_empty() {
                lexical::replace_spans(&statement, body, &replacements, &mut edits);
            }
        }
    }
    lexical::apply_budgeted_edits(body, edits, budget)
}

pub(super) fn rewrite(
    body: &[u8],
    origins: &[usize],
    dialects: crate::SourceDialects<'_>,
    static_macros: &BTreeSet<Vec<u8>>,
    lowered_parameters: &BTreeSet<Vec<u8>>,
    target: super::NumericTarget,
    budget: &WorkBudget,
) -> Result<Option<Vec<u8>>> {
    budget.charge(Resource::ScannedBytes, body.len())?;
    let mut edits = Vec::new();
    let mut control = false;
    for statement in lexical::statements(body)? {
        budget.charge(Resource::Statements, 1)?;
        let first = statement
            .text
            .split(u8::is_ascii_whitespace)
            .next()
            .unwrap_or_default();
        if first.eq_ignore_ascii_case(b".control") {
            control = true;
        } else if first.eq_ignore_ascii_case(b".endc") {
            control = false;
            continue;
        }
        if !control
            && dialects.at_mapped(origins, statement.line)?
                == crate::linked_source::SourceDialect::Ltspice
        {
            // The waveform pass owns the physical source grammar. Its
            // synthesized scalar declarations already contain native
            // arithmetic, but remain eligible for macro/intrinsic binding.
            if first
                .first()
                .is_some_and(|byte| matches!(byte, b'v' | b'V' | b'i' | b'I'))
            {
                continue;
            }
            if first.eq_ignore_ascii_case(b".param") && !lowered_parameters.is_empty() {
                let fields = lexical::tokens(&statement.text)?;
                if fields.get(1).is_some_and(|field| {
                    lowered_parameters.contains(&statement.text[field.clone()].to_ascii_uppercase())
                }) {
                    continue;
                }
            }
            rewrite_card(&statement, first, static_macros, target, &mut edits, budget)
                .with_context(|| dialects.describe_mapped(origins, statement.line))?;
        }
    }
    lexical::apply_budgeted_edits(body, edits, budget)
}

/// Classify all table call sites in one statement. Precompute disjoint
/// parameter groups so repeated calls do not rescan the entire card.
pub(super) enum TablePhases {
    Static,
    Runtime,
    Groups(Vec<Range<usize>>),
}

impl TablePhases {
    pub(super) fn new(text: &[u8], start: usize, budget: &WorkBudget) -> Result<Self> {
        let first = text
            .split(u8::is_ascii_whitespace)
            .next()
            .unwrap_or_default();
        if [
            b".param".as_slice(),
            b".subckt",
            b".model",
            b".if",
            b".elseif",
        ]
        .iter()
        .any(|keyword| first.eq_ignore_ascii_case(keyword))
            || first
                .first()
                .is_some_and(|byte| byte.eq_ignore_ascii_case(&b'x'))
        {
            return Ok(Self::Static);
        }
        if first.eq_ignore_ascii_case(b".func") {
            return Ok(Self::Runtime);
        }
        let mut static_ranges = Vec::new();
        for group in lexical::parameter_groups(text, start..text.len(), budget)? {
            let raw = &text[group.clone()];
            budget.charge(Resource::EvaluationSteps, raw.len())?;
            if !super::functions::is_phase_selection(std::str::from_utf8(raw)?, budget)?
                && !ltspice_runtime_reference(raw)
            {
                static_ranges.push(group);
            }
        }
        // Explicit prepared substitution arguments remain static even if a
        // discarded macro argument contains an electrical reference.
        for call in lexical::function_names(text, b"ltspice_substitute", start) {
            static_ranges.push(lexical::call_span(text, call, budget)?);
        }
        static_ranges.sort_unstable_by_key(|range| range.start);
        let mut disjoint: Vec<Range<usize>> = Vec::new();
        for range in static_ranges {
            if let Some(last) = disjoint.last_mut()
                && range.start <= last.end
            {
                last.end = last.end.max(range.end);
            } else {
                disjoint.push(range);
            }
        }
        Ok(Self::Groups(disjoint))
    }

    pub(super) fn is_static(&self, call: usize) -> bool {
        match self {
            Self::Static => true,
            Self::Runtime => false,
            Self::Groups(groups) => {
                let index = groups.partition_point(|range| range.end <= call);
                groups.get(index).is_some_and(|range| range.contains(&call))
            }
        }
    }
}

/// Annotate source electrical current reads after scalar/operator lowering
/// and macro specialization. Native elaboration resolves each occurrence's
/// actual branch or sampled port; display directives are not electrical reads.
pub(super) fn project_current_reads(
    body: &[u8],
    origins: &[usize],
    dialects: crate::SourceDialects<'_>,
    budget: &WorkBudget,
) -> Result<Option<Vec<u8>>> {
    budget.charge(Resource::ScannedBytes, body.len())?;
    let mut edits = Vec::new();
    let mut control = false;
    for statement in lexical::statements(body)? {
        budget.charge(Resource::Statements, 1)?;
        let text = &statement.text;
        let first = text
            .split(u8::is_ascii_whitespace)
            .next()
            .unwrap_or_default();
        if first.eq_ignore_ascii_case(b".control") {
            control = true;
        } else if first.eq_ignore_ascii_case(b".endc") {
            control = false;
            continue;
        }
        if dialects.at_mapped(origins, statement.line)?
            != crate::linked_source::SourceDialect::Ltspice
            || control
            || !(first.eq_ignore_ascii_case(b".func")
                || first.first().is_some_and(|byte| {
                    matches!(
                        byte.to_ascii_lowercase(),
                        b'b' | b'r' | b'c' | b'l' | b'e' | b'g' | b'f' | b'h' | b'v' | b'i'
                    )
                }))
        {
            continue;
        }
        let Some(start) = expression_start(text, first)? else {
            continue;
        };
        for call in lexical::function_names(text, b"i", start) {
            let tail = &text[call.end..];
            let after_space = tail.trim_ascii_start();
            let Some(argument) = after_space.strip_prefix(b"(") else {
                continue;
            };
            let Some(close) = argument.iter().position(|byte| *byte == b')') else {
                continue;
            };
            let target = argument[..close].trim_ascii();
            // The current grammar names a single device, possibly supplied
            // through a function formal; don't reinterpret a malformed call.
            if target.is_empty()
                || target
                    .iter()
                    .any(|byte| byte.is_ascii_whitespace() || matches!(byte, b',' | b'('))
            {
                continue;
            }
            let end = text.len() - argument.len() + close;
            lexical::replace_span(&statement, call, b"branch_or_sampled_current(i", &mut edits);
            lexical::replace_span(&statement, end..end + 1, b"))", &mut edits);
        }
    }
    lexical::apply_budgeted_edits(body, edits, budget)
}

#[cfg(test)]
mod current_read_tests {
    use super::*;
    use anyhow::Context;

    #[test]
    fn current_reads_preserve_runtime_roles_and_macro_formals() -> Result<()> {
        let input = b".func read(x) {I(x)}\n.func fixed() {0*I(V1)}\nB1 b 0 V=read(C1)+fixed()+I( x1::vdrive )\nB2 c 0 I=I(R1)\nB3 d 0 V=I(\n+ C2)\nF1 e 0 V1 1\n.save I(C1) I(V1)\n.meas tran test FIND I(C1) AT=1m\n.control\nprint I(V1)\n.endc\n";
        let output = project_current_reads(
            input,
            &(1..=input.split_inclusive(|byte| *byte == b'\n').count()).collect::<Vec<_>>(),
            crate::SourceDialects::Uniform(crate::linked_source::SourceDialect::Ltspice),
            &WorkBudget::default(),
        )?
        .context("missing current policy")?;
        let text = std::str::from_utf8(&output)?;
        for expected in [
            ".func read(x) {branch_or_sampled_current(i(x))}",
            ".func fixed() {0*branch_or_sampled_current(i(V1))}",
            "branch_or_sampled_current(i( x1::vdrive ))",
            "I=branch_or_sampled_current(i(R1))",
            "V=branch_or_sampled_current(i(\n+ C2))",
            "F1 e 0 V1 1",
            ".save I(C1) I(V1)",
            ".meas tran test FIND I(C1) AT=1m",
            "print I(V1)",
        ] {
            ensure!(text.contains(expected), "{text}: missing {expected}");
        }
        ensure!(
            input.split_inclusive(|byte| *byte == b'\n').count()
                == output.split_inclusive(|byte| *byte == b'\n').count()
        );
        Ok(())
    }
}

#[cfg(test)]
mod value_form_tests {
    use super::*;
    use crate::{
        SourceDialects,
        linked_source::{RootKind, SourceDialect},
    };

    #[test]
    fn assignmentless_laws_match_explicit_laws_in_both_numeric_targets() -> Result<()> {
        let input = "title\n.param p=.3\n.func adjust(x) {x+.3}\nE1 a 0 VaLuE {if(v(in)>0,adjust(v(in)),{p})}\nG1 b 0 VALUE 'if(i(Vsense)>0,2m,1m)'\nE2 c 0 VALUE\n+ {if(v(in)>0,2,0)}\nG2 d 0 VALUE {if(v(in)>0,2m,1m)} m=2\nElinear e 0 VALUE 0 {2**2}\nGlinear f 0 VOL 0 {2**2}\nEcompact (g 0) VALUE{if(v(in)>0,2,0)}\nGcompact (h 0) VALUE'if(v(in)>0,2m,1m)'\n.end\n";
        let explicit = input
            .replace("VaLuE {", "VALUE= {")
            .replace("VALUE '", "VALUE= '")
            .replace("VALUE\n+", "VALUE=\n+")
            .replace("VALUE {", "VALUE= {")
            .replace("(g 0) VALUE{", "g 0 VALUE={")
            .replace("(h 0) VALUE'", "h 0 VALUE='");
        for target in [
            super::super::NumericTarget::Portable,
            super::super::NumericTarget::Prepared,
        ] {
            let normalize = |text: &str| {
                crate::normalize_selected(
                    text.as_bytes(),
                    RootKind::Deck,
                    SourceDialects::Uniform(SourceDialect::Ltspice),
                    None,
                    None,
                    target,
                    &WorkBudget::default(),
                )
            };
            let implicit = normalize(input)?;
            let explicit = normalize(&explicit)?;
            ensure!(
                implicit.model.bytes == explicit.model.bytes,
                "assignmentless law diverged from explicit law:\n{}\n{}",
                String::from_utf8_lossy(&implicit.model.bytes),
                String::from_utf8_lossy(&explicit.model.bytes)
            );
            ensure!(
                implicit.input_lines == explicit.input_lines,
                "source mapping changed"
            );
            let output = std::str::from_utf8(&implicit.model.bytes)?;
            ensure!(
                output.contains("branch_or_sampled_current(i(Vsense))"),
                "{output}"
            );
            ensure!(output.contains("Elinear e 0 VALUE 0"), "{output}");
            ensure!(output.contains("Glinear f 0 VOL 0"), "{output}");
        }
        Ok(())
    }

    #[test]
    fn compact_and_grouped_forms_preserve_expression_and_terminal_identity() -> Result<()> {
        let input = b"E1 (out 0) VaLuE{if(v(in)>0,2,0)}\nG1 (other\n+ 0) VALUE'2m'\nE2 (third 0) VALUE={3}\nG2 (fourth,0) VALUE {2m}\nE3 out 0 VALUE IF(v(in)>0,2,0)\nE4 (p=) VALUE {2}\nE5 (bus[1] 0) VALUE = {3}\n";
        let origins =
            (1..=input.split_inclusive(|byte| *byte == b'\n').count()).collect::<Vec<_>>();
        let output = normalize_value_forms(
            input,
            &origins,
            SourceDialects::Uniform(SourceDialect::Ltspice),
            &WorkBudget::default(),
        )?
        .context("missing VALUE normalization")?;
        assert_eq!(output, b"E1 out 0 VALUE={if(v(in)>0,2,0)}\nG1 other\n+ 0 VALUE='2m'\nE2 third 0 VALUE={3}\nG2 (fourth,0) VALUE {2m}\nE3 out 0 VALUE IF(v(in)>0,2,0)\nE4 (p=) VALUE {2}\nE5 bus[1] 0 VALUE = {3}\n");
        Ok(())
    }

    #[test]
    fn value_form_projection_respects_source_dialect_and_card_boundaries() -> Result<()> {
        let input = b"E1 a 0 VALUE {v(in)}\nG1 b 0 VALUE 'v(in)'\nE2 c 0 VALUE\n+ {v(in)}\nE3 d 0 VALUE 0 2\nG2 e 0 CUR 0 2\nE4 f 0 VOL {v(in)}\nE5 g 0 VALUE= {v(in)}\nE6 h 0 VALUE {v(in)}\n* E7 h 0 VALUE {v(in)}\n.control\nE8 i 0 VALUE {v(in)}\n.endc\n";
        let mut dialects =
            vec![SourceDialect::Ltspice; input.split_inclusive(|byte| *byte == b'\n').count()];
        dialects[8] = SourceDialect::Native;
        let origins = (1..=dialects.len()).collect::<Vec<_>>();
        let output = normalize_value_forms(
            input,
            &origins,
            SourceDialects::Rows(&dialects),
            &WorkBudget::default(),
        )?
        .context("missing VALUE normalization")?;
        assert_eq!(output, b"E1 a 0 VALUE= {v(in)}\nG1 b 0 VALUE= 'v(in)'\nE2 c 0 VALUE=\n+ {v(in)}\nE3 d 0 VALUE 0 2\nG2 e 0 CUR 0 2\nE4 f 0 VOL {v(in)}\nE5 g 0 VALUE= {v(in)}\nE6 h 0 VALUE {v(in)}\n* E7 h 0 VALUE {v(in)}\n.control\nE8 i 0 VALUE {v(in)}\n.endc\n");
        Ok(())
    }
}
