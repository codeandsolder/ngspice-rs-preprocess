//! Specialize phase-sensitive numeric and table macros without duplicating the source
//! scope resolver. Native macro expansion retains the actual calling scope.

use super::operators;
pub(super) mod shadow;
use crate::{
    IdentifierAllocator, expression_start, lexical,
    native_scalar::{LTSPICE_INVALID_PHASE, LTSPICE_PHASE_SELECT, LTSPICE_RUNTIME_VALUE},
    param_expression::{LtspicePhase, lower_ltspice},
};
use anyhow::{Context, Result, ensure};
use model_preprocess_command::{Resource, WorkBudget};
use std::collections::{BTreeMap, BTreeSet};
use std::ops::Range;

type Names = BTreeMap<Vec<u8>, Vec<u8>>;

/// Function signature identifier (excluding the parameter list).
pub(super) fn name(text: &[u8]) -> Result<Range<usize>> {
    let fields = lexical::tokens(text)?;
    let field = fields
        .get(1)
        .context("missing LTspice function signature")?;
    let end = text[field.clone()]
        .iter()
        .position(|byte| *byte == b'(')
        .map_or(field.end, |index| field.start + index);
    ensure!(field.start < end, "empty LTspice function name");
    Ok(field.start..end)
}

/// The outer braces delimit the function declaration, not a static
/// parameter substitution in its eventual runtime expansion.
pub(super) fn body_span(text: &[u8], start: usize) -> Range<usize> {
    let tail = &text[start..];
    let begin = start + tail.len() - tail.trim_ascii_start().len();
    let end = begin + text[begin..].trim_ascii_end().len();
    if matches!(text.get(begin), Some(b'{' | b'\''))
        && matches!(text.get(end.saturating_sub(1)), Some(b'}' | b'\''))
    {
        begin + 1..end - 1
    } else {
        begin..end
    }
}

fn numeric_phase_sensitive(text: &[u8], start: usize, budget: &WorkBudget) -> Result<bool> {
    let raw = std::str::from_utf8(&text[body_span(text, start)])?;
    if !raw
        .bytes()
        .any(|byte| byte.is_ascii_digit() || byte == b'%')
    {
        return Ok(false);
    }
    let static_body = lower_ltspice(raw, LtspicePhase::StaticMacro, budget);
    let runtime_body = lower_ltspice(raw, LtspicePhase::RuntimeMacro, budget);
    budget.check()?;
    Ok(match (static_body, runtime_body) {
        (Ok(a), Ok(b)) => a != b,
        (Ok(_), Err(_)) | (Err(_), Ok(_)) => true,
        (Err(_), Err(_)) => false,
    })
}

fn first(text: &[u8]) -> &[u8] {
    text.split(u8::is_ascii_whitespace)
        .next()
        .unwrap_or_default()
}

fn expression_calls(text: &[u8], start: usize) -> Vec<Range<usize>> {
    let keyword = first(text);
    lexical::function_calls(text, start)
        .into_iter()
        .filter(|span| {
            span.start != start
                || !(keyword.eq_ignore_ascii_case(b".model")
                    || matches!(keyword.first(), Some(b'E' | b'e' | b'G' | b'g'))
                        && [b"table".as_slice(), b"poly", b"value", b"vol", b"cur"]
                            .iter()
                            .any(|name| text[span.clone()].eq_ignore_ascii_case(name)))
        })
        .collect()
}

/// Build the reverse dependency graph across declarations, conservatively
/// marking every declaration of a shadowed name as phase-sensitive. Generated
/// names are shared across lexical scopes, so native scope rules remain intact.
fn specialized_names(
    input: &[u8],
    body: &[u8],
    origins: &[usize],
    dialects: crate::SourceDialects<'_>,
    static_only: &BTreeSet<Vec<u8>>,
    budget: &WorkBudget,
) -> Result<(Names, BTreeSet<Vec<u8>>)> {
    budget.charge(Resource::ScannedBytes, body.len())?;
    let mut declared = BTreeSet::new();
    let mut reverse = BTreeMap::<Vec<u8>, BTreeSet<Vec<u8>>>::new();
    let mut seeds = BTreeSet::new();
    for statement in lexical::statements(body)? {
        budget.charge(Resource::Statements, 1)?;
        let text = &statement.text;
        if !first(text).eq_ignore_ascii_case(b".func") {
            continue;
        }
        let identifier = text[name(text)?].to_ascii_uppercase();
        ensure!(
            !reserved(&identifier),
            "function name conflicts with a prepared LTspice phase operation"
        );
        declared.insert(identifier.clone());
        if static_only.contains(&identifier) {
            continue;
        }
        let Some(start) = expression_start(text, first(text))? else {
            continue;
        };
        let ltspice = dialects.at_mapped(origins, statement.line)?
            == crate::linked_source::SourceDialect::Ltspice;
        if ltspice && numeric_phase_sensitive(text, start, budget)? {
            seeds.insert(identifier.clone());
        }
        for call in expression_calls(text, start) {
            budget.charge(Resource::GeneratedNodes, 1)?;
            let called = text[call].to_ascii_uppercase();
            if called == b"TABLE" && ltspice {
                seeds.insert(identifier.clone());
            }
            reverse
                .entry(called)
                .or_default()
                .insert(identifier.clone());
        }
    }
    let mut used = IdentifierAllocator::new(input, budget)?;
    let mut pending = Vec::new();
    let mut names = Names::new();
    for seed in seeds {
        let mut base = b"lt_param_".to_vec();
        base.extend_from_slice(&seed);
        let alias = used.fresh(&base)?;
        pending.push(seed.clone());
        names.insert(seed, alias);
    }
    while let Some(dependency) = pending.pop() {
        let Some(dependents) = reverse.get(&dependency) else {
            continue;
        };
        for dependent in dependents {
            if names.contains_key(dependent) {
                continue;
            }
            let mut base = b"lt_param_".to_vec();
            base.extend_from_slice(dependent);
            let alias = used.fresh(&base)?;
            names.insert(dependent.clone(), alias);
            pending.push(dependent.clone());
        }
    }
    Ok((names, declared))
}

fn reserved(name: &[u8]) -> bool {
    [
        LTSPICE_PHASE_SELECT,
        LTSPICE_INVALID_PHASE,
        LTSPICE_RUNTIME_VALUE,
    ]
    .iter()
    .any(|marker| name.eq_ignore_ascii_case(marker.as_bytes()))
}

/// An emitted phase selection may be quoted as a whole physical field.
/// Its alternatives have already been lowered and must not be substituted
/// or decoded again by the source scalar pass.
pub(super) fn is_phase_selection(raw: &str, budget: &WorkBudget) -> Result<bool> {
    let raw = raw.trim();
    let raw = raw
        .strip_prefix('{')
        .and_then(|tail| tail.strip_suffix('}'))
        .unwrap_or(raw)
        .trim();
    let bytes = raw.as_bytes();
    let len = LTSPICE_PHASE_SELECT.len();
    if !bytes
        .get(..len)
        .is_some_and(|name| name.eq_ignore_ascii_case(LTSPICE_PHASE_SELECT.as_bytes()))
        || bytes.get(len) != Some(&b'(')
    {
        return Ok(false);
    }
    Ok(lexical::call_span(bytes, 0..len, budget)?.end == bytes.len())
}

struct PhaseProjection<'a> {
    aliases: &'a Names,
    declared: &'a BTreeSet<Vec<u8>>,
    budget: &'a WorkBudget,
}

impl PhaseProjection<'_> {
    fn static_branch(&self, raw: &[u8]) -> Result<String> {
        let edits = lexical::function_calls(raw, 0)
            .into_iter()
            .filter_map(|call| {
                self.aliases
                    .get(&raw[call.clone()].to_ascii_uppercase())
                    .map(|alias| (call, alias.clone()))
            })
            .collect();
        let rewritten = lexical::apply_budgeted_edits(raw, edits, self.budget)?;
        let raw = std::str::from_utf8(rewritten.as_deref().unwrap_or(raw))?;
        lower_ltspice(raw, LtspicePhase::StaticMacro, self.budget)
    }

    fn runtime_branch(&self, raw: &[u8]) -> Result<String> {
        let edits = self.groups(raw, 0, false)?;
        let rewritten = lexical::apply_budgeted_edits(raw, edits, self.budget)?;
        let raw = std::str::from_utf8(rewritten.as_deref().unwrap_or(raw))?;
        // A prepared alternative is already a scalar argument, not an
        // independently quoted physical field. Its explicit substitutions
        // do not need additional braces.
        lower_ltspice(raw, LtspicePhase::PreparedAlternative, self.budget)
    }

    fn selection(&self, raw: &[u8]) -> Result<String> {
        let _depth = self.budget.enter()?;
        let static_branch = self.static_branch(raw);
        let runtime_branch = self.runtime_branch(raw);
        self.budget.check()?;
        let (static_branch, runtime_branch) = match (static_branch, runtime_branch) {
            (Ok(a), Ok(b)) => (format!("ltspice_substitute({a})"), b),
            (Ok(a), Err(_)) => (
                format!("ltspice_substitute({a})"),
                format!("{LTSPICE_INVALID_PHASE}({a})"),
            ),
            (Err(_), Ok(b)) => (format!("{LTSPICE_INVALID_PHASE}({b})"), b),
            (Err(error), Err(other)) => {
                return Err(error)
                    .with_context(|| format!("neither LTspice brace phase is valid: {other:#}"));
            }
        };
        let output = format!("{LTSPICE_PHASE_SELECT}({static_branch},{runtime_branch})");
        self.budget.charge(Resource::EmittedBytes, output.len())?;
        Ok(output)
    }

    fn groups(
        &self,
        text: &[u8],
        start: usize,
        preserve_field_quotes: bool,
    ) -> Result<Vec<lexical::Edit>> {
        let groups = lexical::parameter_groups(text, start..text.len(), self.budget)?;
        let fields = if preserve_field_quotes {
            lexical::tokens(text)?
        } else {
            Vec::new()
        };
        let mut edits = Vec::new();
        let mut outer_end = start;
        for group in groups {
            if group.start < outer_end {
                continue;
            }
            outer_end = group.end;
            let raw = &text[group.start + 1..group.end - 1];
            self.budget.charge(Resource::EvaluationSteps, raw.len())?;
            if !crate::param_expression::ltspice_runtime_reference(raw)
                && !lexical::function_calls(raw, 0).iter().any(|call| {
                    self.declared
                        .contains(&raw[call.clone()].to_ascii_uppercase())
                })
            {
                continue;
            }
            let mut selection = self.selection(raw)?;
            if fields
                .binary_search_by_key(&group.start, |field| field.start)
                .is_ok_and(|index| fields[index] == group)
            {
                selection.insert(0, '{');
                selection.push('}');
            }
            edits.push((group, selection.into_bytes()));
        }
        Ok(edits)
    }
}

fn runtime_card(keyword: &[u8]) -> bool {
    keyword.first().is_some_and(|byte| {
        matches!(
            byte.to_ascii_lowercase(),
            b'b' | b'e' | b'f' | b'g' | b'h' | b'r' | b'c' | b'l'
        )
    })
}

fn project_calls(
    statement: &lexical::Statement,
    body: &[u8],
    start: usize,
    projection: &PhaseProjection<'_>,
    prepared: bool,
    edits: &mut Vec<lexical::Edit>,
) -> Result<()> {
    let text = &statement.text;
    let calls = expression_calls(text, start);
    ensure!(
        !calls.iter().any(|call| reserved(&text[call.clone()])),
        "source expression uses a reserved prepared LTspice phase operation"
    );
    let deferred = prepared && runtime_card(first(text));
    if !deferred && (calls.is_empty() || projection.aliases.is_empty()) {
        return Ok(());
    }

    let replacements = if deferred {
        projection.groups(text, start, true)?
    } else {
        Vec::new()
    };
    let phases = operators::TablePhases::new(text, start, projection.budget)?;
    let mut group = 0;
    for call in calls {
        while replacements
            .get(group)
            .is_some_and(|(span, _)| span.end <= call.start)
        {
            group += 1;
        }
        if replacements
            .get(group)
            .is_some_and(|(span, _)| span.contains(&call.start))
        {
            continue;
        }
        if phases.is_static(call.start)
            && let Some(alias) = projection
                .aliases
                .get(&text[call.clone()].to_ascii_uppercase())
        {
            // Alias edits do not overlap an already projected phase group.
            lexical::replace_span(statement, call, alias, edits);
        }
    }
    if !replacements.is_empty() {
        lexical::replace_spans(statement, body, &replacements, edits);
    }
    Ok(())
}

fn clone_definition(
    text: &[u8],
    span: Range<usize>,
    alias: &[u8],
    start: usize,
    names: &Names,
    budget: &WorkBudget,
) -> Result<Vec<u8>> {
    let mut edits = vec![(span, alias.to_vec())];
    for call in expression_calls(text, start) {
        if let Some(target) = names.get(&text[call.clone()].to_ascii_uppercase()) {
            edits.push((call, target.clone()));
        }
    }
    Ok(lexical::apply_budgeted_edits(text, edits, budget)?.unwrap_or_default())
}

pub(super) struct Specialization {
    pub bytes: Vec<u8>,
    pub origins: Vec<usize>,
    pub static_macros: BTreeSet<Vec<u8>>,
}

#[derive(Clone, Copy)]
pub(super) struct PhaseFunctions<'a> {
    pub static_only: &'a BTreeSet<Vec<u8>>,
    pub dispatch: &'a shadow::MacroBinding,
}

/// Clone macros that directly or transitively have phase-sensitive bodies. Insert the
/// static clone next to the original declaration, and rewrite static call
/// sites. Each clone has a single physical line with its declaration origin.
pub(super) fn specialize(
    input: &[u8],
    body: &[u8],
    origins: &[usize],
    dialects: crate::SourceDialects<'_>,
    target: super::NumericTarget,
    phases: PhaseFunctions<'_>,
    budget: &WorkBudget,
) -> Result<Option<Specialization>> {
    let (names, declared) =
        specialized_names(input, body, origins, dialects, phases.static_only, budget)?;
    let projection = PhaseProjection {
        aliases: &names,
        declared: &declared,
        budget,
    };
    budget.charge(Resource::ScannedBytes, body.len())?;
    let mut edits = Vec::new();
    let mut inserted = BTreeSet::new();
    let mut control = false;
    for statement in lexical::statements(body)? {
        budget.charge(Resource::Statements, 1)?;
        let text = &statement.text;
        let keyword = first(text);
        if keyword.eq_ignore_ascii_case(b".control") {
            control = true;
        } else if keyword.eq_ignore_ascii_case(b".endc") {
            control = false;
            continue;
        }
        if control {
            continue;
        }
        let Some(start) = expression_start(text, keyword)? else {
            continue;
        };
        if keyword.eq_ignore_ascii_case(b".func") {
            let span = name(text)?;
            let identifier = &text[span.clone()];
            ensure!(
                !expression_calls(text, start).iter().any(|call| {
                    let called = &text[call.clone()];
                    reserved(called)
                        && !(called.eq_ignore_ascii_case(LTSPICE_INVALID_PHASE.as_bytes())
                            && phases.dispatch.generated_dispatch(identifier))
                }),
                "source macro uses a reserved prepared LTspice phase operation"
            );
            if phases
                .static_only
                .contains(&identifier.to_ascii_uppercase())
            {
                for call in expression_calls(text, start) {
                    if let Some(alias) = names.get(&text[call.clone()].to_ascii_uppercase()) {
                        lexical::replace_span(&statement, call, alias, &mut edits);
                    }
                }
                continue;
            }
            if let Some(alias) = names.get(&text[span.clone()].to_ascii_uppercase()) {
                let mut clone = clone_definition(text, span, alias, start, &names, budget)?;
                clone.push(b'\n');
                edits.push((statement.start..statement.start, clone));
                inserted.insert(statement.line);
            }
            continue;
        }
        let prepared = target == super::NumericTarget::Prepared
            && dialects.at_mapped(origins, statement.line)?
                == crate::linked_source::SourceDialect::Ltspice;
        project_calls(&statement, body, start, &projection, prepared, &mut edits)?;
    }
    let Some(bytes) = lexical::apply_budgeted_edits(body, edits, budget)? else {
        return Ok(None);
    };
    let mut mapped = Vec::with_capacity(origins.len() + inserted.len());
    for (index, origin) in origins.iter().copied().enumerate() {
        if inserted.contains(&(index + 1)) {
            mapped.push(origin);
        }
        mapped.push(origin);
    }
    ensure!(
        mapped.len() == bytes.split_inclusive(|byte| *byte == b'\n').count(),
        "LTspice function specialization source mapping is inconsistent"
    );
    Ok(Some(Specialization {
        bytes,
        origins: mapped,
        static_macros: names
            .values()
            .map(|name| name.to_ascii_uppercase())
            .collect(),
    }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        SourceDialects,
        linked_source::{RootKind, SourceDialect},
        parameter_scope::ModelLibrary,
    };

    #[test]
    fn prepared_runtime_leaves_keep_source_phase_and_dialect() -> Result<()> {
        let input = b"title\n.func native(x) {x+.3}\n.func source(x) {x+.3}\n.param p=.3\nVx x 0 .3\nBnative a 0 V=v(x)+.3\nBsource b 0 V=source(v(x))+p+.3 m=2\nBstatic c 0 V={.3}\nElinear e 0 x 0 .3\n.end\n";
        let rows = [
            SourceDialect::Ltspice,
            SourceDialect::Native,
            SourceDialect::Ltspice,
            SourceDialect::Ltspice,
            SourceDialect::Ltspice,
            SourceDialect::Native,
            SourceDialect::Ltspice,
            SourceDialect::Ltspice,
            SourceDialect::Ltspice,
            SourceDialect::Ltspice,
        ];
        for target in [
            super::super::NumericTarget::Portable,
            super::super::NumericTarget::Prepared,
        ] {
            let mapped = crate::normalize_selected(
                input,
                RootKind::Deck,
                SourceDialects::Rows(&rows),
                None,
                None,
                target,
                &WorkBudget::default(),
            )?;
            let text = std::str::from_utf8(&mapped.model.bytes)?;
            let line = |prefix: &str| {
                text.lines()
                    .find(|line| line.starts_with(prefix))
                    .with_context(|| format!("missing {prefix} in {text}"))
            };
            for prefix in [".func native(", "Bnative ", ".param p=", "Vx ", "Elinear "] {
                ensure!(
                    !line(prefix)?.contains(LTSPICE_RUNTIME_VALUE),
                    "{}",
                    line(prefix)?
                );
            }
            if target == super::super::NumericTarget::Prepared {
                let macro_body = line(".func source(")?;
                ensure!(
                    macro_body.contains("ltspice_runtime_value(x)"),
                    "{macro_body}"
                );
                ensure!(
                    macro_body.contains("ltspice_runtime_value(0.30000000000000004)"),
                    "{macro_body}"
                );
                let source = line("Bsource ")?;
                ensure!(source.contains("ltspice_runtime_value(p)"), "{source}");
                ensure!(
                    source.contains("ltspice_runtime_value(0.30000000000000004)"),
                    "{source}"
                );
                ensure!(
                    source.contains("v(x)") || source.contains("V(x)"),
                    "{source}"
                );
                ensure!(source.ends_with("m=2"), "{source}");
                ensure!(line("Bstatic ")?.contains("ltspice_substitute("));
            } else {
                ensure!(!text.contains(LTSPICE_RUNTIME_VALUE));
            }
        }
        Ok(())
    }

    #[test]
    fn measured_nested_group_alternatives() -> Result<()> {
        let input = include_bytes!("../../tests/fixtures/ltspice-numeric/nested-groups.cir");
        let budget = WorkBudget::default();
        let mapped = crate::normalize_selected(
            input,
            RootKind::Deck,
            SourceDialects::Uniform(SourceDialect::Ltspice),
            None,
            None,
            super::super::NumericTarget::Prepared,
            &budget,
        )?;
        let text = std::str::from_utf8(&mapped.model.bytes)?;
        // Supply the measured zero-valued probe only for evaluating the
        // selected runtime alternatives in this scalar test harness.
        let source = text.replacen('\n', "\n.func v(node) {0}\n", 1);
        let library = ModelLibrary::parse_source(source.as_bytes(), RootKind::Deck)?;
        for row in include_str!("../../tests/fixtures/ltspice-numeric/nested-groups.tsv")
            .lines()
            .skip(1)
        {
            let fields: Vec<_> = row.split('\t').collect();
            let line = text
                .lines()
                .find(|line| line.split_whitespace().next() == Some(fields[0]))
                .context("missing measured source")?;
            let raw = line
                .split_once('=')
                .context("missing expression")?
                .1
                .trim()
                .trim_start_matches('{')
                .trim_end_matches('}');
            let offset = raw
                .find(LTSPICE_PHASE_SELECT)
                .context("missing prepared phase selection")?;
            let (_, args) = lexical::call_arguments(
                raw.as_bytes(),
                offset..offset + LTSPICE_PHASE_SELECT.len(),
                &budget,
            )?;
            let value = library.evaluate_scalar(
                0,
                &raw[args[usize::from(fields[1] == "runtime")].clone()],
                &[],
            )?;
            let expected: f64 = fields[2].parse()?;
            ensure!(
                (value - expected).abs() <= 1e-15,
                "{}: {value:.17e} != {expected:.17e}",
                fields[0]
            );
        }
        Ok(())
    }
}
