//! Device identity resolution after file inclusion but before subcircuit
//! specialization. Electrical names are scoped to their containing circuit.

use super::{DialectContext, OpaqueSource, SourceDialect};
use anyhow::{Context, Result, ensure};
use model_preprocess_command::{Resource, WorkBudget};
use serde::{Deserialize, Serialize};
use std::{
    collections::{BTreeMap, BTreeSet},
    fmt::Write as _,
};

/// Admitted logical source statement and its effective language.
#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
pub struct ScopedStatement {
    /// Canonical admitted source identity.
    pub source: String,
    /// Effective file language, not the language of the root deck.
    pub context: DialectContext,
    /// First one-based physical source line.
    pub first_line: usize,
    /// Last physical line, including continuations.
    pub last_line: usize,
    /// Joined, projected source statement.
    pub text: String,
}

impl ScopedStatement {
    /// Copy retained source text and provenance under the shared work limit.
    /// # Errors
    /// Cancellation or exhausted work budget.
    pub fn clone_with_budget(&self, budget: &WorkBudget) -> Result<Self> {
        budget.charge(Resource::GeneratedNodes, 1)?;
        budget.charge(
            Resource::EmittedBytes,
            self.source.len().saturating_add(self.text.len()),
        )?;
        Ok(self.clone())
    }
}

/// Source declaration information needed to resolve `SIMetrix` output names.
/// This is lexical metadata, not a simulator occurrence or node index.
#[derive(Clone, Debug, Eq, Ord, PartialEq, PartialOrd, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SimetrixIdentity {
    /// Source-specific device type/name delimiter.
    pub separator: Option<char>,
    /// Exact containing definition content identity, absent at the root.
    pub definition_id: Option<String>,
    /// Identity of the lexical parent of that definition, if nested.
    pub owner_id: Option<String>,
    /// Source program identity, supplied by the library/root admission stage.
    /// A parsed library stores this externally to its own content digest.
    pub program_id: Option<String>,
    /// For each enclosing definition, whether it is a schematic hierarchy.
    pub schematic_scopes: Vec<bool>,
    /// Ordered terminal namespace of a source subcircuit occurrence.
    pub subcircuit_pins: Option<SubcircuitPins>,
    /// Original declaration token when a compile-time expression generated the name.
    pub source_template: Option<String>,
    /// Zero-based declaration ordinal within the original lexical circuit.
    pub declaration_ordinal: usize,
}

/// Source subcircuit terminals, independent of external node aliasing.
#[derive(Clone, Debug, Eq, Ord, PartialEq, PartialOrd, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum SubcircuitPins {
    /// Explicit names in source port order.
    Named { names: Vec<String> },
    /// Default one-based decimal port names.
    Ordinal { count: usize },
}

/// Source-level name mapping before subsequent primitive lowering and
/// subcircuit specialization. Scope consists of source definition names.
#[derive(Clone, Debug, Eq, Ord, PartialEq, PartialOrd, Serialize, Deserialize)]
pub struct DeviceIdentity {
    pub source: String,
    pub scope: Vec<String>,
    pub declared: String,
    pub displayed: String,
    pub linked: String,
    pub simetrix: Option<SimetrixIdentity>,
}

impl DeviceIdentity {
    /// Validate the shape and uniqueness of retained source output names.
    ///
    /// # Errors
    /// Malformed hierarchy or terminal-name declarations.
    pub fn validate(&self) -> Result<()> {
        if let Some(metadata) = &self.simetrix {
            ensure!(
                metadata.schematic_scopes.len() == self.scope.len(),
                "invalid schematic scope metadata for {}",
                self.declared
            );
            ensure!(
                metadata.definition_id.is_some() == !self.scope.is_empty()
                    && metadata.owner_id.is_some() == (self.scope.len() > 1),
                "invalid lexical definition identity for {}",
                self.declared
            );
            if let Some(pins) = &metadata.subcircuit_pins {
                ensure!(
                    self.declared
                        .as_bytes()
                        .first()
                        .is_some_and(|kind| kind.eq_ignore_ascii_case(&b'X')),
                    "pin names require a subcircuit call"
                );
                if let SubcircuitPins::Named { names } = pins {
                    validate_pin_names(names.iter().map(String::as_str))?;
                }
            }
        }
        Ok(())
    }

    /// Account for retained source-output metadata when copying or scanning.
    ///
    /// # Errors
    /// Cancellation or exhausted work budget.
    pub fn charge_retention_metadata(&self, resource: Resource, budget: &WorkBudget) -> Result<()> {
        if let Some(metadata) = &self.simetrix {
            budget.charge(resource, metadata.schematic_scopes.len())?;
            for id in [
                &metadata.definition_id,
                &metadata.owner_id,
                &metadata.program_id,
                &metadata.source_template,
            ]
            .into_iter()
            .flatten()
            {
                budget.charge(resource, id.len())?;
            }
            match &metadata.subcircuit_pins {
                Some(SubcircuitPins::Named { names }) => {
                    budget.charge(Resource::GeneratedNodes, names.len())?;
                    for name in names {
                        budget.charge(resource, name.len())?;
                    }
                }
                Some(SubcircuitPins::Ordinal { count }) => {
                    budget.charge(Resource::GeneratedNodes, *count)?;
                }
                None => {}
            }
        }
        Ok(())
    }

    /// Copy retained device identity and scope metadata under the work limit.
    /// # Errors
    /// Cancellation or exhausted work budget.
    pub fn clone_with_budget(&self, budget: &WorkBudget) -> Result<Self> {
        budget.charge(Resource::GeneratedNodes, 1)?;
        charge_scope_copy(&self.scope, budget)?;
        for text in [&self.source, &self.declared, &self.displayed, &self.linked] {
            budget.charge(Resource::EmittedBytes, text.len())?;
        }
        self.charge_retention_metadata(Resource::EmittedBytes, budget)?;
        Ok(self.clone())
    }
}

/// Rewritten source with source-level device identities.
#[derive(Clone, Debug)]
pub struct ResolvedDeviceSource {
    pub text: String,
    pub identities: Vec<DeviceIdentity>,
}

#[derive(Default)]
struct Scope {
    schematic: bool,
    deferred_references: bool,
    declarations: usize,
    start: usize,
    end: usize,
    parent: Option<usize>,
    path: Vec<String>,
    displayed: BTreeMap<String, String>,
    declared: BTreeMap<String, String>,
    linked: BTreeMap<String, String>,
}

impl Scope {
    fn insert(&mut self, identity: &DeviceIdentity) -> Result<()> {
        let display = identity.displayed.to_ascii_uppercase();
        let declared = identity.declared.to_ascii_uppercase();
        let linked = identity.linked.to_ascii_uppercase();
        // All three namespaces are checked, so two different source names
        // can never become the same simulator name.
        ensure!(
            !self.displayed.contains_key(&display),
            "duplicate device identity {} in {:?}",
            identity.displayed,
            self.path
        );
        ensure!(
            !self.declared.contains_key(&declared),
            "duplicate device declaration {} in {:?}",
            identity.declared,
            self.path
        );
        ensure!(
            !self.linked.contains_key(&linked),
            "colliding linked device name {} in {:?}",
            identity.linked,
            self.path
        );
        ensure!(
            !self.linked.contains_key(&display)
                && !self.linked.contains_key(&declared)
                && !self.displayed.contains_key(&linked)
                && !self.declared.contains_key(&linked)
                && !self.displayed.contains_key(&declared)
                && !self.declared.contains_key(&display),
            "ambiguous device identity {} in {:?}",
            identity.declared,
            self.path
        );
        self.displayed.insert(display, identity.linked.clone());
        self.declared.insert(declared, identity.linked.clone());
        self.linked.insert(linked, identity.declared.clone());
        Ok(())
    }

    fn resolve<'a>(&'a self, name: &'a str) -> Result<&'a str> {
        let key = name.to_ascii_uppercase();
        let displayed = self.displayed.get(&key);
        let declared = self.declared.get(&key);
        ensure!(
            displayed.is_none() || declared.is_none() || displayed == declared,
            "ambiguous device reference {name} in {:?}",
            self.path
        );
        Ok(displayed.or(declared).map_or(name, String::as_str))
    }
}

fn first_token(text: &str) -> Option<&str> {
    text.split_whitespace().next()
}

/// The first electrical token may itself contain a balanced compile-time
/// expression, including whitespace. Do not truncate a source name template.
pub(crate) fn device_token(text: &str) -> Result<Option<&str>> {
    let text = text.trim_start();
    let raw = text.strip_prefix('!').unwrap_or(text);
    if !raw
        .as_bytes()
        .first()
        .is_some_and(|byte| byte.is_ascii_alphabetic() || *byte == b'{')
        || text
            .trim_end()
            .to_ascii_uppercase()
            .ends_with(" SPICE MACRO-MODEL")
    {
        return Ok(None);
    }
    let mut end = 0;
    while let Some(character) = text[end..].chars().next() {
        if character.is_whitespace() {
            break;
        }
        end = if character == '{' {
            crate::find_closing_brace(text, end)? + 1
        } else {
            end + character.len_utf8()
        };
    }
    Ok((!text[end..].trim().is_empty()).then_some(&text[..end]))
}

fn name_template(token: &str) -> bool {
    token.contains('{') || token.contains("%%")
}

/// A declaration emitted by the interpreter, identified by its lexical ordinal.
/// Repeated loop iterations retain the same source ordinal.
#[derive(Clone, Debug, Eq, PartialEq)]
pub(crate) struct ExecutedDeclaration {
    ordinal: usize,
    rendered: String,
}

impl ExecutedDeclaration {
    pub(crate) fn capture(
        ordinal: usize,
        after: &str,
        budget: &WorkBudget,
    ) -> Result<Option<Self>> {
        // A lexical name template can render a comment, directive or continuation.
        // Its ordinal remains reserved, but only actual device emissions bind.
        let Some(rendered) = device_token(after)? else {
            return Ok(None);
        };
        budget.charge(Resource::GeneratedNodes, 1)?;
        budget.charge(Resource::EmittedBytes, rendered.len())?;
        Ok(Some(Self {
            ordinal,
            rendered: rendered.to_owned(),
        }))
    }
}

/// Index original device rows once, outside recursive control execution.
/// Continuations and opaque blocks never contribute device ordinals.
pub(crate) fn declaration_ordinals(
    lines: &[&str],
    budget: &WorkBudget,
) -> Result<Vec<Option<usize>>> {
    budget.charge(Resource::GeneratedNodes, lines.len())?;
    budget.charge(Resource::Statements, lines.len())?;
    let mut opaque = OpaqueSource::default();
    let mut ordinal = 0usize;
    let mut result = Vec::with_capacity(lines.len());
    for line in lines {
        budget.charge(Resource::ScannedBytes, line.len())?;
        if opaque.consume(line) || device_token(line)?.is_none() {
            result.push(None);
        } else {
            result.push(Some(ordinal));
            ordinal += 1;
        }
    }
    opaque.finish()?;
    Ok(result)
}

fn device_name(token: &str, context: DialectContext) -> Result<(String, String)> {
    // Encoding a token containing a compile-time expression would hide its
    // braces from the interpreter. Resolve the real source spelling later.
    if name_template(token) {
        return Ok((token.to_owned(), token.to_owned()));
    }
    concrete_device_name(token, context)
}

fn concrete_device_name(token: &str, context: DialectContext) -> Result<(String, String)> {
    let prefix = if token.starts_with('!') { "!" } else { "" };
    let raw = token.strip_prefix('!').unwrap_or(token);
    ensure!(
        raw.as_bytes().first().is_some_and(u8::is_ascii_alphabetic)
            && !raw.contains(['{', '}'])
            && !raw.contains(char::is_whitespace),
        "invalid expanded electrical device name {token:?}"
    );
    let displayed = context.device_identity(raw)?;
    let native_alias = raw.as_bytes().get(1) == Some(&b'$');
    let requires_encoding = (displayed != raw && context.separator != Some('$'))
        || (native_alias && context.separator != Some('$'));
    let linked = if requires_encoding {
        let mut name = format!("{prefix}{}__src_", &raw[..1]);
        for byte in raw.bytes() {
            write!(name, "{byte:02x}")?;
        }
        name
    } else {
        token.to_owned()
    };
    Ok((displayed.to_owned(), linked))
}

struct Scan {
    scopes: Vec<Scope>,
    assignments: Vec<(usize, Option<usize>)>,
    identities: Vec<DeviceIdentity>,
}

/// Account for a hierarchical path before copying it into owned metadata.
pub(super) fn charge_scope_copy(path: &[String], budget: &WorkBudget) -> Result<()> {
    budget.charge(Resource::GeneratedNodes, path.len())?;
    for name in path {
        budget.charge(Resource::EmittedBytes, name.len())?;
    }
    Ok(())
}

pub(crate) fn pin_name_range(tokens: &[&str]) -> Option<std::ops::Range<usize>> {
    let start = tokens
        .iter()
        .position(|token| token.eq_ignore_ascii_case("pinnames:"))?
        + 1;
    let count = tokens[start..]
        .iter()
        .take_while(|token| {
            !["vars:", "params:", "pinnames:"]
                .iter()
                .any(|marker| token.eq_ignore_ascii_case(marker))
        })
        .count();
    Some(start..start + count)
}

fn validate_pin_names<'a>(names: impl Iterator<Item = &'a str>) -> Result<()> {
    let mut seen = BTreeSet::new();
    for name in names {
        ensure!(
            !name.is_empty()
                && !name.contains(char::is_whitespace)
                && seen.insert(name.to_ascii_uppercase()),
            "invalid or duplicate terminal name {name}"
        );
    }
    ensure!(!seen.is_empty(), "empty pinnames declaration");
    Ok(())
}

fn subcircuit_pins(text: &str, budget: &WorkBudget) -> Result<Option<SubcircuitPins>> {
    if !text
        .trim_start()
        .as_bytes()
        .first()
        .is_some_and(|kind| kind.eq_ignore_ascii_case(&b'X'))
    {
        return Ok(None);
    }
    let tokens = crate::hierarchy::active_statement_prefix(text)
        .split_whitespace()
        .collect::<Vec<_>>();
    let Some(range) = pin_name_range(&tokens) else {
        return crate::hierarchy::subcircuit_port_count(text)?
            .map(|count| {
                budget.charge(Resource::GeneratedNodes, count)?;
                Ok(SubcircuitPins::Ordinal { count })
            })
            .transpose();
    };
    ensure!(
        !tokens[range.end..]
            .iter()
            .any(|token| token.eq_ignore_ascii_case("pinnames:")),
        "duplicate pinnames declaration"
    );
    let names = &tokens[range];
    validate_pin_names(names.iter().copied())?;
    budget.charge(Resource::GeneratedNodes, names.len())?;
    for name in names {
        budget.charge(Resource::EmittedBytes, name.len())?;
    }
    Ok(Some(SubcircuitPins::Named {
        names: names.iter().map(|name| (*name).to_owned()).collect(),
    }))
}

fn collect(statements: &[ScopedStatement], budget: &WorkBudget) -> Result<Scan> {
    budget.charge(Resource::Statements, statements.len())?;
    let mut scopes = vec![Scope::default()];
    let mut stack = vec![0usize];
    let mut assignments = Vec::with_capacity(statements.len());
    let mut identities = Vec::new();
    let mut opaque = OpaqueSource::default();
    for (line_index, line) in statements.iter().enumerate() {
        budget.charge(Resource::ScannedBytes, line.text.len())?;
        let scope = *stack.last().context("missing root identity scope")?;
        if opaque.consume(&line.text) {
            assignments.push((scope, None));
            continue;
        }
        let first = first_token(&line.text).unwrap_or_default();
        let upper = first.to_ascii_uppercase();
        let mut identity = None;
        match upper.as_str() {
            ".SUBCKT" => {
                if let Some(name) = line.text.split_whitespace().nth(1) {
                    budget.check_depth(stack.len())?;
                    budget.charge(Resource::GeneratedNodes, 1)?;
                    charge_scope_copy(&scopes[scope].path, budget)?;
                    budget.charge(Resource::EmittedBytes, name.len())?;
                    let mut path = scopes[scope].path.clone();
                    path.push(name.to_owned());
                    stack.push(scopes.len());
                    scopes.push(Scope {
                        parent: Some(scope),
                        start: line_index,
                        path,
                        ..Scope::default()
                    });
                }
            }
            "*#HIERARCHY" if line.context.language == SourceDialect::Simetrix && scope != 0 => {
                scopes[scope].schematic = true;
            }
            ".IF" | ".ELSE" | ".ENDIF" | ".WHILE" | ".ENDWHILE" => {
                scopes[scope].deferred_references = true;
            }
            ".ENDS" => {
                ensure!(
                    stack.len() > 1,
                    "unmatched .ends while resolving device identities"
                );
                scopes[scope].end = line_index + 1;
                stack.pop();
            }
            _ => {
                let Some(first) = device_token(&line.text)? else {
                    assignments.push((scope, None));
                    continue;
                };
                budget.charge(Resource::GeneratedNodes, 1)?;
                charge_scope_copy(&scopes[scope].path, budget)?;
                budget.charge(
                    Resource::EmittedBytes,
                    line.source
                        .len()
                        .saturating_add(first.len().saturating_mul(3)),
                )?;
                let (displayed, linked) = device_name(first, line.context)?;
                let ordinal = scopes[scope].declarations;
                scopes[scope].declarations += 1;
                scopes[scope].deferred_references |= name_template(first);
                budget.charge(
                    Resource::EmittedBytes,
                    displayed
                        .len()
                        .saturating_add(linked.len().saturating_mul(4)),
                )?;
                let mapping = DeviceIdentity {
                    source: line.source.clone(),
                    scope: scopes[scope].path.clone(),
                    declared: first.to_owned(),
                    displayed,
                    linked,
                    // Even compatibility-language includes execute in the
                    // SIMetrix output namespace, with their own separator.
                    simetrix: Some(SimetrixIdentity {
                        separator: line.context.separator,
                        definition_id: None,
                        owner_id: None,
                        program_id: None,
                        schematic_scopes: Vec::new(),
                        subcircuit_pins: if name_template(first) {
                            // Source pin expressions are evaluated before binding.
                            None
                        } else {
                            subcircuit_pins(&line.text, budget)?
                        },
                        source_template: None,
                        declaration_ordinal: ordinal,
                    }),
                };
                identity = Some(identities.len());
                identities.push(mapping);
            }
        }
        assignments.push((scope, identity));
    }
    opaque.finish()?;
    ensure!(
        stack.len() == 1,
        "unterminated subcircuit while resolving device identities"
    );
    for &(scope, identity) in &assignments {
        if let Some(index) = identity
            && !scopes[scope].deferred_references
        {
            scopes[scope].insert(&identities[index])?;
        }
        if let Some(index) = identity
            && let Some(metadata) = &mut identities[index].simetrix
        {
            let mut cursor = scope;
            while let Some(parent) = scopes[cursor].parent {
                budget.charge(Resource::EmittedBytes, 1)?;
                metadata.schematic_scopes.push(scopes[cursor].schematic);
                cursor = parent;
            }
            metadata.schematic_scopes.reverse();
        }
    }
    Ok(Scan {
        scopes,
        assignments,
        identities,
    })
}

fn token_spans(text: &str) -> Vec<std::ops::Range<usize>> {
    let mut spans = Vec::new();
    let mut offset = 0;
    while offset < text.len() {
        let rest = &text[offset..];
        let trimmed = rest.trim_start();
        offset += rest.len() - trimmed.len();
        if trimmed.is_empty() {
            break;
        }
        let end = offset + trimmed.find(char::is_whitespace).unwrap_or(trimmed.len());
        spans.push(offset..end);
        offset = end;
    }
    spans
}

/// Rewrite positional control-device references without altering node names.
fn control_references(text: &str, identity: &DeviceIdentity, scope: &Scope) -> Result<String> {
    let tokens = token_spans(text);
    let kind = identity.linked.trim_start_matches('!').as_bytes()[0].to_ascii_uppercase();
    let mut references = Vec::new();
    match kind {
        b'K' => references.extend([1, 2]),
        b'W' => references.push(3),
        b'F' | b'H' => {
            if let Some(span) = tokens.get(3) {
                let control = &text[span.clone()];
                let upper = control.to_ascii_uppercase();
                if let Some(count) = upper
                    .strip_prefix("POLY(")
                    .and_then(|value| value.strip_suffix(')'))
                {
                    let count: usize = count.parse().context("invalid POLY dimension")?;
                    ensure!(
                        count <= tokens.len().saturating_sub(4),
                        "incomplete POLY controls"
                    );
                    references.extend(4..4 + count);
                } else if !upper.starts_with("VALUE") && !upper.starts_with("POLY") {
                    references.push(3);
                }
            }
        }
        _ => {}
    }
    let mut output = text.to_owned();
    for index in references.into_iter().rev() {
        if let Some(span) = tokens.get(index) {
            let target = scope.resolve(&text[span.clone()])?;
            output.replace_range(span.clone(), target);
        }
    }
    Ok(output)
}

fn expression_references(text: &str, scope: &Scope, budget: &WorkBudget) -> Result<String> {
    budget.charge(Resource::EmittedBytes, text.len())?;
    let bytes = text.as_bytes();
    let mut output = String::with_capacity(text.len());
    let mut offset = 0;
    while offset < text.len() {
        let current = text[offset..]
            .chars()
            .next()
            .context("identity expression boundary")?;
        let boundary = offset == 0 || !super::symbol_byte(bytes[offset - 1]);
        if current.eq_ignore_ascii_case(&'i') && boundary {
            let mut open = offset + 1;
            while bytes.get(open).is_some_and(u8::is_ascii_whitespace) {
                open += 1;
            }
            if bytes.get(open) == Some(&b'(') {
                let close = super::group_end(text, open, budget)?;
                let reference = text[open + 1..close].trim();
                let target = scope.resolve(reference)?;
                budget.charge(
                    Resource::EmittedBytes,
                    target.len().saturating_sub(close - open - 1),
                )?;
                output.push_str(&text[offset..=open]);
                output.push_str(target);
                output.push(')');
                offset = close + 1;
                continue;
            }
        }
        output.push(current);
        offset += current.len_utf8();
    }
    Ok(output)
}

/// Resolve names in the combined source lexical scopes. Included source
/// statements retain their original language until this pass.
///
/// # Errors
/// Duplicate/ambiguous device identities or malformed circuit scopes.
pub fn resolve_device_identities(
    statements: &[ScopedStatement],
    budget: &WorkBudget,
) -> Result<ResolvedDeviceSource> {
    let mut scan = collect(statements, budget)?;
    let mut offsets = Vec::with_capacity(statements.len().saturating_add(1));
    offsets.push(0);
    let mut output = String::new();
    let mut opaque = OpaqueSource::default();
    for (line, &(scope, identity)) in statements.iter().zip(&scan.assignments) {
        budget.charge(Resource::Statements, 1)?;
        budget.charge(Resource::ScannedBytes, line.text.len())?;
        let scope = &scan.scopes[scope];
        let rewritten = if opaque.consume(&line.text) {
            line.text.clone()
        } else if let Some(identity) = identity {
            let identity = &scan.identities[identity];
            let text = line.text.trim_start();
            let tail = &text[identity.declared.len()..];
            let statement = format!("{}{tail}", identity.linked);
            if scope.deferred_references {
                statement
            } else {
                let rewritten = control_references(&statement, identity, scope)?;
                expression_references(&rewritten, scope, budget)?
            }
        } else if !scope.deferred_references
            && first_token(&line.text).is_some_and(|first| {
                first.eq_ignore_ascii_case(".param") || first.eq_ignore_ascii_case(".func")
            })
        {
            expression_references(&line.text, scope, budget)?
        } else {
            line.text.clone()
        };
        budget.charge(Resource::EmittedBytes, rewritten.len().saturating_add(1))?;
        writeln!(output, "{rewritten}")?;
        offsets.push(output.len());
    }
    let mut definition_ids = vec![None; scan.scopes.len()];
    for (index, scope) in scan.scopes.iter().enumerate().skip(1) {
        let bytes = &output.as_bytes()[offsets[scope.start]..offsets[scope.end]];
        budget.charge(Resource::ScannedBytes, bytes.len())?;
        definition_ids[index] = Some(crate::hierarchy::definition_scope_id(bytes));
    }
    for (scope, identity) in scan.assignments {
        if let Some(index) = identity
            && let Some(metadata) = &mut scan.identities[index].simetrix
        {
            for id in [
                definition_ids[scope].as_ref(),
                scan.scopes[scope]
                    .parent
                    .and_then(|parent| definition_ids[parent].as_ref()),
            ]
            .into_iter()
            .flatten()
            {
                budget.charge(Resource::EmittedBytes, id.len())?;
            }
            metadata.definition_id = definition_ids[scope].clone();
            metadata.owner_id = scan.scopes[scope]
                .parent
                .and_then(|parent| definition_ids[parent].clone());
        }
    }
    Ok(ResolvedDeviceSource {
        text: output,
        identities: scan.identities,
    })
}

type SourceScope<'a> = (&'a str, Option<&'a str>, Option<&'a str>);
type ScopeTemplates<'a> = BTreeMap<usize, &'a DeviceIdentity>;

/// Exact lexical declaration lookup, constructed once per source program.
/// The interpreter supplies the original declaration ordinal for each emission.
/// No prefix, pattern, or flattened-name inference enters this join.
pub(crate) struct RetentionNames<'a> {
    scopes: BTreeMap<SourceScope<'a>, ScopeTemplates<'a>>,
}

impl<'a> RetentionNames<'a> {
    pub(crate) fn new(
        identities: &'a [DeviceIdentity],
        root_program: &'a str,
        budget: &WorkBudget,
    ) -> Result<Self> {
        let mut scopes = BTreeMap::<SourceScope<'a>, ScopeTemplates<'a>>::new();
        for identity in identities {
            let Some(metadata) = &identity.simetrix else {
                continue;
            };
            budget.charge(Resource::GeneratedNodes, 1)?;
            budget.charge(Resource::ScannedBytes, identity.linked.len())?;
            let key = (
                metadata.program_id.as_deref().unwrap_or(root_program),
                metadata.definition_id.as_deref(),
                metadata.owner_id.as_deref(),
            );
            let slot = scopes
                .entry(key)
                .or_default()
                .entry(metadata.declaration_ordinal);
            match slot {
                std::collections::btree_map::Entry::Vacant(slot) => {
                    slot.insert(identity);
                }
                std::collections::btree_map::Entry::Occupied(slot) => ensure!(
                    *slot.get() == identity,
                    "ambiguous source declaration {}",
                    identity.declared
                ),
            }
        }
        Ok(Self { scopes })
    }

    /// Resolve active source identities before runtime parameter lowering or
    /// child-call rewriting consumes their source pin metadata.
    pub(crate) fn resolve_scope(
        &self,
        key: SourceScope<'_>,
        statements: &mut [String],
        expansions: &[ExecutedDeclaration],
        budget: &WorkBudget,
    ) -> Result<Vec<DeviceIdentity>> {
        let empty = BTreeMap::new();
        let templates = self.scopes.get(&key).unwrap_or(&empty);
        let mut executed = expansions.iter();
        let mut ordinal = 0usize;
        let mut identities = Vec::new();
        let mut assignments = Vec::with_capacity(statements.len());
        let mut scope = Scope::default();
        let mut opaque = OpaqueSource::default();
        for statement in statements.iter() {
            budget.charge(Resource::Statements, 1)?;
            budget.charge(Resource::ScannedBytes, statement.len())?;
            let token = if opaque.consume(statement) {
                None
            } else {
                device_token(statement)?
            };
            let Some(token) = token else {
                assignments.push(None);
                continue;
            };
            let source_ordinal = if expansions.is_empty() {
                ordinal
            } else {
                let declaration = executed
                    .next()
                    .context("missing executed source declaration")?;
                ensure!(
                    token == declaration.rendered,
                    "executed source declaration order disagrees with statement {token}"
                );
                declaration.ordinal
            };
            ordinal += 1;
            let template = templates.get(&source_ordinal).with_context(|| {
                format!("missing executed source declaration {source_ordinal} for {token}")
            })?;
            let mut identity = template.clone_with_budget(budget)?;
            let metadata = identity
                .simetrix
                .as_mut()
                .context("missing retention source scope")?;
            budget.charge(Resource::EmittedBytes, key.0.len())?;
            metadata.program_id = Some(key.0.to_owned());
            if name_template(&template.declared) {
                let (displayed, linked) = concrete_device_name(
                    token,
                    DialectContext {
                        language: SourceDialect::Simetrix,
                        separator: metadata.separator,
                    },
                )?;
                budget.charge(
                    Resource::EmittedBytes,
                    token
                        .len()
                        .saturating_add(displayed.len())
                        .saturating_add(linked.len()),
                )?;
                metadata.source_template =
                    Some(std::mem::replace(&mut identity.declared, token.to_owned()));
                identity.displayed = displayed;
                identity.linked = linked;
            } else {
                ensure!(
                    token.eq_ignore_ascii_case(&template.linked),
                    "executed device token differs from its source declaration: {token}"
                );
            }
            metadata.subcircuit_pins = subcircuit_pins(statement, budget)?;
            identity.validate()?;
            scope.insert(&identity)?;
            assignments.push(Some(identities.len()));
            identities.push(identity);
        }
        opaque.finish()?;
        ensure!(
            executed.next().is_none(),
            "executed source declaration missing from expanded circuit"
        );
        // Resolve current references against the actual active namespace, not
        // the union of declarations in inactive control-flow branches.
        let mut opaque = OpaqueSource::default();
        for (statement, assignment) in statements.iter_mut().zip(assignments) {
            if opaque.consume(statement) {
                continue;
            }
            if let Some(index) = assignment {
                let identity = &identities[index];
                let text = statement.trim_start();
                let token = device_token(text)?.context("missing expanded device token")?;
                let rewritten = control_references(
                    &format!("{}{}", identity.linked, &text[token.len()..]),
                    identity,
                    &scope,
                )?;
                *statement = expression_references(&rewritten, &scope, budget)?;
            } else if first_token(statement).is_some_and(|first| {
                first.eq_ignore_ascii_case(".param") || first.eq_ignore_ascii_case(".func")
            }) {
                *statement = expression_references(statement, &scope, budget)?;
            }
        }
        opaque.finish()?;
        Ok(identities)
    }
}
