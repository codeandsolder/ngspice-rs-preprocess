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
#[derive(Clone, Debug, Eq, PartialEq, Serialize, Deserialize)]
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
}

/// Source subcircuit terminals, independent of external node aliasing.
#[derive(Clone, Debug, Eq, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum SubcircuitPins {
    /// Explicit names in source port order.
    Named { names: Vec<String> },
    /// Default one-based decimal port names.
    Ordinal { count: usize },
}

/// Source-level name mapping before subsequent primitive lowering and
/// subcircuit specialization. Scope consists of source definition names.
#[derive(Clone, Debug, Eq, PartialEq, Serialize, Deserialize)]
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

fn is_device(text: &str) -> bool {
    let mut fields = text.split_whitespace();
    let Some(name) = fields.next() else {
        return false;
    };
    let name = name.strip_prefix('!').unwrap_or(name);
    name.as_bytes().first().is_some_and(u8::is_ascii_alphabetic)
        && fields.next().is_some()
        && !text
            .trim_end()
            .to_ascii_uppercase()
            .ends_with(" SPICE MACRO-MODEL")
}

fn device_name(token: &str, context: DialectContext) -> Result<(String, String)> {
    let prefix = if token.starts_with('!') { "!" } else { "" };
    let raw = token.strip_prefix('!').unwrap_or(token);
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
            ".ENDS" => {
                ensure!(
                    stack.len() > 1,
                    "unmatched .ends while resolving device identities"
                );
                scopes[scope].end = line_index + 1;
                stack.pop();
            }
            _ if is_device(&line.text) => {
                budget.charge(Resource::GeneratedNodes, 1)?;
                charge_scope_copy(&scopes[scope].path, budget)?;
                budget.charge(
                    Resource::EmittedBytes,
                    line.source
                        .len()
                        .saturating_add(first.len().saturating_mul(3)),
                )?;
                let (displayed, linked) = device_name(first, line.context)?;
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
                    simetrix: if line.context.language == SourceDialect::Simetrix {
                        Some(SimetrixIdentity {
                            separator: line.context.separator,
                            definition_id: None,
                            owner_id: None,
                            program_id: None,
                            schematic_scopes: Vec::new(),
                            subcircuit_pins: subcircuit_pins(&line.text, budget)?,
                        })
                    } else {
                        None
                    },
                };
                scopes[scope].insert(&mapping)?;
                identity = Some(identities.len());
                identities.push(mapping);
            }
            _ => {}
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
            let rewritten =
                control_references(&format!("{}{tail}", identity.linked), identity, scope)?;
            expression_references(&rewritten, scope, budget)?
        } else if first_token(&line.text).is_some_and(|first| {
            first.eq_ignore_ascii_case(".param") || first.eq_ignore_ascii_case(".func")
        }) {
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
