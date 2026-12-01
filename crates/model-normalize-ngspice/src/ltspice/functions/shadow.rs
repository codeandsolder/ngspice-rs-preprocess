//! Hygienic projection of source macros that collide with native intrinsics.
//!
//! `LTspice` expands macros in the calling definition's local/global namespace.
//! Give each source declaration an implementation identity and each explicit
//! call (name, arity) a dispatch identity. Local dispatchers override global
//! dispatchers; nested definitions mask enclosing local declarations.

use super::{expression_calls, first, name, reserved};
use crate::{
    IdentifierAllocator, MappedNormalization, NormalizationPass, SourceDialects, expression_start,
    lexical::{self, Edit, Statement},
    linked_source::SourceDialect,
    model_card::parse_function_signature,
};
use anyhow::{Context, Result, ensure};
use model_preprocess_command::{Resource, WorkBudget};
use std::collections::{BTreeMap, BTreeSet};

type Name = Vec<u8>;

#[derive(Debug)]
struct Definition {
    line: usize,
    origin: usize,
    arity: usize,
    implementation: Name,
}

#[derive(Default)]
struct Scope {
    parent: Option<usize>,
    nested: bool,
    definitions: BTreeMap<Name, Definition>,
}

struct Dispatch {
    origin: usize,
    calls: BTreeMap<usize, Name>,
}

pub(in crate::ltspice) struct MacroBinding {
    scopes: Vec<Scope>,
    dispatch: BTreeMap<Name, Dispatch>,
    declarations: BTreeMap<usize, Name>,
    used: Option<IdentifierAllocator>,
    budget: WorkBudget,
}

fn collision(name: &[u8]) -> bool {
    std::str::from_utf8(name).is_ok_and(|name| {
        crate::parameter_scope::reserved_parameter(
            &name.to_ascii_lowercase(),
            SourceDialect::Native,
        ) || crate::native_scalar::Function::from_name(name).is_some()
    }) || name.eq_ignore_ascii_case(b"table")
        || crate::ltspice::HELPERS
            .iter()
            .any(|(intrinsic, _)| name.eq_ignore_ascii_case(intrinsic))
}

impl MacroBinding {
    pub(in crate::ltspice) const fn budget(&self) -> &WorkBudget {
        &self.budget
    }

    pub(in crate::ltspice) fn discover(
        body: &[u8],
        origins: &[usize],
        dialects: SourceDialects<'_>,
        budget: &WorkBudget,
    ) -> Result<Self> {
        budget.charge(Resource::ScannedBytes, body.len())?;
        if !body
            .windows(5)
            .any(|word| word.eq_ignore_ascii_case(b".func"))
        {
            return Ok(Self {
                scopes: Vec::new(),
                dispatch: BTreeMap::new(),
                declarations: BTreeMap::new(),
                used: None,
                budget: budget.clone(),
            });
        }
        let mut scopes = vec![Scope::default()];
        let mut current = 0;
        let mut control = false;
        for statement in lexical::statements(body)? {
            budget.charge(Resource::Statements, 1)?;
            let keyword = first(&statement.text);
            if keyword.eq_ignore_ascii_case(b".control") {
                control = true;
            } else if keyword.eq_ignore_ascii_case(b".endc") {
                control = false;
            } else if !control {
                if keyword.eq_ignore_ascii_case(b".subckt") {
                    scopes[current].nested = true;
                    budget.charge(Resource::GeneratedNodes, 1)?;
                    scopes.push(Scope {
                        parent: Some(current),
                        ..Scope::default()
                    });
                    current = scopes.len() - 1;
                } else if keyword.eq_ignore_ascii_case(b".ends") {
                    current = scopes[current].parent.context("unmatched LTspice .ends")?;
                } else if keyword.eq_ignore_ascii_case(b".func")
                    && dialects.at_mapped(origins, statement.line)? == SourceDialect::Ltspice
                {
                    Self::record(&mut scopes[current], &statement, origins, budget)?;
                }
            }
        }
        ensure!(current == 0, "unclosed LTspice macro scope");
        let selected = scopes
            .iter()
            .enumerate()
            .flat_map(|(index, scope)| {
                scope
                    .definitions
                    .keys()
                    .filter(move |name| collision(name) || index != 0 && scope.nested)
            })
            .cloned()
            .collect::<BTreeSet<_>>();
        let mut result = Self {
            scopes,
            dispatch: BTreeMap::new(),
            declarations: BTreeMap::new(),
            used: None,
            budget: budget.clone(),
        };
        if !selected.is_empty() {
            result.allocate(body, &selected)?;
        }
        Ok(result)
    }

    fn record(
        scope: &mut Scope,
        statement: &Statement,
        origins: &[usize],
        budget: &WorkBudget,
    ) -> Result<()> {
        let span = name(&statement.text)?;
        let (signature, _) =
            parse_function_signature(std::str::from_utf8(&statement.text[span.start..])?)?;
        let identifier = signature.name.into_bytes().to_ascii_uppercase();
        ensure!(!reserved(&identifier), "reserved LTspice phase operation");
        budget.charge(Resource::GeneratedNodes, 1)?;
        budget.charge(Resource::EmittedBytes, identifier.len())?;
        let definition = Definition {
            line: statement.line,
            origin: origins[statement.line - 1],
            arity: signature.formals.len(),
            implementation: Vec::new(),
        };
        ensure!(
            scope
                .definitions
                .insert(identifier.clone(), definition)
                .is_none(),
            "duplicate LTspice function {} in one scope",
            String::from_utf8_lossy(&identifier)
        );
        Ok(())
    }

    fn allocate(&mut self, body: &[u8], selected: &BTreeSet<Name>) -> Result<()> {
        let mut used = IdentifierAllocator::new(body, &self.budget)?;
        for scope in &mut self.scopes {
            for (name, definition) in &mut scope.definitions {
                if !selected.contains(name) {
                    continue;
                }
                definition.implementation = used.fresh(b"lt_macro_implementation")?;
                self.declarations
                    .insert(definition.line, definition.implementation.clone());
                self.dispatch
                    .entry(name.clone())
                    .or_insert_with(|| Dispatch {
                        origin: definition.origin,
                        calls: BTreeMap::new(),
                    });
            }
        }
        self.used = Some(used);
        Ok(())
    }

    fn call_edits(
        &mut self,
        text: &[u8],
        calls: impl IntoIterator<Item = std::ops::Range<usize>>,
    ) -> Result<Vec<Edit>> {
        let Some(used) = &mut self.used else {
            return Ok(Vec::new());
        };
        let mut edits = Vec::new();
        let mut opaque_end = 0;
        for call in calls {
            if call.start < opaque_end {
                continue;
            }
            self.budget.charge(Resource::EvaluationSteps, 1)?;
            let identifier = text[call.clone()].to_ascii_uppercase();
            // Electrical probe arguments are identifiers, not macro calls.
            if matches!(identifier.as_slice(), b"V" | b"I") {
                opaque_end = lexical::call_span(text, call, &self.budget)?.end;
                continue;
            }
            let Some(dispatch) = self.dispatch.get_mut(&identifier) else {
                continue;
            };
            let (_, arguments) = lexical::call_arguments(text, call.clone(), &self.budget)?;
            let alias = match dispatch.calls.entry(arguments.len()) {
                std::collections::btree_map::Entry::Occupied(entry) => entry.into_mut(),
                std::collections::btree_map::Entry::Vacant(entry) => {
                    entry.insert(used.fresh(b"lt_macro_dispatch")?)
                }
            };
            self.budget.charge(Resource::EmittedBytes, alias.len())?;
            edits.push((call, alias.clone()));
        }
        Ok(edits)
    }

    // Only the static branch of a TRIGGER group comes through here. Its
    // independently compiled runtime alternative retains source intrinsics.
    pub(in crate::ltspice) fn expression(&mut self, raw: &str) -> Result<Option<String>> {
        if self.dispatch.is_empty() {
            return Ok(None);
        }
        self.budget.charge(Resource::ScannedBytes, raw.len())?;
        let text = raw.as_bytes();
        let edits = self.call_edits(text, lexical::function_calls(text, 0))?;
        lexical::apply_budgeted_edits(text, edits, &self.budget)?
            .map(String::from_utf8)
            .transpose()
            .map_err(Into::into)
    }

    pub(in crate::ltspice) fn project_cards(
        &mut self,
        body: &[u8],
        origins: &[usize],
        dialects: SourceDialects<'_>,
    ) -> Result<Option<Vec<u8>>> {
        if self.dispatch.is_empty() {
            return Ok(None);
        }
        self.budget.charge(Resource::ScannedBytes, body.len())?;
        let mut edits = Vec::new();
        let mut control = false;
        for statement in lexical::statements(body)? {
            self.budget.charge(Resource::Statements, 1)?;
            let text = &statement.text;
            let keyword = first(text);
            if keyword.eq_ignore_ascii_case(b".control") {
                control = true;
            } else if keyword.eq_ignore_ascii_case(b".endc") {
                control = false;
            } else if !control
                && dialects.at_mapped(origins, statement.line)? == SourceDialect::Ltspice
            {
                if let Some(alias) = self.declarations.get(&statement.line) {
                    lexical::replace_span(&statement, name(text)?, alias, &mut edits);
                }
                // Independent source parsing knows the waveform and trigger
                // boundaries; never mistake SIN/EXP cards for macro calls.
                if matches!(keyword.first(), Some(b'V' | b'v' | b'I' | b'i')) {
                    continue;
                }
                if let Some(start) = expression_start(text, keyword)? {
                    for (span, alias) in self.call_edits(text, expression_calls(text, start))? {
                        lexical::replace_span(&statement, span, &alias, &mut edits);
                    }
                }
            }
        }
        lexical::apply_budgeted_edits(body, edits, &self.budget)
    }

    pub(super) fn generated_dispatch(&self, name: &[u8]) -> bool {
        self.dispatch.values().any(|dispatch| {
            dispatch
                .calls
                .values()
                .any(|alias| alias.eq_ignore_ascii_case(name))
        })
    }

    fn emit_name(
        &self,
        scope: usize,
        name: &[u8],
        dispatch: &Dispatch,
        rows: &mut Rows,
    ) -> Result<()> {
        let definition = self.scopes[scope]
            .definitions
            .get(name)
            .or_else(|| self.scopes[0].definitions.get(name));
        for (&arity, alias) in &dispatch.calls {
            let (target, origin) =
                definition.map_or((Target::Call(name), dispatch.origin), |definition| {
                    let target = if definition.arity == arity {
                        Target::Call(&definition.implementation)
                    } else {
                        // Defer this failed static call to occurrence evaluation.
                        // A trigger may still have a valid intrinsic runtime phase.
                        Target::Invalid
                    };
                    (target, definition.origin)
                });
            rows.push(alias, target, arity, origin, &self.budget)?;
        }
        Ok(())
    }

    fn dispatch_rows(&self, scope: usize, rows: &mut Rows) -> Result<()> {
        if scope == 0 {
            for (name, dispatch) in &self.dispatch {
                self.budget.charge(Resource::EvaluationSteps, 1)?;
                self.emit_name(0, name, dispatch, rows)?;
            }
            return Ok(());
        }
        // Only local declarations and names that an enclosing local scope
        // would leak into this definition need a dispatcher. Unrelated names
        // already resolve globally, independent of the number of siblings.
        let mut names = BTreeSet::new();
        let mut current = Some(scope);
        while let Some(index) = current.filter(|&index| index != 0) {
            for name in self.scopes[index].definitions.keys() {
                self.budget.charge(Resource::EvaluationSteps, 1)?;
                if self.dispatch.contains_key(name) {
                    self.budget.charge(Resource::GeneratedNodes, 1)?;
                    names.insert(name);
                }
            }
            current = self.scopes[index].parent;
        }
        for name in names {
            self.emit_name(scope, name, &self.dispatch[name], rows)?;
        }
        Ok(())
    }

    pub(in crate::ltspice) fn emit(
        &self,
        input: &mut MappedNormalization,
        title: usize,
        title_lines: usize,
    ) -> Result<()> {
        if self.dispatch.is_empty() {
            return Ok(());
        }
        let body = &input.model.bytes[title..];
        let mut rows = Rows::default();
        self.dispatch_rows(0, &mut rows)?;
        let mut edits = Vec::new();
        let mut inserted = BTreeMap::new();
        rows.insert(0, 1, &mut edits, &mut inserted);
        let mut current = 0;
        let mut next = 1;
        let mut control = false;
        self.budget.charge(Resource::ScannedBytes, body.len())?;
        for statement in lexical::statements(body)? {
            self.budget.charge(Resource::Statements, 1)?;
            let keyword = first(&statement.text);
            if keyword.eq_ignore_ascii_case(b".control") {
                control = true;
            } else if keyword.eq_ignore_ascii_case(b".endc") {
                control = false;
            } else if !control {
                if keyword.eq_ignore_ascii_case(b".subckt") {
                    current = next;
                    next += 1;
                } else if keyword.eq_ignore_ascii_case(b".ends") {
                    self.dispatch_rows(current, &mut rows)?;
                    rows.insert(statement.start, statement.line, &mut edits, &mut inserted);
                    current = self.scopes[current]
                        .parent
                        .context("unmatched macro scope")?;
                }
            }
        }
        ensure!(
            current == 0 && next == self.scopes.len(),
            "LTspice macro scope mapping changed during source lowering"
        );
        if let Some(rewritten) = lexical::apply_budgeted_edits(body, edits, &self.budget)? {
            let origins = input.input_lines[title_lines..]
                .iter()
                .enumerate()
                .flat_map(|(index, origin)| {
                    inserted
                        .remove(&(index + 1))
                        .into_iter()
                        .flatten()
                        .chain([*origin])
                })
                .collect::<Vec<_>>();
            ensure!(
                inserted.is_empty()
                    && origins.len() == rewritten.split_inclusive(|byte| *byte == b'\n').count(),
                "LTspice macro origin mapping is inconsistent"
            );
            input.model.bytes.truncate(title);
            input.model.bytes.extend_from_slice(&rewritten);
            input.input_lines.truncate(title_lines);
            input.input_lines.extend(origins);
        }
        input
            .model
            .passes
            .push(NormalizationPass::LtspiceIntrinsics);
        Ok(())
    }
}

#[derive(Clone, Copy)]
enum Target<'a> {
    Call(&'a [u8]),
    Invalid,
}

#[derive(Default)]
struct Rows {
    bytes: Vec<u8>,
    origins: Vec<usize>,
}

impl Rows {
    fn push(
        &mut self,
        alias: &[u8],
        target: Target<'_>,
        arity: usize,
        origin: usize,
        budget: &WorkBudget,
    ) -> Result<()> {
        use std::io::Write as _;
        budget.charge(Resource::GeneratedNodes, arity.saturating_add(1))?;
        let start = self.bytes.len();
        self.bytes.extend_from_slice(b".func ");
        self.bytes.extend_from_slice(alias);
        self.bytes.push(b'(');
        let arguments = (0..arity)
            .map(|index| format!("lt_arg{index}"))
            .collect::<Vec<_>>()
            .join(",");
        write!(&mut self.bytes, "{arguments}) {{")?;
        match target {
            Target::Call(callee) => {
                self.bytes.extend_from_slice(callee);
                writeln!(&mut self.bytes, "({arguments})}}")?;
            }
            Target::Invalid => {
                writeln!(
                    &mut self.bytes,
                    "{}(0)}}",
                    crate::native_scalar::LTSPICE_INVALID_PHASE
                )?;
            }
        }
        budget.charge(Resource::EmittedBytes, self.bytes.len() - start)?;
        self.origins.push(origin);
        Ok(())
    }

    fn insert(
        &mut self,
        offset: usize,
        line: usize,
        edits: &mut Vec<Edit>,
        inserted: &mut BTreeMap<usize, Vec<usize>>,
    ) {
        if !self.bytes.is_empty() {
            edits.push((offset..offset, std::mem::take(&mut self.bytes)));
            inserted.entry(line).or_default().append(&mut self.origins);
        }
    }
}
