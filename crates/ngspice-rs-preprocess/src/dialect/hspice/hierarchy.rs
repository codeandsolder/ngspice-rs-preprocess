//! Explicit HSPICE occurrence bindings. Symbolic aliases avoid evaluating
//! parameters at preparation time, so native analysis still owns expressions.
//! Electrical instance names and terminal identities are never flattened.
use super::{
    LoweredExpansion, SelectedModels, analysis_plan, map_value_tail, map_values, models, mos,
    simetrix,
};
use crate::{HspiceMosDeck, ModelBinding, ModelBindingKind, ModelTarget, OriginLine};
use anyhow::{Context, Result, ensure};
use model_normalize_ngspice::{
    controlled_transfer::{ControlledTransfer, TransferEmitter},
    linked_source::RootKind,
    model_card::{parse_assignments, parse_model_card, positional_prefix},
    parameter_scope::{ModelLibrary, SubcircuitIndex},
    pspice::{
        digital_options::DigitalOptions,
        digital_source::DigitalDeclaration,
        nodes::{NodeKind, NodeReference},
        optional_ports::{OptionalPorts, PortArgument},
    },
    statement_token_spans,
    waveform::{PreparedWaveform, WaveformSpec},
};
use model_preprocess_command::{Resource, WorkBudget};
use model_preprocess_simplis::{
    bind_ordered_actuals, lower_spice_expression, rewrite_parameter_symbols,
    source_dialect::{DialectContext, SourceDialect, model_mapping::Device},
    validate_simetrix_parameter_name,
};
use std::fmt::Write as _;
use std::{
    collections::{BTreeMap, BTreeSet},
    sync::Arc,
};

mod automatic;
mod digital;
mod functions;
use functions::{BindContext, Functions, Scope};

#[derive(Clone, Copy, Default, PartialEq, Eq)]
pub enum Precedence {
    #[default]
    Global,
    Local,
}

type Names = BTreeMap<String, String>;
type Rows = Vec<(String, usize)>;

#[derive(Clone)]
struct Parameter {
    value: String,
    line: usize,
    actual: bool,
}

type Parameters = BTreeMap<String, Parameter>;

struct Call {
    scope: usize,
    instance: String,
    actual_nodes: Vec<String>,
    actuals: Parameters,
    multiplier: Option<String>,
}

#[derive(Default)]
struct Definition {
    body: Vec<usize>,
    parameters: Parameters,
    functions: Functions,
}

fn collect_parameters(
    fields: &str,
    line: usize,
    actual: bool,
    language: SourceDialect,
    parameters: &mut Parameters,
    budget: &WorkBudget,
) -> Result<()> {
    budget.charge(Resource::ScannedBytes, fields.len())?;
    for field in parse_assignments(fields)? {
        budget.charge(Resource::GeneratedNodes, 1)?;
        let name = field.name.to_ascii_uppercase();
        ensure!(
            name.as_bytes().first().is_some_and(u8::is_ascii_alphabetic),
            "invalid HSPICE parameter name {name}"
        );
        if language == SourceDialect::Simetrix {
            validate_simetrix_parameter_name(&name)?;
            ensure!(
                !parameters.contains_key(&name),
                "duplicate SIMetrix parameter {name}"
            );
        }
        parameters.insert(
            name,
            Parameter {
                value: field.expression.context("missing parameter value")?,
                line,
                actual,
            },
        );
    }
    Ok(())
}

fn collect_definitions(
    source: &ModelLibrary,
    lines: &[&str],
    contexts: &[DialectContext],
    native_functions: &BTreeSet<String>,
    budget: &WorkBudget,
) -> Result<Vec<Definition>> {
    budget.charge(Resource::GeneratedNodes, source.scopes.len())?;
    let mut definitions = (0..source.scopes.len())
        .map(|_| Definition::default())
        .collect::<Vec<_>>();
    let starts = source
        .scopes
        .iter()
        .enumerate()
        .skip(1)
        .map(|(id, scope)| (scope.source_line - 1, id))
        .collect::<BTreeMap<_, _>>();
    let mut owner = 0;
    for (line, text) in lines.iter().enumerate().skip(1) {
        budget.charge(Resource::Statements, 1)?;
        budget.charge(Resource::ScannedBytes, text.len())?;
        if let Some(&child) = starts.get(&line) {
            ensure!(
                source.scopes[child].parent == Some(owner),
                "inconsistent lexical scope index"
            );
            owner = child;
            let (_, fields) = positional_prefix(text);
            collect_parameters(
                fields,
                line,
                false,
                contexts[line].language,
                &mut definitions[owner].parameters,
                budget,
            )?;
        } else if owner != 0 && source.scopes[owner].end_line == line + 1 {
            owner = source.scopes[owner]
                .parent
                .context("missing enclosing definition")?;
        } else {
            definitions[owner].body.push(line);
            if analysis_plan::command(text) == ".PARAM" {
                let tail = text
                    .split_once(char::is_whitespace)
                    .context("empty parameter declaration")?
                    .1;
                collect_parameters(
                    tail,
                    line,
                    false,
                    contexts[line].language,
                    &mut definitions[owner].parameters,
                    budget,
                )?;
            } else if analysis_plan::command(text) == ".FUNC" {
                functions::collect(
                    text,
                    line,
                    native_functions,
                    &mut definitions[owner].functions,
                    budget,
                )?;
            }
        }
    }
    ensure!(owner == 0, "unclosed HSPICE hierarchy");
    Ok(definitions)
}

pub(super) fn inner(expression: &str) -> &str {
    expression
        .trim()
        .strip_prefix('{')
        .and_then(|text| text.strip_suffix('}'))
        .unwrap_or_else(|| expression.trim())
}

struct BoundCard {
    text: String,
    value_start: Option<usize>,
}

impl BoundCard {
    fn unmodeled(text: &str) -> Self {
        Self {
            text: text.to_owned(),
            value_start: None,
        }
    }

    fn bind(
        self,
        context: DialectContext,
        scope: &Scope,
        limit: usize,
        budget: &WorkBudget,
    ) -> Result<String> {
        if let Some(offset) = self.value_start {
            // The declaration-aware reference parser owns the model boundary.
            // No structural terminal or model name enters the expression pass.
            map_value_tail(&self.text, offset, limit, budget, |value, remaining| {
                let value = lower_spice_expression(value, context, remaining, budget)?;
                bind_value_fields(&value, scope, remaining, budget)
            })
        } else {
            map_values(
                &self.text,
                context.language,
                limit,
                budget,
                |value, remaining| bind_value_fields(value, scope, remaining, budget),
            )
        }
    }
}

fn bind_value_fields(
    value: &str,
    scope: &Scope,
    remaining: usize,
    budget: &WorkBudget,
) -> Result<String> {
    // Explicit braces make standalone positional parameters native values;
    // the common expression scanner handles expressions without renaming
    // node/current probes, function names or assignment destinations.
    budget.charge(Resource::EvaluationSteps, value.len())?;
    let value = scope.calls(value)?;
    budget.charge(Resource::EmittedBytes, value.len())?;
    let tokens = statement_token_spans(&value)?;
    let names = &scope.names;
    let mut output = String::new();
    let mut previous = 0;
    for (index, range) in tokens.iter().enumerate() {
        output.push_str(&value[previous..range.start]);
        let word = &value[range.clone()];
        let assignment = tokens
            .get(index + 1)
            .is_some_and(|next| &value[next.clone()] == "=");
        if assignment {
            output.push_str(word);
        } else if let Some(alias) = names.get(&word.to_ascii_uppercase()) {
            budget.charge(Resource::EmittedBytes, alias.len().saturating_add(2))?;
            write!(output, "{{{alias}}}")?;
        } else {
            output.push_str(&rewrite_parameter_symbols(word, names, true, budget)?);
        }
        previous = range.end;
    }
    output.push_str(&value[previous..]);
    ensure!(
        output.len() <= remaining,
        "HSPICE expression binding byte budget exceeded"
    );
    Ok(output)
}

fn multiplier_card(text: &str, factor: Option<&str>) -> Result<String> {
    let Some(factor) = factor else {
        return Ok(text.to_owned());
    };
    let command = analysis_plan::command(text);
    if command.is_empty() || command.starts_with(['.', '*']) {
        return Ok(text.to_owned());
    }
    let tokens = statement_token_spans(text)?;
    let device = command.as_bytes()[0];
    // Native parallel multiplicity is available for these devices. Voltage
    // sources (including dependent voltage sources) have no parallel factor.
    let current_behavioral = device == b'B'
        && tokens
            .get(3)
            .is_some_and(|range| text[range.clone()].eq_ignore_ascii_case("I"));
    if matches!(device, b'V' | b'E' | b'H') || device == b'B' && !current_behavioral {
        return Ok(text.to_owned());
    }
    ensure!(
        matches!(
            device,
            b'R' | b'C' | b'L' | b'I' | b'G' | b'F' | b'D' | b'M' | b'Q' | b'J'
        ) || current_behavioral,
        "unqualified multiplier on HSPICE device {command}"
    );
    let mut explicit = None;
    for (index, range) in tokens.iter().enumerate().skip(3) {
        if text[range.clone()].eq_ignore_ascii_case("M")
            && tokens
                .get(index + 1)
                .is_some_and(|eq| &text[eq.clone()] == "=")
        {
            let value = tokens
                .get(index + 2)
                .context("missing element multiplier")?;
            ensure!(
                explicit.replace(value.clone()).is_none(),
                "duplicate element multiplier"
            );
        }
    }
    let mut out = text.to_owned();
    if let Some(range) = explicit {
        let value = inner(&text[range.clone()]);
        out.replace_range(range, &format!("{{({value})*({factor})}}"));
    } else {
        write!(out, " m={{{factor}}}")?;
    }
    Ok(out)
}

#[derive(Default)]
struct ModelFrame<'a> {
    exact: BTreeMap<String, mos::ModelAlias<'a>>,
    bins: BTreeMap<String, Vec<mos::ModelAlias<'a>>>,
}

impl<'a> ModelFrame<'a> {
    fn insert(&mut self, name: String, alias: mos::ModelAlias<'a>) -> Result<()> {
        ensure!(
            !self.exact.contains_key(&name),
            "duplicate HSPICE model {name}"
        );
        if alias.selection.context.language == SourceDialect::Hspice
            && (alias.selection.mapping.device == Device::Bsim4
                || mos::source_bsim3(alias.selection))
            && let Some((base, extension)) = name.split_once('.')
        {
            ensure!(
                !base.is_empty() && !extension.is_empty(),
                "invalid HSPICE bin name {name}"
            );
            self.bins
                .entry(base.to_owned())
                .or_default()
                .push(alias.clone());
        }
        self.exact.insert(name, alias);
        Ok(())
    }
}

struct Binder<'a, 'd> {
    target: ModelTarget,
    budget: &'a WorkBudget,
    source: &'a ModelLibrary,
    index: SubcircuitIndex,
    lines: &'a [&'a str],
    contexts: &'a [DialectContext],
    selections: &'a SelectedModels,
    selection_indices: BTreeMap<usize, usize>,
    model_bindings: Vec<ModelBinding>,
    instance_path: Vec<String>,
    transfers: &'a BTreeMap<usize, ControlledTransfer>,
    optional_ports: &'a BTreeMap<usize, OptionalPorts>,
    digital: &'d BTreeMap<usize, DigitalDeclaration>,
    digital_scopes: Vec<digital::ScopeFrame>,
    digital_topology: digital::Topology,
    pending_digital: Vec<digital::Pending<'d>>,
    root_ports: Vec<BTreeMap<String, String>>,
    waveforms: &'a BTreeMap<usize, PreparedWaveform>,
    bound_waveforms: Vec<PreparedWaveform>,
    native_scopes: Vec<String>,
    transfer_emitter: TransferEmitter<'a>,
    definitions: Vec<Definition>,
    known_functions: Arc<BTreeSet<String>>,
    precedence: Precedence,
    xmult_in_exp: bool,
    prefix: String,
    serial: usize,
    active: Vec<usize>,
    model_frames: Vec<(usize, Arc<ModelFrame<'a>>)>,
    digital_model_frames: Vec<Vec<(usize, Arc<ModelFrame<'a>>)>>,
    pending_mos: BTreeMap<String, mos::Pending<'a>>,
    parameters: Rows,
    emitted_definitions: Rows,
    emitted_bytes: usize,
    limit: usize,
}

impl<'a, 'd> Binder<'a, 'd> {
    fn account(&mut self, text: String, line: usize) -> Result<(String, usize)> {
        self.budget.charge(Resource::GeneratedNodes, 1)?;
        self.budget
            .charge(Resource::EmittedBytes, text.len().saturating_add(1))?;
        self.emitted_bytes = self
            .emitted_bytes
            .saturating_add(text.len().saturating_add(1));
        ensure!(
            self.emitted_bytes <= self.limit,
            "HSPICE occurrence expansion byte budget exceeded"
        );
        Ok((text, line))
    }

    fn fresh(&mut self, kind: char) -> Result<String> {
        self.budget.charge(Resource::GeneratedNodes, 1)?;
        self.serial = self
            .serial
            .checked_add(1)
            .context("HSPICE occurrence identity overflow")?;
        Ok(format!("{}{kind}{}", self.prefix, self.serial))
    }

    fn declare(&mut self, name: &str, value: &str, line: usize) -> Result<()> {
        let text = format!(".param {name}={{{}}}", inner(value));
        let row = self.account(text, line)?;
        self.parameters.push(row);
        Ok(())
    }

    fn definition_language(&self, scope: usize) -> SourceDialect {
        if scope == 0 {
            self.contexts[0].language
        } else {
            self.contexts[self.source.scopes[scope].source_line - 1].language
        }
    }

    fn precedence(&self, scope: usize) -> Precedence {
        if self.definition_language(scope) == SourceDialect::Hspice {
            self.precedence
        } else {
            Precedence::Local
        }
    }

    fn bind_scope(&mut self, scope: usize, names: Names, parent: Option<&Scope>) -> Result<Scope> {
        let budget = self.budget.clone();
        functions::charge_declarations(&self.definitions[scope].functions, &budget)?;
        let local = self.definitions[scope].functions.clone();
        let precedence = self.precedence(scope);
        let limit = self.limit.saturating_sub(self.emitted_bytes);
        let (scope, rows) = Scope::bind(
            names,
            parent,
            local,
            BindContext {
                precedence,
                known: Arc::clone(&self.known_functions),
                limit,
                budget: &budget,
            },
            |kind| self.fresh(kind),
        )?;
        for (text, line) in rows {
            let row = self.account(text, line)?;
            self.parameters.push(row);
        }
        Ok(scope)
    }

    fn visible(
        &mut self,
        scope: usize,
        caller: &Scope,
        root: &Scope,
        actuals: Parameters,
    ) -> Result<Scope> {
        // PSpice parameters/functions defined in a subcircuit are private to
        // that definition. Only main-circuit declarations are inherited;
        // actual argument expressions still evaluate in the calling instance.
        // PSpice A/D Reference Guide 10.5, .SUBCKT and X, pp. 99–101, 317.
        let parent = if matches!(
            self.definition_language(scope),
            SourceDialect::Pspice | SourceDialect::Simetrix
        ) {
            root
        } else {
            caller
        };
        let parameters = &self.definitions[scope].parameters;
        self.budget.charge(
            Resource::GeneratedNodes,
            parameters.len().saturating_add(parent.names.len()),
        )?;
        for (name, parameter) in parameters {
            self.budget.charge(
                Resource::EmittedBytes,
                name.len().saturating_add(parameter.value.len()),
            )?;
        }
        for (name, alias) in &parent.names {
            self.budget.charge(
                Resource::EmittedBytes,
                name.len().saturating_add(alias.len()),
            )?;
        }
        let mut definitions = parameters.clone();
        definitions.extend(actuals);
        if self.precedence(scope) == Precedence::Global {
            definitions.retain(|name, _| !parent.names.contains_key(name));
        }
        let mut names = parent.names.clone();
        for name in definitions.keys() {
            names.insert(name.clone(), self.fresh('p')?);
        }
        let scope = self.bind_scope(scope, names, Some(parent))?;
        for (name, parameter) in definitions {
            let visible = if parameter.actual { caller } else { &scope };
            let expression = visible.expression(&parameter.value)?;
            self.declare(&scope.names[&name], &expression, parameter.line)?;
        }
        Ok(scope)
    }

    fn record_model_binding(
        &mut self,
        line: usize,
        alias: &str,
        kind: ModelBindingKind,
    ) -> Result<()> {
        self.budget.charge(
            Resource::GeneratedNodes,
            self.instance_path.len().saturating_add(1),
        )?;
        for component in &self.instance_path {
            self.budget
                .charge(Resource::EmittedBytes, component.len())?;
        }
        self.budget.charge(Resource::EmittedBytes, alias.len())?;
        self.model_bindings.push(ModelBinding {
            selection: *self
                .selection_indices
                .get(&line)
                .context("missing model selection index")?,
            instance_path: self.instance_path.clone(),
            alias: alias.to_owned(),
            kind,
        });
        Ok(())
    }

    fn enter_models(&mut self, scope: usize, names: &Scope) -> Result<()> {
        let mut aliases = ModelFrame::default();
        self.budget
            .charge(Resource::GeneratedNodes, self.definitions[scope].body.len())?;
        for line in self.definitions[scope].body.clone() {
            self.budget.charge(Resource::Statements, 1)?;
            self.budget
                .charge(Resource::ScannedBytes, self.lines[line].len())?;
            if analysis_plan::command(self.lines[line]) != ".MODEL" {
                continue;
            }
            let mut card = parse_model_card(self.lines[line], line + 1, &[])?;
            let selection = self
                .selections
                .get(&line)
                .context("missing typed model selection")?;
            let instance_temperature = if let Some(value) =
                simetrix::take_instance_temperature(&mut card, selection, self.budget)?
            {
                let expression = names.expression(&value)?;
                let temperature = self.fresh('t')?;
                self.declare(&temperature, &expression, line)?;
                Some(temperature)
            } else {
                None
            };
            let alias = self.fresh('d')?;
            let kind = if mos::source_bsim3(selection) {
                ModelBindingKind::PreparedBsim3
            } else if mos::source_bsim4(selection, self.target) {
                ModelBindingKind::PreparedBsim4
            } else if mos::simetrix_mos(selection) {
                ModelBindingKind::ProjectedMos
            } else {
                ModelBindingKind::Native
            };
            self.record_model_binding(line, &alias, kind)?;
            self.budget.charge(Resource::EmittedBytes, alias.len())?;
            aliases.insert(
                card.name.to_ascii_uppercase(),
                mos::ModelAlias {
                    alias: alias.clone(),
                    selection,
                    instance_temperature,
                },
            )?;
            let text = models::render(&card, &alias, self.budget, |value| names.expression(value))?;
            let row = self.account(text, line)?;
            self.parameters.push(row);
        }
        self.model_frames.push((scope, Arc::new(aliases)));
        Ok(())
    }

    fn candidates(
        &self,
        mut scope: usize,
        model: &str,
        mos: bool,
    ) -> Result<Vec<mos::Candidate<'a>>> {
        let mut candidates = Vec::new();
        loop {
            self.budget
                .charge(Resource::EvaluationSteps, self.model_frames.len())?;
            let (_, aliases) = self
                .model_frames
                .iter()
                .rev()
                .find(|(id, _)| *id == scope)
                .context("inactive lexical HSPICE model scope")?;
            if let Some(alias) = aliases.exact.get(model) {
                self.budget.charge(Resource::GeneratedNodes, 1)?;
                self.budget.charge(
                    Resource::EmittedBytes,
                    alias
                        .alias
                        .len()
                        .saturating_add(alias.instance_temperature.as_ref().map_or(0, String::len)),
                )?;
                candidates.push(mos::Candidate {
                    model: alias.clone(),
                    exact: true,
                });
                break;
            }
            if mos && let Some(bins) = aliases.bins.get(model) {
                for alias in bins {
                    self.budget.charge(Resource::GeneratedNodes, 1)?;
                    self.budget.charge(
                        Resource::EmittedBytes,
                        alias.alias.len().saturating_add(
                            alias.instance_temperature.as_ref().map_or(0, String::len),
                        ),
                    )?;
                    candidates.push(mos::Candidate {
                        model: alias.clone(),
                        exact: false,
                    });
                }
            }
            let Some(parent) = self.source.scopes[scope].parent else {
                break;
            };
            scope = parent;
        }
        Ok(candidates)
    }

    // A modeled passive has a positional value and a model declaration.
    // The PSpice projection leaves its multiplier in a declaration-scoped
    // scalar expression; never interpret its model name as that expression.
    fn passive_reference(
        &self,
        scope: usize,
        text: &str,
        language: SourceDialect,
        ranges: &[std::ops::Range<usize>],
    ) -> Result<Option<std::ops::Range<usize>>> {
        let mut selected = None;
        let positions = if language == SourceDialect::Pspice {
            &[3][..]
        } else {
            &[3, 4][..]
        };
        for &index in positions {
            let Some(range) = ranges.get(index) else {
                continue;
            };
            if ranges
                .get(index + 1)
                .is_some_and(|next| &text[next.clone()] == "=")
                || ranges
                    .get(index.saturating_sub(1))
                    .is_some_and(|previous| &text[previous.clone()] == "=")
            {
                continue;
            }
            if !self
                .candidates(scope, &text[range.clone()].to_ascii_uppercase(), false)?
                .is_empty()
            {
                ensure!(
                    selected.replace(range.clone()).is_none(),
                    "ambiguous modeled passive {text}"
                );
            }
        }
        Ok(selected)
    }

    fn bjt_reference(&self, scope: usize, text: &str) -> Result<std::ops::Range<usize>> {
        let (prefix, _) = positional_prefix(text);
        let mut selected = None;
        for (name, end) in prefix.iter().skip(4).take(2) {
            if self
                .candidates(scope, &name.to_ascii_uppercase(), false)?
                .first()
                .is_some_and(|candidate| candidate.model.selection.mapping.letter == 'Q')
            {
                ensure!(
                    selected.replace(end - name.len()..*end).is_none(),
                    "ambiguous BJT model/substrate reference {text}"
                );
            }
        }
        selected.context("missing or unknown BJT model reference")
    }

    fn model_reference(
        &mut self,
        scope: usize,
        text: &str,
        language: SourceDialect,
    ) -> Result<BoundCard> {
        let Some(kind) = text.as_bytes().first().map(u8::to_ascii_uppercase) else {
            return Ok(BoundCard::unmodeled(text));
        };
        if !matches!(
            kind,
            b'D' | b'M' | b'R' | b'C' | b'L' | b'S' | b'W' | b'A' | b'Q' | b'J'
        ) {
            return Ok(BoundCard::unmodeled(text));
        }
        let spans = statement_token_spans(text)?;
        let range = match kind {
            b'R' | b'C' | b'L' => {
                let Some(range) = self.passive_reference(scope, text, language, &spans)? else {
                    return Ok(BoundCard::unmodeled(text));
                };
                range
            }
            // Generated PSpice switch code models end with a
            // model name, while their typed control ports contain nodes.
            b'A' if language == SourceDialect::Pspice => {
                spans.last().context("missing switch model")?.clone()
            }
            b'Q' => self.bjt_reference(scope, text)?,
            b'A' => anyhow::bail!("unqualified code model occurrence {text}"),
            _ => spans
                .get(match kind {
                    b'D' => 3,
                    b'W' | b'J' => 4,
                    _ => 5,
                })
                .context("missing device model")?
                .clone(),
        };
        let model = text[range.clone()].to_ascii_uppercase();
        let candidates = self.candidates(scope, &model, kind == b'M')?;
        ensure!(!candidates.is_empty(), "unknown model {model}");
        let mut instance_temperature = None;
        let replacement = if kind == b'M' {
            ensure!(
                candidates
                    .iter()
                    .all(|candidate| candidate.model.selection.mapping.letter == 'M'),
                "non-MOS model referenced by MOS occurrence"
            );
            let marker = self.fresh('b')?;
            let pending = mos_binding(model, candidates, language)?;
            self.pending_mos.insert(marker.clone(), pending);
            marker
        } else {
            let model = &candidates[0].model;
            let selected = &model.selection.mapping;
            let matches = if kind == b'A' {
                matches!(
                    selected.device,
                    Device::PspiceContinuousVoltageSwitch
                        | Device::PspiceContinuousCurrentSwitch
                        | Device::PspiceThresholdVoltageSwitch
                        | Device::PspiceThresholdCurrentSwitch
                )
            } else {
                selected.letter == char::from(kind)
            };
            let device = if kind == b'D' {
                "diode".to_owned()
            } else {
                char::from(kind).to_string()
            };
            ensure!(
                matches,
                "non-{device} model referenced by {device} occurrence"
            );
            if kind == b'D' && model.selection.context.language == SourceDialect::Hspice {
                super::validate_diode_geometry(text, &spans)?;
            }
            instance_temperature = model.instance_temperature.as_deref();
            model.alias.clone()
        };
        let mut output = text.to_owned();
        let value_start = (kind == b'Q').then_some(range.start + replacement.len());
        output.replace_range(range, &replacement);
        if let Some(temperature) = instance_temperature
            && model_translate_simplis::syntax::simple_assignment_value(text, "TEMP")?.is_none()
        {
            self.budget
                .charge(Resource::EmittedBytes, temperature.len().saturating_add(8))?;
            write!(output, " TEMP={{{temperature}}}")?;
        }
        Ok(BoundCard {
            text: output,
            value_start,
        })
    }

    fn call_actuals(&mut self, fields: &str, line: usize, caller: &Scope) -> Result<Parameters> {
        let language = self.contexts[line].language;
        if language != SourceDialect::Simetrix {
            let mut actuals = Parameters::new();
            collect_parameters(fields, line, true, language, &mut actuals, self.budget)?;
            return Ok(actuals);
        }
        let budget = self.budget;
        let actuals = bind_ordered_actuals(
            fields,
            &caller.names,
            budget,
            |_, _, expression, visible| {
                let expression = caller.expression_with_names(expression, visible)?;
                let alias = self.fresh('a')?;
                self.declare(&alias, &expression, line)?;
                Ok(alias)
            },
        )?;
        Ok(actuals
            .into_iter()
            .map(|(name, value)| {
                (
                    name,
                    Parameter {
                        value,
                        line,
                        actual: true,
                    },
                )
            })
            .collect())
    }

    // A PSpice omitted node resolves in the root electrical context,
    // even inside a caller with a same-named local node. Thread only
    // actually needed root terminals through specialized definitions.
    fn root_node(&mut self, node: &str) -> Result<String> {
        let Some(frame) = self.root_ports.last() else {
            return Ok(node.to_owned());
        };
        let key = node.to_ascii_lowercase();
        if let Some(alias) = frame.get(&key) {
            return Ok(alias.clone());
        }
        let alias = self.fresh('n')?;
        if !self.digital.is_empty() {
            self.digital_topology.root_alias(&alias, node)?;
        }
        self.budget.charge(Resource::GeneratedNodes, 1)?;
        self.budget.charge(Resource::EmittedBytes, key.len())?;
        self.root_ports
            .last_mut()
            .context("missing root-terminal frame")?
            .insert(key, alias.clone());
        Ok(alias)
    }

    fn call_nodes(&mut self, scope: usize, nodes: &[(&str, usize)]) -> Result<Vec<String>> {
        let opening = self.source.scopes[scope].source_line - 1;
        let Some(signature) = self.optional_ports.get(&opening) else {
            ensure!(
                nodes.len() == self.source.scopes[scope].ports.len(),
                "HSPICE subcircuit {:?} expects {} terminals, got {}",
                self.source.scopes[scope].name,
                self.source.scopes[scope].ports.len(),
                nodes.len()
            );
            return Ok(nodes.iter().map(|(node, _)| (*node).to_owned()).collect());
        };
        let actual = nodes
            .iter()
            .map(|(node, _)| NodeReference::parse(node))
            .collect::<Result<Vec<_>>>()?;
        let mut bound = Vec::new();
        for port in signature.bind(&actual)? {
            let node = match port.argument {
                PortArgument::Actual(node) => node.name.clone(),
                PortArgument::Default(node) => match node.kind {
                    NodeKind::Named if node.name.eq_ignore_ascii_case("gnd") => "0".to_owned(),
                    NodeKind::Named => self.root_node(&node.name)?,
                    NodeKind::Global => node.name.clone(),
                    _ if !self.digital.is_empty() => node.name.clone(),
                    _ => anyhow::bail!(
                        "PSpice digital optional node {} requires digital occurrence binding",
                        node.name
                    ),
                },
            };
            self.budget.charge(Resource::GeneratedNodes, 1)?;
            self.budget.charge(Resource::EmittedBytes, node.len())?;
            bound.push(node);
        }
        Ok(bound)
    }

    fn enter_digital_topology(
        &mut self,
        scope: usize,
        instance: &str,
        line: usize,
        actual_nodes: &mut [String],
    ) -> Result<()> {
        if !self.digital.is_empty() {
            self.digital_topology.enter(
                self.source,
                &self.source.scopes[scope].ports,
                actual_nodes,
                instance,
                self.contexts[line].language,
                self.budget,
            )?;
            // Reserved constant / NC spellings are not native analog node
            // names. Keep the semantic connection in the typed frame.
            if self.contexts[line].language == SourceDialect::Pspice {
                for node in actual_nodes {
                    if matches!(
                        NodeReference::parse(node)?.kind,
                        NodeKind::LogicLow
                            | NodeKind::LogicHigh
                            | NodeKind::LogicUnknown
                            | NodeKind::NotConnected
                    ) {
                        *node = self.fresh('n')?;
                    }
                }
            }
        }
        Ok(())
    }

    fn bind_multiplier(
        &mut self,
        line: usize,
        parent: &Scope,
        actuals: &mut Parameters,
        inherited_multiplier: Option<&str>,
    ) -> Result<Option<String>> {
        // HSPICE X syntax gives M a separate physical multiplier meaning.
        // PSpice X PARAMS: values are ordinary actual arguments; do not turn
        // them into a multiplier or apply the HSPICE XMULT_IN_EXP option.
        let local_multiplier = if self.contexts[line].language == SourceDialect::Hspice {
            let multiplier = actuals
                .get("M")
                .map(|parameter| parent.expression(&parameter.value))
                .transpose()?;
            if !self.xmult_in_exp {
                actuals.remove("M");
            }
            multiplier
        } else {
            None
        };
        Ok(if let Some(local) = local_multiplier {
            let alias = self.fresh('m')?;
            let expression = inherited_multiplier.map_or_else(
                || inner(&local).to_owned(),
                |parent| format!("({parent})*({})", inner(&local)),
            );
            self.declare(&alias, &expression, line)?;
            Some(alias)
        } else {
            inherited_multiplier.map(str::to_owned)
        })
    }

    fn call(
        &mut self,
        owner: usize,
        line: usize,
        parent: &Scope,
        root: &Scope,
        inherited_multiplier: Option<&str>,
    ) -> Result<String> {
        let (positional, fields) = positional_prefix(self.lines[line]);
        let (instance, remaining) = positional.split_first().context("empty X occurrence")?;
        let (target, nodes) = remaining
            .split_last()
            .context("X occurrence has no target")?;
        let scope = self
            .index
            .resolve(self.source, owner, target.0)
            .with_context(|| format!("unknown HSPICE subcircuit {}", target.0))?;
        let mut actual_nodes = self.call_nodes(scope, nodes)?;
        let mut actuals = self.call_actuals(fields, line, parent)?;
        let multiplier = self.bind_multiplier(line, parent, &mut actuals, inherited_multiplier)?;
        self.enter_digital_topology(scope, instance.0, line, &mut actual_nodes)?;
        self.instantiate_call(
            Call {
                scope,
                instance: instance.0.to_owned(),
                actual_nodes,
                actuals,
                multiplier,
            },
            parent,
            root,
        )
    }

    fn instantiate_call(&mut self, call: Call, parent: &Scope, root: &Scope) -> Result<String> {
        let Call {
            scope,
            instance,
            mut actual_nodes,
            actuals,
            multiplier,
        } = call;
        ensure!(
            !self.active.contains(&scope),
            "recursive subcircuit {}",
            self.source.scopes[scope]
                .name
                .as_deref()
                .unwrap_or("<root>")
        );
        let _depth = self.budget.enter()?;
        self.budget.charge(Resource::EvaluationSteps, 1)?;
        let visible = Arc::new(self.visible(scope, parent, root, actuals)?);
        if !self.digital.is_empty() {
            self.digital_scopes.push((scope, Arc::clone(&visible)));
        }
        let native_name = self.fresh('s')?;
        self.active.push(scope);
        self.root_ports.push(BTreeMap::new());
        self.native_scopes.push(native_name.clone());
        self.budget.charge(Resource::EmittedBytes, instance.len())?;
        self.instance_path.push(instance.clone());
        self.enter_models(scope, &visible)?;
        let mut header = format!(".subckt {native_name}");
        for port in &self.source.scopes[scope].ports {
            write!(header, " {port}")?;
        }
        let opening = self.source.scopes[scope].source_line - 1;
        let closing = self.source.scopes[scope].end_line - 1;
        let mut body = Vec::new();
        self.budget
            .charge(Resource::GeneratedNodes, self.definitions[scope].body.len())?;
        for card in self.definitions[scope].body.clone() {
            self.budget.charge(Resource::Statements, 1)?;
            if matches!(
                analysis_plan::command(self.lines[card]).as_str(),
                ".PARAM" | ".MODEL" | ".FUNC"
            ) {
                continue;
            }
            let text = self.card(scope, card, &visible, root, multiplier.as_deref())?;
            body.push(self.account(text, card)?);
        }
        if !self.digital.is_empty() {
            self.digital_topology.leave()?;
        }
        let root_ports = self
            .root_ports
            .pop()
            .context("missing root-terminal frame")?;
        for (node, formal) in root_ports {
            write!(header, " {formal}")?;
            actual_nodes.push(self.root_node(&node)?);
        }
        body.insert(0, self.account(header, opening)?);
        body.push(self.account(format!(".ends {native_name}"), closing)?);
        self.active.pop();
        self.native_scopes.pop();
        self.instance_path.pop();
        self.model_frames.pop();
        if !self.digital.is_empty() {
            self.digital_scopes.pop();
        }
        self.emitted_definitions.extend(body);
        let mut call = instance;
        for node in actual_nodes {
            write!(call, " {node}")?;
        }
        write!(call, " {native_name}")?;
        Ok(call)
    }

    fn bind_transfer(
        &mut self,
        line: usize,
        names: &Scope,
        multiplier: Option<&str>,
    ) -> Result<Option<String>> {
        let Some(transfer) = self.transfers.get(&line) else {
            return Ok(None);
        };
        // Clone once per physical occurrence; its coefficients and control
        // expression are bound in that occurrence, not the declaration's
        // caller or the native simulator's global scope.
        self.budget
            .charge(Resource::EmittedBytes, self.lines[line].len())?;
        let mut transfer = transfer.clone();
        transfer.map_expressions(|value| names.expression(value))?;
        let native = self.transfer_emitter.emit(&transfer)?;
        let result = if let Some((head, tail)) = native.split_once('\n') {
            format!("{}\n{tail}", multiplier_card(head, multiplier)?)
        } else {
            multiplier_card(&native, multiplier)?
        };
        Ok(Some(result))
    }

    fn bind_waveform(&mut self, line: usize, names: &Scope) -> Result<()> {
        let Some(declaration) = self.waveforms.get(&line) else {
            return Ok(());
        };
        let mut waveform = declaration.clone();
        let WaveformSpec::Ltspice(spec) = &mut waveform.spec else {
            anyhow::bail!("unqualified occurrence waveform projection");
        };
        spec.map_scalars(|value| names.expression(value))?;
        waveform.dc_override = waveform
            .dc_override
            .as_deref()
            .map(|value| names.expression(value))
            .transpose()?;
        waveform.idle_in_pop = names.expression(&waveform.idle_in_pop)?;
        // Specialized definitions are emitted at root, even for nested calls.
        waveform.scope = self.native_scopes.last().cloned().into_iter().collect();
        self.budget.charge(Resource::GeneratedNodes, 1)?;
        self.budget.charge(
            Resource::EmittedBytes,
            waveform
                .source
                .len()
                .saturating_add(waveform.artifact.len()),
        )?;
        for part in &waveform.scope {
            self.budget.charge(Resource::EmittedBytes, part.len())?;
        }
        self.bound_waveforms.push(waveform);
        Ok(())
    }

    fn card(
        &mut self,
        owner: usize,
        line: usize,
        names: &Scope,
        root: &Scope,
        multiplier: Option<&str>,
    ) -> Result<String> {
        let text = self.lines[line];
        self.budget.charge(Resource::ScannedBytes, text.len())?;
        self.budget.charge(Resource::Statements, 1)?;
        if let Some(declaration) = self.digital.get(&line) {
            self.budget.charge(
                Resource::GeneratedNodes,
                self.digital_scopes.len().saturating_add(1),
            )?;
            let mut path = self.instance_path.clone();
            path.push(declaration.instance.declaration.name.clone());
            for component in &path {
                self.budget
                    .charge(Resource::EmittedBytes, component.len())?;
            }
            self.budget
                .charge(Resource::GeneratedNodes, self.model_frames.len())?;
            self.digital_model_frames.push(self.model_frames.clone());
            self.pending_digital.push(digital::Pending {
                declaration,
                line,
                path,
                scopes: self.digital_scopes.clone(),
                pins: self
                    .digital_topology
                    .pins(self.source, declaration, self.budget)?,
            });
            return Ok(text.to_owned());
        }
        let command = analysis_plan::command(text);
        if command.starts_with('X') {
            return self.call(owner, line, names, root, multiplier);
        }
        if command.is_empty() || command.starts_with('*') {
            return Ok(text.to_owned());
        }
        if command == ".PARAM" {
            return names.calls(text);
        }
        if let Some(transfer) = self.bind_transfer(line, names, multiplier)? {
            if !self.digital.is_empty() {
                self.digital_topology
                    .observe_analog(self.source, &transfer, None, self.budget)?;
            }
            return Ok(transfer);
        }
        self.bind_waveform(line, names)?;
        let context = self.contexts[line];
        let bound = self.model_reference(owner, text, context.language)?;
        if !self.digital.is_empty() {
            self.digital_topology.observe_analog(
                self.source,
                &bound.text,
                bound.value_start,
                self.budget,
            )?;
        }
        let bound = bound.bind(context, names, self.limit, self.budget)?;
        multiplier_card(&bound, multiplier)
    }

    fn bind_digital(
        &mut self,
        plan: Option<&analysis_plan::AnalysisPlan>,
        names: &Scope,
        library: &ModelLibrary,
        swept_root_parameters: &BTreeSet<String>,
    ) -> Result<Vec<digital::Occurrence<'d>>> {
        let mut digital = Vec::new();
        if !self.pending_digital.is_empty() {
            let options = if let Some(plan) = plan {
                plan.bind_pspice_digital_options(
                    |_, value| {
                        let value = names.expression(value)?;
                        library.evaluate_fixed_scalar(0, inner(&value), swept_root_parameters)
                    },
                    self.budget,
                )?
            } else {
                DigitalOptions::from_effective(&BTreeMap::new())?
            };
            for pending in std::mem::take(&mut self.pending_digital) {
                digital.push(pending.bind(
                    self.source,
                    library,
                    options,
                    swept_root_parameters,
                    self.limit,
                    self.budget,
                )?);
            }
        }
        Ok(digital)
    }

    fn finish(
        mut self,
        mos_options: &mos::Options,
        default_temperature: f64,
        swept_root_parameters: &BTreeSet<String>,
        plan: Option<&analysis_plan::AnalysisPlan>,
    ) -> Result<BoundRows<'d>> {
        let title = self.account(self.lines[0].to_owned(), 0)?;
        let names = self.definitions[0]
            .parameters
            .keys()
            .map(|name| (name.clone(), name.clone()))
            .collect();
        let names = Arc::new(self.bind_scope(0, names, None)?);
        if !self.digital.is_empty() {
            self.digital_scopes.push((0, Arc::clone(&names)));
        }
        self.enter_models(0, &names)?;
        let mut root = Vec::new();
        let mut ends = Vec::new();
        for card in self.definitions[0].body.clone() {
            if matches!(
                analysis_plan::command(self.lines[card]).as_str(),
                ".MODEL" | ".FUNC"
            ) {
                continue;
            }
            let text = self.card(0, card, &names, &names, None)?;
            let row = self.account(text, card)?;
            if analysis_plan::command(self.lines[card]) == ".END" {
                ends.push(row);
            } else {
                root.push(row);
            }
        }
        let mut result = vec![title];
        result.append(&mut self.parameters);
        result.append(&mut root);
        result.append(&mut self.emitted_definitions);
        result.append(&mut ends);
        let mos_options = mos_options.rewrite(|value| names.expression(value), self.budget)?;
        let mut library = bound_model_library(&result, self.budget)?;
        let mut digital = self.bind_digital(plan, &names, &library, swept_root_parameters)?;
        let event_graph = self.bind_automatic_interfaces(
            &mut digital,
            &names,
            plan,
            swept_root_parameters,
            &mut result,
            &mut library,
        )?;
        let (bsim3, bsim4) = mos::finish(
            &mut result,
            &self.pending_mos,
            self.selections,
            &mos::FinishContext {
                target: self.target,
                library: &library,
                options: &mos_options,
                default_temperature,
                swept_root_parameters,
                budget: self.budget,
            },
        )?;
        models::resolve_breakdown(
            &mut result,
            self.selections,
            &library,
            swept_root_parameters,
            self.budget,
        )?;
        // Unreferenced prepared declarations have no recipe candidate and
        // are absent from the electrical artifact. Keep their source selection,
        // but do not publish a non-existent binding.
        self.model_bindings.retain(|binding| match binding.kind {
            ModelBindingKind::PreparedBsim3 => bsim3.models.contains_key(&binding.alias),
            ModelBindingKind::PreparedBsim4 => bsim4.models.contains_key(&binding.alias),
            _ => true,
        });
        if self.target == ModelTarget::PreparedSolverV1 {
            let (generated, generated_bytes) = digital::emit::rows(
                &event_graph,
                &digital,
                &self.digital_topology,
                &self.prefix,
                self.budget,
                self.limit.saturating_sub(self.emitted_bytes),
                if event_graph.explicit.is_empty() {
                    1e-12
                } else {
                    digital::effective_gmin(&result, &library, swept_root_parameters, self.budget)?
                },
            )?;
            self.emitted_bytes += generated_bytes;
            let end = result
                .iter()
                .position(|(row, _)| analysis_plan::command(row) == ".END")
                .unwrap_or(result.len());
            result.splice(end..end, generated);
        }
        Ok(BoundRows {
            rows: result,
            digital,
            event_graph,
            waveforms: self.bound_waveforms,
            bsim3,
            bsim4,
            model_bindings: self.model_bindings,
        })
    }
}

fn mos_binding(
    source_name: String,
    candidates: Vec<mos::Candidate<'_>>,
    language: SourceDialect,
) -> Result<mos::Pending<'_>> {
    let first = candidates.first().context("missing MOS candidate")?;
    let selected = first.model.selection.context.language;
    ensure!(
        candidates
            .iter()
            .all(|candidate| candidate.model.selection.context.language == selected),
        "MOS model family {source_name} combines incompatible source-dialect binning policies"
    );
    ensure!(
        selected == language,
        "MOS instance dialect {language:?} cannot yet use {selected:?} geometry semantics for {source_name}"
    );
    if selected == SourceDialect::Hspice {
        Ok(mos::Pending::Hspice(mos::BinBinding {
            source_name,
            candidates,
        }))
    } else {
        ensure!(
            candidates.len() == 1 && first.exact,
            "non-HSPICE MOS model requires an exact declaration"
        );
        Ok(mos::Pending::Native(first.model.clone()))
    }
}

fn bound_model_library(rows: &Rows, budget: &WorkBudget) -> Result<ModelLibrary> {
    let mut linked = String::new();
    for (row, _) in rows {
        budget.charge(Resource::ScannedBytes, row.len())?;
        budget.charge(Resource::EmittedBytes, row.len().saturating_add(1))?;
        writeln!(linked, "{row}")?;
    }
    ModelLibrary::parse_source_with_budget(linked.as_bytes(), RootKind::Deck, budget.clone())
}

struct BoundRows<'a> {
    digital: Vec<digital::Occurrence<'a>>,
    event_graph: digital::graph::Graph,
    rows: Rows,
    waveforms: Vec<PreparedWaveform>,
    bsim3: HspiceMosDeck,
    bsim4: HspiceMosDeck,
    model_bindings: Vec<ModelBinding>,
}

pub(super) struct BoundExpansion<'a> {
    pub digital: Vec<digital::Occurrence<'a>>,
    pub event_graph: digital::graph::Graph,
    pub bytes: Vec<u8>,
    pub origins: Vec<OriginLine>,
    pub dialects: Vec<SourceDialect>,
    pub waveforms: Vec<PreparedWaveform>,
    pub bsim3: HspiceMosDeck,
    pub bsim4: HspiceMosDeck,
    pub model_bindings: Vec<ModelBinding>,
}

impl BoundExpansion<'_> {
    pub(super) fn require_digital_target(&self, target: ModelTarget) -> Result<bool> {
        let emitted = !self.digital.is_empty();
        if emitted {
            ensure!(
                target == ModelTarget::PreparedSolverV1,
                "PSpice digital execution requires the prepared solver target"
            );
            ensure!(
                self.event_graph.interfaces.is_empty(),
                "PSpice digital execution requires binding {} electrical interfaces",
                self.event_graph.interfaces.len()
            );
        }
        Ok(emitted)
    }
}

pub(super) fn bind<'a>(
    lowered: &'a LoweredExpansion,
    plan: Option<&analysis_plan::AnalysisPlan>,
    limit: usize,
    budget: &WorkBudget,
) -> Result<BoundExpansion<'a>> {
    let LoweredExpansion {
        bytes,
        origins,
        contexts,
        selections,
        transfers,
        optional_ports,
        digital,
        waveforms,
        native_functions,
        state,
        ..
    } = lowered;
    budget.charge(Resource::ScannedBytes, bytes.len())?;
    let text = std::str::from_utf8(bytes)?;
    budget.charge(Resource::Statements, text.lines().count())?;
    let lines = text.lines().collect::<Vec<_>>();
    ensure!(
        lines.len() == origins.len() && lines.len() == contexts.len() && !lines.is_empty(),
        "inconsistent HSPICE source span map"
    );
    let dialects = lowered.dialects(budget)?;
    let source =
        ModelLibrary::parse_source_mapped(bytes, RootKind::Deck, &dialects, budget.clone())?;
    let index = SubcircuitIndex::new(&source)?;
    ensure!(
        index.duplicates().is_empty(),
        "duplicate HSPICE lexical subcircuit declaration"
    );
    let definitions = collect_definitions(&source, &lines, contexts, native_functions, budget)?;
    let lower = text.to_ascii_lowercase();
    let mut prefix = String::from("hspbind_");
    while lower.contains(&prefix) {
        budget.charge(Resource::ScannedBytes, lower.len())?;
        prefix.push('_');
    }
    for definition in &definitions {
        functions::charge_declarations(&definition.functions, budget)?;
    }
    let known_functions = Arc::new(
        definitions
            .iter()
            .flat_map(|definition| definition.functions.keys().cloned())
            .collect(),
    );
    budget.charge(Resource::GeneratedNodes, selections.len())?;
    let binder = Binder {
        target: state.model_target,
        budget,
        source: &source,
        index,
        lines: &lines,
        contexts,
        selections,
        selection_indices: selections
            .keys()
            .enumerate()
            .map(|(index, &line)| (line, index))
            .collect(),
        model_bindings: Vec::new(),
        instance_path: Vec::new(),
        transfers,
        optional_ports,
        digital,
        digital_scopes: Vec::new(),
        digital_topology: digital::Topology::default(),
        pending_digital: Vec::new(),
        root_ports: Vec::new(),
        waveforms,
        bound_waveforms: Vec::new(),
        native_scopes: Vec::new(),
        transfer_emitter: TransferEmitter::new(bytes, budget),
        definitions,
        known_functions,
        precedence: state.parhier.unwrap_or_default(),
        xmult_in_exp: state.xmult_in_exp.unwrap_or_default(),
        prefix,
        serial: 0,
        active: Vec::new(),
        model_frames: Vec::new(),
        digital_model_frames: Vec::new(),
        pending_mos: BTreeMap::new(),
        parameters: Vec::new(),
        emitted_definitions: Vec::new(),
        emitted_bytes: 0,
        limit,
    };
    let rows = binder.finish(
        &state.mos,
        state.default_temperature(),
        &state.swept_root_parameters,
        plan,
    )?;
    project_bound_rows(rows, origins, contexts, limit, budget)
}

fn project_bound_rows<'a>(
    bound: BoundRows<'a>,
    origins: &[OriginLine],
    contexts: &[DialectContext],
    limit: usize,
    budget: &WorkBudget,
) -> Result<BoundExpansion<'a>> {
    let mut output = Vec::new();
    let mut mapped = Vec::new();
    let mut dialects = Vec::new();
    for (text, line) in bound.rows {
        for text in text.split('\n') {
            ensure!(
                output.len().saturating_add(text.len()).saturating_add(1) <= limit,
                "HSPICE occurrence output byte budget exceeded"
            );
            budget.charge(Resource::EmittedBytes, text.len().saturating_add(1))?;
            budget.charge(Resource::GeneratedNodes, 1)?;
            budget.charge(
                Resource::EmittedBytes,
                origins
                    .get(line)
                    .context("invalid HSPICE occurrence origin")?
                    .source
                    .as_os_str()
                    .len(),
            )?;
            output.extend_from_slice(text.as_bytes());
            output.push(b'\n');
            let language = contexts
                .get(line)
                .context("missing bound row dialect")?
                .language;
            // LTspice physical projection already ran; a second application
            // would reapply source-specific network and current-read policies.
            dialects.push(if language == SourceDialect::Ltspice {
                SourceDialect::Native
            } else {
                language
            });
            mapped.push(
                origins
                    .get(line)
                    .context("invalid HSPICE occurrence origin")?
                    .clone(),
            );
        }
    }
    Ok(BoundExpansion {
        digital: bound.digital,
        event_graph: bound.event_graph,
        bytes: output,
        origins: mapped,
        dialects,
        waveforms: bound.waveforms,
        bsim3: bound.bsim3,
        bsim4: bound.bsim4,
        model_bindings: bound.model_bindings,
    })
}
