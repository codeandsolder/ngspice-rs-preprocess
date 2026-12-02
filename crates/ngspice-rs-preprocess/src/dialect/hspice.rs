//! Standalone HSPICE resource admission and native artifact preparation.
//! HSPICE compatibility is local to source resources; no simulator global
//! compatibility flag is set by this producer.
use super::analysis_plan;
use crate::{
    AdmittedSource, Cancellation, LinkedLocation, ModelTarget, NativeProjection, Options,
    OriginLine, PreparedBundle, Request, Resource, SourceGraph, SourceSession, WorkBudget,
    display_path, native_bundle,
};
use anyhow::{Context, Result, bail, ensure};
use model_normalize_ngspice::{
    NormalizationPass, SourceStatement,
    controlled_transfer::ControlledTransfer,
    linked_source::{
        LinkLimits, LinkedSource, ListingRow, RootKind, SourceLinker, capture_listing_protection,
        listing_marker,
    },
    model_card::{
        FunctionSignature, parse_function_signature, parse_parameter_declarations,
        parse_parameter_fields,
    },
    statement_token_spans,
    waveform::PreparedWaveform,
};
use model_preprocess_simplis::{
    LibrarySourceGraph, lower_spice_expression, parse_standalone_library,
    source_dialect::{
        DeviceIdentity, DialectContext, ScopedStatement, SourceDialect,
        model_mapping::ModelSelection,
    },
};
use std::{
    collections::{BTreeMap, BTreeSet},
    fmt::Write as _,
};

mod analysis;
mod bsim4_catalog;
mod hierarchy;
mod ltspice;
pub mod model_sweep;
mod models;
mod mos;
mod projection;
mod pspice;
mod simetrix;

pub(super) const HSPICE: DialectContext = DialectContext {
    language: SourceDialect::Hspice,
    separator: None,
};

#[derive(Clone, Debug, serde::Serialize, serde::Deserialize)]
pub(super) struct LinkedExpansion {
    pub(super) context: DialectContext,
    pub(super) statements: Vec<ScopedStatement>,
    pub(super) sources: BTreeSet<String>,
    origins: Vec<OriginLine>,
    graph: SourceGraph,
}

impl LinkedExpansion {
    pub(super) fn into_library(
        self,
        source: String,
        budget: &WorkBudget,
    ) -> Result<crate::ParsedLibrary> {
        budget.charge(Resource::GeneratedNodes, self.origins.len())?;
        let locations = self
            .origins
            .into_iter()
            .map(|origin| origin.linked.context("missing admitted library occurrence"))
            .collect::<Result<Vec<_>>>()?;
        parse_standalone_library(
            source,
            self.sources,
            self.context,
            self.statements,
            Some(LibrarySourceGraph {
                graph: self.graph,
                locations,
            }),
            budget,
        )
    }
}

/// Resource admission and lexical projection are shared with native decks.
/// HSPICE-specific semantics begin only after the graph has been admitted.
pub(super) fn linked_resource(
    source: &AdmittedSource,
    inherited: DialectContext,
    kind: RootKind,
    request: &Request,
    options: &Options,
    session: &mut SourceSession,
) -> Result<LinkedExpansion> {
    let linked = SourceLinker {
        search_paths: request.search_paths.clone(),
        dialect: inherited.language,
    }
    .link_admitted_with_separator(
        source,
        kind,
        LinkLimits {
            output_bytes: options.output_bytes,
        },
        inherited.separator,
        session,
    )?;
    project_expansion(linked, kind, None, session.budget())
}

fn project_expansion(
    linked: LinkedSource,
    kind: RootKind,
    mapped: Option<&[OriginLine]>,
    budget: &WorkBudget,
) -> Result<LinkedExpansion> {
    let root = linked.visits.first().context("missing root source visit")?;
    let context = DialectContext {
        language: root.dialect,
        separator: root.separator,
    };
    let mut statements = Vec::new();
    let mut origins = Vec::new();
    for row in linked.logical_statements(kind, budget)? {
        let (statement, origin) = project_linked_row(&linked, row, kind, mapped, budget)?;
        statements.push(statement);
        origins.push(origin);
    }
    let skip = usize::from(kind == RootKind::Deck);
    budget.charge(Resource::EvaluationSteps, statements.len())?;
    let listing_rows = statements
        .iter()
        .zip(&origins)
        .skip(skip)
        .map(|(statement, origin)| {
            Ok(ListingRow {
                dialect: statement.context.language,
                text: &statement.text,
                location: origin.linked.context("missing admitted listing origin")?,
                first_line: origin.line,
                last_line: origin.last_line,
            })
        })
        .collect::<Result<Vec<_>>>()?;
    budget.charge(Resource::GeneratedNodes, listing_rows.len())?;
    let listing_protection = capture_listing_protection(listing_rows)?;
    budget.charge(Resource::GeneratedNodes, listing_protection.len())?;
    let mut sources = BTreeSet::new();
    for visit in &linked.visits {
        let name = display_path(&visit.path);
        budget.charge(Resource::EmittedBytes, name.len())?;
        budget.charge(Resource::GeneratedNodes, 1)?;
        sources.insert(name);
    }
    Ok(LinkedExpansion {
        context,
        statements,
        sources,
        origins,
        graph: SourceGraph {
            visits: linked.visits,
            scopes: linked.scopes,
            data_sources: Vec::new(),
            listing_protection,
        },
    })
}

fn project_linked_row(
    linked: &LinkedSource,
    row: SourceStatement,
    kind: RootKind,
    mapped: Option<&[OriginLine]>,
    budget: &WorkBudget,
) -> Result<(ScopedStatement, OriginLine)> {
    let first = linked
        .origin(row.first_line)
        .context("missing logical source origin")?;
    let last = linked
        .origin(row.last_line)
        .context("missing continuation source origin")?;
    ensure!(
        first.visit == last.visit,
        "logical statement crosses source visits"
    );
    let visit = linked
        .visits
        .get(first.visit)
        .context("missing source visit")?;
    let text = if row.text.trim_ascii_start().starts_with(b"*") {
        String::from_utf8_lossy(&row.text).into_owned()
    } else {
        String::from_utf8(row.text).with_context(|| {
            format!(
                "{}:{}: invalid source encoding",
                first.path.display(),
                first.line
            )
        })?
    };
    if kind != RootKind::Deck || row.first_line != 1 {
        ensure!(
            !matches!(
                analysis_plan::command(&text).as_str(),
                ".CONTROL" | ".ENDC" | ".FILE" | ".ENDF"
            ),
            "unsupported standalone SPICE command at {}:{}: {text}",
            first.path.display(),
            first.line
        );
    }
    let (path, first_line, last_line) = if let Some(mapped) = mapped {
        let start = mapped
            .get(row.first_line - 1)
            .context("missing mapped source origin")?;
        let end = mapped
            .get(row.last_line - 1)
            .context("missing mapped continuation origin")?;
        ensure!(
            start.source == end.source && end.last_line >= start.last_line,
            "logical source span crosses schematic resources"
        );
        (&start.source, start.line, end.last_line)
    } else {
        (&first.path, first.line, last.line)
    };
    let source = display_path(path);
    budget.charge(Resource::GeneratedNodes, 2)?;
    budget.charge(
        Resource::EmittedBytes,
        path.as_os_str()
            .len()
            .saturating_add(source.len())
            .saturating_add(text.len()),
    )?;
    let statement = ScopedStatement {
        source,
        context: DialectContext {
            language: visit.dialect,
            separator: visit.separator,
        },
        first_line,
        last_line,
        text,
    };
    let origin = OriginLine {
        source: path.clone(),
        line: first_line,
        last_line,
        linked: Some(LinkedLocation {
            visit: first.visit,
            scope: first.scope,
        }),
    };
    Ok((statement, origin))
}

#[derive(Default)]
struct DeckOptions {
    root_language: SourceDialect,
    temperature_sweep: bool,
    swept_root_parameters: BTreeSet<String>,
    nominal_temperature: bool,
    temperature: bool,
    depth: usize,
    parhier: Option<hierarchy::Precedence>,
    xmult_in_exp: Option<bool>,
    mos: mos::Options,
    model_target: ModelTarget,
}

impl DeckOptions {
    const fn default_temperature(&self) -> f64 {
        if matches!(self.root_language, SourceDialect::Hspice) {
            25.
        } else {
            27.
        }
    }

    fn observe_root_policy(&mut self, statement: &ScopedStatement) -> Result<()> {
        if statement.context.language != self.root_language {
            return Ok(());
        }
        let command = analysis_plan::command(&statement.text);
        if matches!(command.as_str(), ".OPTION" | ".OPTIONS" | ".OPT") {
            let tail = statement
                .text
                .split_once(char::is_whitespace)
                .map_or("", |(_, tail)| tail);
            for field in parse_parameter_fields(tail, &[])? {
                self.nominal_temperature |= field.name.eq_ignore_ascii_case("TNOM");
                self.temperature |= field.name.eq_ignore_ascii_case("TEMP");
            }
        } else if command == ".TEMP" {
            self.temperature = true;
        }
        Ok(())
    }
}

fn normalize_options(text: &str, state: &mut DeckOptions, budget: &WorkBudget) -> Result<String> {
    let tail = text
        .split_once(char::is_whitespace)
        .map_or("", |(_, tail)| tail);
    let mut native = String::from(".options");
    for field in parse_parameter_fields(tail, &[])? {
        let key = field.name.to_ascii_uppercase();
        match key.as_str() {
            "PARHIER" => {
                let value = field
                    .expression
                    .as_deref()
                    .context("PARHIER requires a value")?;
                ensure!(
                    value.eq_ignore_ascii_case("LOCAL") || value.eq_ignore_ascii_case("GLOBAL"),
                    "invalid HSPICE PARHIER value {value}"
                );
                let precedence = if value.eq_ignore_ascii_case("LOCAL") {
                    hierarchy::Precedence::Local
                } else {
                    hierarchy::Precedence::Global
                };
                ensure!(
                    state.parhier.is_none_or(|old| old == precedence),
                    "conflicting HSPICE PARHIER options"
                );
                state.parhier = Some(precedence);
                continue;
            }
            "XMULT_IN_EXP" => {
                let value = field
                    .expression
                    .as_deref()
                    .context("XMULT_IN_EXP requires YES or NO")?;
                let enabled = if value.eq_ignore_ascii_case("YES") {
                    true
                } else if value.eq_ignore_ascii_case("NO") {
                    false
                } else {
                    bail!("invalid HSPICE XMULT_IN_EXP value {value}");
                };
                ensure!(
                    state.xmult_in_exp.is_none_or(|old| old == enabled),
                    "conflicting HSPICE XMULT_IN_EXP options"
                );
                state.xmult_in_exp = Some(enabled);
                continue;
            }
            "DCAP" => continue,
            "WNFLAG" | "WL" | "DEFL" | "DEFW" | "DEFAD" | "DEFAS" | "DEFNRD" | "DEFNRS"
            | "DEFPD" | "DEFPS" => {
                state.mos.set(
                    &key,
                    field
                        .expression
                        .as_deref()
                        .or_else(|| (key == "WL").then_some("1"))
                        .context("missing MOS option value")?,
                    budget,
                )?;
                continue;
            }
            "SCALE" | "SCALM" | "ASPEC" | "UPDATE"
                if state.model_target == ModelTarget::PreparedSolverV1 =>
            {
                state.mos.set(
                    &key,
                    field
                        .expression
                        .as_deref()
                        .or_else(|| (key == "ASPEC").then_some("1"))
                        .context("missing HSPICE model option value")?,
                    budget,
                )?;
                continue;
            }
            "TNOM" => state.nominal_temperature = true,
            "TEMP" => state.temperature = true,
            "ABSTOL" | "VNTOL" | "RELTOL" | "GMIN" | "ITL1" | "ITL2" | "ITL4" | "CHGTOL"
            | "DELMAX" | "INTERP" | "RUNLVL" | "RMIN" | "RMAX" => (),
            _ => bail!("unqualified HSPICE option {}", field.name),
        }
        write!(native, " {}", field.name)?;
        if let Some(value) = field.expression {
            write!(native, "={value}")?;
        } else if key == "INTERP" {
            write!(native, "=1")?;
        } else {
            bail!("HSPICE numeric option {} requires a value", field.name);
        }
    }
    if native == ".options" {
        Ok(format!("* consumed {text}"))
    } else {
        Ok(native)
    }
}

fn lower_source(text: &str) -> Result<String> {
    let ranges = statement_token_spans(text)?;
    let Some(first) = ranges.first() else {
        return Ok(text.to_owned());
    };
    let kind = text[first.clone()]
        .as_bytes()
        .first()
        .map(u8::to_ascii_uppercase);
    let Some(mode) = ranges.get(3) else {
        return Ok(text.to_owned());
    };
    let mode_text = &text[mode.clone()];
    let linear = match kind {
        Some(b'E') => "VCVS",
        Some(b'G') => "VCCS",
        Some(b'F') => "CCCS",
        Some(b'H') => "CCVS",
        _ => return Ok(text.to_owned()),
    };
    if mode_text.eq_ignore_ascii_case(linear) {
        let mut lowered = text.to_owned();
        lowered.replace_range(mode.clone(), "");
        return Ok(lowered);
    }
    let behavioral = match kind {
        Some(b'E') => "VOL",
        Some(b'G') => "CUR",
        _ => return Ok(text.to_owned()),
    };
    if mode_text.eq_ignore_ascii_case(behavioral) {
        ensure!(
            ranges
                .get(4)
                .is_some_and(|range| &text[range.clone()] == "="),
            "HSPICE {behavioral} requires an expression assignment"
        );
        let mut lowered = text.to_owned();
        lowered.replace_range(mode.clone(), "VALUE");
        return Ok(lowered);
    }
    Ok(text.to_owned())
}

/// Resolve the structural prefix of a dependent source. POLY dimensions
/// and electrical control names are not parameter expressions.
fn controlled_value_start(
    text: &str,
    ranges: &[std::ops::Range<usize>],
    kind: u8,
    language: SourceDialect,
) -> Result<usize> {
    let token = |index: usize| ranges.get(index).map_or("", |range| &text[range.clone()]);
    let mode = token(3).to_ascii_uppercase();
    if mode.starts_with("POLY(") || mode == "POLY" {
        let (dimension, first) = if mode == "POLY" {
            (token(4).trim_matches(['(', ')']), 5_usize)
        } else {
            (
                mode.strip_prefix("POLY(")
                    .and_then(|tail| tail.strip_suffix(')'))
                    .context("invalid HSPICE POLY dimension")?,
                4_usize,
            )
        };
        let dimension = dimension
            .parse::<usize>()
            .context("HSPICE POLY requires a constant positive dimension")?;
        ensure!(dimension > 0, "HSPICE POLY requires a positive dimension");
        let controls = dimension
            .checked_mul(if matches!(kind, b'E' | b'G') { 2 } else { 1 })
            .and_then(|count| first.checked_add(count))
            .context("HSPICE POLY control count overflow")?;
        return Ok(ranges
            .get(controls)
            .context("HSPICE POLY lacks controls or coefficients")?
            .start);
    }
    if mode == "VALUE" || mode == "VOL" || mode == "CUR" {
        return Ok(ranges
            .get(4)
            .context("missing HSPICE controlled expression")?
            .start);
    }
    if mode == "LAPLACE" && language == SourceDialect::Hspice && matches!(kind, b'E' | b'G') {
        return Ok(ranges
            .get(6)
            .context("missing HSPICE Laplace coefficients")?
            .start);
    }
    if language == SourceDialect::Hspice {
        // Vendor DELTA is an absolute input-domain width and SMOOTH=2
        // preserves the supplied knots. Native TABLE has a different law.
        // Do not let unqualified PWL forms reach native interpretation.
        ensure!(
            !["PWL", "NPWL", "PPWL", "AND", "NAND", "OR", "NOR"]
                .iter()
                .any(|name| mode == *name || mode.starts_with(&format!("{name}("))),
            "HSPICE controlled PWL requires qualified DELTA/SMOOTH semantics"
        );
    }
    ensure!(
        ![
            "TABLE", "LAPLACE", "FREQ", "VCR", "VCCAP", "CCCR", "CCCAP", "DELAY"
        ]
        .iter()
        .any(|name| mode == *name
            || mode.starts_with(&format!("{name}("))
            || mode.starts_with(&format!("{name}{{"))),
        "unqualified HSPICE controlled transfer {mode}"
    );
    let index = if matches!(kind, b'E' | b'G') { 5 } else { 4 };
    Ok(ranges
        .get(index)
        .context("missing HSPICE controlled source coefficient")?
        .start)
}

/// Identify electrical names before lowering values. In particular, a node
/// named 1x is legal and is not a one-mega engineering literal.
fn map_values(
    text: &str,
    language: SourceDialect,
    limit: usize,
    budget: &WorkBudget,
    mut map: impl FnMut(&str, usize) -> Result<String>,
) -> Result<String> {
    budget.charge(Resource::ScannedBytes, text.len())?;
    budget.charge(Resource::EmittedBytes, text.len())?;
    let command = analysis_plan::command(text);
    let ranges = analysis::analysis_spans(text)?;
    let start = |index: usize| ranges.get(index).map_or(text.len(), |range| range.start);
    let assignment_start = || {
        ranges
            .iter()
            .position(|range| &text[range.clone()] == "=")
            .map_or(text.len(), |index| start(index.saturating_sub(1)))
    };
    let offset = match command.as_str() {
        ".PARAM" | ".TEMP" | ".OPTIONS" | ".OPTION" | ".OPT" | ".IC" | ".NODESET" => start(1),
        ".FUNC" => ranges.get(1).context("missing function declaration")?.end,
        ".TRAN" | ".AC" | ".DC" => {
            let args = ranges
                .iter()
                .skip(1)
                .map(|range| &text[range.clone()])
                .collect::<Vec<_>>();
            let structural = analysis::structural_analysis_fields(
                analysis_plan::analysis_kind(&command),
                &args,
            )?;
            let mut output = String::new();
            let mut previous = 0;
            for (range, structural) in ranges.iter().skip(1).zip(structural) {
                output.push_str(&text[previous..range.start]);
                let value = &text[range.clone()];
                if structural {
                    output.push_str(value);
                } else {
                    let mapped = map(value, limit.saturating_sub(output.len()))?;
                    budget.charge(
                        Resource::EmittedBytes,
                        mapped.len().saturating_sub(value.len()),
                    )?;
                    output.push_str(&mapped);
                }
                previous = range.end;
            }
            output.push_str(&text[previous..]);
            ensure!(
                output.len() <= limit,
                "source expression byte budget exceeded"
            );
            return Ok(output);
        }
        ".SUBCKT" => assignment_start(),
        _ if command.starts_with('.') => return Ok(text.to_owned()),
        _ => match command.as_bytes().first() {
            Some(b'X') => assignment_start(),
            Some(b'M' | b'S') => start(6),
            Some(b'R' | b'C' | b'L' | b'V' | b'I' | b'B') => start(3),
            Some(kind @ (b'E'..=b'H')) => controlled_value_start(text, &ranges, *kind, language)?,
            Some(b'D') => start(4),
            Some(b'W' | b'J') => start(5),
            Some(b'K') => ranges.last().map_or(text.len(), |range| range.start),
            _ => text.len(),
        },
    };
    map_value_tail(text, offset, limit, budget, map)
}

fn map_value_tail(
    text: &str,
    offset: usize,
    limit: usize,
    budget: &WorkBudget,
    mut map: impl FnMut(&str, usize) -> Result<String>,
) -> Result<String> {
    let mut output = text[..offset].to_owned();
    let mapped = map(&text[offset..], limit.saturating_sub(offset))?;
    budget.charge(
        Resource::EmittedBytes,
        mapped.len().saturating_sub(text.len() - offset),
    )?;
    output.push_str(&mapped);
    ensure!(
        output.len() <= limit,
        "source expression byte budget exceeded"
    );
    Ok(output)
}

fn lower_function(
    signature: &FunctionSignature,
    body: &str,
    context: DialectContext,
    limit: usize,
    budget: &WorkBudget,
) -> Result<String> {
    budget.charge(Resource::ScannedBytes, body.len())?;
    let body = body.trim().trim_start_matches('=').trim();
    ensure!(!body.is_empty(), "empty HSPICE function body");
    let value = lower_spice_expression(body, context, limit, budget)?;
    let value = value
        .strip_prefix('{')
        .and_then(|inner| inner.strip_suffix('}'))
        .unwrap_or(&value);
    budget.charge(
        Resource::EmittedBytes,
        signature
            .name
            .len()
            .saturating_add(value.len())
            .saturating_add(
                signature
                    .formals
                    .iter()
                    .map(|formal| formal.len().saturating_add(1))
                    .sum::<usize>(),
            )
            .saturating_add(12),
    )?;
    let output = format!(
        ".func {}({}) {{{value}}}",
        signature.name,
        signature.formals.join(",")
    );
    ensure!(
        output.len() <= limit,
        "HSPICE function declaration byte budget exceeded"
    );
    Ok(output)
}

fn lower_parameter_functions(
    text: &str,
    context: DialectContext,
    limit: usize,
    budget: &WorkBudget,
) -> Result<Option<Vec<String>>> {
    let tail = text
        .split_once(char::is_whitespace)
        .context("empty parameter declaration")?
        .1;
    budget.charge(Resource::ScannedBytes, tail.len())?;
    let declarations = parse_parameter_declarations(tail)?;
    budget.charge(Resource::GeneratedNodes, declarations.len())?;
    if declarations
        .iter()
        .all(|declaration| declaration.function.is_none())
    {
        return Ok(None);
    }
    let mut output = Vec::new();
    let mut remaining = limit;
    for declaration in declarations {
        let value = declaration
            .field
            .expression
            .context("missing HSPICE parameter value")?;
        let line = if let Some(signature) = declaration.function {
            lower_function(&signature, &value, context, remaining, budget)?
        } else {
            let lowered = lower_spice_expression(&value, context, remaining, budget)?;
            format!(".param {}={lowered}", declaration.field.name)
        };
        remaining = remaining
            .checked_sub(line.len().saturating_add(1))
            .context("HSPICE parameter declarations exceed source byte budget")?;
        output.push(line);
    }
    Ok(Some(output))
}

fn validate_diode_geometry(text: &str, fields: &[std::ops::Range<usize>]) -> Result<()> {
    for field in fields.iter().skip(4) {
        let token = &text[field.clone()];
        ensure!(
            !["W", "L", "LM", "LP", "WM", "WP", "THERMAL"]
                .iter()
                .any(|name| token.eq_ignore_ascii_case(name)),
            "geometric or thermal HSPICE diode instance is not qualified"
        );
    }
    Ok(())
}

fn validate_device(
    command: &str,
    text: &str,
    fields: &[std::ops::Range<usize>],
    language: SourceDialect,
) -> Result<()> {
    if !command.starts_with('.') {
        let kind = command.as_bytes()[0];
        ensure!(
            matches!(
                kind,
                b'R' | b'C'
                    | b'L'
                    | b'V'
                    | b'I'
                    | b'E'
                    | b'G'
                    | b'F'
                    | b'H'
                    | b'B'
                    | b'X'
                    | b'D'
                    | b'M'
            ) || language == SourceDialect::Pspice && matches!(kind, b'S' | b'W' | b'Q')
                || language == SourceDialect::Ltspice && matches!(kind, b'S' | b'K')
                || language == SourceDialect::Simetrix && matches!(kind, b'Q' | b'J'),
            "HSPICE device {command} requires qualified model/device lowering"
        );
        if language == SourceDialect::Hspice && kind == b'D' {
            validate_diode_geometry(text, fields)?;
        }
    }
    Ok(())
}

fn lower_card(
    text: &str,
    context: DialectContext,
    state: &mut DeckOptions,
    limit: usize,
    budget: &WorkBudget,
) -> Result<String> {
    let text = text.trim();
    if text.is_empty() || text.starts_with('*') {
        return Ok(text.to_owned());
    }
    let command = analysis_plan::command(text);
    let hspice = context.language == SourceDialect::Hspice;
    ensure!(
        matches!(
            context.language,
            SourceDialect::Hspice
                | SourceDialect::Pspice
                | SourceDialect::Simetrix
                | SourceDialect::Ltspice
        ),
        "foreign source dialect {:?} requires physical occurrence lowering",
        context.language
    );
    let fields = statement_token_spans(text)?;
    if command == ".SUBCKT" {
        state.depth += 1;
        budget.check_depth(state.depth)?;
    } else if command == ".ENDS" {
        state.depth = state.depth.checked_sub(1).context("unmatched .ENDS")?;
    }
    if state.depth > 0
        && (matches!(command.as_str(), ".OPTION" | ".OPTIONS" | ".OPT")
            || matches!(command.as_str(), ".OP" | ".DC" | ".AC" | ".TRAN" | ".TEMP"))
    {
        bail!("HSPICE scoped parameters/options require hierarchy lowering");
    }
    if matches!(
        context.language,
        SourceDialect::Pspice | SourceDialect::Ltspice
    ) {
        validate_device(&command, text, &fields, context.language)?;
        ensure!(
            !command.starts_with('.')
                || matches!(
                    command.as_str(),
                    ".PARAM"
                        | ".FUNC"
                        | ".SUBCKT"
                        | ".ENDS"
                        | ".GLOBAL"
                        | ".END"
                        | ".IC"
                        | ".NODESET"
                )
                || context.language == SourceDialect::Ltspice && command == ".BACKANNO"
                || context.language == state.root_language
                    && matches!(
                        command.as_str(),
                        ".OPTIONS" | ".OPTION" | ".OPT" | ".TEMP" | ".OP" | ".DC" | ".AC" | ".TRAN"
                    ),
            "unqualified {:?} directive in occurrence-bound deck {command}",
            context.language,
        );
        return Ok(text.to_owned());
    }
    if command == ".FUNC" {
        let tail = text
            .split_once(char::is_whitespace)
            .context("empty function declaration")?
            .1;
        budget.charge(Resource::ScannedBytes, tail.len())?;
        let (signature, body) = parse_function_signature(tail)?;
        budget.charge(Resource::GeneratedNodes, signature.formals.len())?;
        return lower_function(&signature, body, context, limit, budget);
    }
    validate_device(&command, text, &fields, context.language)?;
    let mut source = match command.as_str() {
        ".OPTION" | ".OPTIONS" | ".OPT" if hspice => normalize_options(text, state, budget)?,
        ".TEMP" => {
            ensure!(
                fields.len() == 2,
                "HSPICE multiple-temperature sweep requires analysis lowering"
            );
            state.temperature = true;
            text.to_owned()
        }
        ".PARAM" | ".FUNC" | ".SUBCKT" | ".ENDS" | ".GLOBAL" | ".END" | ".OP" | ".DC" | ".AC"
        | ".TRAN" | ".IC" | ".NODESET" => text.to_owned(),
        ".MODEL" => bail!("model selection requires a qualified native mapping"),
        _ if command.starts_with('.') => bail!("unqualified HSPICE directive {command}"),
        _ if hspice => lower_source(text)?,
        _ => text.to_owned(),
    };
    source = map_values(
        &source,
        context.language,
        limit,
        budget,
        |value, remaining| lower_spice_expression(value, context, remaining, budget),
    )?;
    if matches!(command.as_str(), ".OP" | ".DC" | ".AC" | ".TRAN") {
        source = analysis::lower(&source)?;
    }
    Ok(source)
}

fn depletion_mode(
    statements: &[model_preprocess_simplis::source_dialect::ScopedStatement],
    budget: &WorkBudget,
) -> Result<u8> {
    let mut mode = None;
    for statement in statements {
        budget.charge(Resource::Statements, 1)?;
        budget.charge(Resource::ScannedBytes, statement.text.len())?;
        if statement.context.language != SourceDialect::Hspice
            || !matches!(
                analysis_plan::command(&statement.text).as_str(),
                ".OPTION" | ".OPTIONS" | ".OPT"
            )
        {
            continue;
        }
        let tail = statement
            .text
            .split_once(char::is_whitespace)
            .map_or("", |(_, tail)| tail);
        for field in parse_parameter_fields(tail, &[])? {
            if field.name.eq_ignore_ascii_case("DCAP") {
                let value = match field.expression.as_deref() {
                    Some("1") => 1,
                    Some("2") => 2,
                    _ => bail!("unqualified HSPICE DCAP selection"),
                };
                ensure!(
                    mode.is_none_or(|old| old == value),
                    "conflicting HSPICE DCAP options"
                );
                mode = Some(value);
            }
        }
    }
    Ok(mode.unwrap_or(2))
}

type SelectedModels = BTreeMap<usize, ModelSelection>;

struct LoweredExpansion {
    bytes: Vec<u8>,
    origins: Vec<crate::OriginLine>,
    contexts: Vec<DialectContext>,
    /// Keys index the emitted logical source rows before occurrence binding.
    selections: SelectedModels,
    transfers: BTreeMap<usize, ControlledTransfer>,
    waveforms: BTreeMap<usize, PreparedWaveform>,
    native_functions: BTreeSet<String>,
    device_identities: Vec<DeviceIdentity>,
    passes: Vec<NormalizationPass>,
    state: DeckOptions,
}

fn append_lowered_line(
    bytes: &mut Vec<u8>,
    origins: &mut Vec<crate::OriginLine>,
    text: &str,
    origin: crate::OriginLine,
    limit: usize,
    budget: &WorkBudget,
) -> Result<()> {
    ensure!(
        text.len().saturating_add(1) <= limit.saturating_sub(bytes.len()),
        "standalone SPICE output byte budget exceeded"
    );
    budget.charge(Resource::EmittedBytes, text.len().saturating_add(1))?;
    budget.charge(Resource::GeneratedNodes, 1)?;
    bytes.extend_from_slice(text.as_bytes());
    bytes.push(b'\n');
    origins.push(origin);
    Ok(())
}

// These commands select circuit-wide policies, not electrical declarations
// local to a resource. A foreign language override or an independent catalog
// cannot silently acquire authority over the receiving deck's analysis.
fn root_policy(text: &str) -> bool {
    let command = analysis_plan::command(text);
    analysis_plan::tracked(&command) && !matches!(command.as_str(), ".IC" | ".NODESET")
}

fn validate_policy(
    statement: &ScopedStatement,
    root_language: SourceDialect,
    independent_catalog: bool,
) -> Result<()> {
    ensure!(
        !root_policy(&statement.text)
            || (!independent_catalog && statement.context.language == root_language),
        "{}:{}: circuit-wide policy belongs to the {root_language:?} root deck, not {:?} {}",
        statement.source,
        statement.first_line,
        statement.context.language,
        if independent_catalog {
            "catalog resource"
        } else {
            "resource"
        }
    );
    Ok(())
}

fn validate_root_policies(
    statements: &[ScopedStatement],
    root_language: SourceDialect,
    budget: &WorkBudget,
) -> Result<()> {
    for statement in statements.iter().skip(1) {
        budget.charge(Resource::ScannedBytes, statement.text.len())?;
        validate_policy(statement, root_language, false)?;
    }
    Ok(())
}

fn lower_model_declaration(
    statement: &ScopedStatement,
    scope: &[String],
    dcap: u8,
    target: ModelTarget,
    limit: usize,
    budget: &WorkBudget,
) -> Result<(String, Option<ModelSelection>)> {
    match statement.context.language {
        SourceDialect::Pspice => Ok((statement.text.clone(), None)),
        SourceDialect::Ltspice => Ok((
            statement.text.clone(),
            Some(ModelSelection::from_ltspice(statement, scope, budget)?),
        )),
        SourceDialect::Simetrix => {
            let (text, selection) = simetrix::lower_model(statement, scope, limit, budget)?;
            Ok((text, Some(selection)))
        }
        _ => {
            let (text, selection) = models::lower(statement, scope, dcap, target, limit, budget)?;
            Ok((text, Some(selection)))
        }
    }
}

struct ExpansionBuilder<'a> {
    output: LoweredExpansion,
    scope: Vec<String>,
    dcap: u8,
    limit: usize,
    budget: &'a WorkBudget,
}

impl ExpansionBuilder<'_> {
    fn append(&mut self, text: &str, context: DialectContext, origin: OriginLine) -> Result<()> {
        append_lowered_line(
            &mut self.output.bytes,
            &mut self.output.origins,
            text,
            origin,
            self.limit,
            self.budget,
        )?;
        self.output.contexts.push(context);
        Ok(())
    }

    fn lower_statement(&mut self, statement: &ScopedStatement, origin: OriginLine) -> Result<()> {
        if listing_marker(statement.context.language, &statement.text)?.is_some() {
            // Listing visibility is already recorded on the admitted graph.
            return self.append(
                &format!("* {}", statement.text.trim()),
                statement.context,
                origin,
            );
        }
        let remaining = self.limit.saturating_sub(self.output.bytes.len());
        let command = analysis_plan::command(&statement.text);
        if statement.context.language == SourceDialect::Hspice
            && command == ".PARAM"
            && let Some(lines) = lower_parameter_functions(
                &statement.text,
                statement.context,
                remaining,
                self.budget,
            )?
        {
            for line in lines {
                self.budget
                    .charge(Resource::EmittedBytes, origin.source.as_os_str().len())?;
                self.append(&line, statement.context, origin.clone())?;
            }
            return Ok(());
        }
        let text = if command == ".MODEL" {
            let (mut text, selection) = lower_model_declaration(
                statement,
                &self.scope,
                self.dcap,
                self.output.state.model_target,
                remaining,
                self.budget,
            )?;
            if let Some(mut selection) = selection {
                if selection.context.language == SourceDialect::Hspice
                    && self.output.state.root_language != SourceDialect::Hspice
                    && !self.output.state.nominal_temperature
                {
                    text =
                        projection::nominal_temperature(&text, SourceDialect::Hspice, self.budget)?;
                }
                selection.linked = origin.linked;
                self.output
                    .selections
                    .insert(self.output.origins.len(), selection);
            }
            text
        } else {
            match command.as_str() {
                ".SUBCKT" => self.scope.push(
                    statement
                        .text
                        .split_whitespace()
                        .nth(1)
                        .context("missing subcircuit name")?
                        .to_owned(),
                ),
                ".ENDS" => {
                    self.scope.pop().context("unmatched .ends")?;
                }
                _ => (),
            }
            lower_card(
                &statement.text,
                statement.context,
                &mut self.output.state,
                remaining,
                self.budget,
            )?
        };
        self.append(&text, statement.context, origin)
    }
}

fn lower_expansion(
    statements: &[ScopedStatement],
    input_origins: Vec<OriginLine>,
    target: ModelTarget,
    sweep_targets: Vec<model_analysis_plan::sweep::SweepTarget>,
    limit: usize,
    budget: &WorkBudget,
) -> Result<LoweredExpansion> {
    let root_language = statements
        .first()
        .context("missing deck title")?
        .context
        .language;
    validate_root_policies(statements, root_language, budget)?;
    let dcap = depletion_mode(
        statements.get(1..).context("missing HSPICE deck title")?,
        budget,
    )?;
    ensure!(
        statements.len() == input_origins.len(),
        "HSPICE statement origin mismatch"
    );
    let mut builder = ExpansionBuilder {
        output: LoweredExpansion {
            bytes: Vec::new(),
            origins: Vec::new(),
            contexts: Vec::new(),
            selections: SelectedModels::new(),
            transfers: BTreeMap::new(),
            waveforms: BTreeMap::new(),
            native_functions: BTreeSet::new(),
            device_identities: Vec::new(),
            passes: Vec::new(),
            state: DeckOptions {
                model_target: target,
                root_language,
                temperature_sweep: sweep_targets
                    .contains(&model_analysis_plan::sweep::SweepTarget::Temperature),
                swept_root_parameters: sweep_targets
                    .into_iter()
                    .filter_map(|target| match target {
                        model_analysis_plan::sweep::SweepTarget::Parameter { name } => {
                            Some(name.to_ascii_lowercase())
                        }
                        _ => None,
                    })
                    .collect(),
                ..DeckOptions::default()
            },
        },
        scope: Vec::new(),
        dcap,
        limit,
        budget,
    };
    for statement in statements.iter().skip(1) {
        budget.charge(Resource::ScannedBytes, statement.text.len())?;
        builder.output.state.observe_root_policy(statement)?;
    }
    for (index, (statement, origin)) in statements.iter().zip(input_origins).enumerate() {
        budget.charge(Resource::Statements, 1)?;
        budget.charge(Resource::ScannedBytes, statement.text.len())?;
        if index == 0 {
            // Native ngspice can process directives before discarding the title.
            let text = if statement.text.trim_start().starts_with('.') {
                format!("* {}", statement.text)
            } else {
                statement.text.clone()
            };
            builder.append(&text, statement.context, origin)?;
        } else {
            builder
                .lower_statement(statement, origin)
                .with_context(|| {
                    format!(
                        "{}:{}-{}",
                        statement.source, statement.first_line, statement.last_line
                    )
                })?;
        }
    }
    ensure!(
        builder.output.state.depth == 0,
        "unclosed HSPICE subcircuit"
    );
    Ok(builder.output)
}

fn add_catalog(
    statements: &mut Vec<model_preprocess_simplis::source_dialect::ScopedStatement>,
    origins: &mut Vec<crate::OriginLine>,
    graph: &mut SourceGraph,
    members: Vec<(std::borrow::Cow<'_, crate::ParsedLibrary>, String)>,
    limit: usize,
    budget: &WorkBudget,
) -> Result<()> {
    let mut linked = Vec::new();
    let mut linked_origins = Vec::new();
    let mut seen = std::collections::BTreeSet::new();
    let mut size = statements
        .iter()
        .map(|statement| statement.text.len().saturating_add(1))
        .sum::<usize>();
    for (member, _) in members {
        budget.charge(Resource::SourceVisits, 1)?;
        budget.charge(Resource::EvaluationSteps, 1)?;
        if !seen.insert(member.source_id().to_owned()) {
            continue;
        }
        let admitted = member.source_graph();
        let remap = admitted
            .map(|source| graph.append_root(&source.graph, budget))
            .transpose()?;
        for (index, statement) in member.scoped_statements().iter().enumerate() {
            budget.charge(Resource::Statements, 1)?;
            validate_policy(statement, SourceDialect::Hspice, true)?;
            budget.charge(Resource::ScannedBytes, statement.text.len())?;
            size = size.saturating_add(statement.text.len()).saturating_add(1);
            ensure!(
                size <= limit,
                "HSPICE catalog expansion byte budget exceeded"
            );
            budget.charge(Resource::GeneratedNodes, 1)?;
            budget.charge(Resource::EmittedBytes, statement.source.len())?;
            let location = if let (Some(source), Some(remap)) = (admitted, &remap) {
                Some(
                    remap.location(
                        *source
                            .locations
                            .get(index)
                            .context("missing catalog statement location")?,
                    )?,
                )
            } else {
                None
            };
            ensure!(
                listing_marker(statement.context.language, &statement.text)?.is_none()
                    || location.is_some(),
                "HSPICE listing protection requires admitted catalog provenance"
            );
            linked_origins.push(crate::OriginLine {
                source: std::path::PathBuf::from(&statement.source),
                line: statement.first_line,
                last_line: statement.last_line,
                linked: location,
            });
            linked.push(statement.clone_with_budget(budget)?);
        }
    }
    // Catalog support declarations precede root declarations. Explicit root
    // parameter declarations therefore retain last-definition precedence.
    ensure!(
        !statements.is_empty() && !origins.is_empty(),
        "missing HSPICE deck title"
    );
    statements.splice(1..1, linked);
    origins.splice(1..1, linked_origins);
    Ok(())
}

fn insert_root_defaults(
    bytes: &mut Vec<u8>,
    origins: &mut Vec<OriginLine>,
    dialects: &mut Vec<SourceDialect>,
    state: &DeckOptions,
    path: &std::path::Path,
    limit: usize,
    budget: &WorkBudget,
) -> Result<()> {
    if state.root_language != SourceDialect::Hspice {
        return Ok(());
    }
    // HSPICE defaults to 25 C for both device nominal and analysis
    // temperatures. Native ngspice defaults to 27 C.
    let mut defaults = Vec::new();
    if !state.nominal_temperature {
        defaults.push(".options TNOM=25\n");
    }
    if !state.temperature {
        defaults.push(".temp 25\n");
    }
    let insertion = bytes
        .iter()
        .position(|byte| *byte == b'\n')
        .context("missing HSPICE deck title")?
        + 1;
    let synthetic = crate::OriginLine {
        source: path.to_owned(),
        line: 0,
        last_line: 0,
        linked: None,
    };
    let default_text = defaults.concat();
    ensure!(
        bytes.len().saturating_add(default_text.len()) <= limit,
        "standalone SPICE output byte budget exceeded"
    );
    budget.charge(Resource::EmittedBytes, default_text.len())?;
    budget.charge(Resource::GeneratedNodes, defaults.len())?;
    budget.charge(
        Resource::EmittedBytes,
        path.as_os_str().len().saturating_mul(defaults.len()),
    )?;
    bytes.splice(insertion..insertion, default_text.bytes());
    origins.splice(1..1, std::iter::repeat_n(synthetic, defaults.len()));
    dialects.splice(
        1..1,
        std::iter::repeat_n(SourceDialect::Native, defaults.len()),
    );
    Ok(())
}

// Resolve data against the receiving simulation root, after catalog graphs
// have been composed. Replay stores these numeric clauses, never a pathname
// that could reopen a mutable resource.
fn admit_waveform_data(expansion: &mut LinkedExpansion, session: &mut SourceSession) -> Result<()> {
    use model_normalize_ngspice::linked_source::SourceOrigin;
    let root = expansion
        .graph
        .visits
        .first()
        .context("missing simulation root")?
        .path
        .clone();
    for (statement, origin) in expansion
        .statements
        .iter_mut()
        .zip(&expansion.origins)
        .skip(1)
    {
        session.budget().charge(Resource::EvaluationSteps, 1)?;
        if statement.context.language != SourceDialect::Ltspice {
            continue;
        }
        let Some(location) = origin.linked else {
            // Generated catalog source has no admitted filesystem identity.
            continue;
        };
        let visit = expansion
            .graph
            .visits
            .get(location.visit)
            .context("missing waveform source visit")?;
        let reference = SourceOrigin {
            path: visit.path.clone(),
            line: origin.line,
            visit: location.visit,
            scope: location.scope,
        };
        if let Some(text) = model_normalize_ngspice::ltspice::admit_waveform_data(
            &statement.text,
            &root,
            &reference,
            session,
            &mut expansion.graph.data_sources,
        )? {
            statement.text = text;
        }
    }
    Ok(())
}

pub(super) fn prepare(
    root: &AdmittedSource,
    request: &Request,
    options: &Options,
    cancellation: &Cancellation,
    session: &mut SourceSession,
) -> Result<PreparedBundle> {
    let LinkedExpansion {
        context,
        mut statements,
        mut origins,
        mut graph,
        ..
    } = linked_resource(root, HSPICE, RootKind::Deck, request, options, session)?;
    ensure!(
        context.language == SourceDialect::Hspice,
        "HSPICE deck requires HSPICE root analysis policy, got {:?}",
        context.language
    );
    let members = super::catalog_members(request, options, cancellation, session, context)?;
    let budget = session.budget();
    add_catalog(
        &mut statements,
        &mut origins,
        &mut graph,
        members,
        options.output_bytes,
        budget,
    )?;
    let mut expansion = LinkedExpansion {
        context,
        statements,
        origins,
        graph,
        sources: BTreeSet::new(),
    };
    admit_waveform_data(&mut expansion, session)?;
    prepare_expansion(
        &root.path,
        request.format,
        expansion,
        options,
        None,
        session.budget(),
    )
}

/// Route a native-admitted foreign-root deck through the same occurrence
/// compiler without replacing its source-specific analysis capture.
pub fn prepare_foreign_root(
    root: &std::path::Path,
    format: crate::InputFormat,
    mut linked: LinkedSource,
    origins: &[OriginLine],
    options: &Options,
    session: &mut SourceSession,
) -> Result<PreparedBundle> {
    let budget = session.budget();
    let root_language = linked
        .visits
        .first()
        .context("missing root source visit")?
        .dialect;
    ensure!(
        matches!(
            root_language,
            SourceDialect::Pspice | SourceDialect::Ltspice
        ),
        "unqualified mixed occurrence root {root_language:?}"
    );
    // Check foreign global directives before the root analysis pass can
    // neutralize their electrical spelling.
    for row in linked
        .logical_statements(RootKind::Deck, budget)?
        .into_iter()
        .skip(1)
    {
        let (statement, _) =
            project_linked_row(&linked, row, RootKind::Deck, Some(origins), budget)?;
        validate_policy(&statement, root_language, false)?;
    }
    let captured = analysis_plan::source_capture::capture_linked(
        &mut linked,
        RootKind::Deck,
        origins,
        budget,
    )?;
    let mut expansion = project_expansion(linked, RootKind::Deck, Some(origins), budget)?;
    admit_waveform_data(&mut expansion, session)?;
    let budget = session.budget();
    let recipe = model_sweep::RecipeInput::capture(
        root,
        format,
        &expansion,
        captured.as_ref(),
        options.model_target,
        budget,
    )?;
    let mut bundle = prepare_expansion(root, format, expansion, options, captured, budget)?;
    if let Some(recipe) = recipe {
        bundle.model_sweep_recipe = Some(Box::new(recipe.bind(&bundle, budget)?));
    }
    Ok(bundle)
}

fn captured_sweep_targets(
    plan: Option<&analysis_plan::AnalysisPlan>,
) -> impl Iterator<Item = &model_analysis_plan::sweep::SweepTarget> {
    use model_analysis_plan::Directive;
    plan.into_iter()
        .flat_map(|plan| plan.entries.iter())
        .flat_map(|entry| {
            let axes = match &entry.directive {
                Directive::Sweep { axis } => std::slice::from_ref(axis),
                Directive::DcSweep { axes } => axes.as_slice(),
                _ => &[],
            };
            entry
                .independent_axes
                .iter()
                .chain(axes)
                .map(|axis| &axis.target)
        })
}

fn prepare_expansion(
    root: &std::path::Path,
    format: crate::InputFormat,
    expansion: LinkedExpansion,
    options: &Options,
    captured: Option<analysis_plan::AnalysisPlan>,
    budget: &WorkBudget,
) -> Result<PreparedBundle> {
    let LinkedExpansion {
        context,
        statements,
        origins,
        graph,
        ..
    } = expansion;
    let hspice = context.language == SourceDialect::Hspice;
    let original = hspice
        .then(|| analysis::original_statements(&statements, &origins, budget))
        .transpose()?;
    let targets = hspice
        .then(|| {
            analysis::RootTargets::collect(
                statements.iter().map(|statement| statement.text.as_str()),
                budget,
            )
        })
        .transpose()?;
    let sweep_targets = if let Some(targets) = &targets {
        analysis::root_sweep_targets(&statements, targets, budget)?
    } else {
        captured_sweep_targets(captured.as_ref()).cloned().collect()
    };
    let lowered = lower_expansion(
        &statements,
        origins,
        options.model_target,
        sweep_targets,
        options.output_bytes,
        budget,
    )?;
    let lowered = simetrix::project(lowered, options.output_bytes, budget)?;
    let lowered = ltspice::project(lowered, options.model_target, options.output_bytes, budget)?;
    let lowered = pspice::project(lowered, options.output_bytes, budget)?;
    let hierarchy::BoundExpansion {
        mut bytes,
        mut origins,
        mut dialects,
        waveforms,
        bsim3,
        bsim4,
        model_bindings,
    } = hierarchy::bind(&lowered, options.output_bytes, budget)?;
    let LoweredExpansion {
        selections,
        state,
        device_identities,
        mut passes,
        ..
    } = lowered;
    insert_root_defaults(
        &mut bytes,
        &mut origins,
        &mut dialects,
        &state,
        root,
        options.output_bytes,
        budget,
    )?;
    let analysis_plan = if let (Some(original), Some(targets)) = (original, targets) {
        let (electrical, plan) = analysis::extract(
            &bytes,
            &origins,
            &original,
            &targets,
            &statements.first().context("missing deck title")?.text,
            options.output_bytes,
            budget,
        )?;
        bytes = electrical;
        plan
    } else {
        captured
    };
    let mut bundle = native_bundle(
        root.to_owned(),
        format,
        RootKind::Deck,
        NativeProjection::bound(&bytes, RootKind::Deck, &dialects, budget)?,
        &origins,
        Some(graph),
        budget,
    )?;
    bundle.model_selections = selections.into_values().collect();
    bundle.model_bindings = model_bindings;
    bundle.device_identities = device_identities;
    bundle.waveforms.extend(waveforms);
    passes.append(&mut bundle.normalization);
    bundle.normalization = passes;
    bundle.bsim3 = bsim3;
    bundle.bsim4 = bsim4;
    bundle.analysis_plan = analysis_plan;
    Ok(bundle)
}
