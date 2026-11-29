//! Qualified native analysis forms from HSPICE E-2010.12.
use crate::OriginLine;
use crate::analysis_plan::{
    AnalysisDialect, AnalysisPlan, Directive, DirectiveOrigin, Disposition, PlanEntry, PlanKind,
    sweep::{
        Cardinality, CoordinateLaw, CoordinateOrder, LogDirection, LogInterval, SweepAxis,
        SweepExecution, SweepTarget,
    },
    timing,
};
use crate::analysis_plan::{AnalysisKind, analysis_kind, command, native_analysis_shape};
use anyhow::{Context, Result, ensure};
use model_normalize_ngspice::model_card::parse_parameter_fields;
use model_preprocess_command::{Resource, WorkBudget};
use model_preprocess_simplis::source_dialect::{ScopedStatement, SourceDialect};
use std::{collections::BTreeMap, fmt::Write as _};

/// Parse a single HSPICE sweep law without interpreting scalar expressions.
/// The consumed prefix identifies exactly which tokens are structural.
fn law(fields: &[&str]) -> Result<(CoordinateLaw, usize, Vec<usize>)> {
    let owned = |index: usize| {
        fields
            .get(index)
            .map(|field| (*field).to_owned())
            .context("missing HSPICE sweep coordinate")
    };
    let mode = fields
        .first()
        .context("missing HSPICE sweep coordinates")?
        .to_ascii_uppercase();
    let (law, length, structural) = match mode.as_str() {
        "LIN" => (
            CoordinateLaw::LinearCount {
                count: owned(1)?,
                start: owned(2)?,
                stop: owned(3)?,
            },
            4,
            vec![0],
        ),
        "DEC" | "OCT" => (
            CoordinateLaw::Logarithmic {
                points_per_interval: owned(1)?,
                start: owned(2)?,
                stop: owned(3)?,
                interval: if mode == "DEC" {
                    LogInterval::Decade
                } else {
                    LogInterval::Octave
                },
                direction: LogDirection::Increasing,
            },
            4,
            vec![0],
        ),
        "POI" => {
            ensure!(fields.len() >= 3, "missing HSPICE POI coordinates");
            (
                CoordinateLaw::CountedList {
                    count: owned(1)?,
                    values: fields[2..]
                        .iter()
                        .map(|value| (*value).to_owned())
                        .collect(),
                },
                fields.len(),
                vec![0],
            )
        }
        "START" => {
            ensure!(
                fields.len() >= 9
                    && fields[1] == "="
                    && fields[3].eq_ignore_ascii_case("STOP")
                    && fields[4] == "="
                    && fields[6].eq_ignore_ascii_case("STEP")
                    && fields[7] == "=",
                "unsupported HSPICE SWEEP coordinate syntax"
            );
            (
                CoordinateLaw::Linear {
                    start: owned(2)?,
                    stop: owned(5)?,
                    increment: owned(8)?,
                },
                9,
                vec![0, 1, 3, 4, 6, 7],
            )
        }
        _ => (
            CoordinateLaw::Linear {
                start: owned(0)?,
                stop: owned(1)?,
                increment: owned(2)?,
            },
            3,
            Vec::new(),
        ),
    };
    Ok((law, length, structural))
}

struct ParsedAxis {
    name: String,
    law: CoordinateLaw,
    execution: SweepExecution,
}

impl ParsedAxis {
    fn bind(self, targets: &RootTargets) -> Result<SweepAxis> {
        Ok(SweepAxis {
            target: targets.resolve(&self.name)?,
            law: self.law,
            execution: self.execution,
            order: CoordinateOrder::Declared,
            cardinality: Cardinality::Nonempty,
        })
    }
}

/// Names are bound only after hierarchy expansion. Parameter names are not
/// classified by their first letter, and a source must actually exist.
#[derive(Default)]
pub(super) struct RootTargets {
    parameters: std::collections::BTreeSet<String>,
    sources: std::collections::BTreeSet<String>,
}

impl RootTargets {
    pub(super) fn collect<'a>(
        lines: impl Iterator<Item = &'a str>,
        budget: &WorkBudget,
    ) -> Result<Self> {
        let mut targets = Self::default();
        let mut depth = 0_usize;
        for line in lines.skip(1) {
            budget.charge(Resource::ScannedBytes, line.len())?;
            let name = command(line);
            match name.as_str() {
                ".SUBCKT" => depth += 1,
                ".ENDS" => {
                    depth = depth
                        .checked_sub(1)
                        .context("missing enclosing subcircuit")?;
                }
                ".PARAM" if depth == 0 => {
                    let tail = line
                        .split_once(char::is_whitespace)
                        .context("empty parameter declaration")?
                        .1;
                    for declaration in
                        model_normalize_ngspice::model_card::parse_parameter_declarations(tail)?
                    {
                        budget.charge(Resource::GeneratedNodes, 1)?;
                        if declaration.function.is_none() {
                            targets
                                .parameters
                                .insert(declaration.field.name.to_ascii_uppercase());
                        }
                    }
                }
                _ if depth == 0 && name.starts_with(['V', 'I']) => {
                    budget.charge(Resource::GeneratedNodes, 1)?;
                    targets.sources.insert(name);
                }
                _ => {}
            }
        }
        Ok(targets)
    }

    fn resolve(&self, name: &str) -> Result<SweepTarget> {
        if name.eq_ignore_ascii_case("TEMP") {
            return Ok(SweepTarget::Temperature);
        }
        let key = name.to_ascii_uppercase();
        match (self.parameters.contains(&key), self.sources.contains(&key)) {
            (true, false) => Ok(SweepTarget::Parameter {
                name: name.to_owned(),
            }),
            (false, true) => Ok(SweepTarget::Source {
                name: name.to_owned(),
            }),
            (true, true) => anyhow::bail!("ambiguous HSPICE sweep target {name}"),
            (false, false) => anyhow::bail!(
                "unknown or unqualified HSPICE sweep target {name}; use a declared root parameter or independent source"
            ),
        }
    }
}

struct SweepSyntax {
    base_len: usize,
    continuation: Vec<ParsedAxis>,
    independent: Vec<ParsedAxis>,
    structural: Vec<bool>,
}

fn parse_axis(args: &[&str], execution: SweepExecution) -> Result<(ParsedAxis, usize, Vec<usize>)> {
    let (name, fields) = args.split_first().context("missing HSPICE sweep target")?;
    let (law, length, positions) =
        law(fields).context("unsupported HSPICE SWEEP coordinate syntax")?;
    let mut structural = vec![0];
    structural.extend(positions.into_iter().map(|position| position + 1));
    Ok((
        ParsedAxis {
            name: (*name).to_owned(),
            law,
            execution,
        },
        length + 1,
        structural,
    ))
}

fn sweep_syntax(kind: AnalysisKind, args: &[&str]) -> Result<SweepSyntax> {
    let base_len = args
        .iter()
        .position(|field| field.eq_ignore_ascii_case("SWEEP"))
        .unwrap_or(args.len());
    let mut syntax = SweepSyntax {
        base_len,
        continuation: Vec::new(),
        independent: Vec::new(),
        structural: vec![false; args.len()],
    };
    let mut index = 0;
    if kind == AnalysisKind::DcSweep {
        while index < base_len {
            let (axis, length, positions) =
                parse_axis(&args[index..base_len], SweepExecution::Continuation)?;
            for position in positions {
                syntax.structural[index + position] = true;
            }
            syntax.continuation.push(axis);
            index += length;
            ensure!(
                syntax.continuation.len() <= 2,
                "HSPICE DC supports at most two continuation axes"
            );
        }
        ensure!(!syntax.continuation.is_empty(), "missing HSPICE DC sweep");
    } else {
        for (index, field) in args[..base_len].iter().enumerate() {
            syntax.structural[index] = matches!(
                field.to_ascii_uppercase().as_str(),
                "UIC" | "START" | "STOP" | "STEP" | "="
            ) || (index == 0
                && kind == AnalysisKind::Ac
                && matches!(field.to_ascii_uppercase().as_str(), "LIN" | "DEC" | "OCT"));
        }
    }
    index = base_len;
    while index < args.len() {
        syntax.structural[index] = true;
        index += 1;
        let end = args[index..]
            .iter()
            .position(|field| field.eq_ignore_ascii_case("SWEEP"))
            .map_or(args.len(), |offset| index + offset);
        let (axis, length, positions) = parse_axis(&args[index..end], SweepExecution::Independent)?;
        ensure!(
            length == end - index,
            "unsupported HSPICE SWEEP coordinate syntax"
        );
        for position in positions {
            syntax.structural[index + position] = true;
        }
        syntax.independent.push(axis);
        index = end;
    }
    Ok(syntax)
}

pub(super) fn analysis_spans(text: &str) -> Result<Vec<std::ops::Range<usize>>> {
    if command(text) == ".DC" {
        model_normalize_ngspice::statement_comma_field_spans(text)
    } else {
        model_normalize_ngspice::statement_token_spans(text)
    }
}

fn arguments(text: &str) -> Result<Vec<String>> {
    Ok(analysis_spans(text)?
        .into_iter()
        .skip(1)
        .map(|range| text[range].to_owned())
        .collect())
}

pub fn lower(text: &str) -> Result<String> {
    let kind = analysis_kind(&command(text));
    let args = arguments(text)?;
    let fields = args.iter().map(String::as_str).collect::<Vec<_>>();
    let syntax = sweep_syntax(kind, &fields)?;
    ensure!(
        syntax.independent.is_empty()
            || matches!(
                kind,
                AnalysisKind::Ac | AnalysisKind::DcSweep | AnalysisKind::Transient
            ),
        "unqualified HSPICE analysis sweep"
    );
    match kind {
        AnalysisKind::Transient => {
            timing::hspice(&args[..syntax.base_len])?;
        }
        AnalysisKind::DcSweep => {}
        _ => ensure!(
            native_analysis_shape(kind, &args[..syntax.base_len]),
            "unqualified HSPICE analysis {text}"
        ),
    }
    Ok(text.to_owned())
}

/// Resolve sweep targets before static physical projection using the same
/// source grammar and declaration index as the final analysis capture.
pub(super) fn root_sweep_targets(
    statements: &[ScopedStatement],
    targets: &RootTargets,
    budget: &WorkBudget,
) -> Result<Vec<SweepTarget>> {
    let mut result = Vec::new();
    for statement in statements.iter().skip(1) {
        budget.charge(Resource::ScannedBytes, statement.text.len())?;
        if statement.context.language != SourceDialect::Hspice
            || !matches!(command(&statement.text).as_str(), ".DC" | ".AC" | ".TRAN")
        {
            continue;
        }
        let args = arguments(&statement.text)?;
        let fields = args.iter().map(String::as_str).collect::<Vec<_>>();
        let syntax = sweep_syntax(analysis_kind(&command(&statement.text)), &fields)?;
        for axis in syntax.continuation.iter().chain(&syntax.independent) {
            budget.charge(Resource::GeneratedNodes, 1)?;
            result.push(targets.resolve(&axis.name)?);
        }
    }
    Ok(result)
}

/// Use the same grammar for lexical rewriting and final typed extraction.
pub(super) fn structural_analysis_fields(kind: AnalysisKind, args: &[&str]) -> Result<Vec<bool>> {
    Ok(sweep_syntax(kind, args)?.structural)
}

type OriginalStatements<'a> = BTreeMap<(std::path::PathBuf, usize, usize), &'a ScopedStatement>;

pub(super) fn original_statements<'a>(
    statements: &'a [ScopedStatement],
    origins: &[OriginLine],
    budget: &WorkBudget,
) -> Result<OriginalStatements<'a>> {
    let mut original = BTreeMap::new();
    for (statement, origin) in statements.iter().zip(origins) {
        budget.charge(Resource::ScannedBytes, statement.text.len())?;
        if matches!(
            command(&statement.text).as_str(),
            ".OP" | ".DC" | ".AC" | ".TRAN"
        ) {
            budget.charge(Resource::GeneratedNodes, 1)?;
            budget.charge(Resource::EmittedBytes, origin.source.as_os_str().len())?;
            original.insert(
                (origin.source.clone(), origin.line, origin.last_line),
                statement,
            );
        }
    }
    Ok(original)
}

/// Capture one bound analysis without changing its source disposition.
fn analysis_entry(
    line: &str,
    name: String,
    origin: &OriginLine,
    original: &OriginalStatements<'_>,
    targets: &RootTargets,
    budget: &WorkBudget,
) -> Result<PlanEntry> {
    let source = original
        .get(&(origin.source.clone(), origin.line, origin.last_line))
        .context("missing original HSPICE analysis declaration")?;
    ensure!(
        source.context.language == SourceDialect::Hspice,
        "analysis in an included non-HSPICE dialect requires explicit binding"
    );
    let args = arguments(line)?;
    let fields = args.iter().map(String::as_str).collect::<Vec<_>>();
    let syntax = sweep_syntax(analysis_kind(&name), &fields)?;
    let independent_axes = syntax
        .independent
        .into_iter()
        .map(|axis| axis.bind(targets))
        .collect::<Result<Vec<_>>>()?;
    let directive = match name.as_str() {
        ".TRAN" => Directive::ScheduledTransient {
            intent: Box::new(timing::hspice(&args[..syntax.base_len])?),
        },
        ".DC" => Directive::DcSweep {
            axes: syntax
                .continuation
                .into_iter()
                .map(|axis| axis.bind(targets))
                .collect::<Result<Vec<_>>>()?,
        },
        _ => Directive::Analysis {
            analysis: analysis_kind(&name),
            arguments: args[..syntax.base_len].to_vec(),
            uic: false,
        },
    };
    let continuation_count = match &directive {
        Directive::DcSweep { axes } => axes.len(),
        _ => 0,
    };
    budget.charge(
        Resource::GeneratedNodes,
        1 + independent_axes.len() + continuation_count,
    )?;
    budget.charge(
        Resource::EmittedBytes,
        source
            .text
            .len()
            .saturating_add(line.len())
            .saturating_add(origin.source.as_os_str().len()),
    )?;
    let disposition = if matches!(name.as_str(), ".TRAN" | ".DC") || !independent_axes.is_empty() {
        Disposition::RequiresBinding
    } else {
        Disposition::NativeRequest
    };
    Ok(PlanEntry {
        origin: DirectiveOrigin::Source {
            path: origin.source.clone(),
            first_line: origin.line,
            last_line: origin.last_line,
        },
        dialect: AnalysisDialect::Hspice,
        scope: Vec::new(),
        command: name,
        statement: source.text.clone(),
        directive,
        independent_axes,
        parallelism_hint: None,
        disposition,
    })
}

/// Extract analyses after lexical binding, retaining original physical spans.
/// The artifact has no embedded executable analyses or DELMAX option.
pub(super) fn extract(
    bytes: &[u8],
    origins: &[OriginLine],
    original: &OriginalStatements<'_>,
    targets: &RootTargets,
    title: &str,
    limit: usize,
    budget: &WorkBudget,
) -> Result<(Vec<u8>, Option<AnalysisPlan>)> {
    let text = std::str::from_utf8(bytes)?;
    ensure!(
        text.lines().count() == origins.len(),
        "inconsistent HSPICE analysis source map"
    );
    let mut plan = AnalysisPlan::new(
        AnalysisDialect::Hspice,
        PlanKind::Deck,
        Some(title.to_owned()),
    );
    let mut electrical = String::new();
    let mut timing_options = timing::HspiceTimingOptions::default();
    for (index, (line, origin)) in text.lines().zip(origins).enumerate() {
        budget.charge(Resource::ScannedBytes, line.len())?;
        let name = command(line);
        if index != 0 && matches!(name.as_str(), ".OP" | ".DC" | ".AC" | ".TRAN") {
            plan.entries.push(analysis_entry(
                line, name, origin, original, targets, budget,
            )?);
            writeln!(electrical, "* {line}")?;
        } else if index != 0 && matches!(name.as_str(), ".OPTIONS" | ".OPTION" | ".OPT") {
            let tail = line
                .split_once(char::is_whitespace)
                .map_or("", |(_, tail)| tail);
            let mut retained = String::from(".options");
            for field in parse_parameter_fields(tail, &[])? {
                let key = field.name.to_ascii_uppercase();
                let option = match key.as_str() {
                    "DELMAX" => Some(&mut timing_options.delmax),
                    "INTERP" => Some(&mut timing_options.interp),
                    "RUNLVL" => Some(&mut timing_options.runlvl),
                    "RMIN" => Some(&mut timing_options.rmin),
                    "RMAX" => Some(&mut timing_options.rmax),
                    _ => None,
                };
                if let Some(option) = option {
                    *option = Some(timing::SymbolicTimingOption {
                        value: field
                            .expression
                            .context("missing HSPICE timing option value")?,
                        origin: DirectiveOrigin::Source {
                            path: origin.source.clone(),
                            first_line: origin.line,
                            last_line: origin.last_line,
                        },
                    });
                } else {
                    write!(retained, " {}", field.name)?;
                    if let Some(value) = field.expression {
                        write!(retained, "={value}")?;
                    }
                }
            }
            if retained == ".options" {
                writeln!(electrical, "* {line}")?;
            } else {
                writeln!(electrical, "{retained}")?;
            }
        } else {
            writeln!(electrical, "{line}")?;
        }
    }
    for entry in &mut plan.entries {
        if let Directive::ScheduledTransient { intent } = &mut entry.directive {
            intent.options.clone_from(&timing_options);
            intent.try_bind_closed(budget)?;
        }
    }
    ensure!(
        electrical.len() <= limit,
        "standalone SPICE output byte budget exceeded"
    );
    budget.charge(Resource::EmittedBytes, electrical.len())?;
    Ok((
        electrical.into_bytes(),
        (!plan.entries.is_empty()).then_some(plan),
    ))
}
