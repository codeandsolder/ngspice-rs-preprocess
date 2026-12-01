//! Source waveform normalization and mandatory occurrence-bound forcing.

use super::MacroBinding;
use crate::{
    IdentifierAllocator, lexical,
    linked_source::DataResources,
    model_card::parse_spice_constant,
    param_expression::{
        LtspicePhase, lower_ltspice, lower_ltspice_trigger, parse_ltspice_numeric_field,
    },
    waveform::{
        LtspiceExp, LtspicePoint, LtspicePulse, LtspicePwl, LtspicePwlSection, LtspiceRepeatCount,
        LtspiceSine, LtspiceWaveform, PreparedSource, PreparedSourceKind, PreparedWaveform,
        TriggerControl, TriggerExpression, TriggerPart, WaveformSpec,
    },
};
use anyhow::{Context, Result, ensure};
use model_preprocess_command::{AdmittedSource, Resource, WorkBudget};
use std::{
    collections::{BTreeMap, BTreeSet},
    ops::Range,
};

type Span = Range<usize>;

/// Separate waveform fields at whitespace or commas outside expression groups.
/// Return the closing parenthesis separately so additional fields can be
/// emitted without disturbing the original physical continuation lines.
fn arguments(text: &[u8], name_end: usize) -> Result<(Vec<Range<usize>>, usize)> {
    let tail = text[name_end..].trim_ascii_start();
    ensure!(
        tail.first() == Some(&b'('),
        "expected waveform argument list"
    );
    let start = text.len() - tail.len() + 1;
    let mut balanced = lexical::Balanced::default();
    let mut fields = Vec::new();
    let mut field_start = None;
    for (offset, &byte) in text[start..].iter().enumerate() {
        let index = start + offset;
        if balanced.top_level() && (byte.is_ascii_whitespace() || matches!(byte, b',' | b')')) {
            if let Some(begin) = field_start.take() {
                fields.push(begin..index);
            }
            if byte == b')' {
                return Ok((fields, index));
            }
        } else {
            field_start.get_or_insert(index);
            balanced.advance(byte)?;
        }
    }
    anyhow::bail!("unterminated waveform arguments")
}

fn rewrite_tran(
    statement: &lexical::Statement,
    edits: &mut Vec<lexical::Edit>,
    budget: &WorkBudget,
) -> Result<()> {
    let text = &statement.text;
    let fields = lexical::tokens(text)?;
    let args = fields[1..]
        .iter()
        .map(|span| std::str::from_utf8(&text[span.clone()]))
        .collect::<std::result::Result<Vec<_>, _>>()?;
    let intent = super::transient::TransientIntent::parse(&args)?;
    let bound = intent.bind_closed(budget)?;
    let resolved = bound.native_timing()?;
    let timing = if intent
        .modes
        .contains(crate::ltspice::transient::TransientModifier::Uic)
    {
        &fields[1..fields.len() - 1]
    } else {
        &fields[1..]
    };
    if timing.len() == 1 {
        let replacement = resolved
            .iter()
            .map(f64::to_string)
            .collect::<Vec<_>>()
            .join(" ");
        lexical::replace_span(statement, timing[0].clone(), replacement.as_bytes(), edits);
    } else {
        for (index, span) in timing.iter().enumerate() {
            if index + 1 == timing.len() && timing.len() < resolved.len() {
                let replacement = resolved[index..]
                    .iter()
                    .map(f64::to_string)
                    .collect::<Vec<_>>()
                    .join(" ");
                lexical::replace_span(statement, span.clone(), replacement.as_bytes(), edits);
            } else if std::str::from_utf8(&text[span.clone()])
                .ok()
                .and_then(|value| parse_spice_constant(value).ok())
                .map(f64::to_bits)
                != Some(resolved[index].to_bits())
            {
                lexical::replace_span(
                    statement,
                    span.clone(),
                    resolved[index].to_string().as_bytes(),
                    edits,
                );
            }
        }
    }
    Ok(())
}

fn scalar(text: &[u8], field: &Span) -> Result<String> {
    Ok(std::str::from_utf8(&text[field.clone()])?.to_owned())
}

fn positional(text: &[u8], fields: &[Span], index: usize) -> Result<Option<String>> {
    fields
        .get(index)
        .map(|field| scalar(text, field))
        .transpose()
}

#[derive(Clone, Copy)]
enum Shape {
    Exp,
    Pulse,
    Pwl,
    Sine,
}

impl Shape {
    fn identify(field: &[u8]) -> Option<(Self, usize)> {
        for (keyword, shape) in [
            (b"exp".as_slice(), Self::Exp),
            (b"pulse", Self::Pulse),
            (b"pwl", Self::Pwl),
            (b"sine", Self::Sine),
            (b"sin", Self::Sine),
        ] {
            if field
                .get(..keyword.len())
                .is_some_and(|prefix| prefix.eq_ignore_ascii_case(keyword))
                && field.get(keyword.len()).is_none_or(|byte| *byte == b'(')
            {
                return Some((shape, keyword.len()));
            }
        }
        None
    }

    fn positional(self, text: &[u8], fields: &[Span]) -> Result<LtspiceWaveform> {
        match self {
            Self::Exp => {
                ensure!((2..=6).contains(&fields.len()), "invalid LTspice EXP arity");
                Ok(LtspiceWaveform::Exp(LtspiceExp {
                    initial: scalar(text, &fields[0])?,
                    pulsed: scalar(text, &fields[1])?,
                    rise_delay: positional(text, fields, 2)?,
                    rise_tau: positional(text, fields, 3)?,
                    fall_delay: positional(text, fields, 4)?,
                    fall_tau: positional(text, fields, 5)?,
                }))
            }
            Self::Pulse => {
                ensure!(
                    (5..=8).contains(&fields.len()),
                    "invalid LTspice PULSE arity"
                );
                Ok(LtspiceWaveform::Pulse(LtspicePulse {
                    first: scalar(text, &fields[0])?,
                    second: scalar(text, &fields[1])?,
                    delay: scalar(text, &fields[2])?,
                    rise: scalar(text, &fields[3])?,
                    fall: scalar(text, &fields[4])?,
                    width: positional(text, fields, 5)?,
                    period: positional(text, fields, 6)?,
                    count: positional(text, fields, 7)?,
                }))
            }
            Self::Sine => {
                ensure!(
                    (2..=7).contains(&fields.len()),
                    "invalid LTspice SINE arity"
                );
                Ok(LtspiceWaveform::Sine(LtspiceSine {
                    offset: scalar(text, &fields[0])?,
                    amplitude: scalar(text, &fields[1])?,
                    frequency: positional(text, fields, 2)?,
                    delay: positional(text, fields, 3)?,
                    damping: positional(text, fields, 4)?,
                    phase: positional(text, fields, 5)?,
                    count: positional(text, fields, 6)?,
                }))
            }
            Self::Pwl => unreachable!("PWL uses scale and relative-coordinate grammar"),
        }
    }
}

#[derive(Clone, Copy)]
enum ScaleAxis {
    Time,
    Value,
}
impl ScaleAxis {
    const fn parse(field: &[u8]) -> Option<Self> {
        if field.eq_ignore_ascii_case(b"time_scale_factor") {
            Some(Self::Time)
        } else if field.eq_ignore_ascii_case(b"value_scale_factor") {
            Some(Self::Value)
        } else {
            None
        }
    }
}

fn assignment_value(text: &[u8], fields: &[Span], index: usize) -> Result<Span> {
    let equals = fields
        .get(index + 1)
        .context("missing PWL assignment separator")?;
    let value = fields
        .get(index + 2)
        .context("missing PWL assignment value")?;
    ensure!(
        &text[equals.clone()] == b"=",
        "expected PWL assignment separator"
    );
    Ok(value.clone())
}

struct ParsedWaveform {
    spec: LtspiceWaveform,
    span: Span,
    ignored: Vec<Span>,
    triggers: Vec<TriggerClause>,
}

struct TriggerClause {
    span: Span,
    expression: String,
}

fn source_option(word: &[u8]) -> bool {
    [
        b"ac".as_slice(),
        b"dc",
        b"rser",
        b"rpar",
        b"cpar",
        b"distof1",
        b"distof2",
        b"trigger",
        b"time_scale_factor",
        b"value_scale_factor",
    ]
    .iter()
    .any(|option| word.eq_ignore_ascii_case(option))
}

/// In `LTspice` 24.0.12 an independent current source stops interpreting
/// its options at TRIGGER, including invalid controls and later DC/AC
/// options. Voltage sources retain the ordinary expression grammar.
fn source_fields(text: &[u8]) -> Result<(Vec<Span>, usize)> {
    let mut fields = lexical::tokens(text)?;
    let mut end = text.len();
    if matches!(text.trim_ascii_start().first(), Some(b'I' | b'i'))
        && let Some(index) = (3..fields.len()).find(|&index| {
            let previous = &text[fields[index - 1].clone()];
            text[fields[index].clone()].eq_ignore_ascii_case(b"trigger")
                && previous != b"="
                && !previous.eq_ignore_ascii_case(b"for")
        })
    {
        end = fields[index].start;
        fields.truncate(index);
    }
    Ok((fields, end))
}

fn trigger_clauses(
    text: &[u8],
    fields: &[Span],
    after: usize,
    budget: &WorkBudget,
) -> Result<Vec<TriggerClause>> {
    let mut clauses = Vec::new();
    let mut remaining = &fields[fields.partition_point(|field| field.start < after)..];
    while let Some(index) = remaining
        .iter()
        .position(|field| text[field.clone()].eq_ignore_ascii_case(b"trigger"))
    {
        let (clause, consumed) = parse_trigger(text, &remaining[index..], false, budget)?;
        budget.charge(Resource::GeneratedNodes, 1)?;
        clauses.push(clause);
        remaining = &remaining[index + consumed..];
    }
    Ok(clauses)
}

fn parse_trigger(
    text: &[u8],
    fields: &[Span],
    before_waveform: bool,
    budget: &WorkBudget,
) -> Result<(TriggerClause, usize)> {
    let mut first = 1;
    if fields
        .get(first)
        .is_some_and(|field| text[field.clone()] == *b"=")
    {
        first += 1;
    }
    let operand = fields
        .get(first)
        .context("missing LTspice trigger expression")?;
    ensure!(
        !text[operand.clone()].eq_ignore_ascii_case(b"trigger"),
        "missing LTspice trigger expression before next clause"
    );
    let start = operand.start;
    // A named source option can follow an unquoted expression. Test the
    // expression prefix rather than splitting at a symbol of the same name.
    let mut last_error = None;
    for (next, end) in fields
        .iter()
        .enumerate()
        .skip(first + 1)
        .filter(|(_, field)| {
            let word = &text[(*field).clone()];
            source_option(word) || before_waveform && Shape::identify(word).is_some()
        })
        .map(|(index, field)| (index, field.start))
        .chain(std::iter::once((fields.len(), text.len())))
    {
        let raw = std::str::from_utf8(&text[start..end])?.trim_end();
        match lower_ltspice(raw, LtspicePhase::Runtime, budget) {
            Ok(_) => {
                return Ok((
                    TriggerClause {
                        span: fields[0].start..start + raw.len(),
                        expression: raw.to_owned(),
                    },
                    next,
                ));
            }
            Err(error) => {
                budget.check()?;
                // A top-level TRIGGER is always a new clause. It cannot
                // stand in for the missing operand of the preceding one.
                if fields
                    .get(next)
                    .is_some_and(|field| text[field.clone()].eq_ignore_ascii_case(b"trigger"))
                {
                    return Err(error).context("invalid LTspice trigger before next clause");
                }
                last_error = Some(error);
            }
        }
    }
    Err(last_error.context("missing LTspice trigger expression")?)
}

fn point(time: String, value: String) -> LtspicePoint {
    let relative = time.starts_with('+');
    LtspicePoint {
        time: if relative { time[1..].to_owned() } else { time },
        relative,
        value,
    }
}

/// File contents use a numeric token stream, not the circuit expression
/// grammar. `LTspice` accepts whitespace, commas and parentheses; a semicolon
/// or asterisk terminates the stream. Relative times are retained until occurrence binding.
fn file_points(source: &AdmittedSource, budget: &WorkBudget) -> Result<Vec<LtspicePoint>> {
    budget.charge(Resource::ScannedBytes, source.bytes.len())?;
    let text = std::str::from_utf8(&source.bytes)
        .with_context(|| format!("invalid PWL file encoding: {}", source.path.display()))?;
    let mut pending = None;
    let mut points = Vec::new();
    for (index, line) in text.lines().enumerate() {
        budget.charge(Resource::Statements, 1)?;
        let (data, stop) = line
            .split_once([';', '*'])
            .map_or((line, false), |(prefix, _)| (prefix, true));
        for token in data
            .split(|c: char| c.is_ascii_whitespace() || matches!(c, ',' | '(' | ')'))
            .filter(|token| !token.is_empty())
        {
            budget.charge(Resource::EvaluationSteps, token.len())?;
            parse_ltspice_numeric_field(token).with_context(|| {
                format!(
                    "{}:{}: invalid numeric PWL file field {token}",
                    source.path.display(),
                    index + 1
                )
            })?;
            // Keep the admitted source spelling until the common waveform
            // binder converts it. Formatting here would decode it twice
            // when FILE is projected into the inline source grammar.
            let value = token.to_owned();
            budget.charge(Resource::EmittedBytes, value.len().saturating_add(1))?;
            if let Some(time) = pending.take() {
                budget.charge(Resource::GeneratedNodes, 1)?;
                points.push(point(time, value));
            } else {
                pending = Some(value);
            }
        }
        if stop {
            break;
        }
    }
    ensure!(
        pending.is_none() && !points.is_empty(),
        "{}: PWL data requires complete time/value pairs",
        source.path.display()
    );
    Ok(points)
}

fn file_name(raw: &str) -> Result<&str> {
    let name = if raw.starts_with('"') {
        raw.strip_prefix('"')
            .and_then(|value| value.strip_suffix('"'))
            .context("unterminated quoted PWL filename")?
    } else {
        raw
    };
    ensure!(
        !name.is_empty() && !name.contains('"'),
        "invalid PWL filename"
    );
    Ok(name)
}

fn append_groups(
    text: &[u8],
    list: &Span,
    points: &mut Vec<LtspicePoint>,
    budget: &WorkBudget,
) -> Result<()> {
    let mut cursor = list.start;
    while cursor < list.end {
        let (fields, close) = arguments(text, cursor)?;
        ensure!(
            fields.len() >= 2 && fields.len() % 2 == 0 && close < list.end,
            "invalid PWL coordinate pairs"
        );
        budget.charge(Resource::GeneratedNodes, fields.len() / 2)?;
        for [time, value] in fields.as_chunks::<2>().0 {
            points.push(point(scalar(text, time)?, scalar(text, value)?));
        }
        cursor = close + 1;
    }
    Ok(())
}

struct PwlParser<'a, F> {
    text: &'a [u8],
    tokens: &'a [Span],
    index: usize,
    end: usize,
    budget: &'a WorkBudget,
    load_file: &'a mut F,
}

impl<F: FnMut(&str, Span) -> Result<Vec<LtspicePoint>>> PwlParser<'_, F> {
    fn keyword(&self, keyword: &[u8]) -> bool {
        self.tokens
            .get(self.index)
            .is_some_and(|field| self.text[field.clone()].eq_ignore_ascii_case(keyword))
    }

    fn take(&mut self) -> Result<Span> {
        let field = self
            .tokens
            .get(self.index)
            .context("incomplete LTspice PWL section")?
            .clone();
        self.index += 1;
        self.end = field.end;
        Ok(field)
    }

    fn sequence(&mut self, depth: usize) -> Result<Vec<LtspicePwlSection>> {
        self.budget.check_depth(depth)?;
        let mut sections = Vec::new();
        while let Some(field) = self.tokens.get(self.index) {
            self.budget.check()?;
            let word = &self.text[field.clone()];
            let section = if word.starts_with(b"(") {
                let field = self.take()?;
                let mut points = Vec::new();
                append_groups(self.text, &field, &mut points, self.budget)?;
                LtspicePwlSection::Points(points)
            } else if self.keyword(b"file") {
                let path = assignment_value(self.text, self.tokens, self.index)?;
                let raw = std::str::from_utf8(&self.text[path.clone()])?;
                let points = (self.load_file)(file_name(raw)?, field.start..path.end)?;
                self.end = path.end;
                self.index += 3;
                LtspicePwlSection::Points(points)
            } else if self.keyword(b"repeat") {
                self.take()?;
                let count = if self.keyword(b"forever") {
                    self.take()?;
                    LtspiceRepeatCount::Forever
                } else {
                    ensure!(
                        self.keyword(b"for"),
                        "LTspice REPEAT requires FOR or FOREVER"
                    );
                    self.take()?;
                    let field = self.take()?;
                    LtspiceRepeatCount::Finite(scalar(self.text, &field)?)
                };
                let sections = self.sequence(depth + 1)?;
                ensure!(
                    self.keyword(b"endrepeat"),
                    "unterminated LTspice PWL REPEAT"
                );
                self.take()?;
                LtspicePwlSection::Repeat { count, sections }
            } else {
                break;
            };
            self.budget.charge(Resource::GeneratedNodes, 1)?;
            sections.push(section);
        }
        ensure!(
            !sections.is_empty(),
            "LTspice PWL requires nonempty coordinates or repeated sections"
        );
        Ok(sections)
    }
}

fn parse_pwl(
    text: &[u8],
    start: usize,
    name_end: usize,
    load_file: &mut impl FnMut(&str, Span) -> Result<Vec<LtspicePoint>>,
    budget: &WorkBudget,
) -> Result<ParsedWaveform> {
    let tokens = lexical::tokens(&text[name_end..])?
        .into_iter()
        .map(|span| name_end + span.start..name_end + span.end)
        .collect::<Vec<_>>();
    let mut time_scale = "1".to_owned();
    let mut value_scale = "1".to_owned();
    let mut index = 0;
    while let Some(field) = tokens.get(index) {
        let Some(axis) = ScaleAxis::parse(&text[field.clone()]) else {
            break;
        };
        let value = scalar(text, &assignment_value(text, &tokens, index)?)?;
        match axis {
            ScaleAxis::Time => time_scale = value,
            ScaleAxis::Value => value_scale = value,
        }
        index += 3;
    }
    let mut parser = PwlParser {
        text,
        tokens: &tokens,
        index,
        end: name_end,
        budget,
        load_file,
    };
    let sections = parser.sequence(0)?;
    index = parser.index;
    let end = parser.end;
    let triggers = trigger_clauses(text, &tokens, end, budget)?;
    let mut ignored = Vec::new();
    // The vendor consumes trailing scale assignments without applying them.
    while let Some(field) = tokens.get(index) {
        if triggers
            .iter()
            .any(|trigger| trigger.span.contains(&field.start))
        {
            index += 1;
            continue;
        }
        let word = &text[field.clone()];
        if ScaleAxis::parse(word).is_some() {
            let value = assignment_value(text, &tokens, index)?;
            ignored.push(field.start..value.end);
            index += 3;
            continue;
        }
        ensure!(
            !word.starts_with(b"(")
                && ![
                    b"repeat".as_slice(),
                    b"endrepeat",
                    b"trigger",
                    b"file",
                    b"r",
                    b"td"
                ]
                .iter()
                .any(|name| word.eq_ignore_ascii_case(name)),
            "LTspice structured PWL requires typed waveform lowering"
        );
        index += 1;
    }
    Ok(ParsedWaveform {
        spec: LtspiceWaveform::Pwl(LtspicePwl {
            sections,
            time_scale,
            value_scale,
        }),
        span: start..end,
        ignored,
        triggers,
    })
}

enum ParsedSource {
    Waveform(Box<ParsedWaveform>),
    Constant(Vec<TriggerClause>),
}

fn parse_source(
    text: &[u8],
    fields: &[Span],
    load_file: &mut impl FnMut(&str, Span) -> Result<Vec<LtspicePoint>>,
    budget: &WorkBudget,
) -> Result<ParsedSource> {
    // A voltage TRIGGER is an ordinary source option and may precede the
    // waveform. Consume it before recognizing shape keywords so EXP/SIN
    // calls inside an unquoted control are not mistaken for independent sources.
    let mut remaining = fields.get(3..).unwrap_or_default();
    let mut prefix = Vec::new();
    while let Some(field) = remaining.first() {
        let word = &text[field.clone()];
        if word.eq_ignore_ascii_case(b"trigger") {
            let (clause, consumed) = parse_trigger(text, remaining, true, budget)?;
            budget.charge(Resource::GeneratedNodes, 1)?;
            prefix.push(clause);
            remaining = &remaining[consumed..];
            continue;
        }
        let Some((shape, length)) = Shape::identify(word) else {
            remaining = &remaining[1..];
            continue;
        };
        let start = field.start;
        let name_end = start + length;
        let mut parsed = if matches!(shape, Shape::Pwl) {
            parse_pwl(text, start, name_end, load_file, budget)?
        } else {
            let (arguments, close) = arguments(text, name_end)?;
            let triggers = trigger_clauses(text, remaining, close + 1, budget)?;
            ParsedWaveform {
                spec: shape.positional(text, &arguments)?,
                span: start..close + 1,
                ignored: Vec::new(),
                triggers,
            }
        };
        prefix.append(&mut parsed.triggers);
        parsed.triggers = prefix;
        return Ok(ParsedSource::Waveform(Box::new(parsed)));
    }
    Ok(ParsedSource::Constant(prefix))
}

// Admit the same FILE grammar as the waveform parser, replacing only the
// file clauses with equivalent numeric point groups. Occurrence expressions,
// repeat counts, scale factors, DC and trigger syntax remain source-level.
pub(super) fn inline_files(
    text: &str,
    load: &mut impl FnMut(&str) -> Result<AdmittedSource>,
    budget: &WorkBudget,
) -> Result<Option<String>> {
    use std::fmt::Write as _;
    let text = text.as_bytes();
    if !matches!(
        text.trim_ascii_start().first(),
        Some(b'V' | b'v' | b'I' | b'i')
    ) {
        return Ok(None);
    }
    let (fields, end) = source_fields(text)?;
    let prefix = &text[..end];
    if !fields
        .iter()
        .any(|field| text[field.clone()].eq_ignore_ascii_case(b"file"))
    {
        return Ok(None);
    }
    budget.charge(Resource::ScannedBytes, text.len())?;
    let mut edits = Vec::new();
    parse_source(
        prefix,
        &fields,
        &mut |path, span| {
            let points = file_points(&load(path)?, budget)?;
            let mut replacement = String::new();
            replacement.push('(');
            for (index, point) in points.iter().enumerate() {
                if index != 0 {
                    replacement.push(' ');
                }
                if point.relative {
                    replacement.push('+');
                }
                write!(replacement, "{} {}", point.time, point.value)?;
            }
            replacement.push(')');
            budget.charge(Resource::EmittedBytes, replacement.len())?;
            edits.push((span, replacement.into_bytes()));
            Ok(points)
        },
        budget,
    )?;
    lexical::apply_budgeted_edits(text, edits, budget)?
        .map(String::from_utf8)
        .transpose()
        .map_err(Into::into)
}

/// Preserve explicit leading or named DC independent of transient forcing.
/// The native source parser gives the leading scalar precedence over DC=.
fn dc_field(text: &[u8], fields: &[Span], wave: &ParsedWaveform) -> Result<Option<Span>> {
    if let Some(field) = fields.get(3)
        && field.end <= wave.span.start
        && !wave
            .triggers
            .iter()
            .any(|trigger| trigger.span.contains(&field.start))
        && ![b"dc".as_slice(), b"ac", b"distof1", b"distof2"]
            .iter()
            .any(|name| text[field.clone()].eq_ignore_ascii_case(name))
        && fields.get(4).is_none_or(|next| &text[next.clone()] != b"=")
    {
        return Ok(Some(field.clone()));
    }
    let mut dc = None;
    for (index, field) in fields.iter().enumerate().skip(3) {
        if wave.span.contains(&field.start)
            || wave.ignored.iter().any(|span| span.contains(&field.start))
            || wave
                .triggers
                .iter()
                .any(|trigger| trigger.span.contains(&field.start))
        {
            continue;
        }
        if text[field.clone()].eq_ignore_ascii_case(b"dc") {
            let mut value = index + 1;
            if fields
                .get(value)
                .is_some_and(|next| &text[next.clone()] == b"=")
            {
                value += 1;
            }
            dc = Some(
                fields
                    .get(value)
                    .context("missing explicit source DC value")?
                    .clone(),
            );
        }
    }
    Ok(dc)
}

// The independent-source grammar identifies terminal names and waveform
// spans before any scalar decoding. Numeric options outside the waveform
// use the same direct decoder as ordinary source values.
fn source_scalar_edits(
    text: &[u8],
    fields: &[Span],
    excluded: impl Fn(&Span) -> bool,
    target: super::NumericTarget,
    budget: &WorkBudget,
    edits: &mut Vec<lexical::Edit>,
    macros: &mut MacroBinding,
) -> Result<()> {
    for (index, field) in fields.iter().enumerate().skip(3) {
        if excluded(field)
            || fields
                .get(index + 1)
                .is_some_and(|next| &text[next.clone()] == b"=")
        {
            continue;
        }
        let raw = std::str::from_utf8(&text[field.clone()])?;
        let projected = if raw.starts_with(['{', '\'']) {
            macros.expression(raw)?
        } else {
            None
        };
        let projected_raw = projected.as_deref().unwrap_or(raw);
        match super::numeric::physical_field(projected_raw, target, budget)? {
            Some(std::borrow::Cow::Owned(replacement)) => {
                budget.charge(Resource::EmittedBytes, replacement.len())?;
                edits.push((field.clone(), replacement.into_bytes()));
            }
            Some(std::borrow::Cow::Borrowed(_)) => {
                if let Some(replacement) = projected {
                    edits.push((field.clone(), replacement.into_bytes()));
                }
            }
            None => {
                let unsigned = raw.trim_start_matches(['+', '-']);
                ensure!(
                    !(unsigned.as_bytes().first().is_some_and(u8::is_ascii_digit)
                        || unsigned.starts_with('.')
                            && unsigned.as_bytes().get(1).is_some_and(u8::is_ascii_digit)),
                    "invalid complete LTspice numeric source field {raw}"
                );
            }
        }
    }
    Ok(())
}

struct Bind<'a> {
    macros: &'a mut MacroBinding,
    used: &'a mut IdentifierAllocator,
    budget: &'a WorkBudget,
    aliases: BTreeMap<String, String>,
    declarations: Vec<u8>,
    static_functions: Vec<Vec<u8>>,
}

impl Bind<'_> {
    fn scalar(&mut self, raw: &str) -> Result<String> {
        self.budget.charge(Resource::GeneratedNodes, 1)?;
        self.budget
            .charge(Resource::EvaluationSteps, raw.len().max(1))?;
        self.budget.charge(Resource::EmittedBytes, raw.len())?;
        let error = match parse_ltspice_numeric_field(raw) {
            Ok(value) => return Ok(value.to_string()),
            Err(error) => error,
        };
        // A waveform scalar is a direct physical literal or a substitution,
        // never an unbraced arithmetic expression. Do not recover a malformed
        // physical field by parsing it in the behavioral expression grammar.
        let raw = raw.strip_prefix('+').unwrap_or(raw);
        if !(raw.starts_with('{') && raw.ends_with('}')) {
            return Err(error).with_context(|| format!("invalid LTspice waveform scalar {raw}"));
        }
        let projected = self.macros.expression(raw)?;
        let raw = projected.as_deref().unwrap_or(raw);
        if let Some(value) = super::constants::try_evaluate(raw, true, self.budget)? {
            return Ok(value.to_string());
        }
        // Put the expression into its actual declaration scope. All later
        // dialect-specific operator/macro lowering applies to this .param,
        // and the mandatory metadata refers only to the native bound name.
        let expression = lower_ltspice(raw, LtspicePhase::BoundScalar, self.budget)?
            .replace('{', "(")
            .replace('}', ")");
        if let Some(alias) = self.aliases.get(&expression) {
            return Ok(alias.clone());
        }
        let name = self.used.fresh(b"ltprep_waveform")?;
        let name = String::from_utf8(name)?;
        let line = format!(".param {name}={{{expression}}}\n");
        self.budget.charge(Resource::EmittedBytes, line.len())?;
        self.declarations.extend_from_slice(line.as_bytes());
        self.aliases.insert(expression, name.clone());
        Ok(name)
    }

    fn trigger(&mut self, expression: &str) -> Result<TriggerExpression> {
        let _depth = self.budget.enter()?;
        let text = expression.as_bytes();
        let mut groups = Vec::new();
        let mut end = 0;
        for span in lexical::parameter_groups(text, 0..text.len(), self.budget)? {
            if span.start < end {
                continue;
            }
            end = span.end;
            let name = String::from_utf8(self.used.fresh(b"ltprep_trigger_group")?)?;
            let inner = std::str::from_utf8(&text[span.start + 1..span.end - 1])?;
            groups.push((span, name, inner));
        }
        let placeholders = groups.iter().map(|(_, name, _)| name.clone()).collect();
        let edits = groups
            .iter()
            .map(|(span, name, _)| (span.clone(), name.as_bytes().to_vec()))
            .collect();
        let rewritten = lexical::apply_budgeted_edits(text, edits, self.budget)?;
        let runtime = lower_ltspice_trigger(
            std::str::from_utf8(rewritten.as_deref().unwrap_or(text))?,
            &placeholders,
            self.budget,
        )?;
        let mut parts = Vec::new();
        let mut tail = runtime.as_str();
        // The shared operator renderer preserves source operand order and
        // parentheses delimit the unique placeholders without prefix collisions.
        for (_, name, inner) in groups {
            self.budget.charge(Resource::ScannedBytes, tail.len())?;
            let marker = format!("({name})");
            let (before, after) = tail
                .split_once(&marker)
                .context("trigger substitution group occurs outside a scalar operand")?;
            parts.push(TriggerPart::Runtime(before.to_owned()));
            parts.push(self.trigger_group(inner)?);
            tail = after;
        }
        parts.push(TriggerPart::Runtime(tail.to_owned()));
        self.budget.charge(Resource::GeneratedNodes, parts.len())?;
        Ok(TriggerExpression { parts })
    }

    fn trigger_group(&mut self, inner: &str) -> Result<TriggerPart> {
        let projected = self.macros.expression(inner)?;
        let static_source = projected.as_deref().unwrap_or(inner);
        let static_valid =
            lower_ltspice(static_source, LtspicePhase::StaticMacro, self.budget).is_ok();
        self.budget.check()?;
        let declaration_len = self.declarations.len();
        let function_len = self.static_functions.len();
        let fallback = match self.trigger(inner) {
            Ok(program) => Some(Box::new(program)),
            Err(error) => {
                self.budget.check()?;
                self.declarations.truncate(declaration_len);
                self.static_functions.truncate(function_len);
                if !static_valid {
                    return Err(error);
                }
                None
            }
        };
        let static_expression = if static_valid {
            let name = String::from_utf8(self.used.fresh(b"ltprep_trigger_static")?)?;
            let line = format!(".func {name}() {{{static_source}}}\n");
            self.budget.charge(Resource::EmittedBytes, line.len())?;
            self.declarations.extend_from_slice(line.as_bytes());
            self.static_functions
                .push(name.as_bytes().to_ascii_uppercase());
            Some(format!("{name}()"))
        } else {
            None
        };
        Ok(TriggerPart::Substitute {
            static_expression,
            fallback,
        })
    }

    fn controls(
        &mut self,
        triggers: Vec<TriggerClause>,
        text: &[u8],
        replacements: &mut Vec<lexical::Edit>,
    ) -> Result<Option<TriggerControl>> {
        let mut expressions = Vec::with_capacity(triggers.len());
        for trigger in triggers {
            expressions.push(self.trigger(&trigger.expression)?);
            let start = text[..trigger.span.start].trim_ascii_end().len();
            replacements.push((start..trigger.span.end, Vec::new()));
        }
        let mut expressions = expressions.into_iter();
        Ok(expressions
            .next()
            .map(|first| TriggerControl::new(first, expressions.collect())))
    }
}

struct SourcePass<'a, 'r> {
    body: &'a [u8],
    macros: &'a mut MacroBinding,
    artifact: &'a str,
    used: IdentifierAllocator,
    budget: &'a WorkBudget,
    resources: Option<&'a mut DataResources<'r>>,
    target: super::NumericTarget,
    edits: Vec<lexical::Edit>,
    inserted: BTreeMap<usize, usize>,
    independent_sources: Vec<PreparedSource>,
    waveform_rows: Vec<usize>,
    lowered_parameters: BTreeSet<Vec<u8>>,
    static_functions: BTreeSet<Vec<u8>>,
    scope: Vec<String>,
}

impl SourcePass<'_, '_> {
    fn source(&mut self, statement: &lexical::Statement, linked_line: usize) -> Result<()> {
        let (fields, end) = source_fields(&statement.text)?;
        let text = &statement.text[..end];
        let replacements = (end < statement.text.len())
            .then(|| {
                (
                    text.trim_ascii_end().len()..statement.text.len(),
                    Vec::new(),
                )
            })
            .into_iter()
            .collect::<Vec<_>>();
        let budget = self.budget;
        let parsed = parse_source(
            text,
            &fields,
            &mut |path, _| {
                let resources = self
                    .resources
                    .as_deref_mut()
                    .context("LTspice PWL FILE requires linked resource admission")?;
                let source = resources.load_ltspice(path, linked_line)?;
                file_points(&source, budget)
            },
            budget,
        )?;
        match parsed {
            ParsedSource::Waveform(parsed) => {
                self.lower_waveform(statement, text, &fields, *parsed, replacements)
            }
            ParsedSource::Constant(triggers) => {
                self.lower_constant(statement, text, &fields, triggers, replacements)
            }
        }
    }

    fn lower_constant(
        &mut self,
        statement: &lexical::Statement,
        text: &[u8],
        fields: &[Span],
        triggers: Vec<TriggerClause>,
        mut replacements: Vec<lexical::Edit>,
    ) -> Result<()> {
        source_scalar_edits(
            text,
            fields,
            |field| {
                triggers
                    .iter()
                    .any(|trigger| trigger.span.contains(&field.start))
            },
            self.target,
            self.budget,
            &mut replacements,
            self.macros,
        )?;
        if !triggers.is_empty() {
            let mut bind = Bind {
                macros: self.macros,
                used: &mut self.used,
                budget: self.budget,
                aliases: BTreeMap::new(),
                declarations: Vec::new(),
                static_functions: Vec::new(),
            };
            let control = bind
                .controls(triggers, text, &mut replacements)?
                .context("missing voltage trigger clauses")?;
            let name = scalar(text, &fields[0])?;
            let declaration = PreparedSource {
                artifact: self.artifact.to_owned(),
                scope: self.scope.clone(),
                source: name,
                kind: PreparedSourceKind::ValidateVoltageControls(control),
            };
            self.budget.charge(Resource::GeneratedNodes, 1)?;
            crate::waveform::charge_scope(&self.scope, declaration.source.len(), self.budget)?;
            self.static_functions.extend(bind.static_functions);
            let declarations = bind.declarations;
            self.record_source(statement, declaration, declarations);
        }
        lexical::replace_spans(statement, self.body, &replacements, &mut self.edits);
        Ok(())
    }

    fn record_source(
        &mut self,
        statement: &lexical::Statement,
        declaration: PreparedSource,
        declarations: Vec<u8>,
    ) {
        let count = declarations.split_inclusive(|byte| *byte == b'\n').count();
        self.inserted.insert(statement.line, count);
        self.edits
            .push((statement.start..statement.start, declarations));
        self.independent_sources.push(declaration);
        self.waveform_rows.push(statement.line);
    }

    fn lower_waveform(
        &mut self,
        statement: &lexical::Statement,
        text: &[u8],
        fields: &[Span],
        mut parsed: ParsedWaveform,
        mut replacements: Vec<lexical::Edit>,
    ) -> Result<()> {
        let budget = self.budget;
        let dc = dc_field(text, fields, &parsed)?;
        let mut bind = Bind {
            macros: self.macros,
            used: &mut self.used,
            budget: self.budget,
            aliases: BTreeMap::new(),
            declarations: Vec::new(),
            static_functions: Vec::new(),
        };
        parsed.spec.map_scalars(|raw| bind.scalar(raw))?;
        let reference = if bind.aliases.is_empty() && parsed.triggers.is_empty() {
            parsed.spec.native_reference(parse_spice_constant)?
        } else {
            None
        };
        replacements.extend(parsed.ignored.iter().map(|span| {
            let start = text[..span.start].trim_ascii_end().len();
            (start..span.end, Vec::new())
        }));
        source_scalar_edits(
            text,
            fields,
            |field| {
                parsed.span.contains(&field.start)
                    || parsed
                        .ignored
                        .iter()
                        .any(|span| span.contains(&field.start))
                    || parsed
                        .triggers
                        .iter()
                        .any(|trigger| trigger.span.contains(&field.start))
                    || reference.is_none() && dc.as_ref() == Some(field)
            },
            self.target,
            budget,
            &mut replacements,
            bind.macros,
        )?;
        if let Some(reference) = reference {
            replacements.push((parsed.span, reference.into_bytes()));
        } else {
            let dc_override = dc
                .as_ref()
                .map(|field| bind.scalar(std::str::from_utf8(&text[field.clone()])?))
                .transpose()?;
            if let Some((field, value)) = dc.zip(dc_override.as_ref()) {
                let replacement = if parse_spice_constant(value).is_ok() {
                    value.clone()
                } else {
                    format!("{{{value}}}")
                };
                replacements.push((field, replacement.into_bytes()));
            }
            let name = scalar(text, &fields[0])?;
            self.budget.charge(Resource::GeneratedNodes, 1)?;
            crate::waveform::charge_scope(&self.scope, name.len(), self.budget)?;
            let spec = match bind.controls(parsed.triggers, text, &mut replacements)? {
                Some(control) => WaveformSpec::LtspiceTriggered {
                    waveform: parsed.spec,
                    control,
                },
                None => WaveformSpec::Ltspice(parsed.spec),
            };
            let declaration = PreparedSource {
                artifact: self.artifact.to_owned(),
                scope: self.scope.clone(),
                source: name.clone(),
                kind: PreparedSourceKind::Waveform(Box::new(PreparedWaveform {
                    spec,
                    idle_in_pop: "0".to_owned(),
                    dc_override,
                })),
            };
            let initial = if bind.aliases.is_empty() {
                declaration.resolve_waveform(parse_spice_constant)?.dc
            } else {
                0.
            };
            let replacement = if declaration.waveform()?.dc_override.is_some() {
                Vec::new()
            } else {
                format!("DC {initial}").into_bytes()
            };
            replacements.push((parsed.span, replacement));
            bind.declarations.extend_from_slice(
                format!("* mandatory prepared waveform binding for {name}\n").as_bytes(),
            );
            self.lowered_parameters.extend(
                bind.aliases
                    .values()
                    .map(|name| name.as_bytes().to_ascii_uppercase()),
            );
            self.static_functions.extend(bind.static_functions);
            let declarations = bind.declarations;
            self.record_source(statement, declaration, declarations);
        }
        lexical::replace_spans(statement, self.body, &replacements, &mut self.edits);
        Ok(())
    }
}

pub(super) struct SourceRewrite {
    pub bytes: Vec<u8>,
    pub origins: Vec<usize>,
    pub independent_sources: Vec<PreparedSource>,
    pub waveform_origins: Vec<usize>,
    pub lowered_parameters: BTreeSet<Vec<u8>>,
    pub static_functions: BTreeSet<Vec<u8>>,
}

pub(super) fn rewrite(
    body: &[u8],
    artifact: &str,
    origins: &[usize],
    dialects: crate::SourceDialects<'_>,
    resources: Option<&mut DataResources<'_>>,
    target: super::NumericTarget,
    macros: &mut MacroBinding,
) -> Result<Option<SourceRewrite>> {
    let budget = &macros.budget().clone();
    budget.charge(Resource::ScannedBytes, body.len())?;
    let mut pass = SourcePass {
        body,
        macros,
        artifact,
        used: IdentifierAllocator::new(body, budget)?,
        budget,
        resources,
        target,
        edits: Vec::new(),
        inserted: BTreeMap::new(),
        independent_sources: Vec::new(),
        waveform_rows: Vec::new(),
        lowered_parameters: BTreeSet::new(),
        static_functions: BTreeSet::new(),
        scope: Vec::new(),
    };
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
            continue;
        }
        if first.eq_ignore_ascii_case(b".endc") {
            control = false;
            continue;
        }
        if control {
            continue;
        }
        if first.eq_ignore_ascii_case(b".subckt") {
            let name = statement
                .text
                .split(u8::is_ascii_whitespace)
                .nth(1)
                .context("missing subcircuit name")?;
            budget.check_depth(pass.scope.len().saturating_add(1))?;
            budget.charge(Resource::EmittedBytes, name.len())?;
            pass.scope.push(std::str::from_utf8(name)?.to_owned());
        } else if first.eq_ignore_ascii_case(b".ends") {
            ensure!(pass.scope.pop().is_some(), "unmatched .ends");
        } else if dialects.at_mapped(origins, statement.line)?
            == crate::linked_source::SourceDialect::Ltspice
        {
            if first.eq_ignore_ascii_case(b".tran") {
                rewrite_tran(&statement, &mut pass.edits, budget)
                    .with_context(|| dialects.describe_mapped(origins, statement.line))?;
            } else if matches!(first.first(), Some(b'V' | b'v' | b'I' | b'i')) {
                let linked_line = *origins
                    .get(statement.line - 1)
                    .context("missing waveform source origin")?;
                pass.source(&statement, linked_line).with_context(|| {
                    format!(
                        "{}: LTspice source waveform",
                        dialects.describe_mapped(origins, statement.line)
                    )
                })?;
            }
        }
    }
    pass.finish(origins)
}

impl SourcePass<'_, '_> {
    fn finish(self, origins: &[usize]) -> Result<Option<SourceRewrite>> {
        ensure!(
            self.scope.is_empty(),
            "unterminated LTspice subcircuit scope"
        );
        let Some(bytes) = lexical::apply_budgeted_edits(self.body, self.edits, self.budget)? else {
            return Ok(None);
        };
        let mut mapped = Vec::new();
        for (index, origin) in origins.iter().copied().enumerate() {
            if let Some(count) = self.inserted.get(&(index + 1)) {
                mapped.extend(std::iter::repeat_n(origin, *count));
            }
            mapped.push(origin);
        }
        ensure!(
            mapped.len() == bytes.split_inclusive(|byte| *byte == b'\n').count(),
            "waveform source mapping is inconsistent"
        );
        Ok(Some(SourceRewrite {
            bytes,
            origins: mapped,
            independent_sources: self.independent_sources,
            lowered_parameters: self.lowered_parameters,
            static_functions: self.static_functions,
            waveform_origins: self
                .waveform_rows
                .into_iter()
                .map(|line| {
                    origins
                        .get(line - 1)
                        .copied()
                        .context("missing waveform declaration origin")
                })
                .collect::<Result<Vec<_>>>()?,
        }))
    }
}
