//! Source-specific `LTspice` normalization, before native execution.
//!
//! Preserve physical source mapping; generated helper definitions inherit the
//! line of their first use. Native decks do not receive these dialect rewrites.

pub mod bsim3;
mod constants;
mod functions;
mod numeric;
pub(crate) use numeric::{parse_field_literal, percent_value as numeric_percent_value};
pub use numeric::{parse_numeric_literal, parse_parameter_literal, substitute_parameter};
mod operators;
pub mod output_options;
mod sources;
mod table;
pub mod transient;

use crate::{
    IdentifierAllocator, MappedNormalization, NormalizationPass, SourceDialects, expression_start,
    lexical::{self, Edit},
    linked_source::{DataResources, SourceDialect},
};
use anyhow::{Context, Result, ensure};
use model_preprocess_command::{Resource, WorkBudget};
use std::collections::{BTreeMap, BTreeSet};

/// Numeric execution contract selected by the artifact consumer.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum NumericTarget {
    /// Native ngspice can read lowered direct literals, but does not implement
    /// the occurrence-bound `LTspice` substitution intrinsic.
    #[default]
    Portable,
    /// The consumer implements the shared scalar substitution operation and
    /// preserves prepared binary64 constants through expression elaboration,
    /// including occurrence-dependent selection of static or runtime brace
    /// alternatives after macro expansion.
    Prepared,
}

/// Capture file-backed waveform data before specialization or replay.
///
/// Returns equivalent inline source and records
/// each admitted data reference in the original lexical graph.
///
/// # Errors
/// Invalid waveform syntax, unavailable data, or exhausted request budget.
pub fn admit_waveform_data(
    text: &str,
    root: &std::path::Path,
    reference: &crate::linked_source::SourceOrigin,
    session: &mut model_preprocess_command::SourceSession,
    visits: &mut Vec<crate::linked_source::DataSourceVisit>,
) -> Result<Option<String>> {
    let budget = session.budget().clone();
    sources::inline_files(
        text,
        &mut |requested| {
            let (source, visit) =
                crate::linked_source::admit_ltspice_data(root, reference, requested, session)?;
            visits.push(visit);
            Ok(source)
        },
        &budget,
    )
}

const HELPERS: &[(&[u8], &str)] = &[
    (b"if", "(c,a,b) {ternary_fcn(c>0.5,a,b)}"),
    (b"limit", "(x,a,b) {min(max(x,min(a,b)),max(a,b))}"),
    (
        b"pwr",
        "(x,y) {ternary_fcn(x==0,ternary_fcn(y==0,1,0),pow(abs(x),y))}",
    ),
    (
        b"pwrs",
        "(x,y) {ternary_fcn(x==0,ternary_fcn(y==0,1,0),ternary_fcn(x<0,-1,1)*pow(abs(x),y))}",
    ),
    (b"inv", "(x) {ternary_fcn(x>0.5,0,1)}"),
    (b"square", "(x) {x*x}"),
    (b"sqrt", "(x) {sqrt(max(x,0))}"),
    (
        b"round",
        "(x) {ternary_fcn(x<0,-floor(-x+0.5),floor(x+0.5))}",
    ),
    (b"int", "(x) {ternary_fcn(x<0,ceil(x),floor(x))}"),
    (b"u", "(x) {ternary_fcn(x>0,1,0)}"),
    (
        b"mod",
        "(x,y) {x-y*ternary_fcn(x/y>=0,floor(x/y),ceil(x/y))}",
    ),
    (b"buf", "(x) {ternary_fcn(x>0.5,1,0)}"),
    (b"xor", "(x,y) {ternary_fcn((x>0.5)!=(y>0.5),1,0)}"),
    (
        b"pow",
        "(x,y) {ternary_fcn(x==0,ternary_fcn(y==0,1,0),ternary_fcn(x<0,ternary_fcn(y==floor(y),pow(-1,y)*pow(abs(x),y),0),pow(x,y)))}",
    ),
    (
        b"uplim",
        "(x,y,z) {ternary_fcn(z==0,min(x,y),ternary_fcn(x<=y-z,x,y-z*exp((y-z-x)/z)))}",
    ),
    (
        b"dnlim",
        "(x,y,z) {ternary_fcn(z==0,max(x,y),ternary_fcn(x>=y+z,x,y+z*exp((x-y-z)/z)))}",
    ),
];

/// Evaluate a closed scalar using the source dialect's expression semantics.
/// Free parameters must instead be resolved at the actual occurrence.
pub(crate) fn closed_scalar(raw: &[u8], budget: &WorkBudget) -> Result<Option<f64>> {
    let text = std::str::from_utf8(raw)?.trim();
    if let Ok(value) = crate::model_card::parse_spice_constant(text) {
        return Ok(Some(value));
    }
    constants::try_evaluate_native(text, budget)
}

fn resistor_flags(statement: &lexical::Statement, edits: &mut Vec<Edit>) -> Result<()> {
    let text = &statement.text;
    let fields = lexical::tokens(text)?;
    let mut flag = None;
    let mut noisy = false;
    for (index, span) in fields.iter().enumerate().skip(4) {
        if text[fields[index - 1].clone()] == *b"=" {
            continue;
        }
        let field = &text[span.clone()];
        if field.eq_ignore_ascii_case(b"noisy") {
            noisy = true;
        }
        if field.eq_ignore_ascii_case(b"noiseless") {
            ensure!(
                fields
                    .get(index + 1)
                    .is_none_or(|next| text[next.clone()] != *b"="),
                "line {}: LTspice noiseless is a flag, not an assignment",
                statement.line
            );
            ensure!(
                flag.replace(span.clone()).is_none(),
                "line {}: duplicate LTspice noiseless flag",
                statement.line
            );
        }
    }
    if let Some(span) = flag {
        ensure!(
            !noisy,
            "line {}: conflicting noisy and noiseless resistor settings",
            statement.line
        );
        lexical::replace_span(statement, span, b"noisy=0", edits);
    }
    Ok(())
}

fn reject_shadowed_helpers(statement: &lexical::Statement) -> Result<()> {
    let fields = lexical::tokens(&statement.text)?;
    let Some(name) = fields.get(1) else {
        return Ok(());
    };
    let name = &statement.text[name.clone()];
    let name = name.split(|byte| *byte == b'(').next().unwrap_or_default();
    ensure!(
        !HELPERS
            .iter()
            .any(|(helper, _)| name.eq_ignore_ascii_case(helper))
            && ![
                b"abs".as_slice(),
                b"table",
                b"floor",
                b"ceil",
                b"exp",
                b"min",
                b"max",
                b"sgn",
                b"ternary_fcn"
            ]
            .iter()
            .any(|native| name.eq_ignore_ascii_case(native)),
        "line {}: LTspice function definition shadows a dialect intrinsic",
        statement.line
    );
    Ok(())
}

/// Physical dispatch owned by the `LTspice` frontend.
///
/// The diode kind deliberately defers constitutive-family selection until
/// the consumer resolves all ordered, possibly symbolic setters.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum ModelKind {
    Diode,
    VoltageSwitch,
    Resistor,
    Capacitor,
    Inductor,
}

impl ModelKind {
    /// Select a source family with an existing qualified physical path.
    #[must_use = "the source family determines the physical dispatch"]
    pub fn classify(family: &str) -> Option<Self> {
        match family.to_ascii_uppercase().as_str() {
            "D" => Some(Self::Diode),
            "SW" => Some(Self::VoltageSwitch),
            "R" | "RES" => Some(Self::Resistor),
            "C" | "CAP" => Some(Self::Capacitor),
            "L" | "IND" => Some(Self::Inductor),
            _ => None,
        }
    }

    const fn replacement(self) -> Option<(&'static [u8], NormalizationPass)> {
        match self {
            Self::VoltageSwitch => Some((b"ltspice_switch", NormalizationPass::LtspiceSwitch)),
            Self::Diode => Some((b"ltspice_diode", NormalizationPass::LtspiceDiode)),
            _ => None,
        }
    }
}

/// Preserve source model identity without changing ordered setters, names
/// or lexical scope. The consumer resolves diode LEVEL and selects its
/// constitutive family per occurrence, not per source spelling.
fn select_model(
    statement: &lexical::Statement,
    edits: &mut Vec<Edit>,
) -> Result<Option<NormalizationPass>> {
    let mut selected = None;
    for model in crate::model_card::parse_model_cards(&statement.text)? {
        let family = model.family.to_ascii_lowercase();
        let selection = ModelKind::classify(&family).and_then(ModelKind::replacement);
        if let Some((replacement, pass)) = selection {
            let spans = lexical::tokens(&statement.text)?;
            let span = spans.get(2).context("missing model family")?;
            let family_end = span.start + model.family.len();
            ensure!(
                statement
                    .text
                    .get(span.start..family_end)
                    .is_some_and(|value| value.eq_ignore_ascii_case(family.as_bytes())),
                "line {}: inconsistent model family span",
                statement.line
            );
            lexical::replace_span(statement, span.start..family_end, replacement, edits);
            selected = Some(pass);
            continue;
        }
        for field in &model.parameters {
            let name = field.name.to_ascii_lowercase();
            match family.as_str() {
                "c" | "cap" | "l" | "ind" => ensure!(
                    !matches!(
                        name.as_str(),
                        "rser" | "rpar" | "cpar" | "lser" | "rlshunt" | "ic"
                    ),
                    "line {}: LTspice passive model parameter {} requires typed lowering",
                    statement.line,
                    field.name
                ),
                _ => {}
            }
        }
    }
    Ok(selected)
}

fn validate_expression(statement: &lexical::Statement, start: usize) -> Result<()> {
    for name in [
        b"idt".as_slice(),
        b"idtmod",
        b"ddt",
        b"delay",
        b"absdelay",
        b"white",
        b"random",
        b"rand",
        b"gauss",
        b"flat",
    ] {
        ensure!(
            lexical::function_names(&statement.text, name, start).is_empty(),
            "line {}: LTspice function {} requires dialect-specific lowering",
            statement.line,
            String::from_utf8_lossy(name)
        );
    }
    Ok(())
}

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
enum Helper {
    Fixed(usize),
    Table(usize, bool),
}

impl Helper {
    fn base(self) -> Vec<u8> {
        match self {
            Self::Fixed(index) => {
                let mut base = b"lt_intrinsic_".to_vec();
                base.extend_from_slice(HELPERS[index].0);
                base
            }
            Self::Table(points, static_phase) => {
                let phase = if static_phase { "param" } else { "runtime" };
                format!("lt_table_{phase}_{points}").into_bytes()
            }
        }
    }

    fn definition(self, budget: &WorkBudget) -> Result<String> {
        match self {
            Self::Fixed(index) => {
                let definition = HELPERS[index].1;
                budget.charge(Resource::EmittedBytes, definition.len())?;
                Ok(definition.to_owned())
            }
            Self::Table(points, static_phase) => table::definition(points, static_phase, budget),
        }
    }
}

type HelperMap = BTreeMap<Helper, (Vec<u8>, usize)>;

struct RewritePlan {
    edits: Vec<Edit>,
    helpers: HelperMap,
    flags_changed: bool,
    annotation_changed: bool,
    model_passes: Vec<NormalizationPass>,
}

fn rewrite_intrinsics(
    statement: &lexical::Statement,
    start: usize,
    title_lines: usize,
    used: &mut IdentifierAllocator,
    helpers: &mut HelperMap,
    edits: &mut Vec<Edit>,
    static_macros: &BTreeSet<Vec<u8>>,
) -> Result<()> {
    let text = &statement.text;
    for (index, (name, _)) in HELPERS.iter().enumerate() {
        let spans = lexical::function_names(text, name, start);
        if spans.is_empty() {
            continue;
        }
        let helper = Helper::Fixed(index);
        let identifier = helper_identifier(helper, statement.line + title_lines, used, helpers)?;
        for span in spans {
            lexical::replace_span(statement, span, identifier, edits);
        }
    }
    let static_macro = text
        .split(u8::is_ascii_whitespace)
        .next()
        .is_some_and(|keyword| keyword.eq_ignore_ascii_case(b".func"))
        && static_macros.contains(&text[functions::name(text)?].to_ascii_uppercase());
    let table_calls = lexical::function_names(text, b"table", start);
    if table_calls.is_empty() {
        return Ok(());
    }
    let phases = if static_macro {
        operators::TablePhases::Static
    } else {
        operators::TablePhases::new(text, start, &used.budget)?
    };
    for span in table_calls {
        let points = table::point_count(text, span.clone(), &used.budget)?;
        let identifier = helper_identifier(
            Helper::Table(points, phases.is_static(span.start)),
            statement.line + title_lines,
            used,
            helpers,
        )?;
        lexical::replace_span(statement, span, identifier, edits);
    }
    Ok(())
}

fn helper_identifier<'a>(
    helper: Helper,
    origin: usize,
    used: &mut IdentifierAllocator,
    helpers: &'a mut HelperMap,
) -> Result<&'a [u8]> {
    use std::collections::btree_map::Entry;
    let (identifier, _) = match helpers.entry(helper) {
        Entry::Occupied(entry) => entry.into_mut(),
        Entry::Vacant(entry) => {
            let identifier = used.fresh(&helper.base())?;
            entry.insert((identifier, origin))
        }
    };
    Ok(identifier)
}

fn plan_rewrites(
    bytes: &[u8],
    body: &[u8],
    title_lines: usize,
    static_macros: &BTreeSet<Vec<u8>>,
    origins: &[usize],
    dialects: SourceDialects<'_>,
    budget: &WorkBudget,
) -> Result<RewritePlan> {
    budget.charge(Resource::ScannedBytes, body.len())?;
    let mut used = IdentifierAllocator::new(bytes, budget)?;
    let mut edits = Vec::new();
    let mut helpers = HelperMap::new();
    let mut flags_changed = false;
    let mut annotation_changed = false;
    let mut model_passes = Vec::new();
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
        if control
            || dialects.at_mapped(origins, statement.line + title_lines)? != SourceDialect::Ltspice
        {
            continue;
        }
        let location = || dialects.describe_mapped(origins, statement.line + title_lines);
        if first.eq_ignore_ascii_case(b".backanno") {
            ensure!(
                text.eq_ignore_ascii_case(b".backanno"),
                "{}: unexpected .backanno operands",
                location()
            );
            lexical::replace_span(&statement, 0..1, b"*", &mut edits);
            annotation_changed = true;
            continue;
        }
        if first
            .first()
            .is_some_and(|byte| byte.eq_ignore_ascii_case(&b'r'))
        {
            let before = edits.len();
            resistor_flags(&statement, &mut edits).with_context(location)?;
            flags_changed |= before != edits.len();
        }
        if first.eq_ignore_ascii_case(b".func") {
            reject_shadowed_helpers(&statement).with_context(location)?;
        }
        if first.eq_ignore_ascii_case(b".model")
            && let Some(pass) = select_model(&statement, &mut edits).with_context(location)?
            && !model_passes.contains(&pass)
        {
            model_passes.push(pass);
        }
        let Some(start) = expression_start(text, first).with_context(location)? else {
            continue;
        };
        validate_expression(&statement, start).with_context(location)?;
        rewrite_intrinsics(
            &statement,
            start,
            title_lines,
            &mut used,
            &mut helpers,
            &mut edits,
            static_macros,
        )
        .with_context(location)?;
    }
    Ok(RewritePlan {
        edits,
        helpers,
        flags_changed,
        annotation_changed,
        model_passes,
    })
}

#[derive(Default)]
struct SourceNormalization {
    waveform_origins: Vec<usize>,
    lowered_parameters: BTreeSet<Vec<u8>>,
    static_functions: BTreeSet<Vec<u8>>,
}

fn normalize_sources(
    input: &mut MappedNormalization,
    kind: crate::linked_source::RootKind,
    title: usize,
    dialects: SourceDialects<'_>,
    resources: Option<&mut DataResources<'_>>,
    target: NumericTarget,
    budget: &WorkBudget,
) -> Result<SourceNormalization> {
    let title_lines = usize::from(title != 0);
    let artifact = if kind == crate::linked_source::RootKind::Deck {
        "deck.cir"
    } else {
        "model.lib"
    };
    if let Some(lowered) = sources::rewrite(
        &input.model.bytes[title..],
        artifact,
        &input.input_lines[title_lines..],
        dialects,
        resources,
        target,
        budget,
    )? {
        input.model.bytes.truncate(title);
        input.model.bytes.extend_from_slice(&lowered.bytes);
        input.input_lines.truncate(title_lines);
        input.input_lines.extend(lowered.origins);
        input
            .independent_sources
            .extend(lowered.independent_sources);
        let waveform_origins = lowered.waveform_origins;
        input
            .model
            .passes
            .push(NormalizationPass::LtspiceSourceWaveforms);
        return Ok(SourceNormalization {
            waveform_origins,
            lowered_parameters: lowered.lowered_parameters,
            static_functions: lowered.static_functions,
        });
    }
    Ok(SourceNormalization::default())
}

/// Apply documented source-specific rewrites to a linked and normalized
/// artifact, retaining the composed physical line map.
///
/// # Errors
/// Malformed statements, conflicting flags, or ambiguous intrinsic definitions.
pub(crate) fn normalize(
    input: MappedNormalization,
    kind: crate::linked_source::RootKind,
    dialects: SourceDialects<'_>,
    resources: Option<&mut DataResources<'_>>,
    target: NumericTarget,
    budget: &WorkBudget,
) -> Result<MappedNormalization> {
    Ok(normalize_with_origins(input, kind, dialects, resources, target, budget)?.0)
}

fn project_physical_network(
    input: &mut MappedNormalization,
    title: usize,
    title_lines: usize,
    dialects: SourceDialects<'_>,
    budget: &WorkBudget,
) -> Result<()> {
    // Physical network arithmetic consumes exact native scalar fields.
    // Running it earlier would decode derived coefficients as vendor
    // literals a second time and substitute already evaluated values.
    let mut inserted = Vec::new();
    if let Some(series) = crate::series::rewrite(
        &input.model.bytes[title..],
        &mut inserted,
        dialects,
        title_lines,
        crate::series::Phase::Ltspice,
        Some(&input.input_lines),
        budget,
    )? {
        ensure!(
            inserted.is_empty(),
            "LTspice physical projection changed line identity"
        );
        input.model.bytes.truncate(title);
        input.model.bytes.extend_from_slice(&series.bytes);
        input
            .model
            .passes
            .push(NormalizationPass::LtspiceSeriesParasitics);
    }
    Ok(())
}

fn normalize_with_origins(
    mut input: MappedNormalization,
    kind: crate::linked_source::RootKind,
    dialects: SourceDialects<'_>,
    resources: Option<&mut DataResources<'_>>,
    target: NumericTarget,
    budget: &WorkBudget,
) -> Result<(MappedNormalization, Vec<usize>)> {
    let title = if kind == crate::linked_source::RootKind::Deck {
        input
            .model
            .bytes
            .split_inclusive(|byte| *byte == b'\n')
            .next()
            .context("missing LTspice title")?
            .len()
    } else {
        0
    };
    let title_lines = usize::from(title != 0);
    let SourceNormalization {
        waveform_origins,
        lowered_parameters,
        static_functions,
    } = normalize_sources(&mut input, kind, title, dialects, resources, target, budget)?;
    if let Some(lowered) = output_options::rewrite(
        &input.model.bytes[title..],
        &input.input_lines[title_lines..],
        dialects,
        budget,
    )? {
        input.model.bytes.truncate(title);
        input.model.bytes.extend_from_slice(&lowered);
        input
            .model
            .passes
            .push(NormalizationPass::LtspiceOutputOptions);
    }
    let mut static_macros = BTreeSet::new();
    if let Some(specialization) = functions::specialize(
        &input.model.bytes,
        &input.model.bytes[title..],
        &input.input_lines[title_lines..],
        dialects,
        target,
        &static_functions,
        budget,
    )? {
        input.model.bytes.truncate(title);
        input.model.bytes.extend_from_slice(&specialization.bytes);
        input.input_lines.truncate(title_lines);
        input.input_lines.extend(specialization.origins);
        static_macros = specialization.static_macros;
        input
            .model
            .passes
            .push(NormalizationPass::LtspiceIntrinsics);
    }
    static_macros.extend(static_functions);
    if let Some(lowered) = operators::rewrite(
        &input.model.bytes[title..],
        &input.input_lines[title_lines..],
        dialects,
        &static_macros,
        &lowered_parameters,
        target,
        budget,
    )? {
        input.model.bytes.truncate(title);
        input.model.bytes.extend_from_slice(&lowered);
        input.model.passes.push(NormalizationPass::LtspiceOperators);
    }
    project_physical_network(&mut input, title, title_lines, dialects, budget)?;
    let mut input = apply_plan(input, title, title_lines, &static_macros, dialects, budget)?;
    if let Some(lowered) = operators::project_current_reads(
        &input.model.bytes[title..],
        &input.input_lines[title_lines..],
        dialects,
        budget,
    )? {
        input.model.bytes.truncate(title);
        input.model.bytes.extend_from_slice(&lowered);
        if !input
            .model
            .passes
            .contains(&NormalizationPass::LtspiceOperators)
        {
            input.model.passes.push(NormalizationPass::LtspiceOperators);
        }
    }
    Ok((input, waveform_origins))
}

/// Prebinding projection for already admitted logical deck rows.
/// Shared `LTspice` parasitic, expression and waveform lowering runs once.
/// Waveform metadata is keyed by its original one-based input row.
#[derive(Debug)]
pub struct OccurrenceProjection {
    pub mapped: MappedNormalization,
    pub independent_sources: BTreeMap<usize, crate::waveform::PreparedSource>,
}

/// Project `LTspice` resources in a mixed deck before hierarchy specialization.
///
/// # Errors
/// Invalid row map, unsupported physical syntax or exhausted work budget.
pub fn project_rows(
    bytes: &[u8],
    dialects: &[SourceDialect],
    target: NumericTarget,
    budget: &WorkBudget,
) -> Result<OccurrenceProjection> {
    use crate::{NormalizedModel, linked_source::RootKind};
    let count = bytes.split_inclusive(|byte| *byte == b'\n').count();
    ensure!(
        count == dialects.len() && count != 0,
        "LTspice projection row map mismatch"
    );
    budget.charge(Resource::GeneratedNodes, count)?;
    budget.charge(Resource::EmittedBytes, bytes.len())?;
    let title = bytes
        .split_inclusive(|byte| *byte == b'\n')
        .next()
        .context("missing deck title")?;
    let body = &bytes[title.len()..];
    let sources = SourceDialects::Rows(dialects);
    let mut inserted = Vec::new();
    let series = crate::series::rewrite(
        body,
        &mut inserted,
        sources,
        1,
        crate::series::Phase::Native,
        None,
        budget,
    )?;
    let mut mapped = MappedNormalization {
        model: NormalizedModel {
            bytes: title.to_vec(),
            passes: Vec::new(),
        },
        input_lines: vec![1],
        native_functions: BTreeSet::new(),
        independent_sources: Vec::new(),
    };
    if let Some(series) = series {
        mapped.model.bytes.extend_from_slice(&series.bytes);
        if series.ltspice {
            mapped
                .model
                .passes
                .push(NormalizationPass::LtspiceSeriesParasitics);
        }
        if series.native {
            mapped
                .model
                .passes
                .push(NormalizationPass::LtspiceInductorRser);
        }
    } else {
        mapped.model.bytes.extend_from_slice(body);
    }
    let origins = crate::expanded_line_origins(body, &inserted, budget)?;
    mapped.input_lines.extend(
        origins
            .unwrap_or_else(|| (1..count).collect())
            .into_iter()
            .map(|line| line + 1),
    );
    let (mut mapped, waveform_origins) =
        normalize_with_origins(mapped, RootKind::Deck, sources, None, target, budget)?;
    ensure!(
        mapped.independent_sources.len() == waveform_origins.len(),
        "LTspice waveform origin mismatch"
    );
    let independent_sources = waveform_origins
        .into_iter()
        .zip(std::mem::take(&mut mapped.independent_sources))
        .collect::<BTreeMap<_, _>>();
    Ok(OccurrenceProjection {
        mapped,
        independent_sources,
    })
}

fn apply_plan(
    mut input: MappedNormalization,
    title: usize,
    title_lines: usize,
    static_macros: &BTreeSet<Vec<u8>>,
    dialects: SourceDialects<'_>,
    budget: &WorkBudget,
) -> Result<MappedNormalization> {
    let bytes = &input.model.bytes;
    let body = &bytes[title..];
    let plan = plan_rewrites(
        bytes,
        body,
        title_lines,
        static_macros,
        &input.input_lines,
        dialects,
        budget,
    )?;
    let RewritePlan {
        edits,
        helpers,
        flags_changed,
        annotation_changed,
        model_passes,
    } = plan;
    let Some(rewritten) = lexical::apply_budgeted_edits(body, edits, budget)? else {
        return Ok(input);
    };
    let mut output = bytes[..title].to_vec();
    let mut origins = input.input_lines[..title_lines].to_vec();
    for (helper, (identifier, origin)) in &helpers {
        let definition = helper.definition(budget)?;
        budget.charge(
            Resource::EmittedBytes,
            identifier
                .len()
                .saturating_add(definition.len())
                .saturating_add(7),
        )?;
        budget.charge(Resource::GeneratedNodes, 1)?;
        input
            .native_functions
            .insert(std::str::from_utf8(identifier)?.to_ascii_uppercase());
        output.extend_from_slice(b".func ");
        output.extend_from_slice(identifier);
        output.extend_from_slice(definition.as_bytes());
        output.push(b'\n');
        origins.push(
            *input
                .input_lines
                .get(origin - 1)
                .context("missing LTspice helper origin")?,
        );
    }
    output.extend_from_slice(&rewritten);
    origins.extend_from_slice(&input.input_lines[title_lines..]);
    ensure!(
        origins.len() == output.split_inclusive(|byte| *byte == b'\n').count(),
        "LTspice normalization source mapping is inconsistent"
    );
    input.model.bytes = output;
    input.input_lines = origins;
    input.model.passes.extend(model_passes);
    if annotation_changed {
        input
            .model
            .passes
            .push(NormalizationPass::LtspiceBackannotation);
    }
    if flags_changed {
        input
            .model
            .passes
            .push(NormalizationPass::LtspiceNoiselessResistor);
    }
    if !helpers.is_empty()
        && !input
            .model
            .passes
            .contains(&NormalizationPass::LtspiceIntrinsics)
    {
        input
            .model
            .passes
            .push(NormalizationPass::LtspiceIntrinsics);
    }
    Ok(input)
}
