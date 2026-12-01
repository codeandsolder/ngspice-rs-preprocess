//! Source-scoped QSPICE plaintext normalization. No compiled device execution.
mod analysis;
mod bindings;
/// Source-only specialized built-in device declarations.
pub mod builtin_device;
/// Source-only declarations and unresolved module dependency metadata.
pub mod external_module;
mod numeric;
mod source_declarations;
mod sources;
use crate::{
    IdentifierAllocator, RenamedDevice,
    lexical::{
        Edit, Statement, apply_budgeted_edits, remove_spans, replace_span, statements, tokens,
    },
    linked_source::{LinkedSource, RootKind, SourceDialect, SourceOrigin},
    ltspice::NumericTarget,
    model_card::{ModelCard, parse_model_card, parse_spice_constant},
    parameter_scope::declarations::Declarations,
    waveform::{PreparedWaveform, WaveformSpec},
};
use anyhow::{Context, Result, ensure};
use model_preprocess_command::{Resource, WorkBudget};
use std::{
    borrow::Cow,
    fmt,
    ops::Range,
    path::{Path, PathBuf},
};

/// A dialect construct that cannot currently be represented faithfully.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Feature {
    /// Schematic, symbol, raw output or compiled resource.
    NonTextResource,
    /// Invalid byte sequence for the selected source encoding.
    SourceEncoding,
    /// Numeric spelling not representable in the native grammar.
    NumericLiteral,
    /// Conditional topology requires a source-specific binding phase.
    ConditionalTopology,
    /// Source expression operators without a qualified native projection.
    ExpressionLaw,
    /// Ambiguous or contradictory source declaration binding.
    Binding,
    /// Digital, specialized or compiled device class.
    SpecialDevice,
    /// External module declaration without qualified execution.
    ExternalModule,
    /// Simulator-specific command, search path or execution directive.
    Directive,
    /// Implicit or explicit parasitics requiring a physical device contract.
    PassiveParasitics,
    /// Analysis scheduling or output-time semantics.
    TransientTiming,
    /// Independent-source timing or resource semantics requiring a typed binding.
    Waveform,
    /// Nonlinear model laws or defaults without a qualified native binding.
    ModelLaw,
}

impl fmt::Display for Feature {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.write_str(match self {
            Self::NonTextResource => "non-netlist resource",
            Self::SourceEncoding => "source encoding",
            Self::NumericLiteral => "numeric literal",
            Self::Binding => "declaration binding",
            Self::ExpressionLaw => "expression law",
            Self::ConditionalTopology => "conditional topology",
            Self::SpecialDevice => "specialized device class",
            Self::ExternalModule => "external module",
            Self::Directive => "simulator-specific directive",
            Self::PassiveParasitics => "passive parasitics",
            Self::TransientTiming => "transient timing",
            Self::Waveform => "waveform",
            Self::ModelLaw => "model law",
        })
    }
}

/// Structured diagnostic retaining the original admitted source location.
#[derive(Debug)]
pub struct Unsupported {
    /// Original source path.
    pub path: PathBuf,
    /// Original physical line.
    pub line: usize,
    /// Unsupported physical or syntactic feature.
    pub feature: Feature,
    /// Explanation of the unsupported semantics.
    pub detail: String,
}

impl fmt::Display for Unsupported {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            formatter,
            "{}:{}: unsupported QSPICE {}: {}",
            self.path.display(),
            self.line,
            self.feature,
            self.detail
        )
    }
}
impl std::error::Error for Unsupported {}

fn unsupported(path: &Path, line: usize, feature: Feature, detail: &str) -> anyhow::Error {
    Unsupported {
        path: path.to_owned(),
        line,
        feature,
        detail: detail.to_owned(),
    }
    .into()
}

pub(crate) fn validate_resource(path: &Path, input: &[u8]) -> Result<()> {
    if input.contains(&0)
        || input.starts_with(b"\xff\xd8\xff")
        || input.starts_with("ÿØÿÛ".as_bytes())
        || path
            .extension()
            .and_then(|extension| extension.to_str())
            .is_some_and(|extension| {
                ["qsch", "qsym", "qraw", "dll", "exe"]
                    .iter()
                    .any(|candidate| extension.eq_ignore_ascii_case(candidate))
            })
    {
        return Err(unsupported(
            path,
            1,
            Feature::NonTextResource,
            "supply a plaintext circuit or model library",
        ));
    }
    Ok(())
}

// Windows-1252's 0x80..0x9f extension; undefined code points are
// diagnosed instead of inserting replacement characters into names.
const EXTENDED: [Option<char>; 32] = [
    Some('€'),
    None,
    Some('‚'),
    Some('ƒ'),
    Some('„'),
    Some('…'),
    Some('†'),
    Some('‡'),
    Some('ˆ'),
    Some('‰'),
    Some('Š'),
    Some('‹'),
    Some('Œ'),
    None,
    Some('Ž'),
    None,
    None,
    Some('‘'),
    Some('’'),
    Some('“'),
    Some('”'),
    Some('•'),
    Some('–'),
    Some('—'),
    Some('˜'),
    Some('™'),
    Some('š'),
    Some('›'),
    Some('œ'),
    None,
    Some('ž'),
    Some('Ÿ'),
];

// QSPICE documents Windows-1252 netlists. UTF-8 is accepted only with an
// explicit BOM, avoiding heuristic reinterpretation of valid legacy bytes.
// https://forum.qorvo.com/t/can-text-comment-support-chinese-utf8/16722/3
pub(crate) fn decode_resource<'a>(
    path: &Path,
    input: &'a [u8],
    budget: &WorkBudget,
) -> Result<Cow<'a, [u8]>> {
    budget.charge(Resource::ScannedBytes, input.len())?;
    validate_resource(path, input)?;
    if let Some(utf8) = input.strip_prefix(b"\xef\xbb\xbf") {
        if let Err(error) = std::str::from_utf8(utf8) {
            let line = utf8[..error.valid_up_to()]
                .split(|byte| *byte == b'\n')
                .count();
            return Err(unsupported(
                path,
                line,
                Feature::SourceEncoding,
                "invalid explicitly marked UTF-8",
            ));
        }
        return Ok(Cow::Borrowed(utf8));
    }
    if input.is_ascii() {
        return Ok(Cow::Borrowed(input));
    }
    let mut length = 0usize;
    for &byte in input {
        let width = match byte {
            0..=0x7f => 1,
            0x80..=0x9f => EXTENDED[usize::from(byte - 0x80)].map_or(1, char::len_utf8),
            _ => 2,
        };
        length = length
            .checked_add(width)
            .context("QSPICE decoded length overflow")?;
    }
    budget.charge(Resource::EmittedBytes, length)?;
    let mut decoded = String::with_capacity(length);
    let mut line = 1;
    for &byte in input {
        let character = if (0x80..=0x9f).contains(&byte) {
            EXTENDED[usize::from(byte - 0x80)].ok_or_else(|| {
                unsupported(
                    path,
                    line,
                    Feature::SourceEncoding,
                    "undefined Windows-1252 byte",
                )
            })?
        } else {
            char::from(byte)
        };
        decoded.push(character);
        if byte == b'\n' {
            line += 1;
        }
    }
    Ok(Cow::Owned(decoded.into_bytes()))
}

// QSPICE's netlist conditionals are not the native solver's run-time
// expressions. Reject before resource expansion, not after eagerly opening
// all branches. See https://forum.qorvo.com/t/are-there-examples-of-using-the-new-sim-directives-display-if-else-and-endif/23763.
pub(crate) fn check_topology_directive(path: &Path, line: usize, text: &str) -> Result<()> {
    let name = text
        .split(|c: char| c.is_ascii_whitespace() || c == '(')
        .next()
        .unwrap_or_default();
    if [
        ".if", ".elseif", ".elif", ".else", ".endif", ".case", ".endcase",
    ]
    .iter()
    .any(|directive| name.eq_ignore_ascii_case(directive))
    {
        return Err(unsupported(
            path,
            line,
            Feature::ConditionalTopology,
            "conditional selection must precede resource admission and occurrence binding",
        ));
    }
    Ok(())
}

pub(crate) fn reject_nested_search(path: &Path, line: usize) -> anyhow::Error {
    unsupported(
        path,
        line,
        Feature::Directive,
        "nested .libpath requires source-specific resource binding",
    )
}

pub(crate) fn reject_special_device(path: &Path, line: usize) -> Result<()> {
    Err(unsupported(
        path,
        line,
        Feature::SpecialDevice,
        "non-ASCII device designator requires a qualified native model",
    ))
}

fn reject(origin: &SourceOrigin, feature: Feature, detail: &str) -> anyhow::Error {
    unsupported(&origin.path, origin.line, feature, detail)
}

fn literal(field: &[u8]) -> Option<f64> {
    let text = std::str::from_utf8(field).ok()?;
    // An expression, parameter name or quantity with an unknown suffix is not
    // proof of a constant. Only use the shared SPICE literal parser here.
    parse_spice_constant(text)
        .ok()
        .filter(|value| value.is_finite())
}

fn assignment(text: &[u8], fields: &[Range<usize>], index: usize) -> Option<Range<usize>> {
    if index + 2 >= fields.len() || text[fields[index + 1].clone()] != *b"=" {
        return None;
    }
    Some(fields[index].start..fields[index + 2].end)
}

fn lower_passive(
    statement: &Statement,
    origin: &SourceOrigin,
    fields: &[Range<usize>],
    edits: &mut Vec<Edit>,
    input: &[u8],
) -> Result<()> {
    let text = &statement.text;
    let designator = text[0].to_ascii_lowercase();
    if fields.get(3..5).is_some_and(|pair| {
        text[pair[1].clone()] == *b"="
            && [b"r".as_slice(), b"c", b"l", b"q", b"flux"]
                .iter()
                .any(|key| text[pair[0].clone()].eq_ignore_ascii_case(key))
    }) {
        return Err(reject(
            origin,
            Feature::ModelLaw,
            "behavioral resistance/reactance requires a qualified Norton, Thevenin, charge or flux law",
        ));
    }
    if designator == b'r' {
        return Ok(());
    }
    let mut parallel = false;
    let mut series = false;
    let mut removed = Vec::new();
    let mut index = 4;
    while index < fields.len() {
        let key = &text[fields[index].clone()];
        if let Some(span) = assignment(text, fields, index) {
            let value = &text[fields[index + 2].clone()];
            let is_parallel = key.eq_ignore_ascii_case(b"rpar");
            let is_series = key.eq_ignore_ascii_case(b"rser");
            if key.eq_ignore_ascii_case(b"ic")
                || key.eq_ignore_ascii_case(b"cpar")
                || key.eq_ignore_ascii_case(b"lser")
            {
                return Err(reject(
                    origin,
                    Feature::PassiveParasitics,
                    "initial condition or additional parasitic requires a qualified device contract",
                ));
            }
            if is_parallel || is_series {
                let seen = if is_parallel {
                    &mut parallel
                } else {
                    &mut series
                };
                ensure!(
                    !*seen,
                    "{}:{}: duplicate passive resistance assignment",
                    origin.path.display(),
                    origin.line
                );
                *seen = true;
                // A zero parallel resistance disables QSPICE's implicit shunt;
                // a zero series resistance denotes an ideal series branch.
                if literal(value) != Some(0.0) {
                    return Err(reject(
                        origin,
                        Feature::PassiveParasitics,
                        "nonzero or symbolic Rpar/Rser requires a qualified physical device representation",
                    ));
                }
                removed.push(span);
            }
            index += 3;
        } else {
            index += 1;
        }
    }
    if designator == b'l' && !parallel {
        return Err(reject(
            origin,
            Feature::PassiveParasitics,
            "implicit inductor Rpar depends on analysis; specify Rpar=0 for an ideal inductor",
        ));
    }
    remove_spans(statement, input, &removed, edits);
    Ok(())
}

fn check_recovery(
    model: &ModelCard,
    statement: &Statement,
    origin: &SourceOrigin,
    edits: &mut Vec<Edit>,
    input: &[u8],
) -> Result<()> {
    if !["d", "vdmos", "vdmosn", "vdmosp"]
        .iter()
        .any(|family| model.family.eq_ignore_ascii_case(family))
    {
        return Ok(());
    }
    let mut transit = None;
    let mut soft = None;
    let mut remove = Vec::new();
    for parameter in &model.parameters {
        let value = parameter
            .expression
            .as_deref()
            .and_then(|value| literal(value.as_bytes()));
        if parameter.name.eq_ignore_ascii_case("tt") && transit.replace(value).is_some() {
            return Err(reject(
                origin,
                Feature::ModelLaw,
                "duplicate TT assignment has unqualified source precedence",
            ));
        }
        if parameter.name.eq_ignore_ascii_case("vp") {
            if soft.replace(value).is_some() {
                return Err(reject(
                    origin,
                    Feature::ModelLaw,
                    "duplicate VP assignment has unqualified source precedence",
                ));
            }
            if let Some(span) = &parameter.span.value {
                remove.push(parameter.span.name.start..span.end);
            }
        }
    }
    // QSPICE defaults VP to a nonzero diffusion-charge damping parameter.
    // Explicit VP=0 selects the standard snap-recovery law; native's
    // corresponding default is zero. Do not silently substitute it otherwise.
    let explicit_snap = soft == Some(Some(0.));
    let inactive_charge =
        transit == Some(Some(0.)) && soft.flatten().is_some_and(|vp| (0.0..=1.0).contains(&vp));
    if !explicit_snap
        && !inactive_charge
        && (soft.is_some() || transit.is_some_and(|value| value != Some(0.)))
    {
        return Err(reject(
            origin,
            Feature::ModelLaw,
            "QSPICE soft reverse recovery (VP default or explicit value) requires a qualified charge-state law; VP=0 selects native snap recovery",
        ));
    }
    // Model parameters can be comma-separated. Remove the separator after
    // VP when present, otherwise remove the preceding separator if necessary.
    for span in &mut remove {
        let tail = &statement.text[span.end..];
        let trimmed = tail.trim_ascii_start();
        if trimmed.starts_with(b",") {
            span.end += tail.len() - trimmed.len() + 1;
        } else {
            let before = statement.text[..span.start].trim_ascii_end();
            if before.ends_with(b",") {
                span.start = before.len() - 1;
            }
        }
    }
    remove_spans(statement, input, &remove, edits);
    Ok(())
}

fn check_model(
    statement: &Statement,
    origin: &SourceOrigin,
    edits: &mut Vec<Edit>,
    input: &[u8],
) -> Result<()> {
    let model = parse_model_card(std::str::from_utf8(&statement.text)?, origin.line, &[])?;
    if model.family.eq_ignore_ascii_case("d")
        && model.parameters.iter().any(|param| {
            ["ron", "roff", "vfwd", "vrev", "ilimit", "revilimit"]
                .iter()
                .any(|key| param.name.eq_ignore_ascii_case(key))
        })
    {
        return Err(reject(
            origin,
            Feature::ModelLaw,
            "idealized diode requires a native piecewise conduction law",
        ));
    }
    if model.family.eq_ignore_ascii_case("sw") {
        for parameter in &model.parameters {
            if parameter.name.eq_ignore_ascii_case("vh")
                && parameter
                    .expression
                    .as_deref()
                    .and_then(|value| literal(value.as_bytes()))
                    .is_none_or(|value| value < 0.0)
            {
                return Err(reject(
                    origin,
                    Feature::ModelLaw,
                    "negative or symbolic switch hysteresis requires a qualified conductance law",
                ));
            }
            if parameter.name.eq_ignore_ascii_case("level")
                && parameter
                    .expression
                    .as_deref()
                    .and_then(|value| literal(value.as_bytes()))
                    != Some(1.0)
            {
                return Err(reject(
                    origin,
                    Feature::ModelLaw,
                    "switch model level requires a qualified conductance law",
                ));
            }
        }
    }
    check_recovery(&model, statement, origin, edits, input)
}

fn lower_statement(
    statement: &Statement,
    origin: &SourceOrigin,
    fields: &[Range<usize>],
    edits: &mut Vec<Edit>,
    input: &[u8],
) -> Result<()> {
    let text = &statement.text;
    let Some(first) = fields.first() else {
        return Ok(());
    };
    let name = text[first.clone()].to_ascii_lowercase();
    match name.as_slice() {
        b".libpath" | b".control" | b".endc" | b".shell" | b".load" | b".hdl" | b".plugin"
        | b".dll" => Err(reject(
            origin,
            Feature::Directive,
            "external execution or source-defined resource search is not native; use explicit caller search directories for text resources",
        )),
        b".model" => check_model(statement, origin, edits, input),
        b".step" | b".noise" | b".four" | b".display" => Err(reject(
            origin,
            Feature::Directive,
            "analysis or output directive needs source-specific qualification",
        )),
        [b'r' | b'l' | b'c', ..] => lower_passive(statement, origin, fields, edits, input),
        [b'b', ..]
            if fields.get(3..5).is_some_and(|pair| {
                text[pair[0].clone()].eq_ignore_ascii_case(b"r") && text[pair[1].clone()] == *b"="
            }) =>
        {
            Err(reject(
                origin,
                Feature::ModelLaw,
                "behavioral resistor requires a qualified Norton or Thevenin law",
            ))
        }
        [b'a' | b'u' | b'y' | b'n' | b'o' | b'@', ..] => Err(reject(
            origin,
            Feature::SpecialDevice,
            "device class has no qualified QSPICE-to-native binding",
        )),
        _ => Ok(()),
    }
}

// A generated model line retains the original declaration's physical origin.
struct TransformerProjection<'a> {
    enabled: bool,
    body: &'a [u8],
    budget: &'a WorkBudget,
    allocator: Option<IdentifierAllocator>,
    inserted: Vec<usize>,
    renamed: Vec<RenamedDevice>,
}

impl<'a> TransformerProjection<'a> {
    const fn new(enabled: bool, body: &'a [u8], budget: &'a WorkBudget) -> Self {
        Self {
            enabled,
            body,
            budget,
            allocator: None,
            inserted: Vec::new(),
            renamed: Vec::new(),
        }
    }

    fn rewrite(
        &mut self,
        statement: &Statement,
        origin: &SourceOrigin,
        declarations: &Declarations,
        line: usize,
        edits: &mut Vec<Edit>,
    ) -> Result<bool> {
        if !self.enabled || !builtin_device::is_transformer(&statement.text) {
            return Ok(false);
        }
        if self.allocator.is_none() {
            self.allocator = Some(IdentifierAllocator::new(self.body, self.budget)?);
        }
        let allocator = self
            .allocator
            .as_mut()
            .context("missing transformer name allocator")?;
        let (mut text, identity) = builtin_device::project_transformer(
            statement,
            origin,
            allocator,
            declarations.scope_names(statement.line)?,
            line,
            self.budget,
        )
        .with_context(|| {
            format!(
                "QSPICE transformer {}:{}",
                origin.path.display(),
                origin.line
            )
        })?;
        if self.body[statement.start..]
            .split_inclusive(|byte| *byte == b'\n')
            .next()
            .is_some_and(|row| row.ends_with(b"\r\n"))
        {
            text = text.replace('\n', "\r\n");
        }
        replace_span(statement, 0..statement.text.len(), text.as_bytes(), edits);
        for (plus, _) in &statement.continuations {
            edits.push((*plus..*plus + 1, vec![b'*']));
        }
        self.inserted.push(line);
        self.renamed.push(identity);
        Ok(true)
    }
}

/// Native source projection and mandatory occurrence-bound waveform metadata.
pub struct Lowered {
    /// Rewritten bytes, or no change to the linked source.
    pub bytes: Option<Vec<u8>>,
    /// Mandatory waveform declarations for sources with symbolic timing.
    pub waveforms: Vec<PreparedWaveform>,
    /// Original linked input line for every emitted row, when rows were inserted.
    pub input_lines: Option<Vec<usize>>,
    /// Original source identities of renamed native anchors.
    pub renamed: Vec<RenamedDevice>,
}

fn lower_numeric(
    linked: &LinkedSource,
    body: &[u8],
    has_title: bool,
    target: NumericTarget,
    declarations: &Declarations,
    source_statements: Vec<Statement>,
    budget: &WorkBudget,
) -> Result<Option<Vec<u8>>> {
    let mut numeric_edits = Vec::new();
    for statement in source_statements {
        budget.charge(Resource::Statements, 1)?;
        budget.charge(Resource::ScannedBytes, statement.text.len())?;
        let line = statement.line + usize::from(has_title);
        if linked.dialect_at(line) != Some(SourceDialect::Qspice) {
            continue;
        }
        let origin = linked
            .origin(line)
            .context("missing QSPICE source location")?;
        external_module::reject_unqualified(&statement, origin, budget)?;
        if target == NumericTarget::Prepared && builtin_device::is_transformer(&statement.text) {
            continue; // the typed transformer recipe owns its numeric grammar
        }
        builtin_device::reject_unqualified(&statement, origin, budget)?;
        numeric::rewrite(&statement, origin, declarations, &mut numeric_edits)?;
    }
    apply_budgeted_edits(body, numeric_edits, budget)
}

/// Apply the source-specific pass to a linked graph. Inserted model rows retain their
/// originating physical line, so subsequent native passes retain provenance.
/// # Errors
/// Unsupported source semantics, malformed statements or invalid source map.
pub fn lower_linked(
    linked: &LinkedSource,
    kind: RootKind,
    target: NumericTarget,
    budget: &WorkBudget,
) -> Result<Lowered> {
    let input = &linked.bytes;
    budget.charge(Resource::ScannedBytes, input.len())?;
    let title_len = if kind == RootKind::Deck {
        input
            .split_inclusive(|byte| *byte == b'\n')
            .next()
            .context("missing QSPICE deck title")?
            .len()
    } else {
        0
    };
    let body = &input[title_len..];
    let source_statements = statements(body)?;
    let declarations = Declarations::new(&source_statements, budget).map_err(|failure| {
        linked
            .origin(failure.line + usize::from(title_len != 0))
            .map_or_else(
                || anyhow::anyhow!("QSPICE declaration index: {}", failure.error),
                |origin| reject(origin, Feature::Binding, &format!("{:#}", failure.error)),
            )
    })?;
    let lowered = lower_numeric(
        linked,
        body,
        title_len != 0,
        target,
        &declarations,
        source_statements,
        budget,
    )?;
    let body = lowered.as_deref().unwrap_or(body);
    let mut edits = Vec::new();
    let mut waveforms = Vec::new();
    let mut transformers =
        TransformerProjection::new(target == NumericTarget::Prepared, body, budget);
    let source_statements = statements(body)?;
    let settings = analysis::collect(&source_statements, linked, title_len != 0, &declarations)?;
    for statement in source_statements {
        budget.charge(Resource::Statements, 1)?;
        budget.charge(Resource::ScannedBytes, statement.text.len())?;
        let line = statement.line + usize::from(title_len != 0);
        if linked.dialect_at(line) != Some(SourceDialect::Qspice) {
            continue;
        }
        let origin = linked
            .origin(line)
            .context("missing QSPICE source location")?;
        if transformers.rewrite(&statement, origin, &declarations, line, &mut edits)? {
            continue;
        }
        let fields = tokens(&statement.text)?;
        if settings.rewrite(&statement, origin, &fields, &mut edits, body)? {
            continue;
        }
        if let Some(name) = fields.first().map(|field| &statement.text[field.clone()])
            && name
                .first()
                .is_some_and(|byte| matches!(byte.to_ascii_lowercase(), b'v' | b'i'))
        {
            if let Some(binding) =
                sources::rewrite(&statement, origin, &fields, &mut edits, body, budget)?
            {
                budget.charge(Resource::GeneratedNodes, 1)?;
                budget.charge(Resource::EmittedBytes, name.len().saturating_add(10))?;
                waveforms.push(PreparedWaveform {
                    artifact: if kind == RootKind::Deck {
                        "deck.cir"
                    } else {
                        "model.lib"
                    }
                    .to_owned(),
                    scope: declarations.scope_names(statement.line)?,
                    source: std::str::from_utf8(name)?.to_owned(),
                    spec: WaveformSpec::Qspice(binding.waveform),
                    dc_override: binding.dc_override,
                    idle_in_pop: "0".to_owned(),
                });
            }
            continue;
        }
        bindings::rewrite(&statement, origin, &declarations, &fields, &mut edits, body)?;
        lower_statement(&statement, origin, &fields, &mut edits, body)
            .with_context(|| format!("QSPICE source {}:{}", origin.path.display(), origin.line))?;
    }
    let input_lines = crate::expanded_line_origins(input, &transformers.inserted, budget)?;
    let renamed = transformers.renamed;
    let final_body = apply_budgeted_edits(body, edits, budget)?.or(lowered);
    if let Some(body) = &final_body {
        budget.charge(Resource::EmittedBytes, title_len.saturating_add(body.len()))?;
    }
    Ok(Lowered {
        bytes: final_body.map(|body| {
            let mut bytes = input[..title_len].to_vec();
            bytes.extend_from_slice(&body);
            bytes
        }),
        waveforms,
        input_lines,
        renamed,
    })
}

/// Non-ASCII devices with neither an external-module nor a built-in source layout.
pub(crate) fn unqualified_special_designator(text: &[u8]) -> bool {
    text.first().is_some_and(|byte| !byte.is_ascii())
        && !external_module::is_declaration(text)
        && !builtin_device::is_declaration(text)
}
