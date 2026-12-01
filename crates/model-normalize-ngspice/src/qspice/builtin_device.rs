//! Source-only specialized built-in declarations, before physical binding.
use super::{Feature, reject};
mod amplifier;
mod attributes;
mod dac;
mod logic;
mod transformer;
use crate::{
    lexical::{Statement, normalize_nbsp, tokens},
    linked_source::{LinkedSource, RootKind, SourceOrigin},
};
pub use amplifier::{
    AmplifierControl, AmplifierCurrentLimit, AmplifierDriveLaw, AmplifierInputLimit,
    AmplifierInputNetwork, AmplifierKind, AmplifierLayout, AmplifierNoise, AmplifierParameter,
    AmplifierRecipe, AmplifierStage, BoundAmplifier, MultGmSettings, RrOpAmpSettings,
};
use anyhow::{Context, Result, ensure};
pub use dac::{BoundDac, DacLayout, DacParameter, DacRecipe};
pub use logic::{
    BoundGate, GateKind, GateLayout, GateOutput, GateParameter, GateRecipe, GateState, GateTiming,
};
use model_preprocess_command::{Resource, WorkBudget};
pub use transformer::{
    BoundTransformer, Magnetization, PREPARED_TRANSFORMER_MODEL, PhysicalTransformer, Saturation,
    SeriesWinding, TransformerParameter, TransformerRecipe, TransformerWindingBinding,
};

/// Fixed-width QSPICE built-in device designator.
#[derive(Clone, Copy, Debug, Eq, PartialEq, serde::Serialize)]
pub enum BuiltinClass {
    /// Transconductance amplifier or rail-to-rail operational amplifier.
    Amplifier,
    /// Logic and other built-in functions.
    Function,
    /// Digital-to-analog converter.
    Dac,
    /// Dual gate driver.
    DualGateDriver,
}

impl BuiltinClass {
    fn from_statement(text: &[u8]) -> Option<Self> {
        [
            ("Ã", Self::Amplifier),
            ("ã", Self::Amplifier),
            ("¥", Self::Function),
            ("€", Self::Dac),
            ("£", Self::DualGateDriver),
        ]
        .into_iter()
        .find_map(|(prefix, class)| text.starts_with(prefix.as_bytes()).then_some(class))
    }

    /// Number of source slots, including unassigned ports.
    #[must_use = "the count determines the selector position"]
    pub const fn port_count(self) -> usize {
        match self {
            Self::Amplifier | Self::Function => 16,
            Self::Dac => 32,
            Self::DualGateDriver => 64,
        }
    }
}

/// One positional source port, before family-specific pin-role resolution.
#[derive(Clone, Debug, Eq, PartialEq, serde::Serialize)]
pub enum BuiltinPort {
    /// Explicit unassigned-slot marker, not a shared electrical net.
    Unassigned,
    /// Original node identity (including literal ground).
    Node(String),
}

/// One ordered winding, with source terminal polarity preserved.
#[derive(Clone, Debug, Eq, PartialEq, serde::Serialize)]
pub struct TransformerWinding {
    /// First source terminal of the winding.
    pub positive: String,
    /// Second source terminal of the winding.
    pub negative: String,
}

/// The two distinct source layouts of specialized built-in declarations.
#[derive(Clone, Debug, Eq, PartialEq, serde::Serialize)]
pub enum BuiltinLayout {
    /// Fixed source slots with an explicit model or function selector.
    Fixed {
        /// Designator class, distinct from the selector.
        class: BuiltinClass,
        /// Ordered slots, including unused ports.
        ports: Vec<BuiltinPort>,
        /// Original model or function selector, not yet resolved.
        selector: String,
    },
    /// Variable winding pairs, without a model selector.
    Transformer {
        /// Windings in source order, preserving each pair's polarity.
        windings: Vec<TransformerWinding>,
    },
}

impl BuiltinLayout {
    const fn port_count(&self) -> usize {
        match self {
            Self::Fixed { ports, .. } => ports.len(),
            Self::Transformer { windings } => windings.len().saturating_mul(2),
        }
    }
}

/// Source declaration, not a prepared physical or event kernel.
#[derive(Clone, Debug, Eq, PartialEq, serde::Serialize)]
pub struct BuiltinDeclaration {
    /// Physical origin, lexical scope and source visit.
    pub origin: SourceOrigin,
    /// Original instance name, including the designator.
    pub instance: String,
    /// Source layout; transformer declarations have no model selector.
    pub layout: BuiltinLayout,
    /// Uninterpreted parameter tail. Composite values and duplicate fields
    /// retain source order until the selected family supplies their grammar.
    pub parameter_text: String,
}

pub(crate) fn is_declaration(text: &[u8]) -> bool {
    std::str::from_utf8(text).is_ok_and(|text| {
        let text = text.trim_start();
        BuiltinClass::from_statement(text.as_bytes()).is_some() || text.starts_with('×')
    })
}

pub(super) fn is_projectable(text: &[u8]) -> bool {
    std::str::from_utf8(text).is_ok_and(|text| {
        let text = text.trim_start();
        text.starts_with('×')
            || BuiltinClass::from_statement(text.as_bytes()) == Some(BuiltinClass::Function)
    })
}

fn native_terminal(terminal: &str) -> Result<&str> {
    // The target grammar uses punctuation and null as port structure.
    ensure!(
        !terminal.contains(['(', ')', '[', ']', ',', '=', '{', '}', '"', '\'', ';'])
            && !matches!(terminal, "~")
            && !terminal.eq_ignore_ascii_case("null")
            && !terminal.starts_with('%'),
        "unrepresentable native port terminal {terminal}"
    );
    Ok(terminal)
}

fn native_port(port: &BuiltinPort) -> Result<&str> {
    match port {
        BuiltinPort::Unassigned => Ok("null"),
        BuiltinPort::Node(terminal) => native_terminal(terminal),
    }
}

/// Project qualified source declarations through one native anchor and preserve
/// lexical source identity. Unsupported selectors are diagnosed by their recipe.
pub(super) fn project_builtin(
    statement: &Statement,
    origin: &SourceOrigin,
    allocator: &mut crate::IdentifierAllocator,
    scope: Vec<String>,
    input_line: usize,
    budget: &WorkBudget,
) -> Result<(String, crate::RenamedDevice)> {
    let declaration = parse_statement(statement, origin, budget)?;
    let (output, instance) = match &declaration.layout {
        BuiltinLayout::Transformer { windings } => {
            project_transformer(&declaration, windings, allocator, budget)
        }
        BuiltinLayout::Fixed {
            class: BuiltinClass::Function,
            ..
        } => project_gate(&declaration, allocator, budget),
        _ => Err(reject(
            origin,
            Feature::SpecialDevice,
            "unqualified built-in projection",
        )),
    }?;
    budget.charge(Resource::EmittedBytes, output.len())?;
    budget.charge(Resource::GeneratedNodes, output.lines().count())?;
    Ok((
        output,
        crate::RenamedDevice {
            input_line,
            scope,
            declared: declaration.instance,
            linked: instance,
        },
    ))
}

fn project_transformer(
    declaration: &BuiltinDeclaration,
    windings: &[TransformerWinding],
    allocator: &mut crate::IdentifierAllocator,
    budget: &WorkBudget,
) -> Result<(String, String)> {
    use std::fmt::Write as _;
    let recipe = declaration.transformer_recipe(budget)?;
    let instance = String::from_utf8(allocator.fresh(b"a__qspice_transformer")?)?;
    let model = String::from_utf8(allocator.fresh(b"__qspice_transformer_model")?)?;
    let mut output = format!("{instance} %gd[");
    for (index, winding) in windings.iter().enumerate() {
        if index != 0 {
            output.push(' ');
        }
        write!(
            output,
            "({} {})",
            native_terminal(&winding.positive)?,
            native_terminal(&winding.negative)?
        )?;
    }
    write!(
        output,
        "] {model}\n.model {model} {PREPARED_TRANSFORMER_MODEL}({})",
        recipe.native_parameters(budget)?
    )?;
    Ok((output, instance))
}

fn project_gate(
    declaration: &BuiltinDeclaration,
    allocator: &mut crate::IdentifierAllocator,
    budget: &WorkBudget,
) -> Result<(String, String)> {
    use std::fmt::Write as _;
    let recipe = declaration.gate_recipe(budget)?;
    let layout = recipe.layout();
    let instance = String::from_utf8(allocator.fresh(b"a__qspice_gate")?)?;
    let model = String::from_utf8(allocator.fresh(b"__qspice_gate_model")?)?;
    let mut output = format!(
        "{instance} %vd({} {}) %v[{} {}] %v[",
        native_port(layout.positive_supply)?,
        native_port(layout.negative_supply)?,
        native_port(layout.output)?,
        native_port(layout.complement)?
    );
    for (index, input) in layout.inputs.iter().enumerate() {
        if index != 0 {
            output.push(' ');
        }
        output.push_str(native_port(input)?);
    }
    let (declarations, parameters) = recipe.project_parameters(allocator, budget)?;
    write!(
        output,
        "] {model}\n.model {model} rail_powered_gate({parameters})"
    )?;
    if !declarations.is_empty() {
        write!(output, "\n{declarations}")?;
    }
    Ok((output, instance))
}

fn validate_terminal(node: &str) -> Result<()> {
    ensure!(
        !node.contains(['«', '»']) && node != "=",
        "invalid positional port"
    );
    Ok(())
}

fn port(node: &str) -> Result<BuiltinPort> {
    validate_terminal(node)?;
    Ok(if node == "¥" {
        BuiltinPort::Unassigned
    } else {
        BuiltinPort::Node(node.to_owned())
    })
}

fn parse_fixed(text: &str, origin: &SourceOrigin) -> Result<BuiltinDeclaration> {
    let class = BuiltinClass::from_statement(text.as_bytes()).context("unknown built-in class")?;
    let fields = tokens(text.as_bytes())?;
    let name = fields.first().context("missing built-in instance")?;
    let instance = &text[name.clone()];
    ensure!(
        instance.chars().nth(1).is_some(),
        "missing built-in instance identity"
    );
    let selector_index = class.port_count() + 1;
    let selector = fields.get(selector_index).with_context(|| {
        format!(
            "expected {} ordered port slots followed by a model selector",
            class.port_count()
        )
    })?;
    let ports = fields
        .get(1..selector_index)
        .context("missing built-in port slots")?
        .iter()
        .map(|field| port(&text[field.clone()]))
        .collect::<Result<Vec<_>>>()?;
    let selector_text = &text[selector.clone()];
    ensure!(
        !matches!(selector_text, "=" | "¥" | "\"\"" | "''"),
        "missing built-in model selector"
    );
    ensure!(
        fields
            .get(selector_index + 1)
            .is_none_or(|field| &text[field.clone()] != "="),
        "assignment in model selector position"
    );
    Ok(BuiltinDeclaration {
        origin: origin.clone(),
        instance: instance.to_owned(),
        layout: BuiltinLayout::Fixed {
            class,
            ports,
            selector: selector_text.to_owned(),
        },
        parameter_text: text[selector.end..].trim_start().to_owned(),
    })
}

fn parse_transformer(text: &str, origin: &SourceOrigin) -> Result<BuiltinDeclaration> {
    let name_end = text
        .find(|character: char| character.is_whitespace() || character == '«')
        .context("transformer requires a winding group")?;
    let instance = &text[..name_end];
    ensure!(
        instance.chars().nth(1).is_some(),
        "missing transformer identity"
    );
    let mut tail = &text[name_end..];
    let group = super::source_declarations::terminal_group(&mut tail)?;
    let mut nodes = group.split_whitespace();
    let mut windings = Vec::new();
    while let Some(positive) = nodes.next() {
        let negative = nodes
            .next()
            .context("incomplete transformer winding pair")?;
        validate_terminal(positive)?;
        validate_terminal(negative)?;
        windings.push(TransformerWinding {
            positive: positive.to_owned(),
            negative: negative.to_owned(),
        });
    }
    ensure!(
        windings.len() >= 2,
        "transformer requires at least two windings"
    );
    let tail = tail.trim_start();
    ensure!(
        !tail.starts_with(['«', '»']),
        "unexpected transformer terminal group"
    );
    // Validate lexical balancing without assigning meaning to composite turns,
    // duplicate parameters, or source-specific magnetic properties.
    tokens(tail.as_bytes())?;
    Ok(BuiltinDeclaration {
        origin: origin.clone(),
        instance: instance.to_owned(),
        layout: BuiltinLayout::Transformer { windings },
        parameter_text: tail.to_owned(),
    })
}

fn parse(text: &str, origin: &SourceOrigin) -> Result<BuiltinDeclaration> {
    let text = text.trim_start();
    if text.starts_with('×') {
        parse_transformer(text, origin)
    } else {
        parse_fixed(text, origin)
    }
}

fn parse_statement(
    statement: &Statement,
    origin: &SourceOrigin,
    budget: &WorkBudget,
) -> Result<BuiltinDeclaration> {
    budget.charge(
        Resource::EmittedBytes,
        statement
            .text
            .len()
            .saturating_add(origin.path.as_os_str().len()),
    )?;
    let normalized = normalize_nbsp(&statement.text);
    let declaration = std::str::from_utf8(normalized.as_deref().unwrap_or(&statement.text))
        .context("built-in source encoding")
        .and_then(|text| parse(text, origin))
        .map_err(|error| {
            reject(
                origin,
                Feature::SpecialDevice,
                &format!("invalid built-in declaration: {error:#}"),
            )
        })?;
    budget.charge(
        Resource::GeneratedNodes,
        1usize.saturating_add(declaration.layout.port_count()),
    )?;
    Ok(declaration)
}

/// Inspect specialized built-in declarations in the selected linked graph.
/// This does not resolve family-specific pin roles or authorize simulation.
///
/// # Errors
/// Malformed source declarations, missing provenance, or exhausted work budget.
pub fn builtin_devices(
    linked: &LinkedSource,
    kind: RootKind,
    budget: &WorkBudget,
) -> Result<Vec<BuiltinDeclaration>> {
    super::source_declarations::inspect(linked, kind, budget, is_declaration, parse_statement)
}

pub(super) fn reject_unqualified(
    statement: &Statement,
    origin: &SourceOrigin,
    budget: &WorkBudget,
) -> Result<()> {
    if is_declaration(&statement.text) {
        let declaration = parse_statement(statement, origin, budget)?;
        let identity = match &declaration.layout {
            BuiltinLayout::Fixed { selector, .. } => {
                format!("{} selector {selector}", declaration.instance)
            }
            BuiltinLayout::Transformer { .. } => declaration.instance,
        };
        return Err(reject(
            origin,
            Feature::SpecialDevice,
            &format!("{identity} requires a qualified native physical or event kernel"),
        ));
    }
    Ok(())
}
