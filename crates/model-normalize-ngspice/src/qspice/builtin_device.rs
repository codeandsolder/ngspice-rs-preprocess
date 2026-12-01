//! Source-only specialized built-in declarations, before physical binding.
use super::{Feature, numeric, reject};
use crate::{
    lexical::{Statement, normalize_nbsp, tokens},
    linked_source::{LinkedSource, RootKind, SourceOrigin},
    param_expression::{SpiceExpression, SpiceExpressionContext},
};
use anyhow::{Context, Result, ensure};
use model_preprocess_command::{Resource, WorkBudget};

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

/// Explicit ideal winding recipe.
///
/// Static turns expressions are retained until the enclosing electrical
/// occurrence supplies its parameter values. This is source binding, not
/// admission of other built-ins or transformer magnetizing/parasitic options.
#[derive(Clone, Debug)]
pub struct IdealTransformerRecipe<'a> {
    declaration: &'a BuiltinDeclaration,
    windings: &'a [TransformerWinding],
    turns: Vec<SpiceExpression>,
}

/// One source winding paired with its occurrence-resolved signed turns.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BoundTransformerWinding<'a> {
    /// Original ordered terminals.
    pub terminals: &'a TransformerWinding,
    /// Turns evaluated in the electrical occurrence.
    pub turns: f64,
}

impl<'a> IdealTransformerRecipe<'a> {
    /// Original source identity and provenance.
    #[must_use = "source identity and provenance are needed to bind this recipe"]
    pub const fn declaration(&self) -> &'a BuiltinDeclaration {
        self.declaration
    }

    /// Resolve once per electrical occurrence, not per source declaration.
    /// # Errors
    /// Undefined or invalid parameters, zero/nonfinite turns, or work limit.
    pub fn resolve_windings(
        &self,
        context: &mut impl SpiceExpressionContext,
        budget: &WorkBudget,
    ) -> Result<Vec<BoundTransformerWinding<'a>>> {
        self.evaluate_turns(context, budget).map_err(|error| {
            reject(
                &self.declaration.origin,
                Feature::ModelLaw,
                &format!("{}: {error:#}", self.declaration.instance),
            )
        })
    }

    fn evaluate_turns(
        &self,
        context: &mut impl SpiceExpressionContext,
        budget: &WorkBudget,
    ) -> Result<Vec<BoundTransformerWinding<'a>>> {
        budget.charge(Resource::GeneratedNodes, self.turns.len())?;
        let values = self
            .turns
            .iter()
            .zip(self.windings)
            .enumerate()
            .map(|(index, (turn, terminals))| {
                let value = turn
                    .evaluate_with_budget(context, budget)
                    .with_context(|| format!("winding {} turns", index + 1))?;
                ensure!(
                    value.is_finite() && value != 0.,
                    "winding turns must be finite and nonzero"
                );
                Ok(BoundTransformerWinding {
                    terminals,
                    turns: value,
                })
            })
            .collect::<Result<Vec<_>>>()?;
        let primary = values
            .first()
            .context("missing primary winding turns")?
            .turns;
        ensure!(
            values.iter().all(|turn| {
                let ratio = turn.turns / primary;
                ratio.is_finite() && ratio != 0.
            }),
            "winding turns ratio is not representable"
        );
        Ok(values)
    }
}

impl BuiltinDeclaration {
    /// Bind the explicitly specified turns of a documented ideal transformer.
    /// Unknown physical attributes are not ignored; a different physical
    /// binding is needed for nonideal magnetizing, loss or leakage laws.
    /// The caller still owns source identity, reference and electrical
    /// admission; this method does not enable execution in normalization.
    /// # Errors
    /// Incorrect declaration class, malformed or duplicate attributes,
    /// unqualified physical options, invalid turns expression or work limit.
    pub fn ideal_transformer_recipe(
        &self,
        budget: &WorkBudget,
    ) -> Result<IdealTransformerRecipe<'_>> {
        let BuiltinLayout::Transformer { windings } = &self.layout else {
            return Err(reject(
                &self.origin,
                Feature::SpecialDevice,
                "not a transformer declaration",
            ));
        };
        let turns = self
            .parse_ideal_turns(windings.len(), budget)
            .map_err(|error| {
                reject(
                    &self.origin,
                    Feature::ModelLaw,
                    &format!("{}: {error:#}", self.instance),
                )
            })?;
        Ok(IdealTransformerRecipe {
            declaration: self,
            windings,
            turns,
        })
    }

    fn parse_ideal_turns(&self, count: usize, budget: &WorkBudget) -> Result<Vec<SpiceExpression>> {
        let text = &self.parameter_text;
        budget.charge(Resource::ScannedBytes, text.len())?;
        let fields = tokens(text.as_bytes())?;
        budget.charge(Resource::GeneratedNodes, fields.len())?;
        let field = |index: usize| fields.get(index).map(|range| &text[range.clone()]);
        let mut turns = None;
        let mut index = 0;
        // Attribute boundaries are explicit key/equal pairs. Balanced
        // grouped expressions stay one field, including equality inside a
        // group. Preserve winding order and never conflate duplicate keys.
        while let Some(name) = field(index) {
            ensure!(
                field(index + 1) == Some("="),
                "expected transformer attribute assignment: {name}"
            );
            index += 2;
            let start = index;
            while field(index).is_some() && field(index + 1) != Some("=") {
                index += 1;
            }
            ensure!(
                start < index,
                "missing value for transformer attribute {name}"
            );
            ensure!(
                name.eq_ignore_ascii_case("turns"),
                "transformer attribute {name} requires a qualified physical law"
            );
            ensure!(turns.is_none(), "duplicate transformer turns assignment");
            ensure!(
                index - start == count,
                "expected {count} turns expressions, got {}",
                index - start
            );
            let expressions = fields[start..index]
                .iter()
                .map(|range| {
                    let normalized =
                        numeric::scalar_expression(&text[range.clone()], &self.origin, budget)?;
                    let expression = SpiceExpression::parse_with_budget(&normalized, budget)?;
                    if let Some(value) = expression.known_value(budget)? {
                        ensure!(
                            value.is_finite() && value != 0.,
                            "winding turns must be finite and nonzero"
                        );
                    }
                    Ok(expression)
                })
                .collect::<Result<Vec<_>>>()?;
            turns = Some(expressions);
        }
        turns.context("explicit turns required for the ideal transformer binding")
    }
}

pub(crate) fn is_declaration(text: &[u8]) -> bool {
    std::str::from_utf8(text).is_ok_and(|text| {
        let text = text.trim_start();
        BuiltinClass::from_statement(text.as_bytes()).is_some() || text.starts_with('×')
    })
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
