//! Occurrence-bound transformer source attributes, independent of execution.
use super::{BuiltinDeclaration, BuiltinLayout, TransformerWinding};
use crate::{
    lexical::waveform_tokens,
    param_expression::{SpiceExpression, SpiceExpressionContext},
    qspice::{Feature, numeric, reject},
};
use anyhow::{Context, Result, ensure};
use model_preprocess_command::{Resource, WorkBudget};
use std::{collections::BTreeMap, ops::Range};

/// Documented scalar transformer attributes (aliases share one identity).
#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
pub enum TransformerParameter {
    /// Primary shunt capacitance, C or CPAR.
    Capacitance,
    /// Current defining the saturation fraction.
    SaturationCurrent,
    /// Coupling factor, alternate leakage specification.
    Coupling,
    /// Primary magnetizing inductance.
    Inductance,
    /// Leakage inductance, LEAK or LLEAK.
    Leakage,
    /// Asymptotic saturated inductance.
    SaturatedInductance,
    /// Insulation resistance to primary.
    HipotResistance,
    /// Primary parallel resistance.
    ParallelResistance,
    /// Resistance in parallel with leakage inductance.
    LeakageParallelResistance,
    /// Primary series resistance.
    SeriesResistance,
    /// Fractional inductance at the specified saturation current.
    SaturationFraction,
}

impl TransformerParameter {
    fn parse(name: &str) -> Result<Self> {
        Ok(match name.to_ascii_lowercase().as_str() {
            "c" | "cpar" => Self::Capacitance,
            "isat" => Self::SaturationCurrent,
            "k" => Self::Coupling,
            "l" => Self::Inductance,
            "leak" | "lleak" => Self::Leakage,
            "lsat" => Self::SaturatedInductance,
            "rhipot" => Self::HipotResistance,
            "rpar" => Self::ParallelResistance,
            "rparleak" => Self::LeakageParallelResistance,
            "rser" => Self::SeriesResistance,
            "satfrac" => Self::SaturationFraction,
            _ => anyhow::bail!("unqualified transformer attribute {name}"),
        })
    }
}

/// Compiled source transformer recipe.
///
/// Expressions resolve in each electrical occurrence. This type preserves the
/// physical attributes but does not by itself admit a numerical device law.
#[derive(Clone, Debug)]
pub struct TransformerRecipe<'a> {
    declaration: &'a BuiltinDeclaration,
    windings: &'a [TransformerWinding],
    turns: Vec<SpiceExpression>,
    parameters: BTreeMap<TransformerParameter, SpiceExpression>,
}

/// Ordered winding with its occurrence-resolved signed turns.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BoundTransformerWinding<'a> {
    /// Original source terminals in positive/negative order.
    pub terminals: &'a TransformerWinding,
    /// Absolute signed number of turns, not normalized to the primary.
    pub turns: f64,
}

/// Occurrence-specific transformer parameters before physical preparation.
#[derive(Clone, Debug, PartialEq)]
pub struct BoundTransformer<'a> {
    /// Winding order and polarity remain intact.
    pub windings: Vec<BoundTransformerWinding<'a>>,
    /// Explicit scalar attributes; missing values retain their absent state.
    pub parameters: BTreeMap<TransformerParameter, f64>,
}

impl<'a> TransformerRecipe<'a> {
    /// Original source identity and provenance.
    #[must_use = "source identity and provenance are needed to bind this recipe"]
    pub const fn declaration(&self) -> &'a BuiltinDeclaration {
        self.declaration
    }

    /// Evaluate parameters independently for one electrical occurrence.
    /// # Errors
    /// Undefined or invalid parameters, zero/nonfinite turns, or work limit.
    pub fn resolve(
        &self,
        context: &mut impl SpiceExpressionContext,
        budget: &WorkBudget,
    ) -> Result<BoundTransformer<'a>> {
        self.evaluate(context, budget)
            .map_err(|error| source_error(self.declaration, &error))
    }

    fn evaluate(
        &self,
        context: &mut impl SpiceExpressionContext,
        budget: &WorkBudget,
    ) -> Result<BoundTransformer<'a>> {
        budget.charge(
            Resource::GeneratedNodes,
            self.windings.len().saturating_add(self.parameters.len()),
        )?;
        let windings = self
            .windings
            .iter()
            .enumerate()
            .map(|(index, terminals)| {
                let turns = self
                    .turns
                    .get(index)
                    .map_or_else(|| Ok(1.), |expr| expr.evaluate_with_budget(context, budget))
                    .with_context(|| format!("winding {} turns", index + 1))?;
                ensure!(
                    turns.is_finite() && turns != 0.,
                    "winding turns must be finite and nonzero"
                );
                Ok(BoundTransformerWinding { terminals, turns })
            })
            .collect::<Result<Vec<_>>>()?;
        let parameters = self
            .parameters
            .iter()
            .map(|(&key, expr)| {
                let value = expr
                    .evaluate_with_budget(context, budget)
                    .with_context(|| format!("transformer parameter {key:?}"))?;
                Ok((key, value))
            })
            .collect::<Result<BTreeMap<_, _>>>()?;
        Ok(BoundTransformer {
            windings,
            parameters,
        })
    }
}

fn source_error(declaration: &BuiltinDeclaration, error: &anyhow::Error) -> anyhow::Error {
    reject(
        &declaration.origin,
        Feature::ModelLaw,
        &format!("{}: {error:#}", declaration.instance),
    )
}

/// Source assignment selection precedes expression compilation: omitted turns
/// are one, extra list elements are unused, and a later assignment replaces
/// the entire earlier list. Scalar attributes consume their first value.
struct Assignments {
    turns: Range<usize>,
    parameters: BTreeMap<TransformerParameter, usize>,
}

impl Assignments {
    fn select(text: &str, fields: &[Range<usize>], count: usize) -> Result<Self> {
        let field = |index: usize| fields.get(index).map(|range| &text[range.clone()]);
        let mut selected = Self {
            turns: 0..0,
            parameters: BTreeMap::new(),
        };
        let mut index = 0;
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
            if name.eq_ignore_ascii_case("turns") {
                selected.turns = start..index.min(start.saturating_add(count));
            } else {
                ensure!(
                    start < index,
                    "missing value for transformer attribute {name}"
                );
                selected
                    .parameters
                    .insert(TransformerParameter::parse(name)?, start);
            }
        }
        Ok(selected)
    }
}

impl BuiltinDeclaration {
    /// Compile the winding list and scalar transformer attributes.
    ///
    /// The caller still owns source identity and electrical admission. Unknown
    /// physical attributes remain explicit diagnostics, not silent defaults.
    /// # Errors
    /// Incorrect declaration class, malformed attributes, invalid expression,
    /// unqualified parameter name or exhausted work budget.
    pub fn transformer_recipe(&self, budget: &WorkBudget) -> Result<TransformerRecipe<'_>> {
        let BuiltinLayout::Transformer { windings } = &self.layout else {
            return Err(reject(
                &self.origin,
                Feature::SpecialDevice,
                "not a transformer declaration",
            ));
        };
        self.compile_transformer(windings, budget)
            .map_err(|error| source_error(self, &error))
    }

    fn compile_transformer<'a>(
        &'a self,
        windings: &'a [TransformerWinding],
        budget: &WorkBudget,
    ) -> Result<TransformerRecipe<'a>> {
        let text = &self.parameter_text;
        budget.charge(Resource::ScannedBytes, text.len())?;
        let fields = waveform_tokens(text.as_bytes())?;
        budget.charge(Resource::GeneratedNodes, fields.len())?;
        let assignments = Assignments::select(text, &fields, windings.len())?;
        let compile = |index: usize| -> Result<SpiceExpression> {
            let raw = &text[fields[index].clone()];
            let normalized = numeric::scalar_expression(raw, &self.origin, budget)?;
            SpiceExpression::parse_with_budget(&normalized, budget)
        };
        let turns = assignments
            .turns
            .map(|index| {
                let expr = compile(index)?;
                if let Some(value) = expr.known_value(budget)? {
                    ensure!(
                        value.is_finite() && value != 0.,
                        "winding turns must be finite and nonzero"
                    );
                }
                Ok(expr)
            })
            .collect::<Result<Vec<_>>>()?;
        let parameters = assignments
            .parameters
            .into_iter()
            .map(|(key, index)| {
                let expr = compile(index)?;
                if let Some(value) = expr.known_value(budget)? {
                    ensure!(value.is_finite(), "nonfinite transformer parameter {key:?}");
                }
                Ok((key, expr))
            })
            .collect::<Result<BTreeMap<_, _>>>()?;
        Ok(TransformerRecipe {
            declaration: self,
            windings,
            turns,
            parameters,
        })
    }
}
