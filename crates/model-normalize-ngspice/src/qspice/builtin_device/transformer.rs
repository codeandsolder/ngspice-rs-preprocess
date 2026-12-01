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

/// Finite core and the independently qualified passive transformer topology.
///
/// All coefficients are source-resolved physical values, not global solver
/// tolerances. The positive terminal of each non-reference winding has an
/// insulation conductance to the positive terminal of winding zero. The
/// capacitance is across the external primary. The series branch precedes
/// the core and its magnetizing shunt.
#[derive(Clone, Debug, PartialEq)]
pub struct PhysicalTransformer<'a> {
    /// Effective signed turns, including coupling polarity.
    pub windings: Vec<BoundTransformerWinding<'a>>,
    /// Adjacent normalized-voltage constraint resistance, in ohms.
    pub edge_resistance: f64,
    /// Differential shunt conductance of each core winding.
    pub winding_shunt_conductance: f64,
    /// External primary shunt capacitance in farads.
    pub capacitance: f64,
    /// Insulation conductance from each secondary positive to primary positive.
    pub insulation_conductance: f64,
    /// Series primary branch, absent for a direct connection.
    pub series: Option<SeriesWinding>,
    /// Magnetizing branch across the internal primary, absent for infinite L.
    pub magnetization: Option<Magnetization>,
}

/// Series primary R-L branch with a conductance across the entire branch.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SeriesWinding {
    /// Series resistance in ohms.
    pub resistance: f64,
    /// Leakage inductance in henries.
    pub inductance: f64,
    /// Conductance in parallel with both series elements.
    pub parallel_conductance: f64,
}

/// Magnetizing flux law and its parallel conductance.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Magnetization {
    /// Zero-current differential inductance.
    pub inductance: f64,
    /// Explicit nonlinear saturation, absent for a linear inductor.
    pub saturation: Option<Saturation>,
    /// Conductance across the magnetizing branch (may be signed).
    pub parallel_conductance: f64,
}

/// Parameters of a smooth monotonic flux law.
///
/// With zero-current inductance `L` and current `i`, the flux is
/// `Lsat*i + (L-Lsat)*I0*atan(i/I0)`. Its differential inductance is
/// `Lsat + (L-Lsat)/(1+(i/I0)^2)`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Saturation {
    /// Asymptotic positive differential inductance, Lsat.
    pub inductance: f64,
    /// Positive current scale, I0, derived from ISAT and SATFRAC.
    pub knee_current: f64,
}

fn conductance(resistance: f64) -> Result<f64> {
    if resistance == 0. {
        return Ok(0.);
    }
    let value = resistance.recip();
    ensure!(
        value.is_finite() && value != 0.,
        "unrepresentable transformer conductance"
    );
    Ok(value)
}

impl BoundTransformer<'_> {
    fn parameter(&self, parameter: TransformerParameter) -> f64 {
        self.parameters.get(&parameter).copied().unwrap_or(0.)
    }

    fn saturation(&self, inductance: f64) -> Result<Option<Saturation>> {
        use TransformerParameter as P;
        let saturation_current = self.parameter(P::SaturationCurrent);
        if saturation_current <= 0. {
            return Ok(None);
        }
        let saturated_inductance = self.parameter(P::SaturatedInductance);
        let saturated_inductance = if saturated_inductance > 0. {
            saturated_inductance
        } else {
            0.1 * inductance
        };
        let fraction = self.parameter(P::SaturationFraction);
        let fraction = if fraction > 0. { fraction } else { 0.7 };
        // SATFRAC >= 1 can yield a nonfinite or singular differential law.
        // Do not admit it as a different, silently clamped physical model.
        let relative = saturated_inductance / inductance;
        ensure!(
            saturated_inductance.is_finite()
                && saturated_inductance > 0.
                && relative < fraction
                && fraction < 1.,
            "transformer saturation requires 0 < LSAT/L < SATFRAC < 1"
        );
        let knee_current =
            saturation_current * ((fraction - relative).sqrt() / (1. - fraction).sqrt());
        ensure!(
            knee_current.is_finite() && knee_current > 0.,
            "unrepresentable transformer saturation current scale"
        );
        Ok(Some(Saturation {
            inductance: saturated_inductance,
            knee_current,
        }))
    }

    fn series(&self, inductance: f64, coupling: f64) -> Result<Option<SeriesWinding>> {
        use TransformerParameter as P;
        let mut leakage = self.parameter(P::Leakage).max(0.);
        let magnitude = coupling.abs();
        if magnitude > 0. && magnitude < 1. {
            ensure!(leakage == 0., "specify leakage with LEAK or K, not both");
            ensure!(
                inductance > 0.,
                "non-unit coupling requires positive magnetizing L"
            );
            leakage = inductance * (1. - magnitude) * (1. + magnitude);
            ensure!(
                leakage.is_finite() && leakage > 0.,
                "unrepresentable transformer leakage inductance"
            );
        }
        let resistance = if inductance > 0. {
            self.parameter(P::SeriesResistance).max(0.)
        } else {
            0.
        };
        if resistance == 0. && leakage == 0. {
            return Ok(None);
        }
        let parallel_resistance = self.parameter(P::LeakageParallelResistance);
        let parallel_conductance = if parallel_resistance > 0. {
            conductance(parallel_resistance)?
        } else if leakage > 0. {
            // Independent terminal measurements establish this constant
            // default damping, including across different AC sweep limits.
            (1e-12 / std::f64::consts::TAU) / leakage
        } else {
            0.
        };
        ensure!(
            parallel_conductance.is_finite() && (leakage == 0. || parallel_conductance > 0.),
            "unrepresentable transformer leakage damping"
        );
        Ok(Some(SeriesWinding {
            resistance,
            inductance: leakage,
            parallel_conductance,
        }))
    }
}

impl<'a> BoundTransformer<'a> {
    fn prepare(mut self) -> Result<PhysicalTransformer<'a>> {
        use TransformerParameter as P;
        let inductance = self.parameter(P::Inductance);
        let coupling = self.parameter(P::Coupling);
        let series = self.series(inductance, coupling)?;
        let magnetization = if inductance > 0. {
            Some(Magnetization {
                inductance,
                saturation: self.saturation(inductance)?,
                parallel_conductance: conductance(self.parameter(P::ParallelResistance))?,
            })
        } else {
            None
        };
        let capacitance = self.parameter(P::Capacitance).max(0.);
        let insulation_conductance = conductance(self.parameter(P::HipotResistance).max(0.))?;
        // Negative coupling reverses the relative polarity of all secondary
        // windings, including when |K| >= 1 and there is no derived leakage.
        // Reversing the primary alone is electrically equivalent to reversing
        // all secondaries because the core law is invariant to global sign.
        if coupling < 0. {
            self.windings[0].turns = -self.windings[0].turns;
        }
        let edges = u32::try_from(self.windings.len() - 1)
            .context("transformer winding count exceeds qualified dimensions")?;
        Ok(PhysicalTransformer {
            windings: self.windings,
            edge_resistance: 1e-9 / f64::from(edges),
            winding_shunt_conductance: 1e-9,
            capacitance,
            insulation_conductance,
            series,
            magnetization,
        })
    }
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

    /// Bind source parameters to the qualified finite core and passive topology.
    /// # Errors
    /// Invalid occurrence expression or nonrepresentable physical parameters;
    /// saturation laws outside the qualified monotonic domain.
    pub fn resolve_physical(
        &self,
        context: &mut impl SpiceExpressionContext,
        budget: &WorkBudget,
    ) -> Result<PhysicalTransformer<'a>> {
        self.evaluate(context, budget)
            .and_then(BoundTransformer::prepare)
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
