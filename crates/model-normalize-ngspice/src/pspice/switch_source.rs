//! Source switch classification and short-transition declaration binding.
//!
//! The `PSpice` Reference Guide 16.6, pp. 309–311 and 325–328, distinguishes
//! continuous log-resistance interpolation from short-transition switches.
//! TD shifts the transition; it is not a finite transition duration.

use super::{
    digital_source::{Capture, Located, Location},
    scope::{Scopes, charge_card},
    temperature,
};
use crate::{
    IdentifierAllocator,
    model_card::{ModelCard, ModelParameter, parse_spice_constant, positional_prefix},
};
use anyhow::{Context, Result, ensure};
use model_preprocess_command::{Resource, WorkBudget};
use serde::Serialize;
use std::collections::{BTreeMap, BTreeSet};

#[derive(Clone, Copy)]
pub(super) enum SwitchLaw {
    ThresholdVoltage,
    ThresholdCurrent,
    ContinuousVoltage,
    ContinuousCurrent,
}

impl SwitchLaw {
    fn classify<'a>(
        family: &str,
        fields: impl Iterator<Item = &'a ModelParameter> + Clone,
    ) -> Result<Option<Self>> {
        let voltage = family.eq_ignore_ascii_case("vswitch");
        if !voltage && !family.eq_ignore_ascii_case("iswitch") {
            return Ok(None);
        }
        let (threshold, hysteresis, on, off) = if voltage {
            ("vt", "vh", "von", "voff")
        } else {
            ("it", "ih", "ion", "ioff")
        };
        let has = |names: &[&str]| {
            fields.clone().any(|field| {
                names
                    .iter()
                    .any(|name| field.name.eq_ignore_ascii_case(name))
            })
        };
        let discrete = has(&[threshold, hysteresis, "td"]);
        let continuous = has(&[on, off]);
        ensure!(
            !(discrete && continuous),
            "PSpice switch cannot mix threshold and continuous laws"
        );
        let allowed: &[&str] = if discrete {
            &[threshold, hysteresis, "ron", "roff", "td"]
        } else {
            &[on, off, "ron", "roff"]
        };
        for field in fields {
            ensure!(
                allowed
                    .iter()
                    .any(|name| field.name.eq_ignore_ascii_case(name))
                    && field.expression.is_some(),
                "unsupported PSpice switch parameter {}",
                field.name
            );
        }
        Ok(Some(match (voltage, discrete) {
            (true, true) => Self::ThresholdVoltage,
            (false, true) => Self::ThresholdCurrent,
            (true, false) => Self::ContinuousVoltage,
            (false, false) => Self::ContinuousCurrent,
        }))
    }
}

/// Source-selected switch law and effective model in its declaration scope.
struct SwitchModel {
    law: SwitchLaw,
    card: ModelCard,
}

pub(super) struct SwitchAlias {
    pub(super) name: String,
    pub(super) expression: String,
}

/// Unique generated parameter bindings for inherited expressions. A model
/// derived in a different lexical scope reads the alias in the declaring
/// scope instead of reinterpreting a base expression in the child scope.
#[derive(Default)]
pub(super) struct SwitchModels {
    models: BTreeMap<usize, SwitchModel>,
    aliases: BTreeMap<usize, Vec<SwitchAlias>>,
}

impl SwitchModels {
    pub(super) fn collect(scopes: &Scopes, identifiers: &mut IdentifierAllocator) -> Result<Self> {
        let mut result = Self::default();
        let mut names = BTreeMap::<(usize, String), String>::new();
        for (line, family) in scopes.model_declarations() {
            if !family.eq_ignore_ascii_case("vswitch") && !family.eq_ignore_ascii_case("iswitch") {
                continue;
            }
            let chain = scopes.model_chain(line)?;
            let target = chain.last().context("missing PSpice switch model")?;
            ensure!(
                chain
                    .iter()
                    .all(|model| model.card.family.eq_ignore_ascii_case(family)),
                "PSpice switch inheritance changes model family"
            );
            let fields = chain.iter().flat_map(|layer| layer.card.parameters.iter());
            let law = SwitchLaw::classify(family, fields)?.context("missing switch law")?;
            let mut effective = Vec::new();
            let mut seen = BTreeSet::new();
            for layer in chain.iter().rev() {
                charge_card(&layer.card, scopes.budget())?;
                for field in layer.card.parameters.iter().rev() {
                    let key = field.name.to_ascii_lowercase();
                    if !seen.insert(key.clone()) {
                        continue;
                    }
                    let mut field = field.clone();
                    let raw = field
                        .expression
                        .as_deref()
                        .context("missing switch field")?;
                    if layer.scope != target.scope
                        && parse_spice_constant(temperature::expression(raw)).is_err()
                    {
                        let source = layer.card.source_line;
                        let alias = (source, key);
                        let name = if let Some(name) = names.get(&alias) {
                            name.clone()
                        } else {
                            let name = String::from_utf8(
                                identifiers
                                    .fresh(format!("__ps_sw_{source}_{}", alias.1).as_bytes())?,
                            )?;
                            result.aliases.entry(source).or_default().push(SwitchAlias {
                                name: name.clone(),
                                expression: raw.to_owned(),
                            });
                            names.insert(alias, name.clone());
                            name
                        };
                        field.expression = Some(format!("{{{name}}}"));
                    }
                    effective.push(field);
                }
            }
            effective.reverse();
            let mut card = target.card.clone();
            card.parameters = effective;
            result.models.insert(line, SwitchModel { law, card });
        }
        Ok(result)
    }

    pub(super) fn law(&self, line: usize) -> Option<SwitchLaw> {
        self.models.get(&line).map(|model| model.law)
    }

    pub(super) fn card(&self, line: usize, budget: &WorkBudget) -> Result<Option<ModelCard>> {
        self.models
            .get(&line)
            .map(|model| {
                charge_card(&model.card, budget)?;
                Ok(model.card.clone())
            })
            .transpose()
    }

    pub(super) fn take_aliases(&mut self, line: usize) -> Vec<SwitchAlias> {
        self.aliases.remove(&line).unwrap_or_default()
    }
}

/// A symbolic delay must be bound per candidate; it cannot be assumed zero.
fn needs_delayed_kernel<'a>(fields: impl DoubleEndedIterator<Item = &'a ModelParameter>) -> bool {
    fields
        .rev()
        .find(|field| field.name.eq_ignore_ascii_case("td"))
        .is_some_and(|field| {
            field.expression.as_deref().is_none_or(|value| {
                !matches!(
                    parse_spice_constant(temperature::expression(value)),
                    Ok(0.0)
                )
            })
        })
}

/// A differential voltage control or signed controlling branch current.
#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum ControlConnection {
    /// Voltage positive minus negative, with the source GMIN control shunt.
    Voltage {
        /// Positive control node.
        positive: String,
        /// Negative control node.
        negative: String,
    },
    /// Signed current through the named voltage-source branch.
    Current {
        /// Controlling branch name.
        branch: String,
    },
}

/// A short-transition switch declaration, including zero delay, and all its lexical model layers.
/// Transport timing is independently measured; native delivery is qualified separately.
#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct ThresholdSwitchDeclaration {
    /// Original source device identifier.
    pub name: String,
    /// Instance declaration address.
    pub location: Location,
    /// Conducting terminal pair, positive then negative.
    pub terminals: [String; 2],
    /// Control connection, preserving orientation.
    pub control: ControlConnection,
    /// Base-to-derived model declarations with individual lexical scopes.
    pub models: Vec<Located<ModelCard>>,
}

/// Resolved physical parameters for the threshold-parameterized switch law.
/// The native event kernel owns accepted state, queued transitions and delivery.
#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
pub struct BoundThreshold {
    /// On resistance in ohms.
    pub ron: f64,
    /// Off resistance in ohms.
    pub roff: f64,
    /// Signed threshold in volts or amperes according to control connection.
    pub threshold: f64,
    /// Hysteresis in the same control units.
    pub hysteresis: f64,
    /// Transition delay in seconds (not slew time).
    pub delay: f64,
}

/// Occurrence-local physical law selected by the resolved hysteresis sign.
#[derive(Clone, Copy, Debug, PartialEq, Serialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum ResolvedThresholdLaw {
    /// A discrete switch with source-specific DC and transient boundary rules.
    Transport {
        /// Threshold minus nonnegative hysteresis.
        lower: f64,
        /// Threshold plus nonnegative hysteresis.
        upper: f64,
        /// Transport propagation delay in seconds.
        delay: f64,
    },
    /// Negative voltage hysteresis selects continuous cubic log resistance.
    Continuous {
        /// Control at the off-resistance boundary.
        off: f64,
        /// Control at the on-resistance boundary.
        on: f64,
    },
}

impl BoundThreshold {
    /// Select the physical law after expression binding. Negative voltage
    /// hysteresis uses the existing continuous switch law; TD is not applied
    /// to that law. Comparison and event history belong to the native kernel.
    ///
    /// # Errors
    /// Nonfinite or overflowing threshold coordinates or invalid delay.
    pub fn law(self) -> Result<ResolvedThresholdLaw> {
        let plus = self.threshold + self.hysteresis;
        let minus = self.threshold - self.hysteresis;
        ensure!(
            plus.is_finite() && minus.is_finite(),
            "nonfinite PSpice transition boundary"
        );
        ensure!(
            self.delay.is_finite() && self.delay >= 0.,
            "invalid PSpice switch delay"
        );
        if self.hysteresis < 0. {
            Ok(ResolvedThresholdLaw::Continuous {
                off: plus,
                on: minus,
            })
        } else {
            Ok(ResolvedThresholdLaw::Transport {
                lower: minus,
                upper: plus,
                delay: self.delay,
            })
        }
    }
}

impl ThresholdSwitchDeclaration {
    /// Whether the declared delay is nonzero or requires expression binding.
    /// This does not select the physical law before signed hysteresis binds.
    #[must_use = "a declared delay must be preserved until candidate binding"]
    pub fn has_nonzero_or_symbolic_delay(&self) -> bool {
        needs_delayed_kernel(
            self.models
                .iter()
                .flat_map(|model| model.declaration.parameters.iter()),
        )
    }

    /// Resolve effective parameters in the scopes of their declarations.
    ///
    /// Preserve signed hysteresis and delay independently of analysis policy.
    /// The 17.2 reference witnesses distinguish DC from transient threshold
    /// behavior and establish transport delivery; binding does not simulate it.
    ///
    /// # Errors
    /// Missing model, invalid/nonfinite parameters or exhausted budget.
    pub fn bind(
        &self,
        mut resolve: impl FnMut(&Location, &ModelParameter) -> Result<f64>,
        budget: &WorkBudget,
    ) -> Result<BoundThreshold> {
        ensure!(
            !self.models.is_empty(),
            "missing effective PSpice switch model"
        );
        let fields = self.models.iter().rev().flat_map(|model| {
            model
                .declaration
                .parameters
                .iter()
                .rev()
                .map(|field| (&model.location, field))
        });
        let mut number = |name: &str, default| {
            for (location, field) in fields.clone() {
                budget.charge(Resource::EvaluationSteps, 1)?;
                if field.name.eq_ignore_ascii_case(name) {
                    let value = resolve(location, field).with_context(|| {
                        format!("PSpice switch field {} at {location:?}", field.name)
                    })?;
                    ensure!(
                        value.is_finite(),
                        "nonfinite PSpice switch field {}",
                        field.name
                    );
                    return Ok(value);
                }
            }
            Ok(default)
        };
        let (threshold, hysteresis) = match self.control {
            ControlConnection::Voltage { .. } => ("vt", "vh"),
            ControlConnection::Current { .. } => ("it", "ih"),
        };
        let bound = BoundThreshold {
            ron: number("ron", 1.)?,
            roff: number("roff", 1e12)?,
            threshold: number(threshold, 0.)?,
            hysteresis: number(hysteresis, 0.)?,
            delay: number("td", 0.)?,
        };
        ensure!(
            bound.ron > 0. && bound.roff > 0.,
            "nonpositive PSpice switch resistance"
        );
        ensure!(bound.delay >= 0., "negative PSpice switch delay");
        ensure!(
            !matches!(self.control, ControlConnection::Current { .. }) || bound.hysteresis >= 0.,
            "negative PSpice current-switch hysteresis"
        );
        let _ = bound.law()?;
        Ok(bound)
    }
}

impl Capture<'_> {
    pub(super) fn threshold_switch(
        &self,
        text: &str,
        line: usize,
        last_line: usize,
    ) -> Result<Option<ThresholdSwitchDeclaration>> {
        let (positions, tail) = positional_prefix(text);
        let fields = positions
            .iter()
            .map(|(field, _)| *field)
            .collect::<Vec<_>>();
        let name = fields.first().context("missing PSpice switch name")?;
        let voltage_instance = name.starts_with(['s', 'S']);
        let index = if voltage_instance { 5 } else { 4 };
        let Some(model_name) = fields.get(index) else {
            return Ok(None);
        };
        let scope = self.scopes.scope(line)?;
        let Some(model_line) = self
            .scopes
            .find_model(scope, &model_name.to_ascii_lowercase())?
        else {
            return Ok(None);
        };
        if !self.scopes.is_pspice_model(model_line) {
            return Ok(None);
        }
        let chain = self.scopes.model_chain(model_line)?;
        let root = chain.first().context("empty PSpice switch model chain")?;
        let family = root.card.family.as_str();
        if !family.eq_ignore_ascii_case("vswitch") && !family.eq_ignore_ascii_case("iswitch") {
            return Ok(None);
        }
        ensure!(
            chain
                .iter()
                .all(|model| model.card.family.eq_ignore_ascii_case(family)),
            "PSpice switch inheritance changes model family"
        );
        let fields_iter = chain.iter().flat_map(|model| model.card.parameters.iter());
        let Some(law) = SwitchLaw::classify(family, fields_iter)? else {
            return Ok(None);
        };
        if !matches!(
            law,
            SwitchLaw::ThresholdVoltage | SwitchLaw::ThresholdCurrent
        ) {
            return Ok(None);
        }
        ensure!(
            chain.iter().all(|model| !model.conditional),
            "conditional PSpice threshold switch model requires topology binding"
        );
        let control = match (law, voltage_instance, fields.as_slice()) {
            (SwitchLaw::ThresholdVoltage, true, [_, _, _, positive, negative, _]) => {
                ControlConnection::Voltage {
                    positive: (*positive).to_owned(),
                    negative: (*negative).to_owned(),
                }
            }
            (SwitchLaw::ThresholdCurrent, false, [_, _, _, branch, _]) => {
                ControlConnection::Current {
                    branch: (*branch).to_owned(),
                }
            }
            _ => anyhow::bail!("invalid PSpice short-transition switch instance"),
        };
        ensure!(
            tail.trim().is_empty(),
            "unsupported short-transition switch instance assignment"
        );
        self.scopes.budget().charge(Resource::GeneratedNodes, 1)?;
        self.scopes
            .budget()
            .charge(Resource::EmittedBytes, text.len())?;
        let models = chain
            .into_iter()
            .map(|model| {
                charge_card(&model.card, self.scopes.budget())?;
                Ok(Located {
                    location: self.location(
                        model.card.source_line,
                        model.last_line,
                        model.scope,
                    )?,
                    declaration: model.card.clone(),
                })
            })
            .collect::<Result<Vec<_>>>()?;
        Ok(Some(ThresholdSwitchDeclaration {
            name: (*name).to_owned(),
            location: self.location(line, last_line, scope)?,
            terminals: [fields[1].to_owned(), fields[2].to_owned()],
            control,
            models,
        }))
    }
}
