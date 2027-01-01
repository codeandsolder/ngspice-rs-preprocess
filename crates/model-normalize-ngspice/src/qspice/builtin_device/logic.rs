//! Occurrence binding for measured combinational logic declarations.
use super::{
    BuiltinClass, BuiltinDeclaration, BuiltinLayout, BuiltinPort,
    attributes::{StaticValue, assignments, source_error},
};
use crate::{
    lexical::waveform_tokens,
    param_expression::SpiceExpressionContext,
    qspice::{Feature, reject},
};
use anyhow::{Context, Result, ensure};
use model_kernel_mixed_signal::rail_divider::{RailConductances, RailDivider};
use model_preprocess_command::{Resource, WorkBudget};
use std::collections::BTreeMap;

/// Five-input combinational gate operation.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum GateKind {
    /// All connected inputs are high, including the empty conjunction.
    And,
    /// At least one connected input is high.
    Or,
    /// Exactly one connected input is high (source XOR).
    ExactlyOne,
}

/// Measured ordered gate terminal identities.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct GateLayout<'a> {
    /// Operation selected by the source card.
    pub kind: GateKind,
    /// Positive supply.
    pub positive_supply: &'a BuiltinPort,
    /// Negative supply.
    pub negative_supply: &'a BuiltinPort,
    /// True output (may be unused).
    pub output: &'a BuiltinPort,
    /// Complement output (may be unused).
    pub complement: &'a BuiltinPort,
    /// Ordered, optionally unassigned logic input slots.
    pub inputs: &'a [BuiltinPort; 5],
    /// Reserved source slots, not silently mapped to active ports.
    pub reserved: &'a [BuiltinPort; 7],
}

/// Source-specific gate attributes, with shared alias identities.
#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
pub enum GateParameter {
    /// Capacitance to positive rail.
    CapPositive,
    /// Capacitance to negative rail.
    CapNegative,
    /// Explicit initial output logic.
    Initial,
    /// Documented multiplicity.
    Multiplicity,
    /// Logic threshold offset from negative supply.
    Threshold,
    /// Sinking resistance.
    SinkResistance,
    /// Sourcing resistance (including ROUT alias).
    SourceResistance,
    /// Rising propagation delay (TD and TD1).
    RiseDelay,
    /// Falling propagation delay (TD2).
    FallDelay,
    /// Instance temperature.
    Temperature,
    /// Falling transition duration.
    FallTime,
    /// Rising transition duration.
    RiseTime,
    /// Explicit event tolerance.
    TimeTolerance,
    /// Minimum operating supply span.
    Undervoltage,
    /// Impedance multiplier at the midpoint of a transition.
    ImpedanceMultiplier,
}

impl GateParameter {
    fn parse(name: &str) -> Result<Self> {
        Ok(match name.to_ascii_lowercase().as_str() {
            "capvdd" => Self::CapPositive,
            "capvss" => Self::CapNegative,
            "ic" => Self::Initial,
            "m" => Self::Multiplicity,
            "ref" => Self::Threshold,
            "rsink" => Self::SinkResistance,
            "rsrc" | "rout" => Self::SourceResistance,
            "td" | "td1" => Self::RiseDelay,
            "td2" => Self::FallDelay,
            "temp" => Self::Temperature,
            "tfall" => Self::FallTime,
            "trise" => Self::RiseTime,
            "ttol" => Self::TimeTolerance,
            "uvlo" => Self::Undervoltage,
            "zmult" => Self::ImpedanceMultiplier,
            _ => anyhow::bail!("unqualified gate attribute {name}"),
        })
    }
}

/// Lexically scoped gate recipe, compiled before electrical binding.
#[derive(Clone, Debug)]
pub struct GateRecipe<'a> {
    declaration: &'a BuiltinDeclaration,
    layout: GateLayout<'a>,
    parameters: BTreeMap<GateParameter, StaticValue>,
}

/// Electrical output state. Disconnected is a finite off network, not an
/// ordinary low logic state or a perfectly open circuit.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum GateState {
    /// Output pulled toward negative supply.
    Low,
    /// Output pulled toward positive supply.
    High,
    /// Unpowered output.
    Disconnected,
}

impl GateState {
    /// Complement the Boolean state without reconnecting an off output.
    #[must_use = "the complement preserves the disconnected state"]
    pub const fn complement(self) -> Self {
        match self {
            Self::Low => Self::High,
            Self::High => Self::Low,
            Self::Disconnected => Self::Disconnected,
        }
    }
}

/// Measured timing settings for each output direction. Event scheduling,
/// interruption of ramps, and rollback belong to the solver.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GateTiming {
    /// Low-to-high delay.
    pub rise_delay: f64,
    /// High-to-low delay.
    pub fall_delay: f64,
    /// Low-to-high ramp time.
    pub rise_time: f64,
    /// High-to-low ramp time.
    pub fall_time: f64,
    /// Explicit source event tolerance, when positive.
    pub time_tolerance: Option<f64>,
}

/// Occurrence-bound output network settings.
///
/// These describe the source-specific material inputs; they do not
/// introduce solver state or electrical row identities.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GateOutput {
    /// Resistance of the fully asserted upper branch.
    pub source_resistance: f64,
    /// Resistance of the fully asserted lower branch.
    pub sink_resistance: f64,
    /// Positive rail capacitance.
    pub cap_positive: f64,
    /// Negative rail capacitance.
    pub cap_negative: f64,
    /// Mid-transition impedance multiplier.
    pub impedance_multiplier: f64,
}

impl GateOutput {
    /// Bind the common rail-divider material without source defaults in
    /// the electrical consumer.
    /// # Errors
    /// Invalid or unrepresentable material settings.
    pub fn material(self) -> Result<RailDivider> {
        Ok(RailDivider::new(
            self.source_resistance,
            self.sink_resistance,
            self.impedance_multiplier,
        )?)
    }

    /// Select the settled rail network, without materializing electrical rows.
    /// # Errors
    /// Invalid material or configured off conductance.
    pub fn settled(self, state: GateState, gmin: f64) -> Result<RailConductances> {
        match state {
            GateState::High => Ok(self.material()?.at(1.)?),
            GateState::Low => Ok(self.material()?.at(0.)?),
            GateState::Disconnected => Self::disconnected(gmin),
        }
    }

    /// Resolve the measured power-down conductances from configured gmin.
    /// Both branches retain thermal noise; capacitance remains connected.
    /// # Errors
    /// Invalid or unrepresentable configured conductance.
    pub fn disconnected(gmin: f64) -> Result<RailConductances> {
        ensure!(
            gmin.is_finite() && gmin >= 0. && (5. * gmin).is_finite(),
            "invalid gate off conductance"
        );
        Ok(RailConductances::new(0.1 * gmin, 5. * gmin)?)
    }
}

/// Resolved source gate, without accepted or trial event history.
#[derive(Clone, Debug, PartialEq)]
pub struct BoundGate<'a> {
    /// Measured source terminals.
    pub layout: GateLayout<'a>,
    /// Explicit source attributes, including documented no-op attributes.
    pub parameters: BTreeMap<GateParameter, f64>,
    /// Prepared rail output settings.
    pub output: GateOutput,
    /// Prepared timing settings.
    pub timing: GateTiming,
    /// Optional explicit initial state, before receiving live inputs.
    pub initial: Option<bool>,
    /// Explicit threshold offset; otherwise supply midpoint.
    pub threshold: Option<f64>,
    /// Minimum allowed supply voltage.
    pub minimum_supply: f64,
}

impl BoundGate<'_> {
    /// Evaluate the settled Boolean state from a live supply and input sample.
    ///
    /// Unassigned gate inputs are omitted. An explicit initial state overrides
    /// the Boolean result only when initialization is requested; power-down
    /// still takes precedence.
    /// # Errors
    /// Nonfinite input or supply voltage, or unrepresentable threshold.
    pub fn settled_state(
        &self,
        positive: f64,
        negative: f64,
        inputs: [f64; 5],
        initialize: bool,
    ) -> Result<GateState> {
        let span = positive - negative;
        ensure!(
            positive.is_finite() && negative.is_finite() && span.is_finite(),
            "invalid gate supply"
        );
        if span < self.minimum_supply {
            return Ok(GateState::Disconnected);
        }
        let threshold = self
            .threshold
            .map_or_else(|| positive.midpoint(negative), |offset| negative + offset);
        ensure!(threshold.is_finite(), "unrepresentable gate threshold");
        if initialize && let Some(initial) = self.initial {
            return Ok(if initial {
                GateState::High
            } else {
                GateState::Low
            });
        }
        let mut high = 0_u8;
        let mut connected = 0_u8;
        for (port, sample) in self.layout.inputs.iter().zip(inputs) {
            if matches!(port, BuiltinPort::Node(_)) {
                ensure!(sample.is_finite(), "nonfinite connected gate input");
                connected += 1;
                high += u8::from(sample > threshold);
            }
        }
        let state = match self.layout.kind {
            GateKind::And => high == connected,
            GateKind::Or => high != 0,
            GateKind::ExactlyOne => high == 1,
        };
        Ok(if state {
            GateState::High
        } else {
            GateState::Low
        })
    }
}

struct Values<'a>(&'a BTreeMap<GateParameter, f64>);

impl Values<'_> {
    fn get(&self, key: GateParameter) -> f64 {
        self.0.get(&key).copied().unwrap_or(0.)
    }

    fn default_zero(&self, key: GateParameter, default: f64) -> f64 {
        match self.get(key) {
            value if value != 0. => value,
            _ => default,
        }
    }

    fn output(&self) -> Result<GateOutput> {
        use GateParameter as P;
        let source_resistance = self.default_zero(P::SourceResistance, 100.);
        let sink_resistance = self.default_zero(P::SinkResistance, source_resistance);
        let impedance_multiplier = self.default_zero(P::ImpedanceMultiplier, 1.);
        let output = GateOutput {
            source_resistance,
            sink_resistance,
            cap_positive: self.get(P::CapPositive).max(0.),
            cap_negative: self.get(P::CapNegative).max(0.),
            impedance_multiplier,
        };
        output.material()?;
        Ok(output)
    }

    fn timing(&self) -> GateTiming {
        use GateParameter as P;
        let rise_delay = self.get(P::RiseDelay).max(0.);
        let rise_time = self.get(P::RiseTime).max(0.);
        GateTiming {
            rise_delay,
            fall_delay: self.default_zero(P::FallDelay, rise_delay).max(0.),
            rise_time,
            fall_time: self.default_zero(P::FallTime, rise_time).max(0.),
            time_tolerance: self.0.get(&P::TimeTolerance).copied().filter(|v| *v > 0.),
        }
    }
}

impl GateRecipe<'_> {
    /// Bind one electrical occurrence using its lexical parameter context.
    /// # Errors
    /// Unresolved or nonfinite attribute, invalid physical material or budget.
    pub fn resolve(
        &self,
        context: &mut impl SpiceExpressionContext,
        budget: &WorkBudget,
    ) -> Result<BoundGate<'_>> {
        self.bind(context, budget)
            .map_err(|error| source_error(self.declaration, &error))
    }

    fn bind(
        &self,
        context: &mut impl SpiceExpressionContext,
        budget: &WorkBudget,
    ) -> Result<BoundGate<'_>> {
        budget.charge(Resource::GeneratedNodes, self.parameters.len())?;
        let parameters = self
            .parameters
            .iter()
            .map(|(&key, value)| {
                let value = value
                    .expression
                    .evaluate_with_budget(context, budget)
                    .with_context(|| format!("gate parameter {key:?}"))?;
                ensure!(value.is_finite(), "nonfinite gate parameter {key:?}");
                Ok((key, value))
            })
            .collect::<Result<BTreeMap<_, _>>>()?;
        let values = Values(&parameters);
        let output = values.output()?;
        let timing = values.timing();
        let initial = parameters
            .get(&GateParameter::Initial)
            .map(|v| v.round() != 0.);
        let threshold = parameters.get(&GateParameter::Threshold).copied();
        let minimum_supply = values.get(GateParameter::Undervoltage).max(0.);
        Ok(BoundGate {
            layout: self.layout,
            parameters,
            output,
            timing,
            initial,
            threshold,
            minimum_supply,
        })
    }
}

impl BuiltinDeclaration {
    /// Compile one qualified combinational gate declaration.
    /// # Errors
    /// Unsupported selector or port layout, invalid scalar attribute or budget.
    pub fn gate_recipe(&self, budget: &WorkBudget) -> Result<GateRecipe<'_>> {
        let BuiltinLayout::Fixed {
            class: BuiltinClass::Function,
            ports,
            selector,
        } = &self.layout
        else {
            return Err(reject(
                &self.origin,
                Feature::SpecialDevice,
                "not a gate declaration",
            ));
        };
        let kind = match selector.to_ascii_uppercase().as_str() {
            "AND" => GateKind::And,
            "OR" => GateKind::Or,
            "XOR" => GateKind::ExactlyOne,
            _ => {
                return Err(reject(
                    &self.origin,
                    Feature::SpecialDevice,
                    &format!("unqualified gate selector {selector}"),
                ));
            }
        };
        self.compile_gate(kind, ports, budget)
            .map_err(|error| source_error(self, &error))
    }

    fn compile_gate<'a>(
        &'a self,
        kind: GateKind,
        ports: &'a [BuiltinPort],
        budget: &WorkBudget,
    ) -> Result<GateRecipe<'a>> {
        let [
            positive_supply,
            negative_supply,
            output,
            complement,
            rest @ ..,
        ] = ports
        else {
            anyhow::bail!("incomplete gate port layout");
        };
        let (inputs, reserved) = rest.split_at_checked(5).context("incomplete gate inputs")?;
        ensure!(
            [positive_supply, negative_supply]
                .iter()
                .all(|port| matches!(port, BuiltinPort::Node(_))),
            "gate requires connected supply terminals"
        );
        ensure!(
            reserved
                .iter()
                .all(|port| matches!(port, BuiltinPort::Unassigned)),
            "unqualified connected reserved gate slot"
        );
        let layout = GateLayout {
            kind,
            positive_supply,
            negative_supply,
            output,
            complement,
            inputs: inputs.try_into()?,
            reserved: reserved.try_into()?,
        };
        let text = &self.parameter_text;
        budget.charge(Resource::ScannedBytes, text.len())?;
        let fields = waveform_tokens(text.as_bytes())?;
        budget.charge(Resource::GeneratedNodes, fields.len())?;
        let mut selected = BTreeMap::new();
        for assignment in assignments(text, &fields) {
            let assignment = assignment?;
            ensure!(
                assignment.values.len() == 1,
                "gate attribute {} requires one scalar",
                assignment.name
            );
            selected.insert(
                GateParameter::parse(assignment.name)?,
                &text[fields[assignment.values.start].clone()],
            );
        }
        let parameters = selected
            .into_iter()
            .map(|(key, text)| {
                let value = StaticValue::compile(text, &self.origin, budget)?;
                if let Some(known) = value.expression.known_value(budget)? {
                    ensure!(known.is_finite(), "nonfinite gate parameter {key:?}");
                }
                Ok((key, value))
            })
            .collect::<Result<BTreeMap<_, _>>>()?;
        Ok(GateRecipe {
            declaration: self,
            layout,
            parameters,
        })
    }
}
