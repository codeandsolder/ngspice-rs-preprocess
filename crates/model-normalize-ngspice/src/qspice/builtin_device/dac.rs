//! QSPICE DAC declaration and independently measured resistive ladder.
use super::{
    BuiltinClass, BuiltinDeclaration, BuiltinLayout, BuiltinPort,
    attributes::{StaticValue, compile_scalars, resolve_scalars, source_error},
};
use crate::{
    lexical::waveform_tokens,
    param_expression::SpiceExpressionContext,
    qspice::{Feature, reject},
};
use anyhow::{Context, Result, ensure};
use model_kernel_mixed_signal::ladder::R2rLadder;
use model_preprocess_command::{Resource, WorkBudget};
use std::collections::BTreeMap;

/// Measured DAC port roles, in lexical order.
///
/// The fourth terminal is the analog reference, not a logic bit.
/// The following twelve terminals are data bits, least significant first.
/// Reserved and unassigned slots remain distinguishable from ground.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct DacLayout<'a> {
    /// Positive supply.
    pub positive_supply: &'a BuiltinPort,
    /// Negative supply and analog return.
    pub negative_supply: &'a BuiltinPort,
    /// DAC output.
    pub output: &'a BuiltinPort,
    /// Analog reference input, with code-dependent electrical loading.
    pub reference: &'a BuiltinPort,
    /// Twelve ordered digital input slots.
    pub bits: &'a [BuiltinPort; 12],
    /// Reserved source slots, retained for identity and diagnostics.
    pub reserved: &'a [BuiltinPort; 16],
}

/// DAC scalar source attributes. Optional values are not silently discarded.
#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
pub enum DacParameter {
    /// Output buffer impedance.
    Buffer,
    /// Output capacitance to positive supply.
    CapPositive,
    /// Output capacitance to negative supply.
    CapNegative,
    /// Two's-complement input encoding (inverts the most significant bit).
    Twos,
    /// Buffer input voltage noise density.
    VoltageNoise,
    /// Explicit initial ladder word.
    Initial,
    /// Buffer input current noise density.
    CurrentNoise,
    /// Selects the terminating reference rather than the return.
    Lsb,
    /// Source multiplicity.
    Multiplicity,
    /// Ladder unit resistance.
    Resistance,
    /// Logic threshold relative to negative supply.
    Threshold,
    /// Instance temperature.
    Temperature,
    /// Event time tolerance.
    TimeTolerance,
    /// Minimum operating supply span.
    Undervoltage,
}

impl DacParameter {
    fn parse(name: &str) -> Result<Self> {
        Ok(match name.to_ascii_lowercase().as_str() {
            "buffer" => Self::Buffer,
            "capvdd" => Self::CapPositive,
            "capvss" => Self::CapNegative,
            "twos" => Self::Twos,
            "en" => Self::VoltageNoise,
            "ic" => Self::Initial,
            "in" => Self::CurrentNoise,
            "lsb" => Self::Lsb,
            "m" => Self::Multiplicity,
            "rdac" => Self::Resistance,
            "ref" => Self::Threshold,
            "temp" => Self::Temperature,
            "ttol" => Self::TimeTolerance,
            "uvlo" => Self::Undervoltage,
            _ => anyhow::bail!("unqualified DAC attribute {name}"),
        })
    }
}

/// Lexically scoped DAC recipe. Electrical admission requires a qualified
/// consumer of the ladder, event receiver and optional output buffer.
#[derive(Clone, Debug)]
pub struct DacRecipe<'a> {
    declaration: &'a BuiltinDeclaration,
    layout: DacLayout<'a>,
    parameters: BTreeMap<DacParameter, StaticValue>,
}

/// Occurrence-bound DAC inputs, including attributes whose dynamic
/// electrical behavior must still be bound by the consumer.
#[derive(Clone, Debug, PartialEq)]
pub struct BoundDac<'a> {
    /// Measured positional port roles.
    pub layout: DacLayout<'a>,
    /// Explicit resolved source attributes; absent values remain absent.
    pub parameters: BTreeMap<DacParameter, f64>,
}

impl BoundDac<'_> {
    /// Select the physical ladder word from logic samples at a powered,
    /// settled operating point. Initial-condition and power-transition
    /// policies are separate state-machine inputs, not part of this decode.
    /// # Errors
    /// Nonfinite input or supply voltage, or unrepresentable threshold.
    pub fn decode(&self, positive: f64, negative: f64, bits: [f64; 12]) -> Result<u16> {
        ensure!(
            positive.is_finite() && negative.is_finite() && bits.iter().all(|v| v.is_finite()),
            "nonfinite DAC input"
        );
        let positive = if matches!(self.layout.positive_supply, BuiltinPort::Node(_)) {
            positive
        } else {
            0.
        };
        let threshold = self
            .parameters
            .get(&DacParameter::Threshold)
            .map_or_else(|| positive.midpoint(negative), |offset| negative + offset);
        ensure!(threshold.is_finite(), "unrepresentable DAC logic threshold");
        let word = bits.iter().enumerate().fold(0_u16, |word, (index, value)| {
            word | (u16::from(
                (if matches!(&self.layout.bits[index], BuiltinPort::Node(_)) {
                    *value
                } else {
                    0.
                }) > threshold,
            ) << index)
        });
        // The measured flag is rounded to an integer and selected when the
        // resulting value is positive (not a general nonzero predicate).
        let twos = self
            .parameters
            .get(&DacParameter::Twos)
            .is_some_and(|v| v.round() > 0.);
        Ok(if twos { word ^ 2048 } else { word })
    }

    /// Prepare a ladder for an already decoded physical word. The caller
    /// owns receiver state, initialization, supply availability and buffering.
    /// # Errors
    /// Missing, zero or unrepresentable RDAC; invalid physical code.
    pub fn ladder(&self, word: u16) -> Result<R2rLadder> {
        let resistance = self
            .parameters
            .get(&DacParameter::Resistance)
            .copied()
            .context("DAC requires finite nonzero RDAC")?;
        let high_termination = self
            .parameters
            .get(&DacParameter::Lsb)
            .is_some_and(|value| value.round() != 0.);
        Ok(R2rLadder::reduce(
            u64::from(word),
            12,
            high_termination,
            resistance,
        )?)
    }
    /// Source-specific power-down topology. Off conductance is the
    /// configured conductance supplied by the analysis context.
    /// # Errors
    /// Missing resistance or nonrepresentable disconnected network.
    pub fn disconnected_ladder(&self, gmin: f64) -> Result<R2rLadder> {
        let resistance = self
            .parameters
            .get(&DacParameter::Resistance)
            .copied()
            .context("DAC requires finite nonzero RDAC")?;
        let high_termination = self
            .parameters
            .get(&DacParameter::Lsb)
            .is_some_and(|value| value.round() != 0.);
        Ok(R2rLadder::disconnected(
            12,
            high_termination,
            resistance,
            gmin,
            0.1 * gmin,
        )?)
    }
}

impl<'a> DacRecipe<'a> {
    /// Bind source parameters in the current electrical occurrence.
    /// # Errors
    /// Unresolved or nonfinite parameter, or exhausted work budget.
    pub fn resolve(
        &self,
        context: &mut impl SpiceExpressionContext,
        budget: &WorkBudget,
    ) -> Result<BoundDac<'a>> {
        let parameters = resolve_scalars(&self.parameters, context, budget)
            .map_err(|error| source_error(self.declaration, &error))?;
        Ok(BoundDac {
            layout: self.layout,
            parameters,
        })
    }
}

fn selected_attributes<'a>(
    text: &'a str,
    budget: &WorkBudget,
) -> Result<BTreeMap<DacParameter, &'a str>> {
    budget.charge(Resource::ScannedBytes, text.len())?;
    let fields = waveform_tokens(text.as_bytes())?;
    budget.charge(Resource::GeneratedNodes, fields.len())?;
    let mut selected = BTreeMap::new();
    let field = |index: usize| fields.get(index).map(|range| &text[range.clone()]);
    let mut index = 0;
    while let Some(name) = field(index) {
        let key = DacParameter::parse(name)?;
        index += 1;
        if field(index) == Some("=") {
            index += 1;
            let value = field(index).context("missing DAC attribute value")?;
            ensure!(
                value != "=" && field(index + 1) != Some("="),
                "missing DAC attribute value"
            );
            selected.insert(key, value);
            index += 1;
        } else {
            // TWOS is a documented bare flag. A bare LSB was observed not
            // to set the terminating bit, so retain only explicit values.
            match key {
                DacParameter::Twos => {
                    selected.insert(key, "1");
                }
                DacParameter::Lsb => {}
                _ => anyhow::bail!("expected DAC attribute assignment: {name}"),
            }
        }
    }
    Ok(selected)
}

impl BuiltinDeclaration {
    /// Compile the measured DAC port roles and occurrence parameter expressions.
    /// This does not admit a source declaration to an electrical solver.
    /// # Errors
    /// Incorrect class, malformed ports or attributes, invalid expression or
    /// exhausted work budget.
    pub fn dac_recipe(&self, budget: &WorkBudget) -> Result<DacRecipe<'_>> {
        let BuiltinLayout::Fixed {
            class: BuiltinClass::Dac,
            ports,
            selector,
        } = &self.layout
        else {
            return Err(reject(
                &self.origin,
                Feature::SpecialDevice,
                "not a DAC declaration",
            ));
        };
        if !selector.eq_ignore_ascii_case("DAC") {
            return Err(reject(
                &self.origin,
                Feature::SpecialDevice,
                &format!("unqualified DAC selector {selector}"),
            ));
        }
        self.compile_dac(ports, budget)
            .map_err(|error| source_error(self, &error))
    }

    fn compile_dac<'a>(
        &'a self,
        ports: &'a [BuiltinPort],
        budget: &WorkBudget,
    ) -> Result<DacRecipe<'a>> {
        let [
            positive_supply,
            negative_supply,
            output,
            reference,
            rest @ ..,
        ] = ports
        else {
            anyhow::bail!("incomplete DAC port layout");
        };
        let (bits, reserved) = rest.split_at_checked(12).context("incomplete DAC word")?;
        let layout = DacLayout {
            positive_supply,
            negative_supply,
            output,
            reference,
            bits: bits.try_into()?,
            reserved: reserved.try_into()?,
        };
        ensure!(
            [negative_supply, output, reference]
                .iter()
                .all(|port| matches!(port, BuiltinPort::Node(_))),
            "DAC return, output and reference require connected terminals"
        );
        ensure!(
            reserved
                .iter()
                .all(|port| matches!(port, BuiltinPort::Unassigned)),
            "unqualified connected reserved DAC slot"
        );
        let selected = selected_attributes(&self.parameter_text, budget)?;
        let parameters = compile_scalars(selected, &self.origin, budget)?;
        Ok(DacRecipe {
            declaration: self,
            layout,
            parameters,
        })
    }
}
