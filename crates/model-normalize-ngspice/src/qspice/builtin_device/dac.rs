//! QSPICE DAC declaration and independently measured resistive ladder.
use super::{
    BuiltinClass, BuiltinDeclaration, BuiltinLayout, BuiltinPort,
    attributes::{StaticValue, source_error},
};
use crate::{
    lexical::waveform_tokens,
    param_expression::SpiceExpressionContext,
    qspice::{Feature, reject},
};
use anyhow::{Context, Result, ensure};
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

/// Exact three-terminal reduction of a terminated binary R-2R ladder.
///
/// Positive current flows from the first named terminal to the second.
/// The fields may be signed when the source explicitly selects negative R.
///
/// This reduction is independent of terminal voltages and uses only linear
/// network elimination. It does not create an ideal voltage source or
/// discard reference loading.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct R2rLadder {
    /// Conductance from analog reference to output.
    pub reference_output: f64,
    /// Conductance from analog return to output.
    pub return_output: f64,
    /// Conductance directly between reference and return.
    pub reference_return: f64,
}

impl R2rLadder {
    /// Reduce a binary ladder of the requested width. The least significant
    /// rung is eliminated first, so the recurrence retains small weights
    /// without subtracting two nearly equal aggregate conductances.
    /// # Errors
    /// Invalid width, out-of-range word or nonrepresentable unit resistance.
    pub fn reduce(word: u64, width: u32, high_termination: bool, resistance: f64) -> Result<Self> {
        ensure!(
            (1..=64).contains(&width) && (width == 64 || word >> width == 0),
            "invalid R-2R word width"
        );
        let scale = resistance.recip();
        ensure!(scale.is_finite() && scale != 0., "invalid R-2R resistance");
        let mut reference = f64::from(u8::from(high_termination));
        let mut return_path = f64::from(u8::from(!high_termination));
        let mut cross = 0.;
        // The previous reduced stage has total output conductance 1/R.
        // Eliminating it through the next series R contributes half of each
        // output coefficient and a nonnegative reference-return term.
        for bit in 0..width {
            let high = word & (1_u64 << bit) != 0;
            cross = f64::mul_add(reference * return_path, 0.5, cross);
            reference = f64::midpoint(reference, f64::from(u8::from(high)));
            return_path = f64::midpoint(return_path, f64::from(u8::from(!high)));
        }
        let scaled = |coefficient: f64| -> Result<f64> {
            let conductance = coefficient * scale;
            ensure!(
                conductance.is_finite() && (coefficient == 0. || conductance != 0.),
                "unrepresentable R-2R conductance"
            );
            Ok(conductance)
        };
        Ok(Self {
            reference_output: scaled(reference)?,
            return_output: scaled(return_path)?,
            reference_return: scaled(cross)?,
        })
    }
    /// Reduce the unpowered ladder with finite off conductance. Each
    /// intermediate rung has a series unit resistor and a shunt to the
    /// analog return. The output is separated by a finite isolation switch,
    /// with a separate return shunt. The terminating resistor remains
    /// connected even when the data switches are open.
    ///
    /// The caller supplies the conductances of the off switches; their
    /// dependence on simulation policy belongs to source preparation.
    /// # Errors
    /// Invalid dimensions or nonrepresentable/singular network elimination.
    pub fn disconnected(
        width: u32,
        high_termination: bool,
        resistance: f64,
        off_conductance: f64,
        isolation_conductance: f64,
    ) -> Result<Self> {
        ensure!((1..=64).contains(&width), "invalid R-2R width");
        let unit = resistance.recip();
        ensure!(
            unit.is_finite()
                && unit != 0.
                && off_conductance.is_finite()
                && off_conductance >= 0.
                && isolation_conductance.is_finite()
                && isolation_conductance >= 0.,
            "invalid disconnected R-2R network"
        );
        let mut network = Self {
            reference_output: if high_termination { unit } else { 0. },
            return_output: if high_termination { 0. } else { unit },
            reference_return: 0.,
        };
        for _ in 1..width {
            network.series_and_shunt(unit, off_conductance)?;
        }
        network.series_and_shunt(isolation_conductance, off_conductance)?;
        Ok(network)
    }

    fn series_and_shunt(&mut self, series: f64, shunt: f64) -> Result<()> {
        let a = self.reference_output;
        let b = self.return_output;
        // Normalize before summing to prevent avoidable intermediate
        // overflow with small resistances and large conductances.
        let scale = series.abs().max(a.abs()).max(b.abs());
        if scale == 0. {
            self.return_output = shunt;
            return Ok(());
        }
        let denominator = series / scale + a / scale + b / scale;
        ensure!(
            denominator.is_finite() && denominator != 0.,
            "singular disconnected R-2R stage"
        );
        let reference_ratio = (a / scale) / denominator;
        let series_ratio = (series / scale) / denominator;
        self.reference_return = reference_ratio.mul_add(b, self.reference_return);
        self.reference_output = a * series_ratio;
        self.return_output = b.mul_add(series_ratio, shunt);
        ensure!(
            [
                self.reference_return,
                self.reference_output,
                self.return_output
            ]
            .iter()
            .all(|v| v.is_finite()),
            "nonrepresentable disconnected R-2R stage"
        );
        Ok(())
    }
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
        R2rLadder::reduce(u64::from(word), 12, high_termination, resistance)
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
        R2rLadder::disconnected(12, high_termination, resistance, gmin, 0.1 * gmin)
    }
}

impl DacRecipe<'_> {
    /// Bind source parameters in the current electrical occurrence.
    /// # Errors
    /// Unresolved or nonfinite parameter, or exhausted work budget.
    pub fn resolve(
        &self,
        context: &mut impl SpiceExpressionContext,
        budget: &WorkBudget,
    ) -> Result<BoundDac<'_>> {
        budget.charge(Resource::GeneratedNodes, self.parameters.len())?;
        let parameters = self
            .parameters
            .iter()
            .map(|(&key, value)| {
                let value = value
                    .expression
                    .evaluate_with_budget(context, budget)
                    .with_context(|| format!("DAC parameter {key:?}"))?;
                ensure!(value.is_finite(), "nonfinite DAC parameter {key:?}");
                Ok((key, value))
            })
            .collect::<Result<BTreeMap<_, _>>>()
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
        let parameters = selected_attributes(&self.parameter_text, budget)?
            .into_iter()
            .map(|(key, text)| {
                let value = StaticValue::compile(text, &self.origin, budget)?;
                if let Some(known) = value.expression.known_value(budget)? {
                    ensure!(known.is_finite(), "nonfinite DAC parameter {key:?}");
                }
                Ok((key, value))
            })
            .collect::<Result<BTreeMap<_, _>>>()?;
        Ok(DacRecipe {
            declaration: self,
            layout,
            parameters,
        })
    }
}
