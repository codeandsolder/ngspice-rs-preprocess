//! QSPICE DAC declaration and independently measured resistive ladder.
use super::{
    BuiltinClass, BuiltinDeclaration, BuiltinLayout, BuiltinPort,
    attributes::{StaticValue, compile_scalars, native_parameters, resolve_scalars, source_error},
};
use crate::{
    lexical::waveform_tokens,
    param_expression::SpiceExpressionContext,
    qspice::{Feature, reject},
};
use anyhow::{Context, Result, ensure};
use model_kernel_mixed_signal::{
    driver::{ComplementaryDriver, Linearization},
    ladder::R2rLadder,
};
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
    /// Canonical attribute name for occurrence descriptors.
    #[must_use = "the name preserves the typed source attribute identity"]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Buffer => "buffer",
            Self::CapPositive => "capvdd",
            Self::CapNegative => "capvss",
            Self::Twos => "twos",
            Self::VoltageNoise => "en",
            Self::Initial => "ic",
            Self::CurrentNoise => "in",
            Self::Lsb => "lsb",
            Self::Multiplicity => "m",
            Self::Resistance => "rdac",
            Self::Threshold => "ref",
            Self::Temperature => "temp",
            Self::TimeTolerance => "ttol",
            Self::Undervoltage => "uvlo",
        }
    }

    /// Resolve a source attribute name.
    /// # Errors
    /// Unsupported attribute.
    pub fn from_name(name: &str) -> Result<Self> {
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

/// A physical ladder state, independent of input encoding.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum DacWord {
    /// Twelve-bit physical code, least significant bit first.
    Driven(u16),
    /// Finite disconnected ladder, retaining the terminating resistor.
    Disconnected,
}

/// Optional physical complementary output buffer.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DacBuffer {
    /// Positive command-to-current resistance, in ohms.
    pub resistance: f64,
    /// Nonnegative input voltage and current noise amplitudes.
    /// Nonpositive source settings disable the corresponding noise source.
    pub noise: [f64; 2],
}

impl DacBuffer {
    /// Noiseless per-rail leakage relative to configured GMIN.
    pub const LEAKAGE_SCALE: f64 = 0.001;
    /// Source-qualified small-signal tangent policy.
    pub const AC_LINEARIZATION: Linearization = Linearization {
        clamp_negative_gain: true,
        compliance_slope_scale: 2.,
    };
    /// Command-noise injection uses the signed exact material tangent.
    pub const NOISE_LINEARIZATION: Linearization = Linearization {
        clamp_negative_gain: false,
        compliance_slope_scale: 1.,
    };

    /// Prepare the complementary rail material for the configured conductance.
    /// # Errors
    /// Invalid configured conductance or unrepresentable physical driver.
    pub fn driver(&self, gmin: f64) -> Result<ComplementaryDriver> {
        ensure!(
            gmin.is_finite() && gmin >= 0.,
            "invalid DAC configured conductance"
        );
        Ok(ComplementaryDriver::new(
            self.resistance,
            0.001,
            0.5,
            Self::LEAKAGE_SCALE * gmin,
        )?)
    }
}

/// Numeric occurrence material, independent of source node identities.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DacMaterial {
    /// Signed unit resistance, in ohms.
    pub resistance: f64,
    /// Termination is connected to the reference rather than the return.
    pub high_termination: bool,
    /// Invert the live most significant receiver bit.
    pub invert_msb: bool,
    /// Explicit bias/startup word, overriding supply qualification and encoding.
    pub initial: Option<DacWord>,
    /// Threshold offset from the negative supply; absent selects midpoint.
    pub threshold: Option<f64>,
    /// Signed minimum supply span; equality is admitted.
    pub minimum_supply: f64,
    /// Positive event-localization tolerance, if explicitly selected.
    pub time_tolerance: Option<f64>,
    /// Physical capacitances from the ladder target to positive/negative rails.
    pub capacitance: [f64; 2],
    /// Buffer stage; absent uses the ladder target as external output.
    pub buffer: Option<DacBuffer>,
}

const WORD_WIDTH: u32 = 12;
const WORD_MODULUS: u16 = 1 << WORD_WIDTH;
const MSB: u16 = WORD_MODULUS >> 1;

fn initial_word(value: f64) -> DacWord {
    let rounded = value.round();
    if matches!(rounded, -1.) {
        return DacWord::Disconnected;
    }
    // Independent boundary measurements establish the signed 32-bit
    // conversion domain and its out-of-range zero-code result. Extract
    // the low twelve bits without a lossy float-to-integer cast.
    if rounded < f64::from(i32::MIN) || rounded > f64::from(i32::MAX) {
        return DacWord::Driven(0);
    }
    let mut remaining = rounded.rem_euclid(f64::from(WORD_MODULUS));
    let mut word = 0;
    for bit in (0..WORD_WIDTH).rev() {
        let mask = 1_u16 << bit;
        let weight = f64::from(mask);
        if remaining >= weight {
            remaining -= weight;
            word |= mask;
        }
    }
    DacWord::Driven(word)
}

impl DacMaterial {
    /// Physical data receiver width.
    pub const WIDTH: u32 = WORD_WIDTH;
    /// Disconnected shunts scale with the configured GMIN.
    pub const OFF_CONDUCTANCE_SCALE: f64 = 1.;
    /// Final isolation conductance scales with the configured GMIN.
    pub const ISOLATION_CONDUCTANCE_SCALE: f64 = 0.1;
    /// Capacitor damping conductance is C times this scale times GMIN.
    pub const CAPACITOR_DAMPING_SCALE: f64 = 1.;

    /// Prepare a typed, already evaluated attribute map.
    /// # Errors
    /// Nonfinite attribute or absent, zero or unrepresentable resistance.
    pub fn prepare(parameters: &BTreeMap<DacParameter, f64>) -> Result<Self> {
        use DacParameter as P;
        ensure!(
            parameters.values().all(|value| value.is_finite()),
            "nonfinite DAC attribute"
        );
        let get = |key| parameters.get(&key).copied().unwrap_or(0.);
        let resistance = parameters
            .get(&P::Resistance)
            .copied()
            .context("DAC requires finite nonzero RDAC")?;
        let high_termination = get(P::Lsb).abs() >= 0.5;
        R2rLadder::reduce(0, WORD_WIDTH, high_termination, resistance)?;
        let buffer = get(P::Buffer);
        let buffer = (buffer > 0.).then(|| DacBuffer {
            resistance: buffer,
            noise: [get(P::VoltageNoise).max(0.), get(P::CurrentNoise).max(0.)],
        });
        if let Some(buffer) = &buffer {
            buffer.driver(0.)?;
        }
        Ok(Self {
            resistance,
            high_termination,
            invert_msb: get(P::Twos) > 0.5,
            initial: parameters.get(&P::Initial).copied().map(initial_word),
            threshold: parameters.get(&P::Threshold).copied(),
            minimum_supply: get(P::Undervoltage),
            time_tolerance: parameters
                .get(&P::TimeTolerance)
                .copied()
                .filter(|value| *value > 0.),
            capacitance: [get(P::CapPositive).max(0.), get(P::CapNegative).max(0.)],
            buffer,
        })
    }

    /// Decode the live receivers and power status, or apply the explicit
    /// initialization word. Omitted terminals have zero electrical potential,
    /// and never depend on unrelated nodes elsewhere in the circuit.
    /// # Errors
    /// Nonfinite receiver or supply voltage, or unrepresentable threshold/span.
    pub fn word(
        &self,
        positive: Option<f64>,
        negative: f64,
        bits: &[Option<f64>; 12],
        initialize: bool,
    ) -> Result<DacWord> {
        let upper = positive.unwrap_or(0.);
        ensure!(
            upper.is_finite()
                && negative.is_finite()
                && bits.iter().flatten().all(|v| v.is_finite()),
            "nonfinite DAC input"
        );
        if initialize && let Some(word) = self.initial {
            return Ok(word);
        }
        let span = upper - negative;
        let threshold = self
            .threshold
            .map_or_else(|| upper.midpoint(negative), |offset| negative + offset);
        ensure!(
            span.is_finite() && threshold.is_finite(),
            "unrepresentable DAC supply or threshold"
        );
        if span < self.minimum_supply {
            return Ok(DacWord::Disconnected);
        }
        let word = bits.iter().enumerate().fold(0_u16, |word, (index, value)| {
            word | (u16::from(value.unwrap_or(0.) > threshold) << index)
        });
        Ok(DacWord::Driven(if self.invert_msb {
            word ^ MSB
        } else {
            word
        }))
    }

    /// Prepare the physical terminal conductances for an explicit ladder state.
    /// # Errors
    /// Invalid word, conductance policy or nonrepresentable material.
    pub fn ladder(&self, word: DacWord, gmin: f64) -> Result<R2rLadder> {
        ensure!(
            gmin.is_finite() && gmin >= 0.,
            "invalid DAC configured conductance"
        );
        Ok(match word {
            DacWord::Driven(word) => R2rLadder::reduce(
                u64::from(word),
                WORD_WIDTH,
                self.high_termination,
                self.resistance,
            )?,
            DacWord::Disconnected => R2rLadder::disconnected(
                WORD_WIDTH,
                self.high_termination,
                self.resistance,
                Self::OFF_CONDUCTANCE_SCALE * gmin,
                Self::ISOLATION_CONDUCTANCE_SCALE * gmin,
            )?,
        })
    }
}
impl<'a> DacRecipe<'a> {
    /// Ordered source terminal roles, before occurrence binding.
    #[must_use = "terminal roles determine the prepared descriptor port order"]
    pub const fn layout(&self) -> DacLayout<'a> {
        self.layout
    }

    /// Emit explicit canonical lexical setters for a prepared occurrence.
    /// No default or electrical topology is selected during serialization.
    /// # Errors
    /// Exhausted emission budget.
    pub fn native_parameters(&self, budget: &WorkBudget) -> Result<String> {
        native_parameters(&self.parameters, DacParameter::name, budget)
    }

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
        let key = DacParameter::from_name(name)?;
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
                DacParameter::Lsb | DacParameter::Resistance => {}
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
