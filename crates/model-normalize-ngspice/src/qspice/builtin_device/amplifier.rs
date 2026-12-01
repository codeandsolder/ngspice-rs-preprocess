//! QSPICE amplifier source roles and occurrence-specific material settings.
//!
//! The normalized settings describe the independent terminal measurements.
//! Electrical execution, derivatives and integration belong to the shared
//! material kernel and its native consumer, not this source adapter.
use super::{
    BuiltinClass, BuiltinDeclaration, BuiltinLayout, BuiltinPort,
    attributes::{StaticValue, compile_scalars, resolve_scalars, scalar_assignments, source_error},
};
use crate::{
    param_expression::SpiceExpressionContext,
    qspice::{Feature, reject},
};
use anyhow::{Result, ensure};
use model_preprocess_command::WorkBudget;
use std::collections::BTreeMap;

/// Source amplifier selector.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum AmplifierKind {
    /// Multiplying transconductance amplifier.
    MultiplyingTransconductance,
    /// Two-stage rail-to-rail operational amplifier.
    RailToRailOpAmp,
}

/// Electrical identities in the measured fixed-width amplifier declaration.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct AmplifierLayout<'a> {
    /// Selected source family.
    pub kind: AmplifierKind,
    /// Positive supply.
    pub positive_supply: &'a BuiltinPort,
    /// Negative supply.
    pub negative_supply: &'a BuiltinPort,
    /// Output driven by complementary supply branches.
    pub output: &'a BuiltinPort,
    /// Primary inverting input.
    pub inverting: &'a BuiltinPort,
    /// Primary noninverting input.
    pub noninverting: &'a BuiltinPort,
    /// Optional positive multiplication input.
    pub multiply_positive: &'a BuiltinPort,
    /// Optional negative multiplication input.
    pub multiply_negative: &'a BuiltinPort,
    /// Optional additional inverting input.
    pub inverting_secondary: &'a BuiltinPort,
    /// Optional additional noninverting input.
    pub noninverting_secondary: &'a BuiltinPort,
    /// Optional supply-relative enable input.
    pub enable: &'a BuiltinPort,
    /// Reserved source slots, with no established electrical roles.
    pub reserved: &'a [BuiltinPort; 6],
}

/// Scalar source attributes. Alias identities are resolved before evaluation.
#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
pub enum AmplifierParameter {
    /// Open-loop loaded gain.
    OpenLoopGain,
    /// Common-mode input capacitance.
    CapInputCommon,
    /// Differential input capacitance.
    CapInputDifferential,
    /// Output-to-positive-rail capacitance.
    CapPositive,
    /// Output-to-negative-rail capacitance.
    CapNegative,
    /// Miller compensation capacitance.
    CapMiller,
    /// Input voltage noise density.
    VoltageNoise,
    /// Input voltage noise corner frequency.
    VoltageNoiseCorner,
    /// Transconductance bandwidth.
    Bandwidth,
    /// Op-amp gain bandwidth.
    GainBandwidth,
    /// Signed transconductance.
    Transconductance,
    /// Source initial command.
    Initial,
    /// Input current noise density.
    CurrentNoise,
    /// Common-mode current noise frequency coefficient.
    CommonCurrentNoise,
    /// Input current noise corner frequency.
    CurrentNoiseCorner,
    /// Sinking current limit.
    SinkLimit,
    /// Sinking current knee, in command volts.
    SinkKnee,
    /// Sourcing current limit (IOUT and ISRC).
    SourceLimit,
    /// Sourcing current knee, in command volts.
    SourceKnee,
    /// Documented instance multiplicity.
    Multiplicity,
    /// Op-amp phase margin.
    PhaseMargin,
    /// Enable threshold offset from negative supply.
    Threshold,
    /// Load used to specify amplifier gain and bandwidth.
    SpecifiedLoad,
    /// Additional passive output resistance.
    OutputResistance,
    /// Op-amp slew rate.
    SlewRate,
    /// Instance temperature.
    Temperature,
    /// Event time tolerance.
    TimeTolerance,
    /// Minimum supply span.
    Undervoltage,
    /// Cross-conduction command voltage range.
    Crossover,
    /// Positive rail compliance voltage (VDSAT and VDSAT1).
    SourceCompliance,
    /// Negative rail compliance voltage.
    SinkCompliance,
    /// Upper input limit relative to positive rail.
    InputHigh,
    /// Upper input-limit knee in volts.
    InputHighKnee,
    /// Lower input limit relative to negative rail.
    InputLow,
    /// Lower input-limit knee in volts.
    InputLowKnee,
    /// Differential input offset.
    InputOffset,
    /// Multiplying input offset.
    MultiplyOffset,
    /// Output upper command clamp relative to negative rail.
    OutputHigh,
    /// Output lower command clamp relative to negative rail.
    OutputLow,
    /// Op-amp output impedance at gain bandwidth.
    ImpedanceAtBandwidth,
}

impl AmplifierParameter {
    fn parse(name: &str, kind: AmplifierKind) -> Result<Self> {
        let parameter = match name.to_ascii_lowercase().as_str() {
            "avol" => Self::OpenLoopGain,
            "capincm" => Self::CapInputCommon,
            "capinnm" => Self::CapInputDifferential,
            "capvdd" => Self::CapPositive,
            "capvss" => Self::CapNegative,
            "cmiller" => Self::CapMiller,
            "en" => Self::VoltageNoise,
            "enk" => Self::VoltageNoiseCorner,
            "ft" => Self::Bandwidth,
            "gbw" => Self::GainBandwidth,
            "gm" => Self::Transconductance,
            "ic" => Self::Initial,
            "in" => Self::CurrentNoise,
            "inf" => Self::CommonCurrentNoise,
            "ink" => Self::CurrentNoiseCorner,
            "isnk" => Self::SinkLimit,
            "isnkknee" => Self::SinkKnee,
            "isrc" | "iout" => Self::SourceLimit,
            "isrcknee" => Self::SourceKnee,
            "m" => Self::Multiplicity,
            "phi" => Self::PhaseMargin,
            "ref" => Self::Threshold,
            "rload" => Self::SpecifiedLoad,
            "rout" => Self::OutputResistance,
            "slew" => Self::SlewRate,
            "temp" => Self::Temperature,
            "ttol" => Self::TimeTolerance,
            "uvlo" => Self::Undervoltage,
            "vcross" => Self::Crossover,
            "vdsat" | "vdsat1" => Self::SourceCompliance,
            "vdsat2" => Self::SinkCompliance,
            "vinhigh" => Self::InputHigh,
            "vinhighknee" => Self::InputHighKnee,
            "vinlow" => Self::InputLow,
            "vinlowknee" => Self::InputLowKnee,
            "vos1" => Self::InputOffset,
            "vos2" => Self::MultiplyOffset,
            "voutmax" => Self::OutputHigh,
            "voutmin" => Self::OutputLow,
            "zx" => Self::ImpedanceAtBandwidth,
            _ => anyhow::bail!("unqualified amplifier attribute {name}"),
        };
        let exclusive = match parameter {
            Self::Transconductance | Self::Bandwidth => {
                Some(AmplifierKind::MultiplyingTransconductance)
            }
            Self::OpenLoopGain
            | Self::CapMiller
            | Self::GainBandwidth
            | Self::PhaseMargin
            | Self::SpecifiedLoad
            | Self::SlewRate
            | Self::ImpedanceAtBandwidth => Some(AmplifierKind::RailToRailOpAmp),
            _ => None,
        };
        ensure!(
            exclusive.is_none_or(|required| required == kind),
            "attribute {name} is not qualified for {kind:?}"
        );
        Ok(parameter)
    }
}

/// Lexically bound amplifier declaration, before numeric occurrence evaluation.
#[derive(Clone, Debug)]
pub struct AmplifierRecipe<'a> {
    declaration: &'a BuiltinDeclaration,
    layout: AmplifierLayout<'a>,
    parameters: BTreeMap<AmplifierParameter, StaticValue>,
}

/// Independent finite rail-current limit, in physical current units.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AmplifierCurrentLimit {
    /// Nonnegative limiting current; zero disables this active branch.
    pub maximum: f64,
    /// Width of rational transition before the asymptote; zero is a hard limit.
    pub knee: f64,
}

/// Input-voltage limiting material. The rail-relative boundary is signed;
/// the upper limit adds its offset to VDD, the lower subtracts from VSS.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AmplifierInputLimit {
    /// Signed displacement from the relevant rail.
    pub offset: f64,
    /// Positive rational knee width in volts.
    pub knee: f64,
}

/// Input capacitance topology recovered from terminal admittance measurements.
///
/// Without a positive bandwidth the capacitances attach directly to the
/// selected input terminals. Otherwise each selected input drives an ideal
/// unity-gain buffer followed by a one-ohm series resistor; the capacitance
/// network attaches to the two internal nodes instead. Each internal node
/// also has the bandwidth capacitance to the negative supply.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AmplifierInputNetwork {
    /// Capacitance from each input node to each supply.
    pub rail_capacitance: f64,
    /// Capacitance between the two input nodes.
    pub differential_capacitance: f64,
    /// Additional internal pole capacitance to VSS, or direct input topology.
    pub buffer_pole_capacitance: Option<f64>,
}

/// Numeric source contract for MULTGMAMP, not an electrical model.
///
/// The shared material law operates on the signed command after rail-relative
/// input shaping, duplicate-input selection, offsets, gain polarity,
/// output limiting and optional multiplication.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MultGmSettings {
    /// Signed transconductance (negative reverses command polarity before
    /// output clamps and multiplication).
    pub transconductance: f64,
    /// Offset added to the selected differential input before gain polarity.
    pub input_offset: f64,
    /// Offset added to the multiplier differential only when both ports exist.
    pub multiply_offset: f64,
    /// Explicit initial source command, with the original source sign.
    pub initial: Option<f64>,
    /// Optional lower input limit.
    pub input_low: Option<AmplifierInputLimit>,
    /// Optional upper input limit.
    pub input_high: Option<AmplifierInputLimit>,
    /// Optional lower output-command clamp measured from VSS.
    pub output_low: Option<f64>,
    /// Optional upper output-command clamp measured from VSS.
    pub output_high: Option<f64>,
    /// Source and sink compliance voltages, in that order.
    pub compliance: [f64; 2],
    /// Source and sink current limits, in that order.
    pub limits: [Option<AmplifierCurrentLimit>; 2],
    /// Actual half-width of complementary crossover, in amperes.
    pub crossover: f64,
    /// Additional conductance from output to each supply, excluding gmin.
    pub passive_shunt: f64,
    /// Explicit threshold offset, or None for supply midpoint.
    pub threshold: Option<f64>,
    /// Minimum operating supply span.
    pub minimum_supply: f64,
    /// Input capacitance and optional internally buffered bandwidth network.
    pub input_network: AmplifierInputNetwork,
    /// Output capacitances to positive and negative rails, respectively.
    pub output_capacitance: [f64; 2],
}

/// One resolved electrical occurrence, still separate from solver state.
///
/// Dynamic, noise and compensation attributes remain explicit even when
/// their physical composition has not yet been qualified.
#[derive(Clone, Debug, PartialEq)]
pub struct BoundAmplifier<'a> {
    /// Ordered terminal roles and selected family.
    pub layout: AmplifierLayout<'a>,
    /// Explicit source attributes after lexical evaluation and alias selection.
    pub parameters: BTreeMap<AmplifierParameter, f64>,
}

struct Values<'a>(&'a BTreeMap<AmplifierParameter, f64>);

impl Values<'_> {
    fn optional(&self, key: AmplifierParameter) -> Option<f64> {
        self.0.get(&key).copied()
    }

    fn get(&self, key: AmplifierParameter, default: f64) -> f64 {
        self.optional(key).unwrap_or(default)
    }

    fn nonzero(&self, key: AmplifierParameter, default: f64) -> f64 {
        self.optional(key).filter(|v| *v != 0.).unwrap_or(default)
    }

    fn input_limit(
        &self,
        offset: AmplifierParameter,
        knee: AmplifierParameter,
    ) -> Option<AmplifierInputLimit> {
        self.optional(offset).map(|offset| AmplifierInputLimit {
            offset,
            knee: self.nonzero(knee, 0.1).abs(),
        })
    }

    fn input_network(&self) -> Result<AmplifierInputNetwork> {
        use AmplifierParameter as P;
        let common = self.get(P::CapInputCommon, 0.);
        let normal = self.get(P::CapInputDifferential, 0.);
        ensure!(
            common >= 0. && normal >= 0.,
            "negative amplifier input capacitance"
        );
        let rail_capacitance = common * 0.25;
        ensure!(
            normal >= rail_capacitance,
            "CAPINNM must be at least CAPINCM/4"
        );
        let bandwidth = self.get(P::Bandwidth, 0.);
        let buffer_pole_capacitance =
            (bandwidth > 0.).then(|| bandwidth.recip() / std::f64::consts::TAU);
        ensure!(
            buffer_pole_capacitance.is_none_or(|value| value.is_finite() && value > 0.),
            "unrepresentable amplifier bandwidth capacitance"
        );
        Ok(AmplifierInputNetwork {
            rail_capacitance,
            differential_capacitance: normal - rail_capacitance,
            buffer_pole_capacitance,
        })
    }

    fn current_limits(&self, magnitude: f64) -> [Option<AmplifierCurrentLimit>; 2] {
        use AmplifierParameter as P;
        let source = self.optional(P::SourceLimit).map(f64::abs);
        let sink = self.optional(P::SinkLimit).map(f64::abs).or(source);
        // Zero in both effective directions selects the unlimited device;
        // zero in just one explicitly configured direction disables it.
        if source.unwrap_or(0.) == 0. && sink.unwrap_or(0.) == 0. {
            return [None, None];
        }
        let source_knee = self.get(P::SourceKnee, 0.1).abs();
        let sink_knee = self.get(P::SinkKnee, source_knee).abs();
        [(source, source_knee), (sink, sink_knee)].map(|(maximum, volts)| {
            maximum.map(|maximum| AmplifierCurrentLimit {
                maximum,
                knee: (magnitude * volts).min(maximum),
            })
        })
    }
}

impl BoundAmplifier<'_> {
    /// Normalize measured MULTGMAMP defaults and current-limiter settings.
    /// No implicit electrical admission is performed.
    /// # Errors
    /// Wrong selector, missing or zero gain, or unrepresentable material.
    pub fn multgm_settings(&self) -> Result<MultGmSettings> {
        use AmplifierParameter as P;
        ensure!(
            self.layout.kind == AmplifierKind::MultiplyingTransconductance,
            "not a multiplying transconductance amplifier"
        );
        let values = Values(&self.parameters);
        let gm = values.get(P::Transconductance, 0.);
        ensure!(
            gm != 0. && gm.is_finite(),
            "MULTGMAMP requires nonzero finite GM"
        );
        ensure!(
            values
                .optional(P::OutputLow)
                .is_none_or(|value| value >= 0.),
            "VOUTMIN must be nonnegative"
        );
        ensure!(
            values
                .optional(P::OutputHigh)
                .is_none_or(|value| value > 0.),
            "VOUTMAX must be positive"
        );
        let magnitude = gm.abs();
        let limits = values.current_limits(magnitude);
        // Current limiting narrows the crossover before branch evaluation.
        // If a hard limit is selected, the crossover disappears entirely.
        let crossover = limits.iter().flatten().fold(
            magnitude * (0.5 * values.nonzero(P::Crossover, 0.002).abs()),
            |width, limit| width.min(0.01 * limit.knee),
        );
        let source_compliance = values.nonzero(P::SourceCompliance, 0.5).abs();
        let sink_compliance = values.nonzero(P::SinkCompliance, source_compliance).abs();
        let rout = values.get(P::OutputResistance, 0.);
        let passive_shunt = if rout == 0. { 0. } else { 0.5 / rout };
        ensure!(
            crossover.is_finite() && passive_shunt.is_finite(),
            "unrepresentable amplifier output material"
        );
        Ok(MultGmSettings {
            transconductance: gm,
            input_offset: values.get(P::InputOffset, 0.),
            multiply_offset: values.get(P::MultiplyOffset, 0.),
            initial: values.optional(P::Initial),
            input_low: values.input_limit(P::InputLow, P::InputLowKnee),
            input_high: values.input_limit(P::InputHigh, P::InputHighKnee),
            output_low: values.optional(P::OutputLow),
            output_high: values.optional(P::OutputHigh),
            compliance: [source_compliance, sink_compliance],
            limits,
            crossover,
            passive_shunt,
            threshold: values.optional(P::Threshold),
            minimum_supply: values.get(P::Undervoltage, 0.).max(0.),
            input_network: values.input_network()?,
            output_capacitance: [
                values.get(P::CapPositive, 0.).max(0.),
                values.get(P::CapNegative, 0.).max(0.),
            ],
        })
    }
}

impl MultGmSettings {
    /// Resolve per-rail leakage from configured gmin plus explicit ROUT.
    /// # Errors
    /// Nonfinite or negative gmin or unrepresentable resulting conductance.
    pub fn leakage(self, gmin: f64) -> Result<f64> {
        let result = 0.001_f64.mul_add(gmin, self.passive_shunt);
        ensure!(
            gmin.is_finite() && gmin >= 0. && result.is_finite(),
            "invalid amplifier leakage"
        );
        Ok(result)
    }
}

impl AmplifierRecipe<'_> {
    /// Resolve lexical scalars at one electrical occurrence.
    /// # Errors
    /// Missing, nonfinite or unrepresentable material or exhausted budget.
    pub fn resolve(
        &self,
        context: &mut impl SpiceExpressionContext,
        budget: &WorkBudget,
    ) -> Result<BoundAmplifier<'_>> {
        let mut bind = || -> Result<_> {
            let parameters = resolve_scalars(&self.parameters, context, budget)?;
            let bound = BoundAmplifier {
                layout: self.layout,
                parameters,
            };
            if self.layout.kind == AmplifierKind::MultiplyingTransconductance {
                bound.multgm_settings()?;
            }
            Ok(bound)
        };
        bind().map_err(|error| source_error(self.declaration, &error))
    }
}

impl BuiltinDeclaration {
    /// Compile qualified source roles and amplifier scalar expressions.
    /// Unknown selectors or unqualified electrical layouts are diagnosed;
    /// compilation does not imply support for all analysis modes.
    /// # Errors
    /// Unsupported selector, port or attribute, invalid expression or budget.
    pub fn amplifier_recipe(&self, budget: &WorkBudget) -> Result<AmplifierRecipe<'_>> {
        let BuiltinLayout::Fixed {
            class: BuiltinClass::Amplifier,
            ports,
            selector,
        } = &self.layout
        else {
            return Err(reject(
                &self.origin,
                Feature::SpecialDevice,
                "not an amplifier declaration",
            ));
        };
        let kind = match selector.to_ascii_uppercase().as_str() {
            "MULTGMAMP" => AmplifierKind::MultiplyingTransconductance,
            "RROPAMP" => AmplifierKind::RailToRailOpAmp,
            _ => {
                return Err(reject(
                    &self.origin,
                    Feature::SpecialDevice,
                    &format!("unqualified amplifier selector {selector}"),
                ));
            }
        };
        self.compile_amplifier(kind, ports, budget)
            .map_err(|error| source_error(self, &error))
    }

    fn compile_amplifier<'a>(
        &'a self,
        kind: AmplifierKind,
        ports: &'a [BuiltinPort],
        budget: &WorkBudget,
    ) -> Result<AmplifierRecipe<'a>> {
        let [
            positive_supply,
            negative_supply,
            output,
            inverting,
            noninverting,
            multiply_positive,
            multiply_negative,
            inverting_secondary,
            noninverting_secondary,
            enable,
            reserved @ ..,
        ] = ports
        else {
            anyhow::bail!("incomplete amplifier port layout");
        };
        ensure!(
            [
                positive_supply,
                negative_supply,
                output,
                inverting,
                noninverting
            ]
            .iter()
            .all(|port| matches!(port, BuiltinPort::Node(_))),
            "amplifier requires supply, output and primary input terminals"
        );
        ensure!(
            reserved
                .iter()
                .all(|port| matches!(port, BuiltinPort::Unassigned)),
            "unqualified connected reserved amplifier slot"
        );
        let layout = AmplifierLayout {
            kind,
            positive_supply,
            negative_supply,
            output,
            inverting,
            noninverting,
            multiply_positive,
            multiply_negative,
            inverting_secondary,
            noninverting_secondary,
            enable,
            reserved: reserved.try_into()?,
        };
        let selected = scalar_assignments(&self.parameter_text, budget, |name| {
            AmplifierParameter::parse(name, kind)
        })?;
        let parameters = compile_scalars(selected, &self.origin, budget)?;
        Ok(AmplifierRecipe {
            declaration: self,
            layout,
            parameters,
        })
    }
}
