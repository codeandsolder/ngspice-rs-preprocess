//! QSPICE amplifier source roles and occurrence-specific material settings.
//!
//! The normalized settings describe the independent terminal measurements.
//! Electrical execution, derivatives and integration belong to the shared
//! material kernel and its native consumer, not this source adapter.
use super::{
    BuiltinClass, BuiltinDeclaration, BuiltinLayout, BuiltinPort,
    attributes::{
        StaticValue, compile_scalars, native_parameters, resolve_scalars, scalar_assignments,
        source_error,
    },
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

impl<'a> AmplifierLayout<'a> {
    /// Primary and secondary candidates for the oriented differential inputs.
    ///
    /// The two pairs are noninverting and inverting, respectively.
    /// Each pair selects its lower connected input. The RROPAMP source
    /// crosses the secondary terminals relative to MULTGMAMP.
    #[must_use = "the ordered candidates determine the oriented receiver inputs"]
    pub const fn differential_candidates(&self) -> [[&'a BuiltinPort; 2]; 2] {
        let (positive_secondary, negative_secondary) = match self.kind {
            AmplifierKind::MultiplyingTransconductance => {
                (self.noninverting_secondary, self.inverting_secondary)
            }
            AmplifierKind::RailToRailOpAmp => {
                (self.inverting_secondary, self.noninverting_secondary)
            }
        };
        [
            [self.noninverting, positive_secondary],
            [self.inverting, negative_secondary],
        ]
    }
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
    /// Input-buffer bandwidth.
    Bandwidth,
    /// Op-amp gain bandwidth.
    GainBandwidth,
    /// Signed transconductance (ignored for the rail-to-rail op-amp).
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
    /// Canonical attribute name for occurrence descriptors.
    #[must_use = "the name preserves the typed source attribute identity"]
    pub const fn name(self) -> &'static str {
        match self {
            Self::OpenLoopGain => "avol",
            Self::CapInputCommon => "capincm",
            Self::CapInputDifferential => "capinnm",
            Self::CapPositive => "capvdd",
            Self::CapNegative => "capvss",
            Self::CapMiller => "cmiller",
            Self::VoltageNoise => "en",
            Self::VoltageNoiseCorner => "enk",
            Self::Bandwidth => "ft",
            Self::GainBandwidth => "gbw",
            Self::Transconductance => "gm",
            Self::Initial => "ic",
            Self::CurrentNoise => "in",
            Self::CommonCurrentNoise => "inf",
            Self::CurrentNoiseCorner => "ink",
            Self::SinkLimit => "isnk",
            Self::SinkKnee => "isnkknee",
            Self::SourceLimit => "isrc",
            Self::SourceKnee => "isrcknee",
            Self::Multiplicity => "m",
            Self::PhaseMargin => "phi",
            Self::Threshold => "ref",
            Self::SpecifiedLoad => "rload",
            Self::OutputResistance => "rout",
            Self::SlewRate => "slew",
            Self::Temperature => "temp",
            Self::TimeTolerance => "ttol",
            Self::Undervoltage => "uvlo",
            Self::Crossover => "vcross",
            Self::SourceCompliance => "vdsat",
            Self::SinkCompliance => "vdsat2",
            Self::InputHigh => "vinhigh",
            Self::InputHighKnee => "vinhighknee",
            Self::InputLow => "vinlow",
            Self::InputLowKnee => "vinlowknee",
            Self::InputOffset => "vos1",
            Self::MultiplyOffset => "vos2",
            Self::OutputHigh => "voutmax",
            Self::OutputLow => "voutmin",
            Self::ImpedanceAtBandwidth => "zx",
        }
    }

    /// Resolve a source attribute or a documented alias.
    /// # Errors
    /// Unsupported attribute or attribute from the wrong amplifier family.
    pub fn from_name(name: &str, kind: AmplifierKind) -> Result<Self> {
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
        ensure!(
            parameter.valid_for(kind),
            "attribute {name} is not qualified for {kind:?}"
        );
        Ok(parameter)
    }

    const fn valid_for(self, kind: AmplifierKind) -> bool {
        !matches!(
            self,
            Self::OpenLoopGain
                | Self::CapMiller
                | Self::GainBandwidth
                | Self::PhaseMargin
                | Self::SpecifiedLoad
                | Self::SlewRate
                | Self::ImpedanceAtBandwidth
        ) || matches!(kind, AmplifierKind::RailToRailOpAmp)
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
/// With a positive bandwidth each selected input drives an ideal unity-gain
/// buffer followed by a one-ohm series resistor; the capacitance network
/// attaches to the two internal nodes instead. Each internal node also has
/// the bandwidth capacitance to the negative supply. Without this independent
/// pole, the capacitances attach to the phase-filter output when present
/// (see the op-amp settings), or directly to the selected input terminals.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AmplifierInputNetwork {
    /// Capacitance from each input node to each supply.
    pub rail: f64,
    /// Capacitance between the two input nodes.
    pub differential: f64,
    /// Additional internal FT pole capacitance to VSS, if specified.
    pub ft_pole: Option<f64>,
}

/// Source noise coefficients shared by the amplifier families.
///
/// The physical solver owns noise-source placement and covariance. The
/// density coefficients are positive amplitudes, whereas the two corner
/// parameters retain their sign (a negative corner can make a spectrum
/// nonphysical at low frequency and must not silently become positive).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AmplifierNoise {
    /// Input-referred voltage noise amplitude in V/sqrt(Hz).
    pub voltage: f64,
    /// Signed voltage-noise corner in Hz.
    pub voltage_corner: f64,
    /// Independent current noise amplitude at each primary input in A/sqrt(Hz).
    pub current: f64,
    /// Signed input-current noise corner in Hz.
    pub current_corner: f64,
    /// Shared frequency-proportional input current noise coefficient.
    pub common_current: f64,
}

/// Active branch selection and current amplitude law.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum AmplifierDriveLaw {
    /// Complementary branches with nonnegative smoothing and current limits.
    Complementary {
        /// Source and sink current limits, respectively.
        limits: [Option<AmplifierCurrentLimit>; 2],
        /// Actual crossover half-width in amperes.
        crossover: f64,
    },
    /// Rational pole limiter generated by a negative derived stage gain.
    ///
    /// For signed current command e, select the source branch for e>0,
    /// the sink for e below -`negative_cutoff`, and neither otherwise.
    /// For selected magnitude x, the branch amplitude is x/(1-x/pole)
    /// for 0<x<pole, zero above the pole. The exact pole is singular.
    PoleLimited {
        /// Positive location of the current-law pole in amperes.
        pole: f64,
        /// Magnitude of the negative-side cutoff in amperes.
        negative_cutoff: f64,
    },
}

/// Material for a complementary rail-powered driver stage.
///
/// The command voltage is already oriented and limited by the source-specific
/// control law. Both amplifier families use the same physical stage representation.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AmplifierStage {
    /// Positive transconductance magnitude.
    pub transconductance: f64,
    /// Source and sink compliance voltages, in that order.
    pub compliance: [f64; 2],
    /// Active branch selection and current amplitude law.
    pub law: AmplifierDriveLaw,
    /// Passive conductance to each supply, excluding configured gmin.
    pub passive_shunt: f64,
}

/// Common control settings, with the input offset already normalized to
/// the sign of the noninverting-minus-inverting differential.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AmplifierControl {
    /// Offset added to the selected differential input before gain polarity.
    pub input_offset: f64,
    /// Offset added to the multiplier differential only when both ports exist.
    pub multiply_offset: f64,
    /// Explicit initial source command, with the original source sign.
    pub initial: Option<f64>,
    /// Optional lower input limit.
    pub input_low: Option<AmplifierInputLimit>,
    /// Optional upper input limit, effective only for MULTGMAMP.
    pub input_high: Option<AmplifierInputLimit>,
    /// Optional lower output-command clamp measured from VSS.
    /// Reversed bounds must not be reduced to ordinary interval clipping.
    pub output_low: Option<f64>,
    /// Optional upper output-command clamp measured from VSS.
    pub output_high: Option<f64>,
    /// Explicit threshold offset, or None for supply midpoint.
    /// Enable requires its terminal voltage to exceed VSS plus this offset,
    /// or the supply midpoint when absent.
    pub threshold: Option<f64>,
    /// Minimum operating supply span, with equality admitted.
    pub minimum_supply: f64,
    /// Optional positive tolerance for locating enable and UVLO crossings.
    /// This is a solver event-localization setting, not a physical delay.
    pub time_tolerance: Option<f64>,
}

/// Numeric source contract for MULTGMAMP, not an electrical model.
///
/// Apply input shaping and selection, add the input offset, apply gain
/// polarity, clamp the output-relative command, and then apply the optional
/// multiplier before evaluating the shared driver stage.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MultGmSettings {
    /// Single physical complementary driver stage.
    pub drive: AmplifierStage,
    /// Negative GM reverses the input command before output clamps.
    pub polarity: f64,
    /// Source-specific controls and optional initial command.
    pub control: AmplifierControl,
    /// Input capacitance and optional internally buffered bandwidth network.
    pub input_network: AmplifierInputNetwork,
    /// Output capacitances to positive and negative rails, respectively.
    pub output_capacitance: [f64; 2],
}

/// Source-normalized material for the RROPAMP two-stage Miller network.
///
/// No nonlinear execution or dynamic state is supplied by this source adapter.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RrOpAmpSettings {
    /// First physical stage, driven by -polarity times the oriented
    /// differential command after optional multiplication. Its output is
    /// the internal Miller node, not an ideal unlimited gain voltage.
    pub input_stage: AmplifierStage,
    /// Second physical stage, driven by polarity*(midpoint - Miller node)
    /// before output clamps. UVLO gates this stage only;
    /// enable gates both physical stages.
    pub output_stage: AmplifierStage,
    /// Sign of the derived stage gains; both physical commands reverse
    /// when the derived transconductances are negative.
    pub polarity: f64,
    /// Source controls. Explicit IC overrides the two commands with
    /// polarity*IC for the first stage and -IC for the second during OP.
    pub control: AmplifierControl,
    /// Miller capacitance between the two stage nodes.
    pub miller_capacitance: f64,
    /// Time constant of the additional phase compensation network.
    /// Its transfer is (1+x)/(1+6x+17.5x²+31.25x³), x=s*time.
    /// Its output impedance is (1+6x+12.5x²)/(1+6x+17.5x²+31.25x³)
    /// ohms. When FT is absent, the input capacitance network loads this
    /// impedance directly; with FT present, an independent buffered RC
    /// stage follows the phase filter. None selects the unmodified stage.
    pub phase_time: Option<f64>,
    /// Input capacitance topology, including independently specified FT.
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
    /// Numeric occurrence attributes, independent of source node identities.
    pub parameters: AmplifierParameters,
}

/// Evaluated source parameters, independent of ports, expressions and parsing.
#[derive(Clone, Debug, PartialEq)]
pub struct AmplifierParameters {
    kind: AmplifierKind,
    attributes: BTreeMap<AmplifierParameter, f64>,
}

/// Qualified physical settings selected by the numeric occurrence contract.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum AmplifierMaterial {
    /// Single-stage multiplying transconductance driver.
    Multiplying(MultGmSettings),
    /// Two-stage Miller amplifier with optional phase compensation.
    Miller(RrOpAmpSettings),
}

impl AmplifierParameters {
    /// Bind an already evaluated, typed attribute map without a source declaration.
    /// # Errors
    /// Nonfinite value or attribute not supported by the selected family.
    pub fn new(kind: AmplifierKind, attributes: BTreeMap<AmplifierParameter, f64>) -> Result<Self> {
        ensure!(
            attributes
                .iter()
                .all(|(key, value)| key.valid_for(kind) && value.is_finite()),
            "invalid {kind:?} occurrence attribute"
        );
        Ok(Self { kind, attributes })
    }

    /// Explicit attributes, preserving absence versus explicit zero.
    #[must_use = "the original numeric attributes retain source material identity"]
    pub const fn attributes(&self) -> &BTreeMap<AmplifierParameter, f64> {
        &self.attributes
    }

    /// Prepare the selected physical topology and stage material.
    /// # Errors
    /// Invalid or unrepresentable physical settings.
    pub fn prepare(&self) -> Result<AmplifierMaterial> {
        match self.kind {
            AmplifierKind::MultiplyingTransconductance => {
                self.multgm_settings().map(AmplifierMaterial::Multiplying)
            }
            AmplifierKind::RailToRailOpAmp => {
                self.rropamp_settings().map(AmplifierMaterial::Miller)
            }
        }
    }
}

struct Values<'a>(&'a BTreeMap<AmplifierParameter, f64>);

impl Values<'_> {
    fn optional(&self, key: AmplifierParameter) -> Option<f64> {
        self.0.get(&key).copied()
    }

    fn get(&self, key: AmplifierParameter, default: f64) -> f64 {
        self.optional(key).unwrap_or(default)
    }

    fn positive(&self, key: AmplifierParameter, default: f64) -> f64 {
        self.optional(key).filter(|v| *v > 0.).unwrap_or(default)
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
        let rail = common * 0.25;
        ensure!(normal >= rail, "CAPINNM must be at least CAPINCM/4");
        let bandwidth = self.get(P::Bandwidth, 0.);
        let ft_pole = (bandwidth > 0.).then(|| bandwidth.recip() / std::f64::consts::TAU);
        ensure!(
            ft_pole.is_none_or(|value| value.is_finite() && value > 0.),
            "unrepresentable amplifier bandwidth capacitance"
        );
        Ok(AmplifierInputNetwork {
            rail,
            differential: normal - rail,
            ft_pole,
        })
    }

    fn control(&self, kind: AmplifierKind) -> Result<AmplifierControl> {
        use AmplifierParameter as P;
        let output_low = self.optional(P::OutputLow);
        let output_high = self.optional(P::OutputHigh);
        ensure!(
            output_low.is_none_or(|value| value >= 0.),
            "VOUTMIN must be nonnegative"
        );
        ensure!(
            output_high.is_none_or(|value| value > 0.),
            "VOUTMAX must be positive"
        );
        Ok(AmplifierControl {
            input_offset: match kind {
                AmplifierKind::MultiplyingTransconductance => self.get(P::InputOffset, 0.),
                AmplifierKind::RailToRailOpAmp => -self.get(P::InputOffset, 0.),
            },
            multiply_offset: self.get(P::MultiplyOffset, 0.),
            initial: self.optional(P::Initial),
            input_low: self.input_limit(P::InputLow, P::InputLowKnee),
            input_high: match kind {
                AmplifierKind::MultiplyingTransconductance => {
                    self.input_limit(P::InputHigh, P::InputHighKnee)
                }
                AmplifierKind::RailToRailOpAmp => None,
            },
            output_low,
            output_high,
            threshold: self.optional(P::Threshold),
            minimum_supply: self.get(P::Undervoltage, 0.).max(0.),
            time_tolerance: self.optional(P::TimeTolerance).filter(|value| *value > 0.),
        })
    }

    fn output_stage(
        &self,
        magnitude: f64,
        default_compliance: f64,
        passive_shunt: f64,
    ) -> Result<AmplifierStage> {
        use AmplifierParameter as P;
        let source = self.nonzero(P::SourceCompliance, default_compliance).abs();
        let sink = self.nonzero(P::SinkCompliance, source).abs();
        let limits = self.current_limits(magnitude);
        AmplifierStage::new(
            magnitude,
            [source, sink],
            limits,
            self.nonzero(P::Crossover, 0.002).abs(),
            passive_shunt,
        )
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

/// The source phase adjustment is monotone over the measured range
/// 0..145 degrees. Solve once at material binding, not at each load.
fn phase_time(target: f64, bandwidth: f64) -> Result<Option<f64>> {
    if target <= 0. {
        return Ok(None);
    }
    let target = target.min(145_f64.to_radians());
    let mut low = 0_f64;
    let mut high = 0.4_f64;
    for _ in 0..64 {
        let d = low.midpoint(high);
        let square = d * d;
        let phase =
            (d * 31.25_f64.mul_add(-square, 6.)).atan2(17.5_f64.mul_add(-square, 1.)) - d.atan();
        if phase < target {
            low = d;
        } else {
            high = d;
        }
    }
    let time = (low.midpoint(high) / std::f64::consts::TAU) / bandwidth;
    ensure!(
        time.is_finite() && time > 0.,
        "unrepresentable amplifier phase time"
    );
    Ok(Some(time))
}

impl AmplifierParameters {
    /// Normalize measured noise settings without assigning solver noise stamps.
    /// Nonpositive amplitudes disable the corresponding noise source;
    /// signed corner parameters are preserved for frequency-domain diagnostics.
    #[must_use = "the coefficients describe the bound noise sources"]
    pub fn noise(&self) -> AmplifierNoise {
        use AmplifierParameter as P;
        let values = Values(&self.attributes);
        AmplifierNoise {
            voltage: values.get(P::VoltageNoise, 0.).max(0.),
            voltage_corner: values.get(P::VoltageNoiseCorner, 0.),
            current: values.get(P::CurrentNoise, 0.).max(0.),
            current_corner: values.get(P::CurrentNoiseCorner, 0.),
            common_current: values.get(P::CommonCurrentNoise, 0.).max(0.),
        }
    }

    /// Normalize the measured two-stage RROPAMP material and optional phase
    /// compensation. The phase target uses the unloaded compensation
    /// network with its specified resistive load, excluding output
    /// capacitances and configured numerical leakage.
    /// # Errors
    /// Wrong selector, degenerate gain-stage material, invalid capacitance,
    /// or unrepresentable physical parameters.
    pub fn rropamp_settings(&self) -> Result<RrOpAmpSettings> {
        use AmplifierParameter as P;
        ensure!(
            self.kind == AmplifierKind::RailToRailOpAmp,
            "not a rail-to-rail op-amp"
        );
        let values = Values(&self.attributes);
        let avol = values.positive(P::OpenLoopGain, 1e6);
        let bandwidth = values.positive(P::GainBandwidth, 5e6);
        let load = values.positive(P::SpecifiedLoad, 2000.);
        let rout = values.positive(P::OutputResistance, 10_000.);
        let zx = values.positive(P::ImpedanceAtBandwidth, 100.);
        let miller_capacitance = values.positive(P::CapMiller, 1e-12);
        let load_conductance = load.recip() + rout.recip();
        let output_transconductance = zx.recip() - load_conductance;
        ensure!(
            output_transconductance != 0. && output_transconductance.is_finite(),
            "degenerate RROPAMP output stage"
        );
        let polarity = output_transconductance.signum();
        let magnitude = output_transconductance.abs();
        let angular_capacitance = (bandwidth * miller_capacitance) * std::f64::consts::TAU;
        let input_transconductance = angular_capacitance / (zx * magnitude);
        let input_conductance = (input_transconductance / avol) * (magnitude / load_conductance);
        let passive_shunt = 0.5 / rout;
        ensure!(
            [
                angular_capacitance,
                input_transconductance,
                input_conductance,
                passive_shunt,
                load_conductance,
            ]
            .into_iter()
            .all(|value| value.is_finite() && value > 0.),
            "unrepresentable RROPAMP stage material"
        );
        let phase_time = if let Some(target) = values.optional(P::PhaseMargin) {
            // A negative derived gain changes the Miller zero from RHP
            // to LHP; use the signed principal arctangent, not atan2 on
            // the signed gain. The dominant-pole phase remains positive.
            let zero_lag = (angular_capacitance / output_transconductance).atan();
            let pole_ratio = (angular_capacitance / input_conductance)
                * (1. + (output_transconductance + input_conductance) / load_conductance);
            let natural_margin = std::f64::consts::PI - zero_lag - pole_ratio.atan();
            phase_time(natural_margin - target.to_radians(), bandwidth)?
        } else {
            None
        };
        let output_stage = values.output_stage(magnitude, 0.25, passive_shunt)?;
        let slew = values.positive(P::SlewRate, 5e6);
        let slew_current = (miller_capacitance * slew) / (zx * magnitude);
        ensure!(
            slew_current.is_finite() && slew_current > 0.,
            "unrepresentable RROPAMP slew current"
        );
        let input_compliance = output_stage.compliance.map(|volts| volts * 0.25);
        let input_stage = if polarity > 0. {
            let limit = AmplifierCurrentLimit {
                maximum: slew_current,
                knee: (input_transconductance * 0.1).min(slew_current),
            };
            AmplifierStage::new(
                input_transconductance,
                input_compliance,
                [Some(limit); 2],
                0.002,
                input_conductance * 0.5,
            )?
        } else {
            // The signed derived slew current generates an asymmetric
            // cutoff and a rational pole, not a positive saturation limit.
            AmplifierStage::with_law(
                input_transconductance,
                input_compliance,
                AmplifierDriveLaw::PoleLimited {
                    pole: slew_current,
                    negative_cutoff: 0.01 * slew_current,
                },
                input_conductance * 0.5,
            )?
        };
        Ok(RrOpAmpSettings {
            input_stage,
            output_stage,
            polarity,
            control: values.control(self.kind)?,
            miller_capacitance,
            phase_time,
            input_network: values.input_network()?,
            output_capacitance: [
                values.get(P::CapPositive, 0.).max(0.),
                values
                    .get(P::CapNegative, 0.01 * miller_capacitance)
                    .max(0.),
            ],
        })
    }

    /// Normalize measured MULTGMAMP defaults and current-limiter settings.
    /// No implicit electrical admission is performed.
    /// # Errors
    /// Wrong selector, missing or zero gain, or unrepresentable material.
    pub fn multgm_settings(&self) -> Result<MultGmSettings> {
        use AmplifierParameter as P;
        ensure!(
            self.kind == AmplifierKind::MultiplyingTransconductance,
            "not a multiplying transconductance amplifier"
        );
        let values = Values(&self.attributes);
        let gm = values.get(P::Transconductance, 0.);
        ensure!(
            gm != 0. && gm.is_finite(),
            "MULTGMAMP requires nonzero finite GM"
        );
        let rout = values.get(P::OutputResistance, 0.);
        let passive_shunt = if rout == 0. { 0. } else { 0.5 / rout };
        Ok(MultGmSettings {
            drive: values.output_stage(gm.abs(), 0.5, passive_shunt)?,
            polarity: gm.signum(),
            control: values.control(self.kind)?,
            input_network: values.input_network()?,
            output_capacitance: [
                values.get(P::CapPositive, 0.).max(0.),
                values.get(P::CapNegative, 0.).max(0.),
            ],
        })
    }
}

impl AmplifierStage {
    fn new(
        transconductance: f64,
        compliance: [f64; 2],
        limits: [Option<AmplifierCurrentLimit>; 2],
        crossover_volts: f64,
        passive_shunt: f64,
    ) -> Result<Self> {
        // Current limiting narrows the crossover before branch evaluation.
        // If a hard limit is selected, the crossover disappears entirely.
        let crossover = limits.iter().flatten().fold(
            transconductance * (0.5 * crossover_volts),
            |width, limit| width.min(0.01 * limit.knee),
        );
        Self::with_law(
            transconductance,
            compliance,
            AmplifierDriveLaw::Complementary { limits, crossover },
            passive_shunt,
        )
    }

    fn with_law(
        transconductance: f64,
        compliance: [f64; 2],
        law: AmplifierDriveLaw,
        passive_shunt: f64,
    ) -> Result<Self> {
        let representable_law = match law {
            AmplifierDriveLaw::Complementary { limits, crossover } => {
                crossover.is_finite()
                    && crossover >= 0.
                    && limits.iter().flatten().all(|limit| {
                        limit.maximum.is_finite()
                            && limit.maximum >= 0.
                            && limit.knee.is_finite()
                            && limit.knee >= 0.
                            && limit.knee <= limit.maximum
                    })
            }
            AmplifierDriveLaw::PoleLimited {
                pole,
                negative_cutoff,
            } => pole.is_finite() && pole > 0. && negative_cutoff > 0. && negative_cutoff < pole,
        };
        ensure!(
            transconductance.is_finite()
                && transconductance > 0.
                && compliance.iter().all(|v| v.is_finite() && *v > 0.)
                && representable_law
                && passive_shunt.is_finite(),
            "unrepresentable amplifier stage material"
        );
        Ok(Self {
            transconductance,
            compliance,
            law,
            passive_shunt,
        })
    }

    /// Resolve per-rail leakage from configured gmin and passive shunt.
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

impl<'a> AmplifierRecipe<'a> {
    /// Ordered source terminal roles, before occurrence binding.
    #[must_use = "terminal roles determine the prepared descriptor port order"]
    pub const fn layout(&self) -> AmplifierLayout<'a> {
        self.layout
    }

    /// Emit explicit canonical lexical setters for a prepared occurrence.
    /// No default or electrical topology is selected during serialization.
    /// # Errors
    /// Exhausted emission budget.
    pub fn native_parameters(&self, budget: &WorkBudget) -> Result<String> {
        native_parameters(&self.parameters, AmplifierParameter::name, budget)
    }

    /// Resolve lexical scalars at one electrical occurrence.
    /// # Errors
    /// Missing, nonfinite or unrepresentable material or exhausted budget.
    pub fn resolve(
        &self,
        context: &mut impl SpiceExpressionContext,
        budget: &WorkBudget,
    ) -> Result<BoundAmplifier<'a>> {
        let mut bind = || -> Result<_> {
            let parameters = AmplifierParameters::new(
                self.layout.kind,
                resolve_scalars(&self.parameters, context, budget)?,
            )?;
            if self.layout.kind == AmplifierKind::MultiplyingTransconductance {
                parameters.prepare()?;
            } else {
                Values(parameters.attributes()).input_network()?;
            }
            Ok(BoundAmplifier {
                layout: self.layout,
                parameters,
            })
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
            AmplifierParameter::from_name(name, kind)
        })?;
        let parameters = compile_scalars(selected, &self.origin, budget)?;
        Ok(AmplifierRecipe {
            declaration: self,
            layout,
            parameters,
        })
    }
}
