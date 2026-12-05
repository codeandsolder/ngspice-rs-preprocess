//! Complementary driver current and explicit local derivatives.
use super::{require, scaled::Wide};
mod amplitude;
pub mod input;
pub use amplitude::CurrentLimit;
use amplitude::{Amplitude, CommandLaw};
use model_kernel_api::Result;

/// Explicit small-signal derivative policy for a complementary output stage.
///
/// The exact nonlinear derivative is always available. Alternate analysis
/// policies must be explicitly selected rather than changing Newton stamps.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Linearization {
    /// Suppress the command derivative where rail compliance is negative.
    pub clamp_negative_gain: bool,
    /// Multiplier of the nonlinear rail compliance derivative.
    pub compliance_slope_scale: f64,
}

impl Linearization {
    /// Small-signal tangent equal to the exact nonlinear DC derivative.
    pub const EXACT: Self = Self {
        clamp_negative_gain: false,
        compliance_slope_scale: 1.,
    };
}

/// One rail branch, oriented along the requested source or sink current.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BranchResponse {
    /// Branch current in amperes.
    pub current: f64,
    /// Derivative with respect to the local requested command (volts or amperes).
    pub command_derivative: f64,
    /// Derivative with respect to the local rail-to-output voltage drop.
    pub drop_derivative: f64,
}

/// Both complementary branches. Net delivered output current is source
/// minus sink; rail current observations use the two branches separately.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DriverResponse {
    /// Positive rail to output.
    pub source: BranchResponse,
    /// Output to negative rail.
    pub sink: BranchResponse,
}

/// One rail branch's small-signal tangent, without a nonlinear current.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BranchTangent {
    /// Derivative with respect to the local requested command (volts or amperes).
    pub command_derivative: f64,
    /// Derivative with respect to the local rail-to-output voltage drop.
    pub drop_derivative: f64,
}

impl From<BranchResponse> for BranchTangent {
    fn from(response: BranchResponse) -> Self {
        Self {
            command_derivative: response.command_derivative,
            drop_derivative: response.drop_derivative,
        }
    }
}

/// Both rail tangents for the selected small-signal analysis policy.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DriverTangents {
    /// Positive rail to output.
    pub source: BranchTangent,
    /// Output to negative rail.
    pub sink: BranchTangent,
}

/// Independent rail material; leakage is the deterministic conductance.
/// The thermal conductance is explicit, rather than inferred from the
/// nonlinear derivative or the possibly signed/noiseless leakage.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RailMaterial {
    /// Positive rail compliance width in volts.
    pub compliance_voltage: f64,
    /// Deterministic rail-to-output conductance in siemens.
    pub leakage: f64,
    /// Independent passive thermal conductance in siemens (zero is noiseless).
    pub thermal_conductance: f64,
    /// Optional finite current limit, in amperes.
    pub limit: Option<CurrentLimit>,
}

/// Independent rail-current noise coefficients per 4*k*T. Each source
/// returns through its own rail, preserving output/rail covariance.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct DriverNoise {
    /// Source branch coefficient.
    pub source: f64,
    /// Sink branch coefficient.
    pub sink: f64,
}

/// Exact nonlinear affine branch response in independent local coordinates.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AffineBranchResponse {
    /// Rail-oriented current in amperes.
    pub current: f64,
    /// Partial derivative with respect to the branch-selection command.
    pub selector_derivative: f64,
    /// Partial derivative with respect to the affine command.
    pub affine_derivative: f64,
    /// Partial derivative with respect to rail-to-output voltage drop.
    pub drop_derivative: f64,
}

/// Both affine rail responses; the sink uses negated command coordinates.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AffineDriverResponse {
    /// Positive rail to output.
    pub source: AffineBranchResponse,
    /// Output to negative rail.
    pub sink: AffineBranchResponse,
}

#[derive(Clone, Copy, Debug)]
struct RailBranch {
    material: RailMaterial,
    law: CommandLaw,
}

impl RailBranch {
    fn new(material: RailMaterial, law: CommandLaw) -> Result<Self> {
        require(
            material.compliance_voltage.is_finite()
                && material.compliance_voltage > 0.
                && material.leakage.is_finite()
                && material.thermal_conductance.is_finite()
                && material.thermal_conductance >= 0.,
            "invalid driver rail material",
        )?;
        Ok(Self { material, law })
    }

    fn compliance(self, drop: f64) -> (Wide, Wide) {
        let voltage = self.material.compliance_voltage;
        let width = Wide::new(voltage);
        if drop >= voltage {
            (Wide::new(1.), Wide::ZERO)
        } else {
            let ratio = Wide::new(drop).quotient(width);
            if drop <= 0. {
                (ratio.times(2.), Wide::new(2.).quotient(width))
            } else {
                (
                    ratio.times(2. - ratio.value()),
                    Wide::new(voltage - drop)
                        .quotient(width)
                        .times(2.)
                        .quotient(width),
                )
            }
        }
    }

    fn amplitude(self, command: f64, powered: bool) -> Result<Amplitude> {
        if powered {
            self.law.evaluate(command)
        } else {
            Ok(Amplitude::ZERO)
        }
    }

    fn tangent(
        self,
        amplitude: Amplitude,
        compliance: Wide,
        slope: Wide,
        drop: f64,
        linearization: Linearization,
    ) -> Result<BranchTangent> {
        let response = BranchTangent {
            command_derivative: if linearization.clamp_negative_gain && drop < 0. {
                0.
            } else {
                amplitude.gain.product(compliance).value()
            },
            drop_derivative: amplitude.current.product(slope).multiply_add(
                Wide::new(linearization.compliance_slope_scale),
                Wide::new(self.material.leakage),
            ),
        };
        require(
            response.command_derivative.is_finite() && response.drop_derivative.is_finite(),
            "nonrepresentable complementary driver tangent",
        )?;
        Ok(response)
    }

    fn branch(self, command: f64, drop: f64, powered: bool) -> Result<BranchResponse> {
        let amplitude = self.amplitude(command, powered)?;
        let (compliance, slope) = self.compliance(drop);
        let tangent = self.tangent(amplitude, compliance, slope, drop, Linearization::EXACT)?;
        let current = amplitude
            .current
            .multiply_add(compliance, Wide::new(self.material.leakage).times(drop));
        require(
            current.is_finite(),
            "nonrepresentable complementary driver current",
        )?;
        Ok(BranchResponse {
            current,
            command_derivative: tangent.command_derivative,
            drop_derivative: tangent.drop_derivative,
        })
    }

    fn small_signal(
        self,
        command: f64,
        drop: f64,
        powered: bool,
        linearization: Linearization,
    ) -> Result<BranchTangent> {
        let amplitude = self.amplitude(command, powered)?;
        let (compliance, slope) = self.compliance(drop);
        self.tangent(amplitude, compliance, slope, drop, linearization)
    }

    fn affine(
        self,
        selector: f64,
        affine: f64,
        drop: f64,
        powered: bool,
    ) -> Result<AffineBranchResponse> {
        let amplitude = self.amplitude(selector, powered)?;
        let (compliance, slope) = self.compliance(drop);
        let delta = Wide::new(affine).sum(Wide::new(-selector));
        let correction = if drop > 0. {
            amplitude.gain.product(delta)
        } else {
            Wide::ZERO
        };
        let affine_gain = if drop > 0. {
            amplitude.gain.product(compliance)
        } else {
            Wide::ZERO
        };
        let selector_gain = if drop > 0. {
            // Cancellation of the two first-derivative terms is exact.
            amplitude.curvature.product(delta).product(compliance)
        } else {
            amplitude.gain.product(compliance)
        };
        let corrected = amplitude.current.sum(correction);
        let response = AffineBranchResponse {
            current: corrected
                .multiply_add(compliance, Wide::new(self.material.leakage).times(drop)),
            selector_derivative: selector_gain.value(),
            affine_derivative: affine_gain.value(),
            drop_derivative: corrected.multiply_add(slope, Wide::new(self.material.leakage)),
        };
        require(
            [
                response.current,
                response.selector_derivative,
                response.affine_derivative,
                response.drop_derivative,
            ]
            .iter()
            .all(|v| v.is_finite()),
            "nonrepresentable affine driver response",
        )?;
        Ok(response)
    }
}

/// Prepared complementary output material. Independent rail branches share
/// the same constitutive compliance law, with an explicit command law.
#[derive(Clone, Copy, Debug)]
pub struct ComplementaryDriver {
    source: RailBranch,
    sink: RailBranch,
}

impl ComplementaryDriver {
    /// Symmetric voltage-command driver with signed resistance and leakage.
    /// This physical configuration has no finite branch limit and no implicit
    /// thermal source. Crossover is in volts.
    /// # Errors
    /// Invalid or unrepresentable resistance, transition or rail material.
    pub fn new(
        resistance: f64,
        crossover: f64,
        compliance_voltage: f64,
        leakage: f64,
    ) -> Result<Self> {
        let conductance = resistance.recip();
        require(
            conductance.is_finite() && conductance != 0.,
            "invalid driver resistance",
        )?;
        let rail = RailMaterial {
            compliance_voltage,
            leakage,
            thermal_conductance: 0.,
            limit: None,
        };
        Self::complementary(crossover, conductance, rail, rail)
    }

    /// Construct a driver with current-command coordinates in amperes.
    /// Crossover is a nonnegative half-width in amperes; both rail materials
    /// independently specify compliance, leakage, noise and optional limits.
    /// # Errors
    /// Invalid crossover or rail material.
    pub fn from_current_command(
        crossover: f64,
        source: RailMaterial,
        sink: RailMaterial,
    ) -> Result<Self> {
        Self::complementary(crossover, 1., source, sink)
    }

    fn complementary(
        crossover: f64,
        conductance: f64,
        source: RailMaterial,
        sink: RailMaterial,
    ) -> Result<Self> {
        require(
            crossover.is_finite() && crossover >= 0.,
            "invalid driver crossover",
        )?;
        let branch = |material: RailMaterial| {
            RailBranch::new(
                material,
                CommandLaw::Complementary {
                    crossover,
                    conductance,
                    limit: material.limit,
                },
            )
        };
        Ok(Self {
            source: branch(source)?,
            sink: branch(sink)?,
        })
    }

    /// Construct a signed pole-limited current-command stage. Source is
    /// selected above zero, sink below the negative cutoff magnitude. The
    /// selected branch has amplitude x/(1-x/pole) below the pole, zero above,
    /// and a singular response at the pole. No saturating limits are used.
    /// # Errors
    /// Invalid pole/cutoff, rail material, or conflicting finite limit.
    pub fn from_pole_command(
        pole: f64,
        negative_cutoff: f64,
        source: RailMaterial,
        sink: RailMaterial,
    ) -> Result<Self> {
        require(
            pole.is_finite()
                && pole > 0.
                && negative_cutoff.is_finite()
                && negative_cutoff >= 0.
                && negative_cutoff < pole
                && source.limit.is_none()
                && sink.limit.is_none(),
            "invalid pole-limited driver material",
        )?;
        Ok(Self {
            source: RailBranch::new(source, CommandLaw::Pole { pole, cutoff: 0. })?,
            sink: RailBranch::new(
                sink,
                CommandLaw::Pole {
                    pole,
                    cutoff: negative_cutoff,
                },
            )?,
        })
    }

    /// Explicit passive noise coefficients; active tangents and deterministic
    /// leakage never implicitly generate equilibrium thermal noise.
    #[must_use = "noise coefficients must be stamped by the consumer"]
    pub const fn thermal_noise(self) -> DriverNoise {
        DriverNoise {
            source: self.source.material.thermal_conductance,
            sink: self.sink.material.thermal_conductance,
        }
    }

    /// Evaluate a selected nonlinear branch plus a clamped-compliance affine
    /// command correction. The derivatives are partials of the actual
    /// nonlinear response, not the alternate small-signal tangent. At a
    /// compliance zero the inactive-side correction derivative is selected.
    /// # Errors
    /// Nonfinite input, singular material, or unrepresentable response.
    pub fn evaluate_affine(
        self,
        selector: f64,
        affine: f64,
        source_drop: f64,
        sink_drop: f64,
        powered: bool,
    ) -> Result<AffineDriverResponse> {
        require(
            [selector, affine, source_drop, sink_drop]
                .iter()
                .all(|v| v.is_finite()),
            "invalid affine driver evaluation",
        )?;
        Ok(AffineDriverResponse {
            source: self.source.affine(selector, affine, source_drop, powered)?,
            sink: self.sink.affine(-selector, -affine, sink_drop, powered)?,
        })
    }

    /// Evaluate both complementary rail branches with exact derivatives.
    ///
    /// `command` uses the constructor's physical coordinates (volts or amperes). The source drop
    /// is positive rail minus output, and sink drop is output minus negative
    /// rail. The sink branch uses the negative of command.
    ///
    /// The nonlinear evaluator has no alternate tangent argument.
    /// Use [`Self::small_signal`] explicitly for an analysis-specific tangent.
    /// # Errors
    /// Nonfinite input or unrepresentable response.
    pub fn evaluate(
        self,
        command: f64,
        source_drop: f64,
        sink_drop: f64,
        powered: bool,
    ) -> Result<DriverResponse> {
        Self::validate_coordinates(command, source_drop, sink_drop, Linearization::EXACT)?;
        Ok(DriverResponse {
            source: self.source.branch(command, source_drop, powered)?,
            sink: self.sink.branch(-command, sink_drop, powered)?,
        })
    }

    /// Evaluate only the rail tangents for an explicitly selected
    /// small-signal analysis policy. No altered nonlinear response is
    /// exposed to the consumer.
    /// # Errors
    /// Nonfinite input, invalid derivative policy or unrepresentable response.
    pub fn small_signal(
        self,
        command: f64,
        source_drop: f64,
        sink_drop: f64,
        powered: bool,
        linearization: Linearization,
    ) -> Result<DriverTangents> {
        Self::validate_coordinates(command, source_drop, sink_drop, linearization)?;
        Ok(DriverTangents {
            source: self
                .source
                .small_signal(command, source_drop, powered, linearization)?,
            sink: self
                .sink
                .small_signal(-command, sink_drop, powered, linearization)?,
        })
    }

    fn validate_coordinates(
        command: f64,
        source_drop: f64,
        sink_drop: f64,
        linearization: Linearization,
    ) -> Result<()> {
        require(
            [
                command,
                source_drop,
                sink_drop,
                linearization.compliance_slope_scale,
            ]
            .iter()
            .all(|v| v.is_finite())
                && linearization.compliance_slope_scale >= 0.,
            "invalid complementary driver evaluation",
        )
    }
}
