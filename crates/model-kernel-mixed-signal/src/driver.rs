//! Complementary driver current and explicit local derivatives.
use super::{require, scaled};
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
    /// Derivative with respect to the local requested voltage difference.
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
    /// Derivative with respect to the local requested voltage difference.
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

/// Prepared complementary output material.
///
/// All physical scales are explicit inputs. The local branch current is a
/// smooth positive-part command times a signed rail compliance law, with
/// independent leakage across the rail-to-output drop.
#[derive(Clone, Copy, Debug)]
pub struct ComplementaryDriver {
    conductance: f64,
    crossover: f64,
    compliance_voltage: f64,
    leakage: f64,
}

impl ComplementaryDriver {
    /// Construct a validated driver from physical scales.
    /// Signed finite resistance and leakage are supported for deterministic
    /// active-material models; crossover and compliance widths are positive.
    /// # Errors
    /// Invalid or unrepresentable resistance, transition or leakage values.
    pub fn new(
        resistance: f64,
        crossover: f64,
        compliance_voltage: f64,
        leakage: f64,
    ) -> Result<Self> {
        let conductance = resistance.recip();
        require(
            conductance.is_finite()
                && conductance != 0.
                && crossover.is_finite()
                && crossover > 0.
                && compliance_voltage.is_finite()
                && compliance_voltage > 0.
                && leakage.is_finite(),
            "invalid complementary driver material",
        )?;
        Ok(Self {
            conductance,
            crossover,
            compliance_voltage,
            leakage,
        })
    }

    fn positive_command(self, command: f64) -> (f64, f64) {
        if command >= self.crossover {
            (command, 1.)
        } else if command <= -self.crossover {
            (0., 0.)
        } else {
            // Near the negative crossover, form the small distance in
            // voltage coordinates before dividing. 1 + command/crossover
            // would lose significant bits of both the value and derivative.
            let slope = if command < 0. {
                0.5 * ((command + self.crossover) / self.crossover)
            } else {
                1_f64.midpoint(command / self.crossover)
            };
            (self.crossover, slope)
        }
    }

    fn compliance(self, drop: f64) -> (f64, f64) {
        if drop >= self.compliance_voltage {
            (1., 0.)
        } else {
            let x = drop / self.compliance_voltage;
            if drop <= 0. {
                (2. * x, 2. / self.compliance_voltage)
            } else {
                (
                    x * (2. - x),
                    2. * ((self.compliance_voltage - drop) / self.compliance_voltage)
                        / self.compliance_voltage,
                )
            }
        }
    }

    fn branch(
        self,
        command: f64,
        drop: f64,
        powered: bool,
        linearization: Linearization,
    ) -> Result<BranchResponse> {
        let leakage = self.leakage * drop;
        let result = if powered && command > -self.crossover {
            // The positive-part value is scale*slope^2. Form the scale
            // with conductance first: an unscaled positive-part voltage can
            // underflow even if its corresponding branch current does not.
            let (scale, slope) = self.positive_command(command);
            let branch_current = (scale * self.conductance) * slope * slope;
            let command_gain = slope * self.conductance;
            let (compliance, compliance_slope) = self.compliance(drop);
            let drop_gain = branch_current * compliance_slope;
            let response = if linearization.clamp_negative_gain {
                compliance.max(0.)
            } else {
                compliance
            };
            let ordinary = branch_current.is_normal()
                && command_gain.is_normal()
                && (drop == 0. || compliance.is_normal())
                && (drop >= self.compliance_voltage
                    || (compliance_slope.is_normal() && drop_gain.is_normal()));
            let response = BranchResponse {
                current: branch_current.mul_add(compliance, leakage),
                command_derivative: command_gain * response,
                drop_derivative: drop_gain
                    .mul_add(linearization.compliance_slope_scale, self.leakage),
            };
            if ordinary
                && [
                    response.current,
                    response.command_derivative,
                    response.drop_derivative,
                ]
                .iter()
                .all(|value| value.is_finite())
            {
                response
            } else {
                self.scaled_branch(scale, slope, drop, linearization, leakage)
            }
        } else {
            BranchResponse {
                current: leakage,
                command_derivative: 0.,
                drop_derivative: self.leakage,
            }
        };
        require(
            [
                result.current,
                result.command_derivative,
                result.drop_derivative,
            ]
            .iter()
            .all(|v| v.is_finite()),
            "nonrepresentable complementary driver response",
        )?;
        Ok(result)
    }

    /// Reorder the rare extreme-scale products by combining their binary
    /// exponents. The nonlinear law is unchanged; neither a compliance
    /// ratio nor the unsmoothed branch gain needs to be representable alone.
    #[cold]
    fn scaled_branch(
        self,
        scale: f64,
        slope: f64,
        drop: f64,
        linearization: Linearization,
        leakage: f64,
    ) -> BranchResponse {
        let g = self.conductance;
        let v = self.compliance_voltage;
        let factor = linearization.compliance_slope_scale;
        let (current, command_derivative, drop_derivative) = if drop >= v {
            (
                scaled::ratio(&[g, scale, slope, slope], &[]),
                scaled::ratio(&[g, slope], &[]),
                0.,
            )
        } else {
            let shape = if drop <= 0. { 2. } else { 2. - drop / v };
            let current = scaled::ratio(&[g, scale, slope, slope, drop, shape], &[v]);
            let command_derivative = if linearization.clamp_negative_gain && drop < 0. {
                0.
            } else {
                scaled::ratio(&[g, slope, drop, shape], &[v])
            };
            let drop_derivative = if drop <= 0. {
                scaled::ratio(&[g, scale, slope, slope, 2., factor], &[v])
            } else {
                scaled::ratio(&[g, scale, slope, slope, 2., v - drop, factor], &[v, v])
            };
            (current, command_derivative, drop_derivative)
        };
        BranchResponse {
            current: current + leakage,
            command_derivative,
            drop_derivative: drop_derivative + self.leakage,
        }
    }

    /// Evaluate both complementary rail branches with exact derivatives.
    ///
    /// `command` is desired minus actual output voltage. The source drop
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
        self.evaluate_with_policy(
            command,
            source_drop,
            sink_drop,
            powered,
            Linearization::EXACT,
        )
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
        let response =
            self.evaluate_with_policy(command, source_drop, sink_drop, powered, linearization)?;
        Ok(DriverTangents {
            source: response.source.into(),
            sink: response.sink.into(),
        })
    }

    /// Evaluate both complementary rail branches.
    ///
    /// `command` is the desired output voltage minus the actual output.
    /// Drops are positive supply minus output, and output minus negative
    /// supply. The sink branch's local command is the negative of command.
    /// # Errors
    /// Nonfinite input, invalid derivative policy or unrepresentable response.
    fn evaluate_with_policy(
        self,
        command: f64,
        source_drop: f64,
        sink_drop: f64,
        powered: bool,
        linearization: Linearization,
    ) -> Result<DriverResponse> {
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
        )?;
        Ok(DriverResponse {
            source: self.branch(command, source_drop, powered, linearization)?,
            sink: self.branch(-command, sink_drop, powered, linearization)?,
        })
    }
}
