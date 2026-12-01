//! Complementary driver current and explicit local derivatives.
use super::require;
use model_kernel_api::Result;

/// Local derivatives used by a complementary output stage.
///
/// The exact nonlinear derivative is always available. Alternate analysis
/// policies must be explicitly selected rather than changing Newton stamps.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Linearization {
    /// Suppress negative command gain outside a supply rail.
    pub clamp_negative_gain: bool,
    /// Multiplier of the nonlinear rail compliance derivative.
    pub compliance_slope_scale: f64,
}

impl Linearization {
    /// Exact derivative of the nonlinear DC current.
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
                && conductance > 0.
                && crossover.is_finite()
                && crossover > 0.
                && compliance_voltage.is_finite()
                && compliance_voltage > 0.
                && leakage.is_finite()
                && leakage >= 0.,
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
            let slope = 0.5 * (1. + command / self.crossover);
            (self.crossover * slope * slope, slope)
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
                (x * (2. - x), 2. * (1. - x) / self.compliance_voltage)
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
        let result = if powered {
            let (command_value, command_slope) = self.positive_command(command);
            let (compliance, compliance_slope) = self.compliance(drop);
            let branch_current = command_value * self.conductance;
            let response = if linearization.clamp_negative_gain {
                compliance.max(0.)
            } else {
                compliance
            };
            BranchResponse {
                current: branch_current.mul_add(compliance, leakage),
                command_derivative: command_slope * self.conductance * response,
                drop_derivative: (branch_current * compliance_slope)
                    .mul_add(linearization.compliance_slope_scale, self.leakage),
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

    /// Evaluate both complementary rail branches.
    ///
    /// `command` is the desired output voltage minus the actual output.
    /// Drops are positive supply minus output, and output minus negative
    /// supply. The sink branch's local command is the negative of command.
    /// # Errors
    /// Nonfinite input, invalid derivative policy or unrepresentable response.
    pub fn evaluate(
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
