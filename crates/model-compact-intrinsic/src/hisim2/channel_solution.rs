//! Enhancement channel composition and intrinsic source/drain resistance.
//! Copyright (C) 2014 Hiroshima University & STARC; see package LICENSE.

use super::{
    HiSim2BiasDifferential, HiSim2BiasPreparation, HiSim2ChannelCharge, HiSim2ChannelChargeInput,
    HiSim2ChannelChargePoint, HiSim2Conduction, HiSim2ConductionInput, HiSim2ConductionPoint,
    HiSim2ConfinedBodyBias, HiSim2Enhancement, HiSim2EnhancementInput, HiSim2EnhancementPoint,
    HiSim2Resistance, HiSim2Sti, HiSim2StiInput, HiSim2StiPoint, HiSim2SurfaceZone,
    HiSim2SymmetryAddition,
    electrostatic::{BiasSeed, compose, jet},
};
use crate::{ModelError, differential::Jet};

type D = Jet<f64, 3>;
const ROOT_ITERATIONS: usize = 128;
const ROOT_PRECISION: f64 = 32. * f64::EPSILON;
const ADJACENT_ROUNDING_BUDGET: f64 = 128. * f64::EPSILON;

/// Series-resistance treatment selected by the native CORSRD model flag.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum HiSim2SeriesMode {
    /// Explicit circuit prime nodes; no intrinsic current correction.
    External,
    /// Ignore series resistance in the channel law.
    Ignored,
    /// Solve the implicit intrinsic bias/current equations.
    Implicit,
    /// Apply the native drain-current attenuation.
    DrainCorrection,
}

/// Which physical diffusion acts as the drain in normalized coordinates.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum HiSim2Orientation {
    /// Original source is the normalized source.
    Normal,
    /// Original drain is the normalized source.
    Reverse,
}

/// External biases of the normalized, body-confined channel problem.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2ChannelInput {
    /// Body confinement of the orientation-normalized external body bias.
    pub body: HiSim2ConfinedBodyBias,
    /// Nonnegative normalized drain-to-source bias.
    pub drain_v: f64,
    /// Normalized gate-to-source bias.
    pub gate_v: f64,
    /// Selects the physical source/drain series resistances.
    pub orientation: HiSim2Orientation,
}

impl HiSim2ChannelInput {
    const fn bias(self) -> [f64; 3] {
        [self.body.confined_v, self.drain_v, self.gate_v]
    }
}

/// Intrinsic state at the converged internal biases. Derivatives use the
/// normalized internal bias coordinates, before the series-resistance map.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2IntrinsicChannelPoint {
    /// Voltage symmetry addition at the converged internal point.
    pub symmetry: HiSim2SymmetryAddition,
    /// Coupled source/drain electrostatics.
    pub electrostatics: HiSim2EnhancementPoint,
    /// Intrinsic channel charge densities and local coordinate partials.
    pub charge: HiSim2ChannelChargePoint,
    /// Main channel transport before series-current attenuation.
    pub conduction: HiSim2ConductionPoint,
    /// Optional edge-channel leakage state.
    pub sti: Option<HiSim2StiPoint>,
    /// Main channel current after any mode-2 drain correction.
    pub main_current: HiSim2BiasDifferential,
    /// Main plus edge current, before instance multiplicity.
    pub current: HiSim2BiasDifferential,
}

/// Solution of the enhancement channel and intrinsic resistance equations.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2ChannelSolution {
    /// Internal VBS, VDS, VGS and their Jacobian with respect to the
    /// normalized confined external biases at fixed symmetry-confinement slope.
    pub internal_bias: [HiSim2BiasDifferential; 3],
    /// Constitutive quantities with local internal-coordinate derivatives.
    pub intrinsic: HiSim2IntrinsicChannelPoint,
    /// Total intrinsic channel current in amperes before multiplicity;
    /// derivatives refer to the normalized confined external biases.
    pub current: HiSim2BiasDifferential,
}

impl HiSim2ChannelSolution {
    /// Transform any local constitutive derivative through the implicit bias map.
    #[must_use = "the transformed derivative is needed for external terminal stamping"]
    pub fn external_differential(&self, local: HiSim2BiasDifferential) -> HiSim2BiasDifferential {
        compose(local.value, local.gradient, self.internal_bias.map(jet)).into()
    }
}

/// Prepared enhancement-mode channel, including intrinsic resistance treatment.
#[derive(Clone, Debug, PartialEq)]
pub struct HiSim2EnhancementChannel {
    pub(super) bias: HiSim2BiasPreparation,
    pub(super) electrostatics: HiSim2Enhancement,
    pub(super) charge: HiSim2ChannelCharge,
    pub(super) conduction: HiSim2Conduction,
    pub(super) sti: Option<HiSim2Sti>,
    pub(super) resistance: HiSim2Resistance,
}

fn drain_correct(current: D, drain: D, resistance: f64) -> D {
    if resistance == 0. {
        return current;
    }
    // For VDS>0 the source is I/(1+Rd*I/VDS). Use its continuous
    // zero-voltage germ instead of the native 1e-50 denominator guard,
    // which incorrectly leaves the zero-drain conductance unattenuated.
    if drain.value == 0. {
        let conductance = current.gradient[1];
        return D {
            value: 0.,
            gradient: drain
                .gradient
                .map(|d| d * conductance / resistance.mul_add(conductance, 1.)),
        };
    }
    let conductance = current.value / drain.value;
    let attenuation = resistance.mul_add(conductance, 1.).recip();
    let corrected = conductance * attenuation;
    let square = attenuation * attenuation;
    D {
        value: current.value * attenuation,
        gradient: std::array::from_fn(|i| {
            (resistance * corrected * corrected)
                .mul_add(drain.gradient[i], current.gradient[i] * square)
        }),
    }
}

fn identity_bias(bias: [f64; 3]) -> [HiSim2BiasDifferential; 3] {
    std::array::from_fn(|i| D::coordinate(bias[i], i).into())
}

pub(super) fn current_slope(current: HiSim2BiasDifferential, resistance: [f64; 3]) -> f64 {
    current
        .gradient
        .into_iter()
        .zip(resistance)
        .fold(1., |sum, (partial, r)| partial.mul_add(r, sum))
}

type InternalState = ([f64; 3], HiSim2IntrinsicChannelPoint);

struct SeriesTrial {
    state: InternalState,
    residual: f64,
    slope: f64,
    scale: f64,
}

fn solve_series_bracket(
    mut upper: f64,
    guess: f64,
    evaluate: impl Fn(f64) -> Result<SeriesTrial, ModelError>,
) -> Result<InternalState, ModelError> {
    let mut lower = 0.;
    let mut coordinate = if guess > lower && guess < upper {
        guess
    } else {
        upper * 0.5
    };
    for _ in 0..ROOT_ITERATIONS {
        let trial = evaluate(coordinate)?;
        if trial.residual.abs() <= ROOT_PRECISION * trial.scale {
            return Ok(trial.state);
        }
        if trial.residual > 0. {
            upper = coordinate;
        } else {
            lower = coordinate;
        }
        let candidate = coordinate - trial.residual / trial.slope;
        let next = if trial.slope > 0. && candidate > lower && candidate < upper {
            candidate
        } else {
            lower.midpoint(upper)
        };
        if next <= lower || next >= upper {
            // At adjacent floating-point endpoints, the channel evaluation
            // also has rounding uncertainty from its internal voltage coordinates.
            // Account for their local current sensitivity, not a fixed current
            // tolerance (which would incorrectly accept weak-inversion errors).
            let other_coordinate = if trial.residual > 0. { lower } else { upper };
            let other = evaluate(other_coordinate)?;
            let (best, x) = if other.residual.abs() < trial.residual.abs() {
                (other, other_coordinate)
            } else {
                (trial, coordinate)
            };
            let voltage_condition = best
                .state
                .0
                .into_iter()
                .zip(best.state.1.current.gradient)
                .map(|(voltage, partial)| (voltage * partial).abs())
                .sum::<f64>();
            let condition = best.slope.abs().mul_add(x.abs(), best.scale) + voltage_condition;
            if condition.is_finite() && best.residual.abs() <= ADJACENT_ROUNDING_BUDGET * condition
            {
                return Ok(best.state);
            }
            break;
        }
        coordinate = next;
    }
    Err(ModelError::InvalidPhysicalParameter(
        "intrinsic series-resistance convergence",
    ))
}

impl HiSim2EnhancementChannel {
    fn intrinsic(
        &self,
        input: HiSim2ChannelInput,
        bias: [f64; 3],
    ) -> Result<HiSim2IntrinsicChannelPoint, ModelError> {
        self.intrinsic_seeded(input, bias, BiasSeed::Voltage)
    }

    pub(super) fn intrinsic_seeded(
        &self,
        input: HiSim2ChannelInput,
        bias: [f64; 3],
        seed: BiasSeed,
    ) -> Result<HiSim2IntrinsicChannelPoint, ModelError> {
        let symmetry = self.bias.symmetry(input.body, bias[1])?;
        let internal = HiSim2EnhancementInput { bias, symmetry };
        let electrostatics = self.electrostatics.evaluate_seeded(internal, seed)?;
        let charge = self.charge.evaluate(HiSim2ChannelChargeInput {
            body_v: bias[0],
            effective_gate_v: electrostatics.effective_gate.value,
            oxide_capacitance: electrostatics.gate.oxide_capacitance_f_m2.value,
            source_v: electrostatics.source.value,
            difference_v: electrostatics.difference.value,
        })?;
        let conduction = self.conduction.evaluate_seeded(
            &HiSim2ConductionInput::from_channel_seeded(internal, &electrostatics, &charge, seed),
            seed,
        )?;
        let main = if self.resistance.mode == HiSim2SeriesMode::DrainCorrection {
            // The source mode-2 law always uses the physical RD, even in
            // reverse orientation. Mode 1 instead swaps the two diffusions.
            drain_correct(
                jet(conduction.current),
                seed.coordinate(bias[1], 1),
                self.resistance.series_resistance_ohm[0],
            )
        } else {
            jet(conduction.current)
        };
        let sti = if electrostatics.zone == HiSim2SurfaceZone::Accumulation {
            None
        } else {
            self.sti
                .map(|law| {
                    law.evaluate_seeded(
                        &HiSim2StiInput {
                            bias,
                            symmetry,
                            inverse_oxide_capacitance: electrostatics
                                .gate
                                .inverse_oxide_capacitance,
                            mobility: conduction.mobility,
                            channel_length: conduction.channel_length,
                        },
                        seed,
                    )
                })
                .transpose()?
        };
        let current = main + sti.map_or_else(|| D::constant(0.), |p| jet(p.current));
        if !current.finite() {
            return Err(ModelError::InvalidPhysicalParameter(
                "enhancement channel current",
            ));
        }
        Ok(HiSim2IntrinsicChannelPoint {
            symmetry,
            electrostatics,
            charge,
            conduction,
            sti,
            main_current: main.into(),
            current: current.into(),
        })
    }

    pub(super) fn implicit_resistance(&self, orientation: HiSim2Orientation) -> [f64; 3] {
        if self.resistance.mode != HiSim2SeriesMode::Implicit {
            return [0.; 3];
        }
        let [drain, source] = self.resistance.series_resistance_ohm;
        let sum = drain + source;
        let source = match orientation {
            HiSim2Orientation::Normal => source,
            HiSim2Orientation::Reverse => drain,
        };
        [source, sum, source]
    }

    fn current_trial(
        &self,
        input: HiSim2ChannelInput,
        resistance: [f64; 3],
        current: f64,
    ) -> Result<SeriesTrial, ModelError> {
        let external = input.bias();
        let mut bias = std::array::from_fn(|i| (-resistance[i]).mul_add(current, external[i]));
        bias[1] = bias[1].max(0.);
        let point = self.intrinsic(input, bias)?;
        Ok(SeriesTrial {
            state: (bias, point),
            residual: current - point.current.value,
            slope: current_slope(point.current, resistance),
            scale: current.abs().max(point.current.value.abs()),
        })
    }

    fn drain_trial(
        &self,
        input: HiSim2ChannelInput,
        resistance: [f64; 3],
        drain: f64,
    ) -> Result<SeriesTrial, ModelError> {
        let external = input.bias();
        let drop = input.drain_v - drain;
        let current = drop / resistance[1];
        let fraction = resistance[0] / resistance[1];
        let bias = [
            (-fraction).mul_add(drop, external[0]),
            drain,
            (-fraction).mul_add(drop, external[2]),
        ];
        let point = self.intrinsic(input, bias)?;
        Ok(SeriesTrial {
            state: (bias, point),
            residual: point.current.value - current,
            slope: current_slope(point.current, resistance) / resistance[1],
            scale: current.abs().max(point.current.value.abs()),
        })
    }

    fn solve_implicit(
        &self,
        input: HiSim2ChannelInput,
        resistance: [f64; 3],
        initial: HiSim2BiasDifferential,
    ) -> Result<InternalState, ModelError> {
        if initial.value < 0. || !resistance[1].is_finite() {
            return Err(ModelError::InvalidPhysicalParameter(
                "intrinsic series-resistance input",
            ));
        }
        // The root lies within 0 <= I <= VDS/Rsum. Split the physical
        // bracket at its midpoint, then solve in the smaller coordinate:
        // current for small voltage drop, internal drain voltage for large
        // voltage drop. This avoids subtracting two nearly equal biases
        // when a highly conductive device is driven through a large resistor.
        let half_drain = input.drain_v * 0.5;
        let half_current = half_drain / resistance[1];
        let slope = current_slope(initial, resistance);
        let prediction = initial.value / slope;
        if !half_current.is_finite() {
            return solve_series_bracket(f64::MAX, prediction, |i| {
                self.current_trial(input, resistance, i)
            });
        }
        let midpoint = self.drain_trial(input, resistance, half_drain)?;
        if midpoint.residual.abs() <= ROOT_PRECISION * midpoint.scale {
            return Ok(midpoint.state);
        }
        if midpoint.residual > 0. {
            let prediction = half_drain - midpoint.residual / midpoint.slope;
            solve_series_bracket(half_drain, prediction, |v| {
                self.drain_trial(input, resistance, v)
            })
        } else {
            solve_series_bracket(half_current, prediction, |i| {
                self.current_trial(input, resistance, i)
            })
        }
    }

    /// Evaluate enhancement channel current and its implicit series-resistance map.
    ///
    /// The caller supplies polarity/orientation-normalized external biases
    /// and the native body-confinement state. Body extrapolation and terminal
    /// multiplicity are applied outside this law. The local solution is
    /// differentiated at fixed confinement slope, matching the native inner
    /// bias solve. All terminal laws can reuse its internal-bias Jacobian.
    ///
    /// # Errors
    /// Invalid biases, nonfinite transport state, singular Jacobian or failed
    /// convergence of the intrinsic series-resistance equation.
    pub fn evaluate(&self, input: HiSim2ChannelInput) -> Result<HiSim2ChannelSolution, ModelError> {
        let external = input.bias();
        if !external.into_iter().all(f64::is_finite) || input.drain_v < 0. {
            return Err(ModelError::InvalidPhysicalParameter(
                "normalized channel input",
            ));
        }
        let initial = self.intrinsic(input, external)?;
        let resistance = self.implicit_resistance(input.orientation);
        if resistance[1] == 0. {
            return Ok(HiSim2ChannelSolution {
                internal_bias: identity_bias(external),
                current: initial.current,
                intrinsic: initial,
            });
        }
        let (bias, intrinsic) = if initial.current.value == 0. || input.drain_v == 0. {
            (external, initial)
        } else {
            self.solve_implicit(input, resistance, initial.current)?
        };
        let slope = current_slope(intrinsic.current, resistance);
        if !slope.is_finite() || slope <= 0. {
            return Err(ModelError::InvalidPhysicalParameter(
                "series-resistance Jacobian",
            ));
        }
        let gradient = intrinsic.current.gradient.map(|partial| partial / slope);
        let internal_bias = std::array::from_fn(|i| HiSim2BiasDifferential {
            value: bias[i],
            gradient: std::array::from_fn(|j| {
                if i == j {
                    // Form the diagonal numerator directly. In the high-series
                    // limit 1-r_i*dI/dV_i loses the remaining small derivative.
                    intrinsic
                        .current
                        .gradient
                        .into_iter()
                        .zip(resistance)
                        .enumerate()
                        .filter(|(k, _)| *k != i)
                        .fold(1., |sum, (_, (partial, r))| partial.mul_add(r, sum))
                        / slope
                } else {
                    -resistance[i] * gradient[j]
                }
            }),
        });
        Ok(HiSim2ChannelSolution {
            internal_bias,
            intrinsic,
            current: HiSim2BiasDifferential {
                value: intrinsic.current.value,
                gradient,
            },
        })
    }
}
