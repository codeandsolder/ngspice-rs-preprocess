//! Independent effective drain maps for the `HiSIM2` depletion-mode channel.
//! Copyright (C) 2014 Hiroshima University & STARC; see package LICENSE.

use super::{PreparedHiSim2Instance, channel::SILICON_PERMITTIVITY, temperature::ELECTRON_CHARGE};
use crate::{ModelError, differential::Jet};

type D = Jet<f64, 4>;

// Native CODEP transition and soft-bound parameters. The two maps intentionally
// use different lower bounds and gate-dependent ceiling operations.
const LINEAR_DRAIN_LIMIT: f64 = 1e-3;
const ELECTROSTATIC_OFFSET: f64 = 2.;
const ELECTROSTATIC_MINIMUM: f64 = 0.3;
const ELECTROSTATIC_SMOOTHING: f64 = 0.2;
const RADICAND_SMOOTHING: f64 = 2.;
const RADICAND_GUARD: f64 = 1e-50;
const GATE_SMOOTHING: f64 = 0.5;
const GATE_CEILING_RATIO: f64 = 0.8;
const RESISTIVE_SMOOTHING: f64 = 1.;
const RESISTIVE_GUARD: f64 = 10. * f64::EPSILON;

/// Coordinates after polarity/orientation normalization and electrostatic bias correction.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2DepletionDrainInput {
    /// Original normalized nonnegative drain bias (VDSORG), in volts.
    pub drain_v: f64,
    /// Effective gate potential (VGP), including the gate corrections, in volts.
    pub gate_v: f64,
    /// Smoothly confined body coordinate (VBSZ), distinct from endpoint VBSC.
    pub body_v: f64,
    /// Bias-dependent oxide capacitance per area, in F/m².
    pub oxide_capacitance_f_m2: f64,
}

/// Drain map value and local analytic partials.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2DepletionDrainDifferential {
    /// Effective voltage in volts.
    pub value_v: f64,
    /// Derivative with respect to the original drain bias (V/V).
    pub d_drain: f64,
    /// Derivative with respect to the corrected gate bias (V/V).
    pub d_gate: f64,
    /// Derivative with respect to the confined body bias (V/V).
    pub d_body: f64,
    /// Derivative with respect to oxide capacitance per area (V m²/F).
    pub d_oxide_capacitance: f64,
}

impl HiSim2DepletionDrainDifferential {
    const fn from_jet(value: D) -> Self {
        let [d_drain, d_gate, d_body, d_oxide_capacitance] = value.gradient;
        Self {
            value_v: value.value,
            d_drain,
            d_gate,
            d_body,
            d_oxide_capacitance,
        }
    }
}

/// Distinct effective drain biases used by the depletion channel.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2DepletionDrainPoint {
    /// Electrostatic saturation precursor (native VDSEFF).
    pub electrostatic: HiSim2DepletionDrainDifferential,
    /// Effective local drain quasi-Fermi potential for the Poisson endpoint.
    pub endpoint: HiSim2DepletionDrainDifferential,
    /// Resistive/back-channel driving voltage (native VDSEFF0).
    pub resistive: HiSim2DepletionDrainDifferential,
}

/// Frozen material and transport coefficients for the independent drain maps.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2DepletionDrain {
    film_charge_permittivity: f64,
    thermal_voltage: f64,
    transition_power: f64,
    resistive_offset: f64,
    resistive_scale: f64,
    leakage: f64,
}

impl PreparedHiSim2Instance {
    /// Get the drain mapping law for a depletion-mode occurrence.
    #[must_use = "enhancement devices use a distinct effective drain law"]
    pub fn depletion_drain(&self) -> Option<HiSim2DepletionDrain> {
        let channel = self.channel();
        let mode = channel.depletion_mode?;
        Some(HiSim2DepletionDrain {
            film_charge_permittivity: ELECTRON_CHARGE * mode.doping_m3 * SILICON_PERMITTIVITY,
            thermal_voltage: self.temperature().thermal_voltage_v,
            transition_power: channel.transport.drain_transition,
            resistive_offset: mode.drain_bias[0],
            resistive_scale: mode.drain_bias[1],
            leakage: mode.leakage,
        })
    }
}

// Bounded-power upper limit with variable bound and smoothing width. For the
// saturated branch evaluate the complement directly: no large powers and no
// subtraction of nearly equal voltages. All three inputs retain their partials.
fn ceiling(value: D, bound: D, delta: D, power: f64) -> D {
    let distance = value - bound;
    if distance.value <= -delta.value {
        return value;
    }
    if delta.value == 0. {
        return bound;
    }
    let shifted = distance + delta;
    let exponent = 2. * power;
    if shifted.value < delta.value {
        let ratio = shifted / delta;
        bound + (ratio / (ratio.powf(exponent) + 1.).powf(exponent.recip()) - 1.) * delta
    } else {
        bound + delta * ((delta / shifted).powf(exponent).ln_1p() / -exponent).exp_m1()
    }
}

fn floor(value: D, bound: f64, delta: f64, power: f64) -> D {
    -ceiling(-value, D::constant(-bound), D::constant(delta), power)
}

// v / (1 + (v/s)^p)^(1/p), using only ratios <= 1.
fn saturation(drain: D, limit: D, power: f64) -> D {
    let (lo, hi) = if drain.value <= limit.value {
        (drain, limit)
    } else {
        (limit, drain)
    };
    lo / ((lo / hi).powf(power).ln_1p() / power).exp()
}

struct Coordinates {
    drain: D,
    gate: D,
    body: D,
    oxide: D,
}

impl Coordinates {
    fn new(input: HiSim2DepletionDrainInput) -> Self {
        Self {
            drain: D::coordinate(input.drain_v, 0),
            gate: D::coordinate(input.gate_v, 1),
            body: D::coordinate(input.body_v, 2),
            oxide: D::coordinate(input.oxide_capacitance_f_m2, 3),
        }
    }
}

impl HiSim2DepletionDrain {
    fn limiting_voltage(&self, bias: &Coordinates, offset: f64) -> D {
        let a = D::constant(self.film_charge_permittivity) / bias.oxide / bias.oxide;
        let gate = bias.gate + offset;
        let raw = (gate - self.thermal_voltage - bias.body) * 2. / a + 1.;
        let radicand = floor(raw, 0., RADICAND_SMOOTHING, 2.) + RADICAND_GUARD;
        // Rationalized sqrt complement avoids loss when the radicand is near one.
        gate + a * (-radicand + 1.) / (radicand.sqrt() + 1.)
    }

    /// Evaluate both effective-drain laws and their local partial derivatives.
    ///
    /// The native identity branch includes exactly 1 mV. Above that value the
    /// three maps follow their distinct saturation laws; the derivative at the
    /// branch point is that of the native identity branch.
    ///
    /// # Errors
    /// Nonfinite input/output, negative normalized drain, nonpositive oxide
    /// capacitance, or invalid prepared transition/material coefficients.
    pub fn evaluate(
        &self,
        input: HiSim2DepletionDrainInput,
    ) -> Result<HiSim2DepletionDrainPoint, ModelError> {
        if ![
            input.drain_v,
            input.gate_v,
            input.body_v,
            input.oxide_capacitance_f_m2,
        ]
        .into_iter()
        .all(f64::is_finite)
            || input.drain_v < 0.
            || input.oxide_capacitance_f_m2 <= 0.
            || !self.transition_power.is_finite()
            || self.transition_power <= 0.
            || !self.film_charge_permittivity.is_finite()
            || self.film_charge_permittivity <= 0.
        {
            return Err(ModelError::InvalidPhysicalParameter(
                "depletion drain coordinates or preparation",
            ));
        }
        let bias = Coordinates::new(input);
        let [electrostatic, endpoint, resistive] = if input.drain_v <= LINEAR_DRAIN_LIMIT {
            [bias.drain; 3]
        } else {
            let limit = floor(
                self.limiting_voltage(&bias, ELECTROSTATIC_OFFSET),
                ELECTROSTATIC_MINIMUM,
                ELECTROSTATIC_SMOOTHING,
                4.,
            );
            let electrostatic = saturation(bias.drain, limit, self.transition_power);
            let gate = floor(bias.gate, 0., GATE_SMOOTHING, 2.);
            let endpoint = ceiling(electrostatic, gate, gate * GATE_CEILING_RATIO, 2.);
            let limit = floor(
                self.limiting_voltage(&bias, self.resistive_offset) * self.resistive_scale,
                self.leakage,
                RESISTIVE_SMOOTHING,
                4.,
            ) + RESISTIVE_GUARD;
            let resistive = saturation(bias.drain, limit, self.transition_power);
            [electrostatic, endpoint, resistive]
        };
        if ![electrostatic, endpoint, resistive]
            .into_iter()
            .all(D::finite)
        {
            return Err(ModelError::InvalidPhysicalParameter(
                "depletion drain result",
            ));
        }
        Ok(HiSim2DepletionDrainPoint {
            electrostatic: HiSim2DepletionDrainDifferential::from_jet(electrostatic),
            endpoint: HiSim2DepletionDrainDifferential::from_jet(endpoint),
            resistive: HiSim2DepletionDrainDifferential::from_jet(resistive),
        })
    }
}
