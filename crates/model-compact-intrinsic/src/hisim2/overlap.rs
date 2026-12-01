//! `HiSIM2` overlap electrostatics, including the native analytical selectors.
//! Copyright (C) 2014 Hiroshima University & STARC; see package LICENSE.

use super::{
    HiSim2BiasPreparation, HiSim2ChannelPoisson, HiSim2PoissonInput, electrostatic::compose,
    poisson::charge_jets,
};
use crate::{ModelError, differential::Jet};

type D = Jet<f64, 3>;
const EPS: f64 = 10. * f64::EPSILON;
const OVERLAP_BODY_SHIFT: f64 = 1e-12;
const APPROXIMATE_UPPER_SMOOTHING: f64 = 0.06;
const INVERSION_BOUND_SHIFT: f64 = 0.1;

/// Source `Fn_SU2` with a differentiable bound, retaining the absolute-value
/// rule for negative bounds and rationalizing the cancellation-prone branch.
pub(super) fn smooth_limit(value: D, bound: D, delta: f64) -> D {
    let a = bound - value - delta;
    let magnitude = if bound.value < 0. { -bound } else { bound };
    let product = magnitude * delta;
    let root = a.mul_add(a, product * 4.).sqrt();
    if a.value < 0. {
        bound - product * 2. / (root - a)
    } else {
        value + delta - product * 2. / (root + a)
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum OverlapMode {
    DepletionApproximation,
    SmoothedApproximation,
    Iterative,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct DopedOverlap {
    pub(super) area: f64,
    pub(super) oxide: f64,
    pub(super) coefficient: f64,
    pub(super) thermal_voltage: f64,
    pub(super) log_carrier: f64,
    pub(super) minimum: f64,
    pub(super) flatband: f64,
    pub(super) mode: OverlapMode,
}

fn log_sum_exp(a: D, b: D) -> D {
    if a.value >= b.value {
        a + (b - a).exp().ln_1p()
    } else {
        b + (a - b).exp().ln_1p()
    }
}

// Solve the low-chi cubic from the native analytical overlap model. Its
// derivative is positive on the physical half-line; use the shared bracket.
fn cubic_offset(target: D, scale: f64) -> Result<D, ModelError> {
    let tail = (-3_f64).exp();
    let root = (2. + tail).sqrt();
    let a = 1. / (9. * std::f64::consts::SQRT_2) - 7_f64.mul_add(tail, 5.) / (54. * root);
    let b = (1. + tail) / (2. * root) - std::f64::consts::SQRT_2 / 3.;
    let c = std::f64::consts::FRAC_1_SQRT_2 + scale.recip();
    let (value, slope) = super::poisson::solve_overlap_cubic(target.value / scale, a, b, c)?;
    Ok(D {
        value,
        gradient: target.gradient.map(|d| d / (scale * slope)),
    })
}

impl DopedOverlap {
    fn analytic_chi(self, target: D, body: D) -> Result<D, ModelError> {
        let scale = self.coefficient / self.oxide / self.thermal_voltage;
        let square = scale * scale;
        let mut chi = D::constant(3.);
        for _ in 0..2 {
            let term = target - 1. + (-chi).exp();
            let radicand = (term * (4. / square) + 1.).max(EPS);
            chi = target - term * 2. / (radicand.sqrt() + 1.);
        }
        if chi.value < 3. {
            chi = cubic_offset(target, scale)?;
        }
        if self.mode == OverlapMode::SmoothedApproximation {
            let shifted = target + INVERSION_BOUND_SHIFT / self.thermal_voltage;
            let log_gamma = body / self.thermal_voltage + self.log_carrier + square.ln();
            let upper = |psi: D| {
                let term = if psi.value == 0. {
                    log_gamma
                } else {
                    let magnitude = if psi.value < 0. { -psi } else { psi };
                    log_sum_exp(log_gamma, magnitude.ln() * 2.)
                };
                term - log_gamma
            };
            let first = smooth_limit(upper(shifted), shifted, 1.);
            let second = upper(shifted - first + INVERSION_BOUND_SHIFT / self.thermal_voltage);
            chi = smooth_limit(chi, second, APPROXIMATE_UPPER_SMOOTHING);
        }
        Ok(chi)
    }

    fn charges(self, body: D, gate: D) -> Result<[D; 2], ModelError> {
        let poisson = HiSim2ChannelPoisson::with_carrier(self.thermal_voltage, self.log_carrier);
        let coordinates = [
            body,
            D::constant(0.),
            gate,
            D::constant(self.coefficient / self.oxide),
            D::constant(self.minimum),
        ];
        if gate.value < body.value || self.mode == OverlapMode::Iterative {
            let (point, raw) = poisson.evaluate_with_offset(HiSim2PoissonInput {
                body: body.value,
                effective_drain: 0.,
                effective_gate: gate.value,
                poisson_scale: coordinates[3].value,
                minimum_surface_potential: self.minimum,
            })?;
            let Some(raw) = raw else {
                let charge =
                    (gate - compose(point.potential_v, point.partials, coordinates)) * self.oxide;
                return Ok([charge, D::constant(0.)]);
            };
            let offset = compose(raw.value, raw.partials, coordinates).max(2.5e-13);
            let chi = offset / self.thermal_voltage;
            let [bulk, inversion] =
                charge_jets(chi, body / self.thermal_voltage + self.log_carrier);
            let bulk = if chi.value < 5. { bulk + EPS } else { bulk };
            let inversion_charge = inversion * (inversion / (bulk.hypot(inversion) + bulk));
            return Ok([bulk * self.coefficient, inversion_charge * self.coefficient]);
        }
        let target = (gate - body) / self.thermal_voltage;
        let chi = self.analytic_chi(target, body)?;
        let bulk = (chi + (-chi).exp_m1()).max(EPS).sqrt() * self.coefficient;
        let total = (target - chi) * (self.thermal_voltage * self.oxide);
        Ok([bulk, total - bulk])
    }

    /// The doped overlap depends on the external electrode voltages, not the
    /// series-resistance-adjusted channel. Only the junction-body confinement
    /// at each physical diffusion is applied.
    pub(super) fn evaluate(
        self,
        bias: [f64; 3],
        confinement: HiSim2BiasPreparation,
    ) -> Result<[[D; 2]; 2], ModelError> {
        let [body, drain, gate] = std::array::from_fn(|i| D::coordinate(bias[i], i));
        let effective_gate = body - gate + self.flatband;
        let evaluate = |reference: D| {
            let raw = reference - EPS;
            let confined = confinement.confine_body(raw.value)?;
            // No reverse-body limiting in the native overlap law.
            let limited = if confined.region == super::HiSim2BodyBiasRegion::ForwardConfinement {
                D {
                    value: confined.confined_v,
                    gradient: raw.gradient.map(|d| d * confined.slope),
                }
            } else {
                raw
            };
            let charges = self.charges(limited + OVERLAP_BODY_SHIFT, effective_gate)?;
            Ok(charges.map(|q| q * self.area))
        };
        Ok([evaluate(body - drain)?, evaluate(body)?])
    }
}
