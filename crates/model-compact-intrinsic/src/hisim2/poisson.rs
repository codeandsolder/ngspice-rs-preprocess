//! Enhancement-mode channel-end Poisson equation for `HiSIM2`.
//! Copyright (C) 2014 Hiroshima University & STARC; see package LICENSE.

use super::{HiSim2Electrostatics, HiSim2Temperature, instance::positive};
use crate::{ModelError, differential::Jet};

mod drop;
pub(super) use drop::bulk_delta;

pub(super) const POLYNOMIAL_LIMIT: f64 = 5.;
pub(super) const WEAK_ZONE_LIMIT: f64 = 3.;
// Published source polynomial coefficients, matched to the high-chi law at 5.
const DEPLETION: [f64; 5] = [
    std::f64::consts::FRAC_1_SQRT_2,
    -0.117_851_130_197_758,
    0.017_880_050_633_883_3,
    -0.001_637_301_627_791_91,
    6.369_649_188_663_52e-5,
];
const INVERSION: [f64; 3] = [
    2.969_315_485_577_1e-1,
    -7.053_654_284_009_761e-2,
    6.115_288_895_133_18e-3,
];
const MINIMUM_SURFACE_OFFSET: f64 = 2.5e-13;
// Each accepted step contracts the bracket or reduces the residual rapidly.
const ROOT_ITERATIONS: usize = 128;
const ROOT_RELATIVE_PRECISION: f64 = 8. * f64::EPSILON;

/// Independent coordinates of the channel-end Poisson equation.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2PoissonInput {
    /// Normalized internal body-to-source voltage.
    pub body: f64,
    /// Effective normalized drain voltage; zero at the source end.
    pub effective_drain: f64,
    /// Effective gate voltage after flatband, SCE and poly-depletion corrections.
    pub effective_gate: f64,
    /// Poisson voltage scale (CNST0/COX).
    pub poisson_scale: f64,
    /// Source accumulation-potential limiting scale.
    pub minimum_surface_potential: f64,
}

impl HiSim2PoissonInput {
    const fn coordinates(self) -> [f64; 5] {
        [
            self.body,
            self.effective_drain,
            self.effective_gate,
            self.poisson_scale,
            self.minimum_surface_potential,
        ]
    }
}

/// Surface-potential branch selected by the original enhancement-mode law.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum HiSim2SurfaceZone {
    /// Accumulation, including the native bounded analytic approximation.
    Accumulation,
    /// Low-chi depletion (zone D1).
    Depletion,
    /// Transition region (zone D2).
    Transition,
    /// High-chi inversion (zone D3).
    Inversion,
}

/// Surface potential and its local independent-coordinate partial derivatives.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2SurfacePoint {
    /// Channel-end surface potential in volts.
    pub potential_v: f64,
    /// Partials in body, effective drain, effective gate, scale, minimum order.
    ///
    /// Implicit Poisson-law derivatives, with the minimum-offset guard
    /// differentiated as a bound of the returned value.
    pub partials: [f64; 5],
    /// Constitutive branch.
    pub zone: HiSim2SurfaceZone,
}

/// Frozen enhancement-mode channel Poisson coefficients.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2ChannelPoisson {
    thermal_voltage: f64,
    log_carrier_ratio: f64,
}

#[derive(Clone, Copy)]
struct Charge {
    value: f64,
    chi_slope: f64,
    log_carrier_slope: f64,
}

fn polynomial<const N: usize>(coefficients: [f64; N], x: f64) -> (f64, f64) {
    let (value, slope) = coefficients
        .into_iter()
        .rev()
        .fold((0_f64, 0_f64), |(value, slope), c| {
            (value.mul_add(x, c), slope.mul_add(x, value))
        });
    (value, slope)
}

#[derive(Clone, Copy)]
pub(super) struct ChargeComponents {
    pub(super) bulk: f64,
    pub(super) bulk_slope: f64,
    pub(super) inversion: f64,
    pub(super) inversion_slope: f64,
}

pub(super) fn bulk_component(chi: f64) -> (f64, f64) {
    if chi < POLYNOMIAL_LIMIT {
        let (p, dp) = polynomial(DEPLETION, chi);
        (chi * p, chi.mul_add(dp, p))
    } else {
        let bulk = (chi - 1.).sqrt();
        (bulk, 0.5 / bulk)
    }
}

pub(super) fn bulk_jet<const N: usize>(chi: Jet<f64, N>) -> Jet<f64, N> {
    let (value, slope) = bulk_component(chi.value);
    Jet {
        value,
        gradient: chi.gradient.map(|d| d * slope),
    }
}

pub(super) fn charge_components(chi: f64, log_carrier: f64) -> ChargeComponents {
    let (bulk, bulk_slope) = bulk_component(chi);
    let (inversion, inversion_slope) = if chi < POLYNOMIAL_LIMIT {
        let (i, di) = polynomial(INVERSION, chi);
        let carrier = (0.5 * log_carrier).exp();
        let chi2 = chi * chi;
        (
            chi2 * chi * i * carrier,
            chi2 * chi.mul_add(di, 3. * i) * carrier,
        )
    } else {
        // Form the carrier-weighted exponential in the log domain.
        let tail = -(-chi).exp_m1();
        let inversion = (0.5 * (log_carrier + chi + tail.ln())).exp();
        (inversion, 0.5 * inversion / tail)
    };
    ChargeComponents {
        bulk,
        bulk_slope,
        inversion,
        inversion_slope,
    }
}

pub(super) fn charge_jets<const N: usize>(
    chi: Jet<f64, N>,
    log_carrier: Jet<f64, N>,
) -> [Jet<f64, N>; 2] {
    let c = charge_components(chi.value, log_carrier.value);
    let bulk = Jet {
        value: c.bulk,
        gradient: chi.gradient.map(|d| d * c.bulk_slope),
    };
    let inversion = Jet {
        value: c.inversion,
        gradient: std::array::from_fn(|i| {
            c.inversion_slope
                .mul_add(chi.gradient[i], 0.5 * c.inversion * log_carrier.gradient[i])
        }),
    };
    [bulk, inversion]
}

fn depletion_charge(chi: f64, log_carrier: f64) -> Charge {
    let c = charge_components(chi, log_carrier);
    let root = c.bulk.hypot(c.inversion);
    if root == 0. {
        return Charge {
            value: 0.,
            chi_slope: DEPLETION[0],
            log_carrier_slope: 0.,
        };
    }
    let ratio = c.inversion / root;
    Charge {
        value: root,
        chi_slope: (c.bulk / root).mul_add(c.bulk_slope, ratio * c.inversion_slope),
        log_carrier_slope: 0.5 * ratio * c.inversion,
    }
}

pub(super) fn solve_overlap_cubic(
    target: f64,
    a: f64,
    b: f64,
    c: f64,
) -> Result<(f64, f64), ModelError> {
    let minimum_slope = c - b.min(0.).powi(2) / (3. * a);
    let upper = target / minimum_slope;
    let slope = |x: f64| x.mul_add((3. * a).mul_add(x, 2. * b), c);
    let value = solve_bracketed(upper, target / c, |x| {
        (
            x.mul_add(x.mul_add(a.mul_add(x, b), c), -target),
            slope(x),
            target,
        )
    })?;
    Ok((value, slope(value)))
}

/// The original accumulation Cardano expression solves this monotone cubic.
/// Solving the cubic directly avoids cancellation in the two opposing
/// cube-root terms at flatband.
fn accumulation_charge(chi: f64) -> Charge {
    let coefficient = std::f64::consts::FRAC_1_SQRT_2;
    Charge {
        value: chi * chi.mul_add(chi.mul_add(1. / 36., 1. / 6.), 1.) * coefficient,
        chi_slope: chi.mul_add(chi.mul_add(1. / 12., 1. / 3.), 1.) * coefficient,
        log_carrier_slope: 0.,
    }
}

/// Solve x + scale*q(x/vt) = target for a monotone nonnegative charge law.
/// A bracketed Newton step cannot escape the physical interval; bisection
/// handles an overflowing exponential or an excessively large Newton step.
fn solve_offset(
    target: f64,
    scale: f64,
    thermal_voltage: f64,
    charge: impl Fn(f64) -> Charge,
) -> Result<f64, ModelError> {
    let inverse_thermal = thermal_voltage.recip();
    let evaluate = |offset: f64| {
        let q = charge(offset * inverse_thermal);
        (
            scale.mul_add(q.value, offset - target),
            (scale * inverse_thermal).mul_add(q.chi_slope, 1.),
            target,
        )
    };
    let initial = target / ((scale * inverse_thermal).mul_add(DEPLETION[0], 1.));
    solve_bracketed(target, initial, evaluate)
}

fn solve_bracketed(
    mut upper: f64,
    mut offset: f64,
    evaluate: impl Fn(f64) -> (f64, f64, f64),
) -> Result<f64, ModelError> {
    let mut lower = 0.;
    let (mut residual, mut derivative, mut reference) = evaluate(offset);
    for _ in 0..ROOT_ITERATIONS {
        if residual.is_finite()
            && reference.is_finite()
            && residual.abs() <= ROOT_RELATIVE_PRECISION * reference
        {
            return Ok(offset);
        }
        if residual > 0. || !residual.is_finite() {
            upper = offset;
        } else {
            lower = offset;
        }
        if upper - lower <= ROOT_RELATIVE_PRECISION * upper {
            return Ok(lower.midpoint(upper));
        }
        let candidate = offset - residual / derivative;
        let midpoint = lower.midpoint(upper);
        if candidate > lower.midpoint(midpoint) && candidate < upper.midpoint(midpoint) {
            offset = candidate;
        } else if candidate > lower && candidate < upper && residual.is_finite() {
            // Permit rapid local Newton convergence even when the candidate
            // lies near a bracket endpoint. In strong inversion an ordinary
            // Newton step only reduces a large exponential residual by e;
            // insist on an eightfold reduction before accepting such a step.
            let (next_residual, next_derivative, next_reference) = evaluate(candidate);
            if next_residual.abs() <= 0.125 * residual.abs() {
                offset = candidate;
                residual = next_residual;
                derivative = next_derivative;
                reference = next_reference;
                continue;
            }
            // Even a rejected finite trial provides a tighter physical bracket.
            if next_residual > 0. || !next_residual.is_finite() {
                upper = upper.min(candidate);
            } else {
                lower = lower.max(candidate);
            }
            offset = lower.midpoint(upper);
        } else {
            offset = midpoint;
        }
        (residual, derivative, reference) = evaluate(offset);
    }
    Err(ModelError::InvalidPhysicalParameter(
        "surface-potential convergence",
    ))
}

#[derive(Clone, Copy)]
pub(super) struct RawSourceOffset {
    pub(super) value: f64,
    pub(super) partials: [f64; 5],
}

impl HiSim2ChannelPoisson {
    pub(super) const fn with_carrier(thermal_voltage: f64, log_carrier_ratio: f64) -> Self {
        Self {
            thermal_voltage,
            log_carrier_ratio,
        }
    }

    fn accumulation(self, input: HiSim2PoissonInput) -> Result<HiSim2SurfacePoint, ModelError> {
        let magnitude = solve_offset(
            input.body - input.effective_gate,
            input.poisson_scale,
            self.thermal_voltage,
            accumulation_charge,
        )?;
        let q = accumulation_charge(magnitude / self.thermal_voltage);
        let inverse = (input.poisson_scale / self.thermal_voltage)
            .mul_add(q.chi_slope, 1.)
            .recip();
        let offset = Jet::<f64, 5> {
            value: -magnitude,
            gradient: [-inverse, 0., inverse, q.value * inverse, 0.],
        };
        let minimum = Jet::<f64, 5>::coordinate(input.minimum_surface_potential, 4);
        let ratio = offset / minimum;
        let limited =
            offset / (ratio * ratio + 1.).sqrt() + Jet::<f64, 5>::coordinate(input.body, 0);
        Ok(HiSim2SurfacePoint {
            potential_v: limited.value,
            partials: limited.gradient,
            zone: HiSim2SurfaceZone::Accumulation,
        })
    }

    fn depletion(
        self,
        input: HiSim2PoissonInput,
    ) -> Result<(HiSim2SurfacePoint, RawSourceOffset), ModelError> {
        let beta = self.thermal_voltage.recip();
        let log_carrier =
            (input.body - input.effective_drain).mul_add(beta, self.log_carrier_ratio);
        let charge = |chi| depletion_charge(chi, log_carrier);
        let raw_offset = solve_offset(
            input.effective_gate - input.body,
            input.poisson_scale,
            self.thermal_voltage,
            charge,
        )?;
        let q = charge(raw_offset * beta);
        let inverse = (input.poisson_scale * beta)
            .mul_add(q.chi_slope, 1.)
            .recip();
        let carrier = input.poisson_scale * beta * q.log_carrier_slope * inverse;
        let raw = RawSourceOffset {
            value: raw_offset,
            partials: [-inverse - carrier, carrier, inverse, -q.value * inverse, 0.],
        };
        let offset = raw_offset.max(MINIMUM_SURFACE_OFFSET);
        let chi = offset * beta;
        let partials = if raw_offset < MINIMUM_SURFACE_OFFSET {
            [1., 0., 0., 0., 0.]
        } else {
            [
                1. - inverse - carrier,
                carrier,
                inverse,
                -q.value * inverse,
                0.,
            ]
        };
        Ok((
            HiSim2SurfacePoint {
                potential_v: input.body + offset,
                partials,
                zone: if chi < WEAK_ZONE_LIMIT {
                    HiSim2SurfaceZone::Depletion
                } else if chi < POLYNOMIAL_LIMIT {
                    HiSim2SurfaceZone::Transition
                } else {
                    HiSim2SurfaceZone::Inversion
                },
            },
            raw,
        ))
    }

    /// Solve the source or drain channel-end Poisson equation.
    ///
    /// The source end uses zero effective drain voltage. In accumulation the
    /// drain end equals the source end, as in the original evaluator.
    /// Input partials are independent, so the caller can compose both the
    /// ordinary bias derivatives and the reciprocal SCE iteration derivative.
    ///
    /// # Errors
    /// Invalid input, singular scale, nonfinite output or failed root convergence.
    pub fn evaluate(self, input: HiSim2PoissonInput) -> Result<HiSim2SurfacePoint, ModelError> {
        self.evaluate_with_offset(input).map(|(point, _)| point)
    }

    pub(super) fn evaluate_with_offset(
        self,
        input: HiSim2PoissonInput,
    ) -> Result<(HiSim2SurfacePoint, Option<RawSourceOffset>), ModelError> {
        if !input.coordinates().into_iter().all(f64::is_finite)
            || input.effective_drain < 0.
            || input.poisson_scale <= 0.
        {
            return Err(ModelError::InvalidPhysicalParameter(
                "surface-potential input",
            ));
        }
        let (point, raw) = if input.effective_gate < input.body {
            if input.minimum_surface_potential == 0. {
                return Err(ModelError::InvalidPhysicalParameter("accumulation limit"));
            }
            (self.accumulation(input)?, None)
        } else {
            let (point, raw) = self.depletion(input)?;
            (point, Some(raw))
        };
        if point.potential_v.is_finite() && point.partials.into_iter().all(f64::is_finite) {
            Ok((point, raw))
        } else {
            Err(ModelError::InvalidPhysicalParameter(
                "surface-potential output",
            ))
        }
    }
}

pub(super) fn prepare_poisson(
    electrostatics: &HiSim2Electrostatics,
    temperature: &HiSim2Temperature,
) -> Result<HiSim2ChannelPoisson, ModelError> {
    let ratio = positive(electrostatics.bulk_charge[1], "equilibrium carrier ratio")?;
    Ok(HiSim2ChannelPoisson {
        thermal_voltage: temperature.thermal_voltage_v,
        log_carrier_ratio: ratio.ln(),
    })
}
