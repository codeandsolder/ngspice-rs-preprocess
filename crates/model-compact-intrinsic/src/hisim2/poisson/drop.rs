//! Cancellation-free channel-end potential difference.
//! Copyright (C) 2014 Hiroshima University & STARC; see package LICENSE.

use super::{
    DEPLETION, HiSim2ChannelPoisson, INVERSION, MINIMUM_SURFACE_OFFSET, POLYNOMIAL_LIMIT,
    charge_jets, depletion_charge, polynomial, solve_bracketed,
};
use crate::{ModelError, differential::Jet};

const BULK_POLYNOMIAL: [f64; 6] = [
    0.,
    DEPLETION[0],
    DEPLETION[1],
    DEPLETION[2],
    DEPLETION[3],
    DEPLETION[4],
];
const INVERSION_POLYNOMIAL: [f64; 6] = [0., 0., 0., INVERSION[0], INVERSION[1], INVERSION[2]];

type D<const N: usize> = Jet<f64, N>;

// Horner divided difference: p(x+d)-p(x), without forming the subtraction
// or losing d when x+d rounds to x.
fn polynomial_delta<const N: usize, const M: usize>(
    coefficients: [f64; M],
    base: D<N>,
    delta: D<N>,
) -> D<N> {
    let end = base + delta;
    let (_, divided) = coefficients.into_iter().rev().fold(
        (D::constant(0.), D::constant(0.)),
        |(value, divided), c| {
            (
                value.mul_add(base, D::constant(c)),
                divided.mul_add(end, value),
            )
        },
    );
    delta * divided
}

fn high_log_ratio<const N: usize>(base: D<N>, delta: D<N>, drain: D<N>) -> D<N> {
    let tail = (-base).exp();
    let correction = tail * (-(-delta).exp_m1()) / (-(-base).exp_m1());
    (delta - drain + correction.ln_1p()) * 0.5
}

fn exponential_delta<const N: usize>(base: D<N>, end: D<N>, log_ratio: D<N>) -> D<N> {
    if log_ratio.value <= 0. {
        base * log_ratio.exp_m1()
    } else {
        -end * (-log_ratio).exp_m1()
    }
}

pub(in crate::hisim2) fn bulk_delta<const N: usize>(
    chi: D<N>,
    delta: D<N>,
    bulk0: D<N>,
    bulk1: D<N>,
) -> D<N> {
    if chi.value >= POLYNOMIAL_LIMIT {
        delta / (bulk0 + bulk1)
    } else if delta.value < POLYNOMIAL_LIMIT - chi.value {
        polynomial_delta(BULK_POLYNOMIAL, chi, delta)
    } else {
        let left = D::constant(POLYNOMIAL_LIMIT) - chi;
        let right = delta - left;
        let low_bulk = POLYNOMIAL_LIMIT * polynomial(DEPLETION, POLYNOMIAL_LIMIT).0;
        let high_bulk = (POLYNOMIAL_LIMIT - 1.).sqrt();
        polynomial_delta(BULK_POLYNOMIAL, chi, left)
            + (high_bulk - low_bulk)
            + right / (bulk1 + high_bulk)
    }
}

fn component_deltas<const N: usize>(
    chi: D<N>,
    delta: D<N>,
    log_carrier: D<N>,
    drain: D<N>,
    source: [D<N>; 2],
    end: [D<N>; 2],
) -> [D<N>; 2] {
    let [bulk0, inv0] = source;
    let [bulk1, inv1] = end;
    let bulk = bulk_delta(chi, delta, bulk0, bulk1);
    if chi.value >= POLYNOMIAL_LIMIT {
        [
            bulk,
            exponential_delta(inv0, inv1, high_log_ratio(chi, delta, drain)),
        ]
    } else if delta.value < POLYNOMIAL_LIMIT - chi.value {
        let inversion = polynomial_delta(INVERSION_POLYNOMIAL, chi, delta)
            * ((log_carrier - drain) * 0.5).exp()
            + inv0 * (-drain * 0.5).exp_m1();
        [bulk, inversion]
    } else {
        // Preserve the actual piecewise-polynomial join, including the
        // small difference between the two native coefficient representations.
        let left = D::constant(POLYNOMIAL_LIMIT) - chi;
        let right = delta - left;
        let low_inv = POLYNOMIAL_LIMIT.powi(3) * polynomial(INVERSION, POLYNOMIAL_LIMIT).0;
        let high_inv = POLYNOMIAL_LIMIT.exp_m1().sqrt();
        let carrier = ((log_carrier - drain) * 0.5).exp();
        let low_step = polynomial_delta(INVERSION_POLYNOMIAL, chi, left) * carrier
            + inv0 * (-drain * 0.5).exp_m1();
        let boundary_jump = carrier * (high_inv - low_inv);
        let high_step = -inv1
            * (-high_log_ratio(D::constant(POLYNOMIAL_LIMIT), right, D::constant(0.))).exp_m1();
        [bulk, low_step + boundary_jump + high_step]
    }
}

impl HiSim2ChannelPoisson {
    fn drop_residual<const N: usize>(self, inputs: [D<N>; 5]) -> (D<N>, f64) {
        let [body, drain, source_offset, scale, drop] = inputs;
        let beta = self.thermal_voltage.recip();
        let chi = source_offset * beta;
        let delta = drop * beta;
        let log_carrier = body * beta + self.log_carrier_ratio;
        let drain = drain * beta;
        let source = charge_jets(chi, log_carrier);
        let end = charge_jets(chi + delta, log_carrier - drain);
        let sum = source[0].hypot(source[1]) + end[0].hypot(end[1]);
        let [bulk, inversion] = component_deltas(chi, delta, log_carrier, drain, source, end);
        // (Qd²-Qs²)/(Qd+Qs), factoring the two component differences.
        // Divide the sums before multiplying so the individual squares
        // need not be representable.
        let difference =
            bulk * ((source[0] + end[0]) / sum) + inversion * ((source[1] + end[1]) / sum);
        let residual = scale.mul_add(difference, drop);
        (
            residual,
            drop.value.abs().max((scale.value * difference.value).abs()),
        )
    }

    /// The source offset is the *unclamped* source Poisson root, not its
    /// absolute surface voltage. The difference remains representable even
    /// when adding it to that absolute voltage would round to the source.
    pub(in crate::hisim2) fn evaluate_drop(
        self,
        inputs: [f64; 4],
    ) -> Result<(f64, [f64; 4]), ModelError> {
        let [body, drain, source_offset, scale] = inputs;
        if !inputs.into_iter().all(f64::is_finite)
            || source_offset < 0.
            || drain < 0.
            || scale <= 0.
        {
            return Err(ModelError::InvalidPhysicalParameter("surface drop input"));
        }
        if source_offset == 0. {
            return Ok((0., [0.; 4]));
        }
        let evaluate = |drop: f64| {
            let (r, reference) = self.drop_residual([
                D::<1>::constant(body),
                D::constant(drain),
                D::constant(source_offset),
                D::constant(scale),
                D::coordinate(drop, 0),
            ]);
            (r.value, r.gradient[0], reference)
        };
        let (initial_residual, initial_slope, _) = evaluate(0.);
        let log_carrier = body.mul_add(self.thermal_voltage.recip(), self.log_carrier_ratio);
        let upper =
            scale * depletion_charge(source_offset / self.thermal_voltage, log_carrier).value;
        let initial = (-initial_residual / initial_slope).clamp(0., upper);
        let drop = if upper == 0. {
            0.
        } else {
            solve_bracketed(upper, initial, evaluate)?
        };
        let [body, drain, offset, scale] =
            std::array::from_fn(|i| D::<5>::coordinate(inputs[i], i));
        let (residual, _) =
            self.drop_residual([body, drain, offset, scale, D::coordinate(drop, 4)]);
        // The drain derivative depends only on the drain-end charge, not
        // a difference of two charges. Evaluate it directly even when the
        // source and drain carrier concentrations differ by many decades.
        let beta = self.thermal_voltage.recip();
        let end = depletion_charge(
            (inputs[2] + drop) * beta,
            (inputs[0] - inputs[1]).mul_add(beta, self.log_carrier_ratio),
        );
        let slope = (inputs[3] * beta).mul_add(end.chi_slope, 1.);
        let mut partials = std::array::from_fn(|i| -residual.gradient[i] / slope);
        partials[1] = inputs[3] * beta * end.log_carrier_slope / slope;
        // The source's minimum-offset guard applies to both channel ends.
        // Retain a stable difference even if the absolute voltages coincide.
        let drop = if source_offset < MINIMUM_SURFACE_OFFSET {
            let remaining = MINIMUM_SURFACE_OFFSET - source_offset;
            if drop <= remaining {
                return Ok((0., [0.; 4]));
            }
            partials[2] += 1.;
            drop - remaining
        } else {
            drop
        };
        if !drop.is_finite() || !partials.into_iter().all(f64::is_finite) {
            return Err(ModelError::InvalidPhysicalParameter("surface drop output"));
        }
        Ok((drop, partials))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn independent_absolute_root_witnesses() -> Result<(), ModelError> {
        let mut comparisons = 0;
        let mut max_error = 0_f64;
        for row in include_str!("../../../tests/fixtures/hisim2/poisson_drop.txt").lines() {
            let v: Vec<f64> = row.split_whitespace().map(|s| s.parse().unwrap()).collect();
            assert_eq!(v.len(), 11);
            let law = HiSim2ChannelPoisson {
                thermal_voltage: v[0],
                log_carrier_ratio: v[1],
            };
            let (drop, partials) = law.evaluate_drop([v[2], v[3], v[4], v[5]])?;
            for (i, (actual, expected)) in std::iter::once(drop)
                .chain(partials)
                .zip(v[6..].iter().copied())
                .enumerate()
            {
                let error =
                    (actual - expected).abs() / actual.abs().max(expected.abs()).max(1e-290);
                max_error = max_error.max(error);
                assert!(
                    error <= 5e-10,
                    "drop witness {i}: {actual:.17e} != {expected:.17e}, error {error:.3e}, {row}"
                );
                comparisons += 1;
            }
        }
        println!(
            "{comparisons} independent absolute-root values and derivatives; max relative error {max_error:.3e}"
        );
        Ok(())
    }
}
