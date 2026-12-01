//! Shared Berkeley bulk BSIM3 charge partition and overlap equations.
use crate::differential::Jet;
use model_kernel_api::taylor::{
    GuardPredicate, GuardRecorder,
    arithmetic::{Lift, Scalar},
};
use std::cmp::Ordering;

const DELTA_1: f64 = 0.02;
const DELTA_4: f64 = 0.02;

/// Rationalized square-root depletion potential, retaining small increments.
pub fn depletion<S: Scalar + Lift<P>, P: Scalar>(arg: Jet<S>, k1: P) -> Jet<S> {
    let half = k1.scale(0.5);
    let root = (arg + Jet::constant_value(S::lift(half * half))).sqrt();
    if half.compare(0.) != Some(Ordering::Less) {
        arg / (root + Jet::constant_value(S::lift(half))) * Jet::constant_value(S::lift(k1))
    } else {
        (root - Jet::constant_value(S::lift(half))) * Jet::constant_value(S::lift(k1))
    }
}

/// Smooth saturation voltage from CAPMOD=2, in a cancellation-resistant form.
pub fn smooth_drain<S: Scalar>(saturation: Jet<S>, drain: Jet<S>) -> Jet<S> {
    let offset = saturation - drain - DELTA_4;
    let root = (offset * offset + saturation * (4. * DELTA_4)).sqrt();
    // The subtractive form is safe only when the drain is sufficiently
    // above the saturation knee. Use the conjugate even for negative
    // offset near VDS=0, where a tiny Vdsat would otherwise cancel.
    if drain.value.compare_to((saturation + DELTA_4).value) == Some(Ordering::Greater) {
        saturation * (Jet::constant(1.) - Jet::constant(2. * DELTA_4) / (root - offset))
    } else {
        drain * (saturation * 2. / (saturation + drain + DELTA_4 + root))
    }
}

/// Channel charge per oxide capacitance in the linear region (and the
/// smoothed CAPMOD=2 regime). The partition polynomials are evaluated in
/// normalized coordinates, avoiding cubic powers of tiny overdrive voltages.
pub fn channel<S: Scalar>(
    overdrive: Jet<S>,
    abulk: Jet<S>,
    drain: Jet<S>,
    epsilon: f64,
    xpart: f64,
) -> [Jet<S>; 4] {
    let drop = abulk * drain;
    let mean = overdrive - drop * 0.5 + epsilon;
    let ratio = drop / mean;
    let correction = drain * ratio / 12.;
    let gate = overdrive - drain * 0.5 + correction;
    let bulk = (Jet::constant(1.) - abulk) * (drain * 0.5 - correction);
    let mobile = -(overdrive - drop * 0.5 + drop * ratio / 12.);
    let source = if xpart > 0.5 {
        -(overdrive * 0.5 + drop * 0.25 - drop * ratio / 24.)
    } else if xpart < 0.5 {
        let u = overdrive / mean;
        let polynomial = u * (u * (u - ratio * (4. / 3.)) + ratio * ratio * (2. / 3.))
            - ratio * ratio * ratio * (2. / 15.);
        -mean * polynomial * 0.5
    } else {
        mobile * 0.5
    };
    [gate, bulk, source, mobile]
}

pub fn saturated<S: Scalar>(overdrive: Jet<S>, saturation: Jet<S>, xpart: f64) -> [Jet<S>; 4] {
    let gate = overdrive - saturation / 3.;
    let bulk = (saturation - overdrive) / 3.;
    let source = overdrive
        * if xpart > 0.5 {
            -2. / 3.
        } else if xpart < 0.5 {
            -0.4
        } else {
            -1. / 3.
        };
    [gate, bulk, source, overdrive * (-2. / 3.)]
}

pub fn abrupt_overlap<S: Scalar + Lift<P>, P: Scalar>(
    v: S,
    base: P,
    extra: P,
    kappa: P,
    site: u16,
    guards: &mut GuardRecorder<'_>,
) -> (S, S) {
    if guards.select(
        site,
        GuardPredicate::Less,
        v,
        S::constant(0.),
        !extra.is_zero(),
    ) {
        let root = (S::constant(1.) - v.scale(4.) / S::lift(kappa)).sqrt();
        (
            S::lift(base) + S::lift(extra) / root,
            (S::lift(base) + S::lift(extra.scale(2.)) / root.offset(1.)) * v,
        )
    } else {
        (S::lift(base + extra), v.scale_by(base + extra))
    }
}

pub fn overlap_cv<S: Scalar + Lift<P>, P: Scalar>(v: S, base: P, extra: P, kappa: P) -> (S, S) {
    let offset = v.offset(DELTA_1);
    let root = offset.mul_add(offset, S::constant(4.0 * DELTA_1)).sqrt();
    let negative_half = if offset.compare(0.) == Some(Ordering::Greater) {
        S::constant(-2.0 * DELTA_1) / (offset + root)
    } else {
        (offset - root).scale(0.5)
    };
    let ratio = negative_half.scale(-4.) / S::lift(kappa);
    let secondary = ratio.offset(1.).sqrt();
    let secondary_offset = ratio / secondary.offset(1.);
    let correction = secondary_offset / secondary * (-negative_half / root);
    let capacitance = S::lift(extra).mul_add(-correction, S::lift(base + extra));
    let charge = S::lift(extra).mul_add(
        -negative_half * (secondary_offset / secondary.offset(1.)),
        v.scale_by(base + extra),
    );
    (capacitance, charge)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn smooth_drain_retains_deep_subthreshold_small_signal() {
        for saturation in [1e-15_f64, 1e-6, 0.1, 10.] {
            let sat = Jet::constant(saturation);
            let zero = smooth_drain(sat, Jet::coordinate(0., 0));
            let small = smooth_drain(sat, Jet::coordinate(1e-18, 0));
            let slope = saturation / (saturation + DELTA_4);
            assert_eq!(zero.value, 0.);
            assert!(small.value > 0.);
            assert!((zero.gradient[0] - slope).abs() <= 8. * f64::EPSILON * slope);
            assert!((small.value / 1e-18 - slope).abs() <= 8. * f64::EPSILON * slope);
        }
    }
}
