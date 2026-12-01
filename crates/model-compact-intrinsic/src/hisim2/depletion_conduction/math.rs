//! Stable evaluation of the native bounded-power and exponential laws.

use crate::differential::Jet;

type D<const N: usize> = Jet<f64, N>;

// Complement of the saturated portion of the bounded-power ceiling.
fn saturated_gap<const N: usize>(distance: D<N>, delta: f64, power: f64) -> D<N> {
    let shifted = distance + delta;
    let exponent = 2. * power;
    if shifted.value < delta {
        let ratio = shifted / delta;
        (D::constant(1.) - ratio / (ratio.powf(exponent) + 1.).powf(exponent.recip())) * delta
    } else {
        -((D::constant(delta) / shifted).powf(exponent).ln_1p() / -exponent).exp_m1() * delta
    }
}

pub(super) fn ceiling<const N: usize>(value: D<N>, bound: D<N>, delta: f64, power: f64) -> D<N> {
    let distance = value - bound;
    if distance.value <= -delta {
        value
    } else {
        bound - saturated_gap(distance, delta, power)
    }
}

// Preserve the ceiling complement directly for a remaining-width calculation.
pub(super) fn ceiling_gap<const N: usize>(value: D<N>, bound: f64, delta: f64, power: f64) -> D<N> {
    let distance = value - bound;
    if distance.value <= -delta {
        -distance
    } else {
        saturated_gap(distance, delta, power)
    }
}

pub(super) fn floor<const N: usize>(value: D<N>, bound: f64, delta: f64, power: f64) -> D<N> {
    -ceiling(-value, D::constant(-bound), delta, power)
}

// Taylor polynomial of (exp(x)-1-x)/x², through x⁸/10!.
// For |x| <= .01 the omitted term is below double precision relative to 1/2.
fn exponential_remainder_ratio<const N: usize>(x: D<N>) -> D<N> {
    [
        1. / 3628800.,
        1. / 362880.,
        1. / 40320.,
        1. / 5040.,
        1. / 720.,
        1. / 120.,
        1. / 24.,
        1. / 6.,
        0.5,
    ]
    .into_iter()
    .fold(D::constant(0.), |acc, c| acc * x + c)
}

pub(super) fn remainder<const N: usize>(x: D<N>) -> D<N> {
    if x.value.abs() <= 0.01 {
        x * x * exponential_remainder_ratio(x)
    } else {
        x.exp_m1() - x
    }
}

pub(super) fn positive_root_remainder<const N: usize>(x: D<N>) -> D<N> {
    if x.value <= 0.01 {
        x * exponential_remainder_ratio(x).sqrt()
    } else {
        remainder(x).sqrt()
    }
}

pub(super) fn hypot<const N: usize>(x: D<N>, y: D<N>) -> D<N> {
    let value = x.value.hypot(y.value);
    if value == 0. {
        return D::constant(0.);
    }
    D {
        value,
        gradient: std::array::from_fn(|i| {
            (x.value / value).mul_add(x.gradient[i], (y.value / value) * y.gradient[i])
        }),
    }
}

// Native SymAdd is a degree-six polynomial, not the exact expm1 function.
pub(super) fn symmetry_add<const N: usize>(value: D<N>, add: f64) -> D<N> {
    let x = value * (2. / add);
    let polynomial = [1. / 5040., 1. / 720., 1. / 120., 1. / 24., 1. / 6., 0.5, 1.]
        .into_iter()
        .fold(D::constant(0.), |acc, c| acc * x + c);
    D::constant(add) / polynomial
}

pub(super) fn smooth_zero<const N: usize>(x: D<N>, delta: f64) -> D<N> {
    let root = hypot(x, D::constant(2. * delta));
    if x.value >= 0. {
        (x + root) * 0.5
    } else {
        D::constant(2. * delta * delta) / (root - x)
    }
}
