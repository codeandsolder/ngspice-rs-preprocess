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
const REMAINDER_COEFFICIENTS: [f64; 9] = [
    1. / 3_628_800.,
    1. / 362_880.,
    1. / 40320.,
    1. / 5040.,
    1. / 720.,
    1. / 120.,
    1. / 24.,
    1. / 6.,
    0.5,
];

fn exponential_remainder_ratio<const N: usize>(x: D<N>) -> D<N> {
    REMAINDER_COEFFICIENTS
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

// Divided difference of fourth powers; the difference of the arguments is
// supplied independently so nearly coincident rounded arguments do not lose it.
fn fourth_difference<const N: usize>(x: D<N>, y: D<N>, difference: D<N>) -> D<N> {
    difference * (x + y) * (x * x + y * y)
}

// Difference of two zero-bounded, p=2 floors. The reciprocal form is used
// on the deep-depletion tail, the ordinary normalized ratio near the linear
// branch. Both compute the small difference without subtracting two floors.
fn front_floor_difference<const N: usize>(x: D<N>, y: D<N>, difference: D<N>, delta: f64) -> D<N> {
    if x.value >= delta && y.value >= delta {
        return difference;
    }
    if x.value < 0. && y.value < 0. {
        let rx = D::constant(delta) / (D::constant(delta) - x);
        let ry = D::constant(delta) / (D::constant(delta) - y);
        let dr = difference / (D::constant(delta) - x) * ry;
        let ty = ry.powf(4.);
        let exponent = fourth_difference(rx, ry, dr) / (ty + 1.);
        return -((exponent.ln_1p() * -0.25).exp_m1()) * (-ty.ln_1p() * 0.25).exp() * delta;
    }
    // The following branch is needed only for close arguments around or
    // above zero; use direct evaluation for separated arguments.
    if difference.value.abs() > delta * 0.5 {
        return floor(x, 0., delta, 2.) - floor(y, 0., delta, 2.);
    }
    let zx = (D::constant(delta) - x) / delta;
    let zy = (D::constant(delta) - y) / delta;
    if x.value >= delta {
        return x - delta + zy / (zy.powf(4.) + 1.).powf(0.25) * delta;
    }
    if y.value >= delta {
        return -(y - delta + zx / (zx.powf(4.) + 1.).powf(0.25) * delta);
    }
    let hx = (-(zx.powf(4.).ln_1p()) * 0.25).exp();
    let dh = hx
        * (-(fourth_difference(zy, zx, difference / delta) / (zx.powf(4.) + 1.)).ln_1p() * 0.25)
            .exp_m1();
    difference * (hx + dh) + zx * dh * delta
}

fn root_remainder_difference<const N: usize>(x: D<N>, y: D<N>, difference: D<N>) -> D<N> {
    if x.value <= 0.01 && y.value <= 0.01 {
        // Polynomial divided difference of P(t), where sqrt(R(t))=t sqrt(P(t)).
        let (px, divided) = REMAINDER_COEFFICIENTS
            .into_iter()
            .fold((D::constant(0.), D::constant(0.)), |(p, d), c| {
                (p * x + c, d * y + p)
            });
        let sx = px.sqrt();
        let sy = exponential_remainder_ratio(y).sqrt();
        return difference * (sx + y * divided / (sx + sy));
    }
    if difference.value.abs() > 0.5 * x.value.max(y.value) {
        return positive_root_remainder(x) - positive_root_remainder(y);
    }
    let denominator = positive_root_remainder(x) + positive_root_remainder(y);
    let quotient = if difference.value.abs() <= 0.01 {
        difference * exponential_remainder_ratio(difference)
    } else {
        remainder(difference) / difference
    };
    difference * (y.exp_m1() + y.exp() * quotient) / denominator
}

pub(super) fn front_remainder_difference<const N: usize>(
    x: D<N>,
    y: D<N>,
    difference: D<N>,
    delta: f64,
    beta: f64,
) -> D<N> {
    let sx = floor(x, 0., delta, 2.) * beta;
    let sy = floor(y, 0., delta, 2.) * beta;
    let d = front_floor_difference(x, y, difference, delta) * beta;
    root_remainder_difference(sx, sy, d)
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

#[cfg(test)]
mod tests {
    use super::{D, front_remainder_difference};

    #[test]
    fn front_difference_retains_adjacent_voltage_information() {
        // Independent 100-digit reference, exact binary64 input voltages.
        for (x, y, expected) in [
            (-8., (-8_f64).next_up(), -5.550_951_416_533_244e-25),
            (-0.1, (-0.1_f64).next_up(), -2.755_964_978_461_785e-18),
            (0.06, 0.06_f64.next_down(), 4.700_434_765_133_902e-16),
            (0.06, 0.060_000_000_000_000_1, -7.050_652_147_700_86e-15),
            (0.1, 0.1_f64.next_up(), -1.915_587_571_588_122e-15),
            (5., 5_f64.next_up(), -1.633_552_661_758_010_6e28),
            (-2., -2.000_000_000_001, 5.731_187_211_883_385_5e-19),
        ] {
            let x = D::<2>::coordinate(x, 0);
            let y = D::coordinate(y, 1);
            let result = front_remainder_difference(x, y, x - y, 0.06, 38.6635);
            assert!(result.finite());
            assert!(
                (result.value - expected).abs() <= 5e-13 * expected.abs(),
                "{:e} != {expected:e}",
                result.value
            );
            assert!(result.gradient[0] > 0. && result.gradient[1] < 0.);
        }
        for voltage in [-8., -0.1, 0., 0.06, 0.1, 5.] {
            let x = D::<2>::coordinate(voltage, 0);
            let y = D::coordinate(voltage, 1);
            let result = front_remainder_difference(x, y, x - y, 0.06, 38.6635);
            assert_eq!(result.value, 0.);
            assert!(result.gradient[0] > 0.);
            assert!(
                (result.gradient[0] + result.gradient[1]).abs()
                    <= 8. * f64::EPSILON * result.gradient[0]
            );
        }
    }
}
