//! Rare-path product/quotient evaluation when a physical scale and its
//! counterpart cannot be multiplied or divided in the ordinary order.

/// Evaluate a product of finite factors divided by nonzero finite scales.
/// Normalizing each factor by a power of two preserves its significand,
/// even for subnormals. The final rounding to subnormal range occurs only
/// after all exponents have been combined.
pub fn ratio(numerators: &[f64], denominators: &[f64]) -> f64 {
    ratio_with_power(numerators, denominators, 0)
}

/// Include an exact power of two that need not itself fit in binary64.
pub(super) fn ratio_with_power(numerators: &[f64], denominators: &[f64], power: i32) -> f64 {
    if numerators.contains(&0.) {
        let negative = numerators
            .iter()
            .chain(denominators)
            .fold(false, |sign, value| sign ^ value.is_sign_negative());
        return if negative { -0. } else { 0. };
    }
    let mut mantissa = 1.;
    let mut exponent = power;
    for &factor in numerators {
        let (part, power) = split(factor);
        mantissa *= part;
        exponent += power;
    }
    for &divisor in denominators {
        let (part, power) = split(divisor);
        mantissa /= part;
        exponent -= power;
    }
    let (mantissa, power) = split(mantissa);
    exponent += power;
    if exponent > 1023 {
        f64::INFINITY.copysign(mantissa)
    } else if exponent >= -1022 {
        mantissa * power_of_two(exponent)
    } else if exponent >= -1075 {
        // The intermediate is normal and exactly power-of-two scaled.
        // The last multiply rounds once to the desired subnormal.
        (mantissa * power_of_two(exponent + 1074)) * f64::from_bits(1)
    } else {
        0_f64.copysign(mantissa)
    }
}

fn split(value: f64) -> (f64, i32) {
    const EXPONENT: u64 = 0x7ff0_0000_0000_0000;
    let bits = value.to_bits();
    let (bits, adjustment) = if bits & EXPONENT == 0 {
        ((value * power_of_two(54)).to_bits(), -54)
    } else {
        (bits, 0)
    };
    let exponent = i32::try_from((bits & EXPONENT) >> 52).unwrap_or_default();
    let mantissa = f64::from_bits((bits & !EXPONENT) | (1023_u64 << 52));
    (mantissa, exponent - 1023 + adjustment)
}

fn power_of_two(exponent: i32) -> f64 {
    f64::from_bits(u64::from((exponent + 1023).cast_unsigned()) << 52)
}

/// Retain the low component of an addition in a floating-point expansion.
fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let high = a + b;
    let virtual_b = high - a;
    let low = (a - (high - virtual_b)) + (b - virtual_b);
    (high, low)
}

/// Exact expansion growth for six normalized product components.
fn sum_components(components: [f64; 6]) -> f64 {
    let mut expansion = [0.; 6];
    for (length, component) in components.into_iter().enumerate() {
        let mut carry = component;
        for value in &mut expansion[..length] {
            (carry, *value) = two_sum(carry, *value);
        }
        expansion[length] = carry;
    }
    expansion.into_iter().sum()
}

/// A finite weighted resistance in scaled coordinates, retaining the exact
/// complement of the supplied fraction through a signed cancellation.
pub(super) fn weighted_resistance(source: f64, sink: f64, fraction: f64) -> (f64, i32) {
    let complement = 1. - fraction;
    let complement_error = (1. - complement) - fraction;
    let normalize = |a: f64, b: f64| {
        let (a, ea) = split(a);
        let (b, eb) = split(b);
        (a, b, ea + eb)
    };
    let (a, b, ea) = normalize(source, fraction);
    let (c, d, ec) = normalize(sink, complement);
    let exponent = ea.max(ec);
    // A term beyond the subnormal range in the common scale cannot affect
    // a nonzero leading product. Cancellation only occurs at nearby powers.
    let align = |value: f64, power: i32| {
        let shift = power - exponent;
        if shift >= -1022 {
            value * power_of_two(shift)
        } else if shift >= -1075 {
            (value * power_of_two(shift + 1074)) * f64::from_bits(1)
        } else {
            0_f64.copysign(value)
        }
    };
    let a = align(a, ea);
    let c = align(c, ec);
    let first = a * b;
    let second = c * d;
    let first_low = a.mul_add(b, -first);
    let second_low = c.mul_add(d, -second);
    let (third, third_low) = if complement_error == 0. {
        (0., 0.)
    } else {
        let (e, f, ee) = normalize(sink, complement_error);
        if ee - exponent < -1022
            && sum_components([first, first_low, second, second_low, 0., 0.]) == 0.
        {
            // The dominant products cancel exactly. Keep the smaller
            // correction in its own scale, even below the common subnormal.
            return (e * f, ee);
        }
        let e = align(e, ee);
        let third = e * f;
        (third, e.mul_add(f, -third))
    };
    (
        sum_components([first, first_low, second, second_low, third, third_low]),
        exponent,
    )
}
