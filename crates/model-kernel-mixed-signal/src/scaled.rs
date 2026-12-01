//! Rare-path product/quotient evaluation when a physical scale and its
//! counterpart cannot be multiplied or divided in the ordinary order.

/// Evaluate a product of finite factors divided by positive finite scales.
/// Normalizing each factor by a power of two preserves its significand,
/// even for subnormals. The final rounding to subnormal range occurs only
/// after all exponents have been combined.
pub(super) fn ratio(numerators: &[f64], denominators: &[f64]) -> f64 {
    if numerators.contains(&0.) {
        let negative = numerators
            .iter()
            .fold(false, |sign, value| sign ^ value.is_sign_negative());
        return if negative { -0. } else { 0. };
    }
    let mut mantissa = 1.;
    let mut exponent = 0;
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

const fn power_of_two(exponent: i32) -> f64 {
    f64::from_bits(u64::from((exponent + 1023).cast_unsigned()) << 52)
}
