//! Rare-path product/quotient evaluation when a physical scale and its
//! counterpart cannot be multiplied or divided in the ordinary order.

/// Evaluate a product of finite factors divided by positive finite scales.
/// Normalizing each factor by a power of two preserves its significand,
/// even for subnormals. The final rounding to subnormal range occurs only
/// after all exponents have been combined.
pub fn ratio(numerators: &[f64], denominators: &[f64]) -> f64 {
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
    compose(mantissa, exponent)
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

/// Extended-exponent value for intermediate constitutive quantities.
/// Ordinary representable products use binary64 directly; only intermediate
/// overflow or underflow needs an exponent offset. No final value is widened.
#[derive(Clone, Copy, Debug)]
pub struct Wide {
    value: f64,
    exponent: i32,
}

impl Wide {
    pub const ZERO: Self = Self::new(0.);

    pub const fn new(value: f64) -> Self {
        Self { value, exponent: 0 }
    }

    fn parts(self) -> (f64, i32) {
        let (part, exponent) = split(self.value);
        (part, self.exponent + exponent)
    }

    fn normalized(value: f64, exponent: i32) -> Self {
        if value == 0. {
            return Self::new(value);
        }
        let (part, power) = split(value);
        let exponent = exponent + power;
        let ordinary = compose(part, exponent);
        if ordinary.is_normal() {
            Self::new(ordinary)
        } else {
            Self {
                value: part,
                exponent,
            }
        }
    }

    pub const fn is_positive(self) -> bool {
        self.value > 0.
    }

    pub fn value(self) -> f64 {
        if self.exponent == 0 {
            self.value
        } else {
            let (part, exponent) = self.parts();
            compose(part, exponent)
        }
    }

    pub fn product(self, other: Self) -> Self {
        if self.value == 0. || other.value == 0. {
            return Self::new(self.value * other.value);
        }
        let value = self.value * other.value;
        if self.exponent == 0 && other.exponent == 0 && value.is_normal() {
            return Self::new(value);
        }
        let (a, ea) = self.parts();
        let (b, eb) = other.parts();
        Self::normalized(a * b, ea + eb)
    }

    pub fn quotient(self, other: Self) -> Self {
        if self.value == 0. {
            return Self::new(self.value / other.value);
        }
        let value = self.value / other.value;
        if self.exponent == 0 && other.exponent == 0 && value.is_normal() {
            return Self::new(value);
        }
        let (a, ea) = self.parts();
        let (b, eb) = other.parts();
        Self::normalized(a / b, ea - eb)
    }

    pub fn times(self, value: f64) -> Self {
        self.product(Self::new(value))
    }

    pub fn sum(self, other: Self) -> Self {
        if self.value == 0. {
            return other;
        }
        if other.value == 0. {
            return self;
        }
        let value = self.value + other.value;
        if self.exponent == 0 && other.exponent == 0 && value.is_finite() {
            return Self::new(value);
        }
        let (a, ea) = self.parts();
        let (b, eb) = other.parts();
        let exponent = ea.max(eb);
        Self::normalized(
            compose(a, ea - exponent) + compose(b, eb - exponent),
            exponent,
        )
    }

    pub fn multiply_add(self, other: Self, addend: Self) -> f64 {
        if self.exponent == 0 && other.exponent == 0 && addend.exponent == 0 {
            self.value.mul_add(other.value, addend.value)
        } else {
            self.product(other).sum(addend).value()
        }
    }
}

fn compose(mantissa: f64, exponent: i32) -> f64 {
    if exponent > 1023 {
        f64::INFINITY.copysign(mantissa)
    } else if exponent >= -1022 {
        mantissa * power_of_two(exponent)
    } else if exponent >= -1075 {
        (mantissa * power_of_two(exponent + 1074)) * f64::from_bits(1)
    } else {
        0_f64.copysign(mantissa)
    }
}
