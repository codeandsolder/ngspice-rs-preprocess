//! Stack-only forward differentiation of a fixed-coordinate constitutive law.
//!
//! The coefficient type owns time-series arithmetic. Differentiating a law
//! with `Series` values yields the normalized physical Jacobian series, not
//! derivatives of an interpolation or a Newton linearization.

use model_kernel_api::taylor::arithmetic::Scalar;
use std::{
    cmp::Ordering,
    ops::{Add, Div, Mul, Neg, Sub},
};

#[derive(Clone, Copy)]
pub struct Jet<S = f64, const N: usize = 3> {
    pub value: S,
    pub gradient: [S; N],
}

impl<S: Scalar, const N: usize> Jet<S, N> {
    pub fn constant(value: f64) -> Self {
        Self::constant_value(S::constant(value))
    }

    pub fn constant_value(value: S) -> Self {
        Self {
            value,
            gradient: [S::constant(0.); N],
        }
    }

    pub fn coordinate(value: S, index: usize) -> Self {
        let mut point = Self::constant_value(value);
        point.gradient[index] = S::constant(1.);
        point
    }

    fn unary(self, value: S, slope: S) -> Self {
        Self {
            value,
            gradient: self.gradient.map(|d| d * slope),
        }
    }

    fn binary(self, rhs: Self, value: S, a: S, b: S) -> Self {
        Self {
            value,
            gradient: std::array::from_fn(|i| a.mul_add(self.gradient[i], b * rhs.gradient[i])),
        }
    }

    pub fn exp(self) -> Self {
        let value = self.value.exp();
        self.unary(value, value)
    }

    pub fn exp_m1(self) -> Self {
        self.unary(self.value.exp_m1(), self.value.exp())
    }

    pub fn ln(self) -> Self {
        self.unary(self.value.ln(), self.value.recip())
    }

    pub fn powf(self, exponent: f64) -> Self {
        if exponent == 0. {
            return Self::constant(1.);
        }
        let value = self.value.powf(exponent);
        self.unary(value, self.value.powf(exponent - 1.).scale(exponent))
    }

    pub fn ln_1p(self) -> Self {
        self.unary(self.value.ln_1p(), self.value.offset(1.).recip())
    }

    pub fn mul_add(self, multiplier: Self, addend: Self) -> Self {
        Self {
            value: self.value.mul_add(multiplier.value, addend.value),
            gradient: std::array::from_fn(|i| {
                self.value.mul_add(
                    multiplier.gradient[i],
                    multiplier
                        .value
                        .mul_add(self.gradient[i], addend.gradient[i]),
                )
            }),
        }
    }

    pub fn tanh(self) -> Self {
        let value = self.value.tanh();
        let tail = self.value.abs().scale(-2.).exp();
        let denominator = tail.offset(1.);
        self.unary(value, tail.scale(4.) / (denominator * denominator))
    }

    pub fn sqrt(self) -> Self {
        let value = self.value.sqrt();
        self.unary(value, S::constant(0.5) / value)
    }

    /// A bound is part of the constitutive law, not a Jacobian-only clamp.
    pub fn max(self, lower: f64) -> Self {
        if self.value.compare(lower) == Some(Ordering::Less) {
            Self::constant(lower)
        } else {
            self
        }
    }

    pub fn min(self, upper: f64) -> Self {
        if self.value.compare(upper) == Some(Ordering::Greater) {
            Self::constant(upper)
        } else {
            self
        }
    }

    pub fn finite(self) -> bool {
        self.value.is_finite() && self.gradient.into_iter().all(Scalar::is_finite)
    }
}

impl<S: Scalar, const N: usize> From<f64> for Jet<S, N> {
    fn from(value: f64) -> Self {
        Self::constant(value)
    }
}

impl<S: Scalar, const N: usize, T: Into<Self>> Add<T> for Jet<S, N> {
    type Output = Self;
    fn add(self, rhs: T) -> Self {
        let rhs = rhs.into();
        self.binary(
            rhs,
            self.value + rhs.value,
            S::constant(1.),
            S::constant(1.),
        )
    }
}

impl<S: Scalar, const N: usize, T: Into<Self>> Sub<T> for Jet<S, N> {
    type Output = Self;
    fn sub(self, rhs: T) -> Self {
        let rhs = rhs.into();
        self.binary(
            rhs,
            self.value - rhs.value,
            S::constant(1.),
            S::constant(-1.),
        )
    }
}

impl<S: Scalar, const N: usize, T: Into<Self>> Mul<T> for Jet<S, N> {
    type Output = Self;
    fn mul(self, rhs: T) -> Self {
        let rhs = rhs.into();
        self.binary(rhs, self.value * rhs.value, rhs.value, self.value)
    }
}

impl<S: Scalar, const N: usize, T: Into<Self>> Div<T> for Jet<S, N> {
    type Output = Self;
    fn div(self, rhs: T) -> Self {
        let rhs = rhs.into();
        let value = self.value / rhs.value;
        // Divide after the derivative subtraction; do not square the denominator.
        let gradient = std::array::from_fn(|i| {
            (-value).mul_add(rhs.gradient[i], self.gradient[i]) / rhs.value
        });
        Self { value, gradient }
    }
}

impl<S: Scalar, const N: usize> Neg for Jet<S, N> {
    type Output = Self;
    fn neg(self) -> Self {
        self.unary(-self.value, S::constant(-1.))
    }
}

/// Scalar and analytic gradient in the owning constitutive law’s coordinate order.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Differential<const N: usize> {
    pub value: f64,
    pub gradient: [f64; N],
}

impl<const N: usize> Differential<N> {
    pub(crate) const fn constant(value: f64) -> Self {
        Self {
            value,
            gradient: [0.; N],
        }
    }
    pub(crate) const fn coordinate(value: f64, index: usize, scale: f64) -> Self {
        let mut gradient = [0.; N];
        gradient[index] = scale;
        Self { value, gradient }
    }
    pub(crate) fn map(self, value: f64, slope: f64) -> Self {
        Self {
            value,
            gradient: self.gradient.map(|g| g * slope),
        }
    }
    pub(crate) fn sqrt(self) -> Self {
        let root = self.value.sqrt();
        self.map(root, 0.5 / root)
    }
    pub(crate) fn exp(self) -> Self {
        let exp = self.value.exp();
        self.map(exp, exp)
    }
    pub(crate) fn exp_m1(self) -> Self {
        self.map(self.value.exp_m1(), self.value.exp())
    }
    /// Real power of a strictly positive constitutive argument.
    pub(crate) fn positive_pow(self, exponent: f64) -> Self {
        let power = self.value.powf(exponent);
        self.map(power, exponent * power / self.value)
    }
    pub(crate) fn ln(self) -> Self {
        self.map(self.value.ln(), self.value.recip())
    }
    pub(crate) fn ln_1p(self) -> Self {
        self.map(self.value.ln_1p(), (1. + self.value).recip())
    }
    pub(crate) fn tanh(self) -> Self {
        let value = self.value.tanh();
        self.map(value, (-value).mul_add(value, 1.))
    }
    pub(crate) fn half_positive(self, regularization: Self) -> Self {
        let root = (self * self + regularization).sqrt();
        if self.value >= 0. {
            (self + root) * 0.5
        } else {
            regularization / (root - self) * 0.5
        }
    }
    pub(crate) fn checked(self, name: &'static str) -> Result<Self, crate::ModelError> {
        if self.value.is_finite() && self.gradient.into_iter().all(f64::is_finite) {
            Ok(self)
        } else {
            Err(crate::ModelError::InvalidPhysicalParameter(name))
        }
    }
}

impl<const N: usize> Add for Differential<N> {
    type Output = Self;
    fn add(self, rhs: Self) -> Self {
        Self {
            value: self.value + rhs.value,
            gradient: std::array::from_fn(|i| self.gradient[i] + rhs.gradient[i]),
        }
    }
}
impl<const N: usize> Sub for Differential<N> {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self {
        self + -rhs
    }
}
impl<const N: usize> Mul for Differential<N> {
    type Output = Self;
    fn mul(self, rhs: Self) -> Self {
        Self {
            value: self.value * rhs.value,
            gradient: std::array::from_fn(|i| {
                self.gradient[i].mul_add(rhs.value, self.value * rhs.gradient[i])
            }),
        }
    }
}
impl<const N: usize> Div for Differential<N> {
    type Output = Self;
    fn div(self, rhs: Self) -> Self {
        let value = self.value / rhs.value;
        Self {
            value,
            gradient: std::array::from_fn(|i| {
                (-value).mul_add(rhs.gradient[i], self.gradient[i]) / rhs.value
            }),
        }
    }
}
impl<const N: usize> Neg for Differential<N> {
    type Output = Self;
    fn neg(self) -> Self {
        self.map(-self.value, -1.)
    }
}

macro_rules! scalar_ops {
    ($trait:ident, $method:ident) => {
        impl<const N: usize> $trait<f64> for Differential<N> {
            type Output = Self;
            fn $method(self, rhs: f64) -> Self {
                self.$method(Self::constant(rhs))
            }
        }
        impl<const N: usize> $trait<Differential<N>> for f64 {
            type Output = Differential<N>;
            fn $method(self, rhs: Differential<N>) -> Differential<N> {
                Differential::constant(self).$method(rhs)
            }
        }
    };
}
scalar_ops!(Add, add);
scalar_ops!(Sub, sub);
scalar_ops!(Mul, mul);
scalar_ops!(Div, div);

impl<const N: usize> Default for Differential<N> {
    fn default() -> Self {
        Self::constant(0.)
    }
}
