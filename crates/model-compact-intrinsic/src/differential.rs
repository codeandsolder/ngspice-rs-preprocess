//! Stack-only forward differentiation of a three-coordinate constitutive law.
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
pub struct Jet<S = f64> {
    pub value: S,
    pub gradient: [S; 3],
}

impl<S: Scalar> Jet<S> {
    pub fn constant(value: f64) -> Self {
        Self::constant_value(S::constant(value))
    }

    pub fn constant_value(value: S) -> Self {
        Self {
            value,
            gradient: [S::constant(0.); 3],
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

impl<S: Scalar> From<f64> for Jet<S> {
    fn from(value: f64) -> Self {
        Self::constant(value)
    }
}

impl<S: Scalar, T: Into<Self>> Add<T> for Jet<S> {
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

impl<S: Scalar, T: Into<Self>> Sub<T> for Jet<S> {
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

impl<S: Scalar, T: Into<Self>> Mul<T> for Jet<S> {
    type Output = Self;
    fn mul(self, rhs: T) -> Self {
        let rhs = rhs.into();
        self.binary(rhs, self.value * rhs.value, rhs.value, self.value)
    }
}

impl<S: Scalar, T: Into<Self>> Div<T> for Jet<S> {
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

impl<S: Scalar> Neg for Jet<S> {
    type Output = Self;
    fn neg(self) -> Self {
        self.unary(-self.value, S::constant(-1.))
    }
}
