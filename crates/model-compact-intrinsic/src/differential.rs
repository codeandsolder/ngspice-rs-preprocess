//! Stack-only forward differentiation of a fixed-coordinate constitutive law.
//!
//! The coefficient type owns time-series arithmetic. Differentiating a law
//! with `Series` values yields the normalized physical Jacobian series, not
//! derivatives of an interpolation or a Newton linearization.

use model_kernel_api::taylor::arithmetic::{DifferentiableScalar, Scalar, Series};
use std::{
    cmp::Ordering,
    ops::{Add, Div, Mul, Neg, Sub},
};

/// First-order coordinate derivatives of a scalar or normalized time germ.
#[must_use = "coordinate arithmetic returns a new differentiated value"]
#[derive(Clone, Copy, Debug)]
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

    /// Seed one independent physical coordinate.
    ///
    /// # Panics
    /// If the coordinate index is outside the fixed gradient width.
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

impl<S: Scalar, const N: usize> Default for Jet<S, N> {
    fn default() -> Self {
        Self::constant(0.)
    }
}

impl<S: DifferentiableScalar, const N: usize> Scalar for Jet<S, N> {
    fn constant(value: f64) -> Self {
        Self::constant(value)
    }

    fn value(self) -> f64 {
        self.value.value()
    }

    fn compare(self, boundary: f64) -> Option<Ordering> {
        // Select the physical branch using the primal right-hand germ, not
        // a coordinate derivative (which is not a time direction).
        self.value.compare(boundary)
    }

    fn compare_to(self, rhs: Self) -> Option<Ordering> {
        self.value.compare_to(rhs.value)
    }

    fn is_zero(self) -> bool {
        self.value.is_zero() && self.gradient.into_iter().all(Scalar::is_zero)
    }

    fn is_finite(self) -> bool {
        self.finite()
    }

    fn exp(self) -> Self {
        self.exp()
    }

    fn exp_m1(self) -> Self {
        self.exp_m1()
    }

    fn ln(self) -> Self {
        self.ln()
    }

    fn ln_1p(self) -> Self {
        self.ln_1p()
    }

    fn sqrt(self) -> Self {
        if self.is_zero() { self } else { self.sqrt() }
    }

    fn powf(self, exponent: f64) -> Self {
        self.powf(exponent)
    }

    fn mul_add(self, multiplier: Self, addend: Self) -> Self {
        self.mul_add(multiplier, addend)
    }

    fn midpoint(self, other: Self) -> Self {
        Self {
            value: self.value.midpoint(other.value),
            gradient: std::array::from_fn(|i| self.gradient[i].midpoint(other.gradient[i])),
        }
    }

    fn abs(self) -> Self {
        if self.value.compare(0.) == Some(Ordering::Less) {
            -self
        } else {
            self
        }
    }

    fn tanh(self) -> Self {
        self.tanh()
    }

    fn atan(self) -> Self {
        let slope = if self.value.value().abs() > 1. {
            let inverse = self.value.recip();
            let square = inverse * inverse;
            square / square.offset(1.)
        } else {
            (self.value * self.value).offset(1.).recip()
        };
        self.unary(self.value.atan(), slope)
    }

    fn exp_with_value(self, value: f64) -> Self {
        let lifted = self.value.exp_with_value(value);
        self.unary(lifted, lifted)
    }

    fn exprel(self) -> Self {
        self.unary(self.value.exprel(), self.value.exprel_slope())
    }

    fn exprel_slope(self) -> Self {
        self.unary(self.value.exprel_slope(), self.value.exprel_curvature())
    }

    fn degree(self) -> usize {
        self.value.degree()
    }

    fn into_series(self) -> Series {
        self.value.into_series()
    }

    fn with_value(mut self, value: f64) -> Self {
        self.value = self.value.with_value(value);
        self
    }

    fn scale(self, factor: f64) -> Self {
        Self {
            value: self.value.scale(factor),
            gradient: self.gradient.map(|d| d.scale(factor)),
        }
    }

    fn offset(mut self, value: f64) -> Self {
        self.value = self.value.offset(value);
        self
    }
}
