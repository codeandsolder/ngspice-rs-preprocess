//! Fixed-capacity normalized Taylor arithmetic and the scalar constitutive
//! abstraction.
//!
//! Constant operands broadcast without allocating or carrying
//! a separate order context. Nonregular operations propagate nonfinite values
//! that the physical output contract rejects.
use super::{MAX_ORDER, coefficients};
use crate::{Error, Result};
use std::{
    cmp::Ordering,
    fmt::Debug,
    ops::{Add, Div, Mul, Neg, Sub},
};

/// Scalar elementary operations shared by point and Taylor constitutive laws.
pub trait Scalar:
    Copy
    + Debug
    + Default
    + Add<Output = Self>
    + Sub<Output = Self>
    + Mul<Output = Self>
    + Div<Output = Self>
    + Neg<Output = Self>
{
    fn constant(value: f64) -> Self;
    fn value(self) -> f64;
    fn compare(self, boundary: f64) -> Option<Ordering>;
    fn is_zero(self) -> bool;
    fn is_finite(self) -> bool;
    #[must_use = "scalar operations return a new value"]
    fn exp(self) -> Self;
    #[must_use = "scalar operations return a new value"]
    fn exp_m1(self) -> Self;
    #[must_use = "scalar operations return a new value"]
    fn ln(self) -> Self;
    #[must_use = "scalar operations return a new value"]
    fn ln_1p(self) -> Self;
    #[must_use = "scalar operations return a new value"]
    fn sqrt(self) -> Self;
    #[must_use = "scalar operations return a new value"]
    fn powf(self, exponent: f64) -> Self;
    /// Raise a scalar to an independently varying exponent. Constant
    /// exponents retain the existing integer-power behavior at zero and
    /// negative bases; varying exponents require a positive base.
    #[must_use = "scalar operations return a new value"]
    fn pow(self, exponent: Self) -> Self {
        let variation = exponent.with_value(0.);
        if variation.is_zero() {
            self.powf(exponent.value())
        } else {
            self.powf(exponent.value()) * (variation * self.ln()).exp()
        }
    }
    #[must_use = "scalar operations return a new value"]
    fn mul_add(self, multiplier: Self, addend: Self) -> Self;
    /// Coefficientwise midpoint, without overflowing or prematurely underflowing.
    #[must_use = "scalar operations return a new value"]
    fn midpoint(self, other: Self) -> Self;
    #[must_use = "scalar operations return a new value"]
    fn abs(self) -> Self;
    #[must_use = "scalar operations return a new value"]
    fn tanh(self) -> Self;
    #[must_use = "scalar operations return a new value"]
    fn atan(self) -> Self;
    /// Lift an exponential whose scaled constant term is already evaluated.
    /// Useful when the unscaled exp(x) would overflow in higher coefficients.
    #[must_use = "scalar operations return a new value"]
    fn exp_with_value(self, value: f64) -> Self;
    /// Regular continuation of expm1(x)/x through zero.
    #[must_use = "scalar operations return a new value"]
    fn exprel(self) -> Self;
    /// Derivative of the same regular exponential quotient.
    #[must_use = "scalar operations return a new value"]
    fn exprel_slope(self) -> Self;
    fn degree(self) -> usize;
    /// Capture the exact normalized germ without re-evaluating the law.
    fn into_series(self) -> Series;
    #[must_use = "scalar operations return a new value"]
    fn with_value(self, value: f64) -> Self;

    fn compare_to(self, rhs: Self) -> Option<Ordering> {
        let ordering = self.value().partial_cmp(&rhs.value())?;
        if ordering == Ordering::Equal {
            (self - rhs).compare(0.)
        } else {
            Some(ordering)
        }
    }

    #[must_use = "scalar operations return a new value"]
    fn scale(self, factor: f64) -> Self {
        self * Self::constant(factor)
    }
    #[must_use = "scalar operations return a new value"]
    fn offset(self, value: f64) -> Self {
        self + Self::constant(value)
    }
    #[must_use = "scalar operations return a new value"]
    fn recip(self) -> Self {
        Self::constant(1.) / self
    }
}

/// A scalar that supports forward differentiation of every elementary law.
///
/// Coordinate derivatives have the same coefficient type as the value, so
/// this also supports derivatives along a normalized time series. The
/// curvature of the regular exponential quotient is needed when
/// differentiating its slope.
pub trait DifferentiableScalar: Scalar {
    #[must_use = "scalar operations return a new value"]
    fn exprel_curvature(self) -> Self;
}

/// Lift immutable prepared coefficients into the evaluation scalar.
///
/// Ordinary time germs use constant f64 coefficients; parameter germs carry their
/// seeded coefficients without constructing a second constitutive law.
pub trait Lift<P: Scalar>: Scalar {
    fn lift(value: P) -> Self;

    #[must_use = "scalar operations return a new value"]
    fn scale_by(self, factor: P) -> Self {
        self * Self::lift(factor)
    }

    #[must_use = "scalar operations return a new value"]
    fn offset_by(self, value: P) -> Self {
        self + Self::lift(value)
    }
}

impl<S: Scalar> Lift<f64> for S {
    fn lift(value: f64) -> Self {
        Self::constant(value)
    }

    fn scale_by(self, factor: f64) -> Self {
        self.scale(factor)
    }

    fn offset_by(self, value: f64) -> Self {
        self.offset(value)
    }
}

impl<const CAPACITY: usize> Lift<Self> for Polynomial<CAPACITY> {
    fn lift(value: Self) -> Self {
        value
    }
}

// Integral of exp(value*t)*t^(moment-1) on [0,1] near zero.
// |value| <= 1: 24 terms bound the omitted tail below binary64 rounding
// even at the largest requested moment. No subtraction of nearly equal
// exponentials and no division by a vanishing germ are needed.
const MOMENT_LIMIT: f64 = 0.125;
fn small_exp_moment(value: f64, moment: u32) -> f64 {
    let mut term = 1.;
    let mut sum = f64::from(moment).recip();
    for n in 1..=24_u32 {
        term *= value / f64::from(n);
        let addition = term / f64::from(n + moment);
        sum += addition;
        if addition.abs() <= f64::EPSILON * sum.abs() {
            break;
        }
    }
    sum
}

impl Scalar for f64 {
    fn constant(value: f64) -> Self {
        value
    }
    fn value(self) -> f64 {
        self
    }
    fn compare(self, boundary: f64) -> Option<Ordering> {
        self.partial_cmp(&boundary)
    }
    fn compare_to(self, rhs: Self) -> Option<Ordering> {
        // A scalar has no higher coefficients to inspect at equality.
        self.partial_cmp(&rhs)
    }
    fn is_zero(self) -> bool {
        self == 0.
    }
    fn is_finite(self) -> bool {
        self.is_finite()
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
        self.sqrt()
    }
    fn powf(self, exponent: f64) -> Self {
        self.powf(exponent)
    }
    fn mul_add(self, multiplier: Self, addend: Self) -> Self {
        self.mul_add(multiplier, addend)
    }
    fn midpoint(self, other: Self) -> Self {
        Self::midpoint(self, other)
    }
    fn abs(self) -> Self {
        self.abs()
    }
    fn tanh(self) -> Self {
        self.tanh()
    }
    fn atan(self) -> Self {
        self.atan()
    }
    fn exp_with_value(self, value: f64) -> Self {
        value
    }
    fn exprel(self) -> Self {
        if self == 0. { 1. } else { self.exp_m1() / self }
    }
    fn exprel_slope(self) -> Self {
        if self.abs() <= MOMENT_LIMIT {
            small_exp_moment(self, 2)
        } else {
            (self.exp() - self.exprel()) / self
        }
    }
    fn degree(self) -> usize {
        0
    }
    fn into_series(self) -> Series {
        Series::constant_value(self)
    }
    fn with_value(self, value: f64) -> Self {
        value
    }
}

impl DifferentiableScalar for f64 {
    fn exprel_curvature(self) -> Self {
        if self.abs() <= 1. {
            small_exp_moment(self, 3)
        } else {
            (-2.0_f64).mul_add(self.exprel_slope(), self.exp()) / self
        }
    }
}

/// Bounded, allocation-free local series. The inactive suffix is always zero.
///
/// The capacity is a compile-time coefficient count in `1..=MAX_ORDER+1`,
/// allowing low-order derivative kernels to avoid maximum-order temporaries.
#[derive(Clone, Copy, Debug)]
pub struct Polynomial<const CAPACITY: usize> {
    coefficients: [f64; CAPACITY],
    order: usize,
}

/// Full-order local time series used by the physical Taylor ABI.
pub type Series = Polynomial<{ MAX_ORDER + 1 }>;

/// First-order parameter germ; identical arithmetic with compact storage.
pub type Tangent = Polynomial<2>;

impl<const CAPACITY: usize> Default for Polynomial<CAPACITY> {
    fn default() -> Self {
        Self::constant_value(0.)
    }
}

impl<const CAPACITY: usize> Polynomial<CAPACITY> {
    const fn zero(order: usize) -> Self {
        const { assert!(CAPACITY > 0 && CAPACITY <= MAX_ORDER + 1) };
        Self {
            coefficients: [0.; CAPACITY],
            order,
        }
    }

    /// # Errors
    /// Empty, excessive or nonfinite coefficient sequence.
    pub fn from_coefficients(coefficients: impl IntoIterator<Item = f64>) -> Result<Self> {
        let mut result = Self::zero(0);
        let mut count = 0;
        for coefficient in coefficients {
            if count >= CAPACITY {
                return Err(Error::Shape("Taylor coefficient order"));
            }
            if !coefficient.is_finite() {
                return Err(Error::Domain("nonfinite Taylor coefficient".into()));
            }
            result.coefficients[count] = coefficient;
            count += 1;
        }
        if count == 0 {
            return Err(Error::Shape("empty Taylor germ"));
        }
        result.order = count - 1;
        Ok(result)
    }

    /// Access a coefficient; constants and lower-degree operands broadcast zero.
    #[must_use = "the coefficient contributes to physical Taylor assembly"]
    pub fn coefficient(&self, degree: usize) -> f64 {
        self.coefficients.get(degree).copied().unwrap_or(0.)
    }

    #[must_use = "the active order bounds coefficient operations"]
    pub const fn order(&self) -> usize {
        self.order
    }

    fn active(&self) -> &[f64] {
        &self.coefficients[..=self.order]
    }

    const fn constant_value(value: f64) -> Self {
        let mut series = Self::zero(0);
        series.coefficients[0] = value;
        series
    }

    const fn invalid(order: usize) -> Self {
        let mut result = Self::zero(order);
        result.coefficients[0] = f64::NAN;
        result
    }

    fn is_constant(&self) -> bool {
        self.active()[1..].iter().all(|v| *v == 0.)
    }

    // Series constructors establish the coefficient shape once. Internal
    // calls bypass only the external slice-length check, never the numerical
    // domain checks. Every recurrence still has one implementation.
    #[inline]
    fn computed(order: usize, evaluate: impl FnOnce(&mut [f64])) -> Self {
        let mut result = Self::zero(order);
        evaluate(&mut result.coefficients[..=order]);
        result
    }

    #[inline]
    fn computed_checked(order: usize, evaluate: impl FnOnce(&mut [f64]) -> Result<()>) -> Self {
        let mut result = Self::zero(order);
        if evaluate(&mut result.coefficients[..=order]).is_err() {
            return Self::invalid(order);
        }
        result
    }

    fn exponential(self, value: f64) -> Self {
        Self::computed(self.order, |output| {
            coefficients::exp_with_value_valid(self.active(), value, output);
        })
    }

    fn compose_derivative(self, value: f64, slope: Self) -> Self {
        Self::computed(self.order, |output| {
            coefficients::compose_derivative_valid(self.active(), value, slope.active(), output);
        })
    }

    fn small_exp_moment(self, moment: u32) -> Self {
        // Coefficient k of the shifted entire function equals the integral
        // of exp(x0*t)*t^(k+moment-1) / k!. Compose with a zero-constant
        // germ; retaining exactly the requested polynomial order is enough.
        let mut coefficients = [0.; CAPACITY];
        let mut reciprocal_factorial = 1.;
        for (k, coefficient) in (0_u32..).zip(&mut coefficients[..=self.order]) {
            if k != 0 {
                reciprocal_factorial /= f64::from(k);
            }
            *coefficient = small_exp_moment(self.value(), moment + k) * reciprocal_factorial;
        }
        let delta = self.with_value(0.);
        coefficients[..=self.order]
            .iter()
            .rev()
            .fold(Self::constant(0.), |sum, &coefficient| {
                sum * delta + Self::constant(coefficient)
            })
    }
}

impl<const CAPACITY: usize> Add for Polynomial<CAPACITY> {
    type Output = Self;
    fn add(mut self, rhs: Self) -> Self {
        self.order = self.order.max(rhs.order);
        for (a, b) in self.coefficients[..=self.order]
            .iter_mut()
            .zip(rhs.coefficients)
        {
            *a += b;
        }
        self
    }
}
impl<const CAPACITY: usize> Neg for Polynomial<CAPACITY> {
    type Output = Self;
    fn neg(mut self) -> Self {
        for a in &mut self.coefficients[..=self.order] {
            *a = -*a;
        }
        self
    }
}
impl<const CAPACITY: usize> Sub for Polynomial<CAPACITY> {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self {
        self + (-rhs)
    }
}
impl<const CAPACITY: usize> Mul for Polynomial<CAPACITY> {
    type Output = Self;
    fn mul(self, rhs: Self) -> Self {
        // Reuse the owned fixed-capacity operand for scalar scaling.
        if self.order == 0 {
            return rhs.scale(self.value());
        }
        if rhs.order == 0 {
            return self.scale(rhs.value());
        }
        Self::computed(self.order.max(rhs.order), |output| {
            coefficients::multiply_valid(self.active(), rhs.active(), output);
        })
    }
}
impl<const CAPACITY: usize> Div for Polynomial<CAPACITY> {
    type Output = Self;
    fn div(mut self, rhs: Self) -> Self {
        if rhs.order == 0 {
            if coefficients::divide_scalar_in_place(
                &mut self.coefficients[..=self.order],
                rhs.value(),
            )
            .is_err()
            {
                return Self::invalid(self.order);
            }
            return self;
        }
        Self::computed_checked(self.order.max(rhs.order), |output| {
            coefficients::divide_valid(self.active(), rhs.active(), output)
        })
    }
}

impl<const CAPACITY: usize> Scalar for Polynomial<CAPACITY> {
    fn constant(value: f64) -> Self {
        Self::constant_value(value)
    }
    fn value(self) -> f64 {
        self.coefficients[0]
    }
    fn compare(self, boundary: f64) -> Option<Ordering> {
        coefficients::compare(self.active(), boundary)
    }
    fn is_zero(self) -> bool {
        self.active().iter().all(|v| *v == 0.)
    }
    fn is_finite(self) -> bool {
        self.active().iter().all(|v| v.is_finite())
    }
    fn exp(self) -> Self {
        self.exponential(self.value().exp())
    }
    fn exp_m1(self) -> Self {
        let mut result = self.exp();
        result.coefficients[0] = self.value().exp_m1();
        result
    }
    fn ln(self) -> Self {
        if self.value() <= 0. {
            return Self::invalid(self.order);
        }
        self.compose_derivative(self.value().ln(), self.recip())
    }
    fn ln_1p(self) -> Self {
        if self.value() <= -1. {
            return Self::invalid(self.order);
        }
        self.compose_derivative(self.value().ln_1p(), self.offset(1.).recip())
    }
    fn sqrt(self) -> Self {
        Self::computed_checked(self.order, |output| {
            coefficients::sqrt_valid(self.active(), output)
        })
    }
    fn powf(self, exponent: f64) -> Self {
        // Integer powers at zero are regular. Other nonpositive-base germs
        // are not generically analytic; reject rather than invent a series.
        if exponent == 0. {
            return Self::constant(1.);
        }
        if self.is_constant() {
            return Self::constant(self.value().powf(exponent));
        }
        if self.value() > 0. {
            let mut exponent_log = self.ln().scale(exponent);
            let value = self.value().powf(exponent);
            exponent_log.coefficients[0] = 0.;
            return exponent_log.exponential(value);
        }
        if exponent.fract() != 0. || !exponent.is_finite() {
            return Self::invalid(self.order);
        }
        if self.value() < 0. {
            let magnitude = (-self).powf(exponent);
            return if exponent.rem_euclid(2.) == 0. {
                magnitude
            } else {
                -magnitude
            };
        }
        // A nonconstant germ at zero has valuation at least one. Integer
        // powers above the retained order vanish; negative powers are poles.
        if exponent < 0. {
            return Self::invalid(self.order);
        }
        let Some(mut remaining) = (1_u32..)
            .take(self.order)
            .find(|&n| f64::from(n).to_bits() == exponent.to_bits())
        else {
            return Self::zero(self.order);
        };
        let mut base = self;
        let mut result = Self::constant(1.);
        while remaining != 0 {
            if remaining & 1 != 0 {
                result = result * base;
            }
            remaining >>= 1;
            if remaining != 0 {
                base = base * base;
            }
        }
        result
    }
    fn mul_add(self, multiplier: Self, addend: Self) -> Self {
        Self::computed(
            self.order.max(multiplier.order).max(addend.order),
            |output| {
                coefficients::mul_add_valid(
                    self.active(),
                    multiplier.active(),
                    addend.active(),
                    output,
                );
            },
        )
    }
    fn abs(self) -> Self {
        if self.compare(0.) == Some(Ordering::Less) {
            -self
        } else {
            self
        }
    }
    fn scale(mut self, factor: f64) -> Self {
        for coefficient in &mut self.coefficients[..=self.order] {
            *coefficient *= factor;
        }
        self
    }
    fn tanh(self) -> Self {
        let mut slope = [0.; MAX_ORDER];
        Self::computed_checked(self.order, |output| {
            coefficients::tanh_valid(self.active(), output, &mut slope[..self.order])
        })
    }
    fn atan(self) -> Self {
        let slope = if self.value().abs() > 1. {
            let inv = self.recip();
            let square = inv * inv;
            square / square.offset(1.)
        } else {
            (self * self).offset(1.).recip()
        };
        self.compose_derivative(self.value().atan(), slope)
    }
    fn exp_with_value(self, value: f64) -> Self {
        self.exponential(value)
    }
    fn exprel(self) -> Self {
        if self.is_constant() {
            return Self::constant(self.value().exprel());
        }
        if self.value().abs() <= MOMENT_LIMIT {
            self.small_exp_moment(1).with_value(self.value().exprel())
        } else {
            self.exp_m1() / self
        }
    }
    fn exprel_slope(self) -> Self {
        if self.is_constant() {
            return Self::constant(self.value().exprel_slope());
        }
        if self.value().abs() <= MOMENT_LIMIT {
            self.small_exp_moment(2)
        } else {
            (self.exp() - self.exprel()) / self
        }
    }
    fn midpoint(mut self, other: Self) -> Self {
        self.order = self.order.max(other.order);
        for (lhs, rhs) in self.coefficients[..=self.order]
            .iter_mut()
            .zip(other.coefficients)
        {
            *lhs = f64::midpoint(*lhs, rhs);
        }
        self
    }
    fn into_series(self) -> Series {
        let mut result = Series::zero(self.order);
        result.coefficients[..=self.order].copy_from_slice(self.active());
        result
    }
    fn degree(self) -> usize {
        self.order
    }
    fn with_value(mut self, value: f64) -> Self {
        self.coefficients[0] = value;
        self
    }
}

impl<const CAP: usize> DifferentiableScalar for Polynomial<CAP> {
    fn exprel_curvature(self) -> Self {
        if self.is_constant() {
            return Self::constant(self.value().exprel_curvature());
        }
        if self.value().abs() <= 1. {
            self.small_exp_moment(3)
        } else {
            (self.exp() - self.exprel_slope().scale(2.)) / self
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bounded_capacity_preserves_the_full_arithmetic_and_guard_germ() -> Result<()> {
        type Short = Polynomial<4>;
        let coefficients = [0.2, -0.3, 0.1, 0.05];
        let short = Short::from_coefficients(coefficients)?;
        let full = Series::from_coefficients(coefficients)?;
        let law = |x: Short| x.exp().mul_add(x.atan(), x.exprel_curvature()) / x.offset(2.);
        let baseline = full.exp().mul_add(full.atan(), full.exprel_curvature()) / full.offset(2.);
        let actual = law(short).into_series();
        assert_eq!(actual.order(), 3);
        for degree in 0..=3 {
            assert_eq!(
                actual.coefficient(degree).to_bits(),
                baseline.coefficient(degree).to_bits()
            );
        }
        assert!(Short::from_coefficients([0.; 5]).is_err());
        Ok(())
    }

    #[test]
    fn regular_exponential_curvature_has_exact_analytic_coefficients() -> Result<()> {
        const SUBDIVISIONS: u32 = 16_384;
        let series = Series::from_coefficients(
            [0., 1.]
                .into_iter()
                .chain(std::iter::repeat_n(0., MAX_ORDER - 1)),
        )?;
        let curvature = series.exprel_curvature();
        let mut reciprocal_factorial = 1.;
        for (index, degree) in (0..=MAX_ORDER).zip(0_u32..) {
            if degree != 0 {
                reciprocal_factorial /= f64::from(degree);
            }
            let expected = reciprocal_factorial / f64::from(degree + 3);
            let actual = curvature.coefficient(index);
            assert!((actual - expected).abs() <= 4. * f64::EPSILON * expected);
        }
        // Independent composite Simpson integral of t² exp(x*t).
        for center in [-100., -2., -1., -0.5, 0., 0.5, 1., 2., 100.] {
            let integrate = |index: u32| {
                let t = f64::from(index) / f64::from(SUBDIVISIONS);
                let weight = if index == 0 || index == SUBDIVISIONS {
                    1.
                } else if index % 2 == 0 {
                    2.
                } else {
                    4.
                };
                weight * t * t * (center * t).exp()
            };
            let expected =
                (0..=SUBDIVISIONS).map(integrate).sum::<f64>() / (3. * f64::from(SUBDIVISIONS));
            let actual = center.exprel_curvature();
            assert!(
                (actual - expected).abs() <= 2e-9 * expected,
                "{center}: {actual} vs {expected}"
            );
        }
        Ok(())
    }

    #[test]
    fn midpoint_preserves_extreme_coefficients_and_broadcast_order() -> Result<()> {
        let tiny = f64::from_bits(1);
        let a = Series::from_coefficients([f64::MAX, tiny, -tiny])?;
        let b = Series::from_coefficients([f64::MAX, tiny, -tiny, f64::MAX])?;
        let midpoint = a.midpoint(b);
        assert_eq!(midpoint.order(), 3);
        for (index, expected) in [f64::MAX, tiny, -tiny, f64::MAX.midpoint(0.)]
            .into_iter()
            .enumerate()
        {
            assert_eq!(midpoint.coefficient(index).to_bits(), expected.to_bits());
        }
        Ok(())
    }

    #[test]
    fn full_order_exp_and_geometric_series() -> Result<()> {
        let x = Series::from_coefficients(
            [0., 1.]
                .into_iter()
                .chain(std::iter::repeat_n(0., MAX_ORDER - 1)),
        )?;
        let e = x.exp();
        let geometric = (Series::constant(1.) - x).recip();
        let mut expected = 1.;
        let mut degree = 0.;
        for k in 0..=MAX_ORDER {
            if k != 0 {
                degree += 1.;
                expected /= degree;
            }
            assert!((e.coefficient(k) / expected - 1.).abs() < 3e-14);
            assert_eq!(geometric.coefficient(k).to_bits(), 1_f64.to_bits());
        }
        Ok(())
    }

    #[test]
    fn regular_exponential_quotient_retains_all_orders() -> Result<()> {
        let x = Series::from_coefficients(
            [0., 1.]
                .into_iter()
                .chain(std::iter::repeat_n(0., MAX_ORDER - 1)),
        )?;
        let y = x.exprel();
        let slope = x.exprel_slope();
        let mut reciprocal_factorial = 1.;
        for (k, degree) in (0..=MAX_ORDER).zip(0_u32..) {
            if degree != 0 {
                reciprocal_factorial /= f64::from(degree);
            }
            let expected = reciprocal_factorial / f64::from(degree + 1);
            let expected_slope = reciprocal_factorial / f64::from(degree + 2);
            assert!((y.coefficient(k) / expected - 1.).abs() < 3e-14);
            assert!((slope.coefficient(k) / expected_slope - 1.).abs() < 3e-14);
        }
        Ok(())
    }

    #[test]
    fn right_germ_and_regular_zero_integer_power() -> Result<()> {
        let x = Series::from_coefficients([0., 0., -2., 1., 0.])?;
        assert_eq!(x.compare(0.), Some(Ordering::Less));
        assert_eq!(x.abs().coefficient(2).to_bits(), 2_f64.to_bits());
        assert_eq!(x.powf(2.).coefficient(4).to_bits(), 4_f64.to_bits());
        assert!(!x.powf(0.5).is_finite());
        assert!(!x.recip().is_finite());
        Ok(())
    }
}

#[cfg(test)]
mod parameter_tests {
    use super::*;

    #[test]
    fn varying_exponent_uses_the_same_scalar_law() -> Result<()> {
        let x = 2.3_f64;
        let base = Tangent::from_coefficients([x, 0.3])?;
        let exponent = Tangent::from_coefficients([1.7, -0.4])?;
        let result = base.pow(exponent);
        let expected = x.powf(1.7);
        let derivative = expected * (1.7_f64.mul_add(0.3 / x, -0.4 * x.ln()));
        assert_eq!(result.value().to_bits(), expected.to_bits());
        assert!((result.coefficient(1) - derivative).abs() < 1e-14);
        assert!(std::mem::size_of::<Tangent>() < std::mem::size_of::<Series>());
        let full = base.into_series().pow(exponent.into_series());
        for n in 0..=1 {
            assert_eq!(
                result.coefficient(n).to_bits(),
                full.coefficient(n).to_bits()
            );
        }
        Ok(())
    }
}
