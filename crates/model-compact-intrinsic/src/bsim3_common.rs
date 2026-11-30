//! Shared Berkeley bulk BSIM3 arithmetic.
pub mod charge;
pub mod noise;
pub mod nqs;
pub mod terminal;

#[derive(Clone, Copy)]
pub struct BinningFactors {
    length: f64,
    width: f64,
    area: f64,
}

impl BinningFactors {
    pub const fn new(length: f64, width: f64, bin_unit: i32) -> Self {
        let (scale, area_scale) = if bin_unit == 1 {
            (1e-6, 1e-12)
        } else {
            (1., 1.)
        };
        Self {
            length: scale / length,
            width: scale / width,
            area: area_scale / (length * width),
        }
    }

    #[expect(
        clippy::suboptimal_flops,
        reason = "Native BSIM3 binning uses separately rounded products and left-associated sums"
    )]
    pub const fn apply(self, base: f64, length: f64, width: f64, area: f64) -> f64 {
        base + length * self.length + width * self.width + area * self.area
    }
}

use crate::differential::Jet;
use model_kernel_api::taylor::arithmetic::Scalar;
use std::{
    cmp::Ordering,
    ops::{Add, Div, Mul, Neg, Sub},
};

/// Arithmetic required by the common saturation root. Both the explicit
/// derivative evaluator and the forward differentiated evaluator use this law.
pub trait RootArithmetic:
    Copy
    + Add<Output = Self>
    + Sub<Output = Self>
    + Mul<Output = Self>
    + Div<Output = Self>
    + Neg<Output = Self>
{
    fn constant(value: f64) -> Self;
    fn sqrt(self) -> Self;
    fn mul_add(self, multiplier: Self, addend: Self) -> Self;
    fn positive(self) -> bool;
}

impl<S: Scalar> RootArithmetic for S {
    fn constant(value: f64) -> Self {
        S::constant(value)
    }
    fn sqrt(self) -> Self {
        Scalar::sqrt(self)
    }
    fn mul_add(self, multiplier: Self, addend: Self) -> Self {
        Scalar::mul_add(self, multiplier, addend)
    }
    fn positive(self) -> bool {
        self.compare(0.) == Some(Ordering::Greater)
    }
}

impl<S: Scalar> RootArithmetic for Jet<S> {
    fn constant(value: f64) -> Self {
        Self::constant(value)
    }
    fn sqrt(self) -> Self {
        self.sqrt()
    }
    fn mul_add(self, multiplier: Self, addend: Self) -> Self {
        self.mul_add(multiplier, addend)
    }
    fn positive(self) -> bool {
        self.value.compare(0.) == Some(Ordering::Greater)
    }
}

/// The smaller root of a*x² - 2*b*x + 2*c = 0, and the discriminant
/// root used by implicit differentiation. Rationalization also handles a=0
/// without division by the vanishing quadratic coefficient when b>0.
pub fn saturation_root<T: RootArithmetic>(a: T, b: T, c: T) -> (T, T) {
    let two = T::constant(2.);
    let discriminant = (two * a).mul_add(-c, b * b).sqrt();
    let root = if b.positive() {
        two * (c / (b + discriminant))
    } else {
        (b - discriminant) / a
    };
    (root, discriminant)
}
