//! Shared Berkeley bulk BSIM3 arithmetic.
pub mod charge;
pub mod nqs;
pub mod terminal;

#[derive(Clone, Copy)]
pub struct BinningFactors<S = f64> {
    length: S,
    width: S,
    area: S,
}

impl<S: Scalar> BinningFactors<S> {
    pub fn new(length: S, width: S, bin_unit: i32) -> Self {
        let (scale, area_scale) = if bin_unit == 1 {
            (1e-6, 1e-12)
        } else {
            (1., 1.)
        };
        Self {
            length: S::constant(scale) / length,
            width: S::constant(scale) / width,
            area: S::constant(area_scale) / (length * width),
        }
    }

    // Native BSIM3 binning retains separately rounded products and left-associated sums.
    pub fn apply(self, base: S, length: S, width: S, area: S) -> S {
        base + length * self.length + width * self.width + area * self.area
    }
}

use model_kernel_api::taylor::arithmetic::Scalar;
use std::cmp::Ordering;

/// The smaller root of a*x² - 2*b*x + 2*c = 0, and the discriminant
/// root used by implicit differentiation. Rationalization also handles a=0
/// without division by the vanishing quadratic coefficient when b>0.
pub fn saturation_root<T: Scalar>(a: T, b: T, c: T) -> (T, T) {
    let two = T::constant(2.);
    let discriminant = (two * a).mul_add(-c, b * b).sqrt();
    let root = if b.compare(0.) == Some(Ordering::Greater) {
        two * (c / (b + discriminant))
    } else {
        (b - discriminant) / a
    };
    (root, discriminant)
}
