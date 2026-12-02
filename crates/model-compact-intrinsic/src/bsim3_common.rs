//! Shared Berkeley bulk BSIM3 arithmetic.
pub mod charge;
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
