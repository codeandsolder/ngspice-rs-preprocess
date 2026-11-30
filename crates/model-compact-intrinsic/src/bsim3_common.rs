//! Shared Berkeley bulk BSIM3 size-binning arithmetic.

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
