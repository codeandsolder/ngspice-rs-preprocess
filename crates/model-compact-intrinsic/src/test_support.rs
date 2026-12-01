//! Independent evaluation helpers shared by compact-model tests.
use model_kernel_api::taylor::arithmetic::Series;

/// Evaluate a Taylor germ by Horner's rule without copying its coefficient storage.
pub fn sample(germ: &Series, time: f64) -> f64 {
    (0..=germ.order())
        .rev()
        .fold(0., |sum: f64, n| sum.mul_add(time, germ.coefficient(n)))
}
