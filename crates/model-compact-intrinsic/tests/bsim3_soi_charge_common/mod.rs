//! Shared SOI charge derivative checks.
use super::bsim3_soi_law_common::close;
use model_compact_intrinsic::Bsim3SoiChargePoint;
use model_kernel_api::taylor::arithmetic::Series;

// dQ/dt = C(V) dV/dt, checked coefficientwise through order six.
pub fn check_chain_rule(point: &Bsim3SoiChargePoint<Series>, voltage: &Series, scale: f64) {
    for degree in 1..=6_u32 {
        let derivative = (1..=degree)
            .map(|k| {
                f64::from(k)
                    * voltage.coefficient(k as usize)
                    * point.capacitance.coefficient((degree - k) as usize)
            })
            .sum::<f64>();
        close(
            point.charge.coefficient(degree as usize) * f64::from(degree),
            derivative,
            scale,
            "Taylor chain rule",
        );
    }
}
