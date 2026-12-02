//! Shared SOI charge-fixture preparation and Taylor chain-rule comparisons.
use super::bsim3_soi_common::from_fixture;
use model_compact_intrinsic::{
    Bsim3SoiChargePoint, Bsim3SoiPreparedOccurrence, ModelVariant, prepare_bsim3_soi_model,
    prepare_bsim3_soi_occurrence,
};
use model_kernel_api::taylor::arithmetic::Series;

pub fn fixture(
    variant: ModelVariant,
    text: &str,
) -> Result<(Bsim3SoiPreparedOccurrence, f64, &str), Box<dyn std::error::Error>> {
    let (card, records) = text.split_once("---\n").ok_or("separator")?;
    let (header, card) = card.split_once('\n').ok_or("ambient header")?;
    let ambient = header
        .strip_prefix("# ambient Kelvin ")
        .ok_or("ambient")?
        .parse()?;
    let (temperature_rise, card) =
        if let Some(header) = card.strip_prefix("# temperature rise Kelvin ") {
            let (rise, rest) = header.split_once('\n').ok_or("temperature rise")?;
            (rise.parse()?, rest)
        } else {
            (0.0, card)
        };
    let (model, instance) = from_fixture(variant, card)?;
    let source = prepare_bsim3_soi_model(&model, 300.15)?;
    Ok((
        prepare_bsim3_soi_occurrence(&source, &instance, ambient, 4)?,
        temperature_rise,
        records,
    ))
}

pub fn close(actual: f64, expected: f64, scale: f64, label: &str) {
    assert!(
        actual.is_finite()
            && (actual - expected).abs() <= 2e-13 * scale.max(actual.abs()).max(expected.abs()),
        "{label}: {actual:.17e} vs {expected:.17e} (scale {scale:.17e})"
    );
}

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
