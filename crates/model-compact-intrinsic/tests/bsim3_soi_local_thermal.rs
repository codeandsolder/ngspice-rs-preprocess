//! Native local electrothermal values and independently differentiated witnesses.
use model_compact_intrinsic::{Bsim3SoiThermalPoint, ModelError, ModelVariant};
use model_kernel_api::taylor::arithmetic::{Scalar, Series};

mod bsim3_soi_common;
mod bsim3_soi_law_common;
use bsim3_soi_law_common::{close, fixture};
type TestResult = Result<(), Box<dyn std::error::Error>>;

const fn fields<S: Scalar>(point: Bsim3SoiThermalPoint<S>) -> [S; 13] {
    [
        point.temperature_kelvin,
        point.thermal_voltage,
        point.temperature_ratio,
        point.intrinsic_density,
        point.built_in_voltage,
        point.back_flat_band,
        point.depletion_depth,
        point.transport.mobility,
        point.transport.saturation_velocity,
        point.transport.intrinsic_resistance,
        point.transport.mobility_coefficients[0],
        point.transport.mobility_coefficients[1],
        point.transport.mobility_coefficients[2],
    ]
}

fn compare(variant: ModelVariant, text: &str) -> TestResult {
    let (prepared, _, records) = fixture(variant, text)?;
    assert_eq!(records.lines().count(), 18);
    for line in records.lines() {
        let values: Vec<f64> = line.split('\t').map(str::parse).collect::<Result<_, _>>()?;
        let [accepted_rise, trial_rise, native_phi, expected @ ..]: [f64; 29] =
            values.try_into().map_err(|_| "thermal witness columns")?;
        let surface = prepared
            .surface_state_at_temperature(prepared.material.ambient_kelvin + accepted_rise)?;
        close(surface.potential(), native_phi, 1.0, "frozen phi");
        let actual = fields(prepared.evaluate_local_thermal(trial_rise, surface)?);
        let germ = fields(prepared.evaluate_local_thermal(
            Series::from_coefficients([trial_rise, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0])?,
            surface,
        )?);
        for index in 0..13 {
            // Include the neighbouring values in the derivative roundoff scale
            // when a linear transport coefficient crosses zero.
            let value_scale = if index == 5 {
                1.0
            } else {
                expected[index].abs().max(0.01 * expected[13 + index].abs())
            };
            close(actual[index], expected[index], value_scale, line);
            close(
                germ[index].coefficient(0),
                actual[index],
                value_scale,
                "thermal Taylor value",
            );
            let slope = germ[index].coefficient(1);
            let native = expected[13 + index];
            // Independent finite difference of native values at fixed frozen
            // phi. The native FD/DD hand derivative is wrong for nsub<0.
            let roundoff = 64.0 * f64::EPSILON * value_scale / 0.01;
            assert!(
                slope.is_finite()
                    && (slope - native).abs()
                        <= 2e-6_f64.mul_add(slope.abs().max(native.abs()), roundoff),
                "{line}: field {index}, thermal slope {slope:.17e} vs {native:.17e}"
            );
        }
        // Native frozen phi/depletion depth never acquire thermal derivatives.
        assert!((1..=6).all(|degree| germ[6].coefficient(degree) == 0.0));
        for index in [0, 1, 2, 8, 9, 10, 11, 12] {
            assert!((2..=6).all(|degree| germ[index].coefficient(degree) == 0.0));
        }
    }
    Ok(())
}

#[test]
fn native_local_temperature_and_frozen_surface() -> TestResult {
    macro_rules! cases {
        ($($case:literal),+ $(,)?) => {{
            $(
                compare(ModelVariant::Bsim3SoiFd,include_str!(concat!("fixtures/bsim3-soi-local-thermal/55-",$case,".txt")))?;
                compare(ModelVariant::Bsim3SoiDd,include_str!(concat!("fixtures/bsim3-soi-local-thermal/56-",$case,".txt")))?;
                compare(ModelVariant::Bsim3SoiPd,include_str!(concat!("fixtures/bsim3-soi-local-thermal/57-",$case,".txt")))?;
            )+
        }};
    }
    cases!(
        "default",
        "n-positive",
        "n-negative",
        "p-positive",
        "p-negative",
        "transport-binned",
        "transport-clamp",
        "transport-heated-clamp"
    );
    Ok(())
}

#[test]
fn inactive_heat_is_not_a_trial_coordinate() -> TestResult {
    let (inactive, _, _) = fixture(
        ModelVariant::Bsim3SoiPd,
        include_str!("fixtures/bsim3-soi-local-thermal/57-default.txt"),
    )?;
    let (heated, _, _) = fixture(
        ModelVariant::Bsim3SoiPd,
        include_str!("fixtures/bsim3-soi-local-thermal/57-n-positive.txt"),
    )?;
    let surface = inactive.initial_surface_state();
    assert_eq!(
        inactive.evaluate_local_thermal(0.0, surface)?,
        inactive.evaluate_local_thermal(f64::NAN, surface)?
    );
    assert_eq!(
        heated.evaluate_local_thermal(-400.0, heated.initial_surface_state()),
        Err(ModelError::InvalidPhysicalParameter(
            "SOI junction temperature"
        ))
    );
    assert_eq!(
        heated.surface_state_at_temperature(-1.0),
        Err(ModelError::InvalidPhysicalParameter(
            "SOI predictor temperature"
        ))
    );
    Ok(())
}
