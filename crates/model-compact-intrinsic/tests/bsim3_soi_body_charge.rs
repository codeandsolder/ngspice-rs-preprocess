//! Native body junction storage and electrothermal Taylor witnesses.
use model_compact_intrinsic::{Bsim3SoiPreparedOccurrence, ModelError, ModelVariant};
use model_kernel_api::taylor::{GuardRecorder, GuardTrace, arithmetic::Series};

mod bsim3_soi_charge_common;
mod bsim3_soi_common;
mod bsim3_soi_law_common;
use bsim3_soi_charge_common::check_chain_rule;
use bsim3_soi_law_common::{close, fixture};
type TestResult = Result<(), Box<dyn std::error::Error>>;

fn check_temperature(
    prepared: &Bsim3SoiPreparedOccurrence,
    voltage: [f64; 2],
    rise: f64,
    expected_slope: [f64; 2],
    charge_scale: [f64; 2],
) -> TestResult {
    let thermal_germ = prepared.evaluate_body_junction_charge(
        [
            Series::from_coefficients([voltage[0], 0.0])?,
            Series::from_coefficients([voltage[1], 0.0])?,
        ],
        Series::from_coefficients([rise, 1.0])?,
        &mut GuardRecorder::disabled(),
    )?;
    for index in 0..2 {
        let actual = thermal_germ[index].charge.coefficient(1);
        let expected = expected_slope[index];
        // The native oracle differentiates Q(T) by fourth-order Richardson.
        // Native Q subtracts nearly equal depletion terms at tiny voltage.
        // Bound its binary64 cancellation by the physical Q scale, not the
        // small residual Q. The finest central difference has h=0.01 K;
        // 32 roundoff units include the source arithmetic and Richardson weights.
        let roundoff = 32.0 * f64::EPSILON * charge_scale[index] / 0.01;
        let scale = expected.abs().max(actual.abs());
        assert!(
            actual.is_finite() && (actual - expected).abs() <= (2e-7_f64).mul_add(scale, roundoff),
            "thermal slope: {actual:.17e} vs {expected:.17e}, bias {}, rise {rise}",
            voltage[index]
        );
    }
    Ok(())
}

fn compare(variant: ModelVariant, text: &str) -> TestResult {
    let (prepared, rise, records) = fixture(variant, text)?;
    assert_eq!(records.lines().count(), 11);
    for line in records.lines() {
        let values: Vec<f64> = line.split('\t').map(str::parse).collect::<Result<_, _>>()?;
        let [
            drain_v,
            source_v,
            drain_q,
            drain_c,
            source_q,
            source_c,
            drain_t,
            source_t,
        ]: [f64; 8] = values.try_into().map_err(|_| "columns")?;
        let voltage = [drain_v, source_v];
        let result = prepared.evaluate_body_junction_charge(
            voltage,
            rise,
            &mut GuardRecorder::disabled(),
        )?;
        let expected = [(drain_q, drain_c), (source_q, source_c)];
        for index in 0..2 {
            let (charge, capacitance) = expected[index];
            close(
                result[index].charge,
                charge,
                capacitance.abs() * voltage[index].abs().max(1.0),
                line,
            );
            close(
                result[index].capacitance,
                capacitance,
                capacitance.abs(),
                line,
            );
        }
        let input = [
            Series::from_coefficients([drain_v, 0.12, 0.01, -0.01, 0., 0., 0.])?,
            Series::from_coefficients([source_v, -0.09, 0.02, 0.01, 0., 0., 0.])?,
        ];
        let mut trace = GuardTrace::default();
        let germ = prepared.evaluate_body_junction_charge(
            input,
            Series::from_coefficients([rise, 0., 0., 0., 0., 0., 0.])?,
            &mut GuardRecorder::new(&mut trace),
        )?;
        let mut sites = std::collections::BTreeSet::new();
        assert!(
            trace
                .records()
                .iter()
                .all(|guard| (6..=16).contains(&guard.site) && sites.insert(guard.site))
        );
        if variant == ModelVariant::Bsim3SoiFd {
            assert!(sites.is_empty());
        }
        for index in 0..2 {
            let scale = expected[index].1.abs();
            close(
                germ[index].charge.coefficient(0),
                result[index].charge,
                scale * voltage[index].abs().max(1.0),
                "Taylor value",
            );
            close(
                germ[index].capacitance.coefficient(0),
                result[index].capacitance,
                scale,
                "Taylor capacitance",
            );
            check_chain_rule(&germ[index], &input[index], scale);
        }
        check_temperature(
            &prepared,
            voltage,
            rise,
            [drain_t, source_t],
            std::array::from_fn(|index| {
                expected[index]
                    .0
                    .abs()
                    .max(expected[index].1.abs() * voltage[index].abs().max(1.0))
            }),
        )?;
    }
    Ok(())
}

macro_rules! compare_families {
    ($($case:literal),+ $(,)?) => {{
        $(
            compare(ModelVariant::Bsim3SoiFd,include_str!(concat!("fixtures/bsim3-soi-body-charge/55-",$case,".txt")))?;
            compare(ModelVariant::Bsim3SoiDd,include_str!(concat!("fixtures/bsim3-soi-body-charge/56-",$case,".txt")))?;
            compare(ModelVariant::Bsim3SoiPd,include_str!(concat!("fixtures/bsim3-soi-body-charge/57-",$case,".txt")))?;
        )+
    }};
}

#[test]
fn native_depletion() -> TestResult {
    compare_families!("half", "hot", "cold-p", "linear", "zero");
    Ok(())
}

#[test]
fn native_diffusion_and_local_temperature() -> TestResult {
    compare_families!(
        "diffusion",
        "diffusion-p",
        "heated",
        "heated-p",
        "heated-zero-rise"
    );
    Ok(())
}

#[test]
fn temperature_is_only_a_coordinate_when_self_heating_is_active() -> TestResult {
    let (ambient, _, _) = fixture(
        ModelVariant::Bsim3SoiPd,
        include_str!("fixtures/bsim3-soi-body-charge/57-diffusion.txt"),
    )?;
    let (heated, _, _) = fixture(
        ModelVariant::Bsim3SoiPd,
        include_str!("fixtures/bsim3-soi-body-charge/57-heated.txt"),
    )?;
    let voltage = [0.1, 0.3];
    assert_eq!(
        ambient.evaluate_body_junction_charge(voltage, 0.0, &mut GuardRecorder::disabled())?,
        ambient.evaluate_body_junction_charge(voltage, f64::NAN, &mut GuardRecorder::disabled())?
    );
    assert_eq!(
        heated.evaluate_body_junction_charge(voltage, -400.0, &mut GuardRecorder::disabled()),
        Err(ModelError::InvalidPhysicalParameter(
            "SOI junction temperature"
        ))
    );
    assert_eq!(
        heated.evaluate_body_junction_charge([0., f64::NAN], 0.0, &mut GuardRecorder::disabled()),
        Err(ModelError::InvalidPhysicalParameter(
            "SOI body junction voltage"
        ))
    );
    Ok(())
}
