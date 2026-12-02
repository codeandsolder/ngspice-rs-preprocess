//! Native body junction storage and electrothermal Taylor witnesses.
use model_compact_intrinsic::{
    Bsim3SoiPreparedOccurrence, ModelVariant, prepare_bsim3_soi_model, prepare_bsim3_soi_occurrence,
};
use model_kernel_api::taylor::{GuardRecorder, GuardTrace, arithmetic::Series};

mod bsim3_soi_common;
use bsim3_soi_common::from_fixture;
type TestResult = Result<(), Box<dyn std::error::Error>>;

fn fixture(
    variant: ModelVariant,
    text: &str,
) -> Result<(Bsim3SoiPreparedOccurrence, &str), Box<dyn std::error::Error>> {
    let (card, records) = text.split_once("---\n").ok_or("separator")?;
    let (header, card) = card.split_once('\n').ok_or("ambient")?;
    let ambient = header
        .strip_prefix("# ambient Kelvin ")
        .ok_or("ambient")?
        .parse()?;
    let (model, instance) = from_fixture(variant, card)?;
    Ok((
        prepare_bsim3_soi_occurrence(
            &prepare_bsim3_soi_model(&model, 300.15)?,
            &instance,
            ambient,
            4,
        )?,
        records,
    ))
}

fn close(actual: f64, expected: f64, scale: f64, description: &str) {
    assert!(
        actual.is_finite()
            && (actual - expected).abs() <= 3e-13 * scale.max(actual.abs()).max(expected.abs()),
        "{description}: {actual:.17e} vs {expected:.17e}, scale {scale:.17e}"
    );
}

fn compare(variant: ModelVariant, text: &str) -> TestResult {
    let (prepared, records) = fixture(variant, text)?;
    assert_eq!(records.lines().count(), 11);
    for line in records.lines() {
        let values: Vec<f64> = line.split('\t').map(str::parse).collect::<Result<_, _>>()?;
        let [drain_v, source_v, drain_q, drain_c, source_q, source_c]: [f64; 6] =
            values.try_into().map_err(|_| "columns")?;
        let voltage = [drain_v, source_v];
        let result =
            prepared.evaluate_body_junction_charge(voltage, 0.0, &mut GuardRecorder::disabled())?;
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
            Series::from_coefficients([0.0, 0., 0., 0., 0., 0., 0.])?,
            &mut GuardRecorder::new(&mut trace),
        )?;
        let mut sites = std::collections::BTreeSet::new();
        assert!(trace.records().iter().all(|guard| sites.insert(guard.site)));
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
            for degree in 1..=6_u32 {
                let derivative = (1..=degree)
                    .map(|k| {
                        f64::from(k)
                            * input[index].coefficient(k as usize)
                            * germ[index].capacitance.coefficient((degree - k) as usize)
                    })
                    .sum::<f64>();
                close(
                    germ[index].charge.coefficient(degree as usize) * f64::from(degree),
                    derivative,
                    scale,
                    "Taylor chain rule",
                );
            }
        }
    }
    Ok(())
}

#[test]
fn native_depletion() -> TestResult {
    macro_rules! family {
        ($variant:expr,$level:literal) => {
            for text in [
                include_str!(concat!(
                    "fixtures/bsim3-soi-body-charge/",
                    $level,
                    "-half.txt"
                )),
                include_str!(concat!(
                    "fixtures/bsim3-soi-body-charge/",
                    $level,
                    "-hot.txt"
                )),
                include_str!(concat!(
                    "fixtures/bsim3-soi-body-charge/",
                    $level,
                    "-cold-p.txt"
                )),
                include_str!(concat!(
                    "fixtures/bsim3-soi-body-charge/",
                    $level,
                    "-linear.txt"
                )),
                include_str!(concat!(
                    "fixtures/bsim3-soi-body-charge/",
                    $level,
                    "-zero.txt"
                )),
            ] {
                compare($variant, text)?;
            }
        };
    }
    family!(ModelVariant::Bsim3SoiFd, "55");
    family!(ModelVariant::Bsim3SoiDd, "56");
    family!(ModelVariant::Bsim3SoiPd, "57");
    Ok(())
}
