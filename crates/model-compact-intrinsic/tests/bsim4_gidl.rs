use model_compact_intrinsic::{
    Bsim4Bias, Bsim4GidlPoint, Bsim4InstanceDefaults, Bsim4ModelDefaults, Bsim4Revision,
    ParameterValue, PreparedBsim4Gidl,
};
use model_kernel_api::taylor::{
    GuardRecorder, GuardTrace,
    arithmetic::{Scalar, Series},
};

mod bsim4_fixture;
use bsim4_fixture::TestResult;

fn bias<S>([gate, drain, bulk]: [S; 3]) -> Bsim4Bias<S> {
    Bsim4Bias { gate, drain, bulk }
}

const fn fields<S: Scalar>(p: Bsim4GidlPoint<S>) -> [(&'static str, S); 2] {
    [("gidl", p.drain_to_bulk_a), ("gisl", p.source_to_bulk_a)]
}

fn compare(
    evaluator: &PreparedBsim4Gidl,
    rows: &[(&str, f64); 11],
    label: &str,
    failures: &mut Vec<String>,
) -> TestResult<usize> {
    let [("vgs", g), ("vds", d), ("vbs", b), expected @ ..] = rows else {
        return Err("invalid C GIDL witness".into());
    };
    let voltages = [*g, *d, *b];
    let actual = evaluator.evaluate(bias(voltages), &mut GuardRecorder::disabled())?;
    for ((name, value), (reference, expected)) in fields(actual).into_iter().zip(expected) {
        assert_eq!(name, *reference);
        let tolerance = 2e-10 * expected.abs().max(1e-300);
        if (value - expected).abs() > tolerance {
            failures.push(format!("{label}/{name}: {value:.17e} != {expected:.17e}"));
        }
    }
    for axis in 0..3 {
        let [gate, drain, bulk] = voltages;
        let germ = [
            Series::from_coefficients([gate, f64::from(u8::from(axis == 0))])?,
            Series::from_coefficients([drain, f64::from(u8::from(axis == 1))])?,
            Series::from_coefficients([bulk, f64::from(u8::from(axis == 2))])?,
        ];
        let mut trace = GuardTrace::default();
        let point = evaluator.evaluate(bias(germ), &mut GuardRecorder::new(&mut trace))?;
        for (index, ((name, jet), (_, scalar))) in
            fields(point).into_iter().zip(fields(actual)).enumerate()
        {
            let coefficient = jet.coefficient(0);
            let tolerance = 2e-10 * scalar.abs().max(1e-300);
            if (coefficient - scalar).abs() > tolerance {
                failures.push(format!(
                    "{label}/{name}/germ center: {coefficient:.17e} != {scalar:.17e}"
                ));
            }
            // Native analytical partials for the original edges, corrected
            // to source-referenced coordinates (4.7 exponential field-only\n            // partials independently checked by four-point value differences).\n            // Unlike channel mode, these
            // remain valid at zero drain bias.
            let (reference, slope) = if index == 0 {
                expected[2 + axis]
            } else {
                expected[5 + axis]
            };
            assert_eq!(reference, format!("d{axis}_{name}"));
            let derivative = jet.coefficient(1);
            let tolerance = 2e-9 * slope.abs().max(scalar.abs()).max(1e-300);
            if (derivative - slope).abs() > tolerance {
                failures.push(format!("{label}/{reference}: {derivative:.17e} != {slope:.17e}, tolerance {tolerance:.3e}"));
            }
        }
        assert!(!trace.records().is_empty());
    }
    Ok(8)
}

#[test]
fn original_terminal_leakage_matches_exact_native_releases() -> TestResult {
    let mut cases = 0;
    let mut points = 0;
    let mut comparisons = 0;
    let mut failures = Vec::new();
    for case in bsim4_fixture::cases(include_str!("fixtures/bsim4/gidl.tsv")) {
        let case = case?;
        let [l, w, nf] = case.geometry.ok_or("missing geometry")?;
        let model = Bsim4ModelDefaults::prepare(case.revision, case.model_inputs, 315.15)?;
        let instance = Bsim4InstanceDefaults::prepare(
            &model,
            [
                ("l", ParameterValue::Real(l)),
                ("w", ParameterValue::Real(w)),
                ("nf", ParameterValue::Real(nf)),
            ]
            .into_iter()
            .chain(case.instance_inputs),
            1.,
        )?;
        let evaluator = instance.prepare_gidl(case.temperature)?;
        let (rows, remainder) = case.expected.as_chunks::<11>();
        for (index, row) in rows.iter().enumerate() {
            let label = format!("{}/{}/{index}", case.revision.version(), case.label);
            comparisons += compare(&evaluator, row, &label, &mut failures)?;
            points += 1;
        }
        assert_eq!(remainder, []);
        cases += 1;
    }
    assert!(
        failures.is_empty(),
        "{} edge differences:\n{}",
        failures.len(),
        failures.join("\n")
    );
    assert_eq!(cases, 64);
    assert_eq!(points, 704);
    assert_eq!(comparisons, 5632);
    Ok(())
}

#[test]
fn exponential_body_pole_has_native_point_and_directional_limits() -> TestResult {
    let model = Bsim4ModelDefaults::prepare(
        Bsim4Revision::V470,
        [
            ("gidlmod", ParameterValue::Integer(1)),
            ("agidl", ParameterValue::Real(2e-8)),
            ("bgidl", ParameterValue::Real(2e8)),
            ("cgidl", ParameterValue::Real(0.)),
            ("fgidl", ParameterValue::Real(-0.25)),
            ("kgidl", ParameterValue::Real(0.3)),
        ],
        300.15,
    )?;
    let instance = Bsim4InstanceDefaults::prepare(&model, [], 1.)?;
    let evaluator = instance.prepare_gidl(300.15)?;
    let pole = evaluator.evaluate(bias([-1., 0.5, 0.25]), &mut GuardRecorder::disabled())?;
    let positive = evaluator.evaluate(
        bias([
            Series::constant(-1.),
            Series::constant(0.5),
            Series::from_coefficients([0.25, 1.])?,
        ]),
        &mut GuardRecorder::disabled(),
    )?;
    let negative = evaluator.evaluate(
        bias([
            Series::constant(-1.),
            Series::constant(0.5),
            Series::from_coefficients([0.25, -1.])?,
        ]),
        &mut GuardRecorder::disabled(),
    )?;
    assert!(pole.drain_to_bulk_a > 0.);
    assert_eq!(
        pole.drain_to_bulk_a.to_bits(),
        positive.drain_to_bulk_a.coefficient(0).to_bits()
    );
    assert!(negative.drain_to_bulk_a.is_zero());
    assert_eq!(
        positive.drain_to_bulk_a.coefficient(1).to_bits(),
        0_f64.to_bits()
    );
    Ok(())
}
