use model_compact_intrinsic::{
    Bsim4Bias, Bsim4GateCurrentPoint, Bsim4InstanceDefaults, Bsim4ModelDefaults, ParameterValue,
    PreparedBsim4GateCurrent,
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

const fn fields<S: Scalar>(p: Bsim4GateCurrentPoint<S>) -> [(&'static str, S); 10] {
    [
        ("voxacc", p.accumulation_oxide_v),
        ("voxinv", p.depletion_inversion_oxide_v),
        ("pigcd", p.partition_coefficient),
        ("igc", p.channel_current_a),
        ("igcd", p.gate_to_drain_channel_a),
        ("igcs", p.gate_to_source_channel_a),
        ("igd", p.gate_to_drain_edge_a),
        ("igs", p.gate_to_source_edge_a),
        ("igbacc", p.gate_to_bulk_accumulation_a),
        ("igbinv", p.gate_to_bulk_inversion_a),
    ]
}

fn floor(name: &str) -> f64 {
    match name {
        "voxacc" | "voxinv" => 1e-9,
        "pigcd" => 1.,
        _ => 1e-30,
    }
}

fn compare_value(label: &str, name: &str, actual: f64, expected: f64, failures: &mut Vec<String>) {
    if (actual - expected).abs() > 2e-10 * expected.abs().max(floor(name)) {
        failures.push(format!("{label}/{name}: {actual:.17e} != {expected:.17e}"));
    }
}

fn compare(
    evaluator: &PreparedBsim4GateCurrent,
    rows: &[(&str, f64); 43],
    label: &str,
    failures: &mut Vec<String>,
) -> TestResult<usize> {
    let [("vgs", g), ("vds", d), ("vbs", b), expected @ ..] = rows else {
        return Err("invalid C transport witness".into());
    };
    let voltages = [*g, *d, *b];
    let actual = evaluator.evaluate(bias(voltages), &mut GuardRecorder::disabled())?;
    for ((name, value), (reference, expected)) in fields(actual).into_iter().zip(expected) {
        assert_eq!(name, *reference);
        compare_value(label, name, value, *expected, failures);
    }
    let mut comparisons = 10;
    for axis in 0..3 {
        let [gate, drain, bulk] = voltages;
        let germ = [
            Series::from_coefficients([gate, f64::from(u8::from(axis == 0))])?,
            Series::from_coefficients([drain, f64::from(u8::from(axis == 1))])?,
            Series::from_coefficients([bulk, f64::from(u8::from(axis == 2))])?,
        ];
        let mut trace = GuardTrace::default();
        let point = evaluator.evaluate(bias(germ), &mut GuardRecorder::new(&mut trace))?;
        for ((name, jet), (_, scalar)) in fields(point).into_iter().zip(fields(actual)) {
            compare_value(label, name, jet.coefficient(0), scalar, failures);
        }
        // A central difference at exactly zero Vds crosses the physical
        // forward/reverse surface. Its slope is not a one-sided germ.
        if axis == 1 && drain == 0. {
            continue;
        }
        for (index, ((name, jet), (_, value))) in
            fields(point).into_iter().zip(fields(actual)).enumerate()
        {
            let (reference, slope) = expected[10 + axis * 10 + index];
            assert_eq!(reference, format!("d{axis}_{name}"));
            let derivative = jet.coefficient(1);
            // Four-point central C difference, h=100 uV. Include a
            // cancellation allowance proportional to the physical value.
            let tolerance = 2e-10_f64.mul_add(value.abs().max(floor(name)), 2e-6 * slope.abs());
            if (derivative - slope).abs() > tolerance.max(1e-300) {
                failures.push(format!("{label}/{reference}: {derivative:.17e} != {slope:.17e}, tolerance {tolerance:.3e}"));
            }
            comparisons += 1;
        }
        assert!(!trace.records().is_empty());
    }
    Ok(comparisons)
}

#[test]
fn exact_gate_current_values_and_derivatives_match_independent_c() -> TestResult {
    let mut cases = 0;
    let mut failures = Vec::new();
    let mut points = 0;
    let mut comparisons = 0;
    for case in bsim4_fixture::cases(include_str!("fixtures/bsim4/gate_current.tsv")) {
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
        let evaluator = instance.prepare_gate_current(case.temperature)?;
        let (rows, remainder) = case.expected.as_chunks::<43>();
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
        "{} current differences:\n{}",
        failures.len(),
        failures.join("\n")
    );
    assert_eq!(cases, 68);
    assert_eq!(points, 748);
    assert_eq!(comparisons, 29_240);
    Ok(())
}
