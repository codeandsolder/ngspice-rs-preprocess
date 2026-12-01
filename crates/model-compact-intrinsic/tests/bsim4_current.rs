use model_compact_intrinsic::{
    Bsim4Bias, Bsim4CurrentPoint, Bsim4InstanceDefaults, Bsim4ModelDefaults, ParameterValue,
    PreparedBsim4Current,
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

const fn fields<S: Scalar>(p: Bsim4CurrentPoint<S>) -> [(&'static str, S); 16] {
    [
        ("centroid", p.centroid_m),
        ("coxeff", p.effective_oxide_capacitance_f_per_m2),
        ("beta", p.beta_a_per_v2),
        ("idl", p.linear_conductance_s),
        ("fp", p.pocket_factor),
        ("pvag", p.gate_early_factor),
        ("cclm", p.clm_coefficient),
        ("vaclm", p.clm_early_v),
        ("vadibl", p.dibl_early_v),
        ("vadits", p.dits_early_v),
        ("vascbe", p.scbe_early_v),
        ("ids", p.channel_conductance_s),
        ("noise", p.noise_conductance_s),
        ("fsevl", p.source_velocity_factor),
        ("cdrain", p.drain_current_a),
        ("isub", p.substrate_current_a),
    ]
}

fn floor(name: &str) -> f64 {
    match name {
        "centroid" | "coxeff" | "beta" => 1e-9,
        "idl" | "ids" | "noise" | "cdrain" | "isub" => 1e-30,
        _ => 1.,
    }
}

fn compare_value(label: &str, name: &str, actual: f64, expected: f64, failures: &mut Vec<String>) {
    if (actual - expected).abs() > 2e-10 * expected.abs().max(floor(name)) {
        failures.push(format!("{label}/{name}: {actual:.17e} != {expected:.17e}"));
    }
}

fn compare(
    evaluator: &PreparedBsim4Current,
    rows: &[(&str, f64); 67],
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
    let mut comparisons = 16;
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
            let (reference, slope) = expected[16 + axis * 16 + index];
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
fn exact_current_values_and_derivatives_match_independent_c() -> TestResult {
    let mut cases = 0;
    let mut failures = Vec::new();
    let mut points = 0;
    let mut comparisons = 0;
    for case in bsim4_fixture::cases(include_str!("fixtures/bsim4/current.tsv")) {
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
        let group = model.prepare_native_currents(&[instance], case.temperature)?;
        let evaluator = group.first().ok_or("missing current evaluator")?;
        let (rows, remainder) = case.expected.as_chunks::<67>();
        for (index, row) in rows.iter().enumerate() {
            let label = format!("{}/{}/{index}", case.revision.version(), case.label);
            comparisons += compare(evaluator, row, &label, &mut failures)?;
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
    assert_eq!(cases, 40);
    assert_eq!(points, 440);
    assert_eq!(comparisons, 27_520);
    Ok(())
}
