use model_compact_intrinsic::{
    Bsim4Bias, Bsim4InstanceDefaults, Bsim4ModelDefaults, Bsim4SaturationPoint, ParameterValue,
    PreparedBsim4Saturation,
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

const fn fields<S: Scalar>(p: Bsim4SaturationPoint<S>) -> [(&'static str, S); 8] {
    [
        ("lambda", p.lambda),
        ("vdsat", p.saturation_drain_v),
        ("vdseff", p.effective_drain_v),
        ("excess", p.excess_drain_v),
        ("overshoot", p.overshoot_factor),
        ("esat", p.saturation_field_v_per_m),
        ("esatl", p.saturation_field_length_v),
        ("vasat", p.saturation_early_v),
    ]
}

fn compare_value(label: &str, name: &str, actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() <= 2e-10 * expected.abs().max(1.),
        "{label}/{name}: {actual:.17e} != {expected:.17e}"
    );
}

fn compare(
    evaluator: &PreparedBsim4Saturation,
    rows: &[(&str, f64); 35],
    label: &str,
) -> TestResult<usize> {
    let [("vgs", g), ("vds", d), ("vbs", b), expected @ ..] = rows else {
        return Err("invalid C transport witness".into());
    };
    let voltages = [*g, *d, *b];
    let actual = evaluator.evaluate(bias(voltages), &mut GuardRecorder::disabled())?;
    for ((name, value), (reference, expected)) in fields(actual).into_iter().zip(expected) {
        assert_eq!(name, *reference);
        compare_value(label, name, value, *expected);
    }
    let mut comparisons = 8;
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
            compare_value(label, name, jet.coefficient(0), scalar);
        }
        // A central difference at exactly zero Vds crosses the physical
        // forward/reverse surface. Its slope is not a one-sided germ.
        if axis == 1 && drain == 0. {
            continue;
        }
        for (index, ((name, jet), (_, value))) in
            fields(point).into_iter().zip(fields(actual)).enumerate()
        {
            let (reference, slope) = expected[8 + axis * 8 + index];
            assert_eq!(reference, format!("d{axis}_{name}"));
            let derivative = jet.coefficient(1);
            // Four-point central C difference, h=100 uV. Include a
            // cancellation allowance proportional to the physical value.
            let tolerance = 2e-10_f64.mul_add(value.abs().max(1.), 2e-6 * slope.abs());
            assert!(
                (derivative - slope).abs() <= tolerance.max(1e-300),
                "{label}/{reference}: {derivative:.17e} != {slope:.17e}, tolerance {tolerance:.3e}"
            );
            comparisons += 1;
        }
        assert!(!trace.records().is_empty());
    }
    Ok(comparisons)
}

#[test]
fn exact_saturation_values_and_derivatives_match_independent_c() -> TestResult {
    let mut cases = 0;
    let mut points = 0;
    let mut comparisons = 0;
    for case in bsim4_fixture::cases(include_str!("fixtures/bsim4/saturation.tsv")) {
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
        let evaluator = instance.prepare_saturation(case.temperature)?;
        let (rows, remainder) = case.expected.as_chunks::<35>();
        for (index, row) in rows.iter().enumerate() {
            let label = format!("{}/{}/{index}", case.revision.version(), case.label);
            comparisons += compare(&evaluator, row, &label)?;
            points += 1;
        }
        assert_eq!(remainder, []);
        cases += 1;
    }
    assert_eq!(cases, 76);
    assert_eq!(points, 836);
    assert_eq!(comparisons, 26_144);
    Ok(())
}

#[test]
fn saturation_quadratic_has_a_regular_zero_resistance_limit() -> TestResult {
    use model_compact_intrinsic::Bsim4Revision;
    for revision in [
        Bsim4Revision::V450,
        Bsim4Revision::V464,
        Bsim4Revision::V470,
    ] {
        let model = Bsim4ModelDefaults::prepare(
            revision,
            [
                ("rdsmod", ParameterValue::Integer(1)),
                ("a2", ParameterValue::Real(1. - 1e-12)),
            ],
            300.15,
        )?;
        let instance = Bsim4InstanceDefaults::prepare(&model, [], 1.)?;
        let evaluator = instance.prepare_saturation(300.15)?;
        let p = evaluator.evaluate(bias([1., 0.4, -0.2]), &mut GuardRecorder::disabled())?;
        let gate = (2. * 8.617_087e-5_f64).mul_add(300.15, p.transport.bias.effective_overdrive_v);
        let bulk = p.transport.bulk_factor;
        let field = p.transport.saturation_field_length_v;
        let quadratic = 2. * bulk * (p.lambda.recip() - 1.);
        let linear = gate.mul_add(2.0_f64.mul_add(p.lambda.recip(), -1.), bulk * field);
        let constant = gate * field;
        let drain = p.saturation_drain_v;
        let residual = (0.5 * quadratic * drain).mul_add(drain, (-linear).mul_add(drain, constant));
        assert!(residual.abs() <= 8. * f64::EPSILON * constant.abs());
        let zero = evaluator.evaluate(
            bias([
                Series::constant(1.),
                Series::from_coefficients([0., 1.])?,
                Series::constant(-0.2),
            ]),
            &mut GuardRecorder::disabled(),
        )?;
        assert_eq!(
            zero.effective_drain_v.coefficient(0).to_bits(),
            0_f64.to_bits()
        );
        let small = evaluator.evaluate(bias([1., 1e-7, -0.2]), &mut GuardRecorder::disabled())?;
        assert!(
            (zero.effective_drain_v.coefficient(1) - small.effective_drain_v / 1e-7).abs() < 1e-6
        );
    }
    Ok(())
}
