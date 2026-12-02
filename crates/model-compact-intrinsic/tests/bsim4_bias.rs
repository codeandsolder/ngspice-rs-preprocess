use model_compact_intrinsic::{
    Bsim4Bias, Bsim4BiasPoint, Bsim4InstanceDefaults, Bsim4ModelDefaults, Bsim4Revision,
    ParameterValue, PreparedBsim4Bias,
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

fn fields<S: Scalar>(point: Bsim4BiasPoint<S>) -> [(&'static str, S); 14] {
    [
        ("reverse", S::constant(f64::from(u8::from(point.reverse)))),
        ("drain", point.drain_v),
        ("body", point.effective_body_v),
        ("phi", point.surface_potential_v),
        ("sqrtphi", point.sqrt_surface_potential),
        ("xdep", point.depletion_width_m),
        ("theta", point.short_channel_theta),
        ("vth", point.threshold_v),
        ("n", point.subthreshold_factor),
        ("nstar", point.noise_carrier_density),
        ("vgs_eff", point.effective_gate_source_v),
        ("vgd_eff", point.effective_gate_drain_v),
        ("gate_eff", point.effective_gate_v),
        ("overdrive", point.effective_overdrive_v),
    ]
}

fn close(case: &str, name: &str, actual: f64, expected: f64) {
    let floor = match name {
        "xdep" | "theta" | "nstar" | "overdrive" => 1e-300,
        _ => 1.,
    };
    assert!(
        (actual - expected).abs() <= 2e-10 * expected.abs().max(floor),
        "{case}/{name}: {actual:.17e} != {expected:.17e}"
    );
}

fn compare(evaluator: &PreparedBsim4Bias, rows: &[(&str, f64)], label: &str) -> TestResult<usize> {
    let [("vgs", g), ("vds", d), ("vbs", b), expected @ ..] = rows else {
        return Err("invalid C bias witness".into());
    };
    let voltages = [*g, *d, *b];
    let actual = evaluator.evaluate(bias(voltages), &mut GuardRecorder::disabled())?;
    for ((name, value), (reference, expected)) in fields(actual).into_iter().zip(expected) {
        assert_eq!(name, *reference);
        close(label, name, value, *expected);
    }
    for (column, axis) in ["gs", "ds", "bs"].into_iter().enumerate() {
        let germ = [
            Series::from_coefficients([*g, f64::from(u8::from(column == 0))])?,
            Series::from_coefficients([*d, f64::from(u8::from(column == 1))])?,
            Series::from_coefficients([*b, f64::from(u8::from(column == 2))])?,
        ];
        let mut trace = GuardTrace::default();
        let jet = evaluator.evaluate(bias(germ), &mut GuardRecorder::new(&mut trace))?;
        for ((name, value), (_, scalar)) in fields(jet).into_iter().zip(fields(actual)) {
            close(label, name, value.coefficient(0), scalar);
        }
        let threshold = format!("dth_d{axis}");
        let overdrive = format!("dov_d{axis}");
        for (name, value) in [
            (threshold, jet.threshold_v.coefficient(1)),
            (overdrive, jet.effective_overdrive_v.coefficient(1)),
        ] {
            let reference = expected
                .iter()
                .find(|row| row.0 == name)
                .ok_or("missing C derivative")?
                .1;
            close(label, &name, value, reference);
        }
        assert!(!trace.records().is_empty());
    }
    Ok(expected.len())
}

#[test]
fn exact_release_bias_and_local_derivatives_match_independent_c() -> TestResult {
    let mut cases = 0;
    let mut points = 0;
    let mut comparisons = 0;
    for case in bsim4_fixture::cases(include_str!("fixtures/bsim4/bias.tsv")) {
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
        let evaluator = instance.prepare_bias(case.temperature)?;
        assert_eq!(evaluator.revision(), case.revision);
        let (rows, remainder) = case.expected.as_chunks::<23>();
        for (index, row) in rows.iter().enumerate() {
            let label = format!("{}/{}/{index}", case.revision.version(), case.label);
            comparisons += compare(&evaluator, row, &label)?;
            points += 1;
        }
        assert_eq!(remainder, []);
        cases += 1;
    }
    assert_eq!(cases, 44);
    assert_eq!(points, 484);
    assert_eq!(comparisons, 9_680);
    Ok(())
}

#[test]
fn conduction_mode_is_selected_from_the_exact_one_sided_germ() -> TestResult {
    for revision in [
        Bsim4Revision::V450,
        Bsim4Revision::V464,
        Bsim4Revision::V470,
    ] {
        let model = Bsim4ModelDefaults::prepare(revision, [], 300.15)?;
        let instance = Bsim4InstanceDefaults::prepare(&model, [], 1.)?;
        let evaluator = instance.prepare_bias(300.15)?;
        let bias_at_zero =
            evaluator.evaluate(bias([0.8, 0., -0.2]), &mut GuardRecorder::disabled())?;
        for (direction, reverse) in [(1., false), (-1., true)] {
            let mut trace = GuardTrace::default();
            let point = evaluator.evaluate(
                bias([
                    Series::constant(0.8),
                    Series::from_coefficients([0., direction])?,
                    Series::constant(-0.2),
                ]),
                &mut GuardRecorder::new(&mut trace),
            )?;
            assert_eq!(point.reverse, reverse);
            close(
                "one sided",
                "threshold",
                point.threshold_v.coefficient(0),
                bias_at_zero.threshold_v,
            );
            close("one sided", "drain", point.drain_v.coefficient(1), 1.);
            assert_eq!(trace.records()[0].site, 0);
            assert_eq!(trace.records()[0].selected, reverse);
        }
    }
    Ok(())
}
