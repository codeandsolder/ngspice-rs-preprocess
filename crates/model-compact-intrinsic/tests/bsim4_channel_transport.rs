use model_compact_intrinsic::{
    Bsim4Bias, Bsim4ChannelTransportPoint, Bsim4InstanceDefaults, Bsim4ModelDefaults,
    ParameterValue, PreparedBsim4ChannelTransport,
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

const fn fields<S: Scalar>(p: Bsim4ChannelTransportPoint<S>) -> [(&'static str, S); 10] {
    [
        ("width", p.effective_width_m),
        ("rds", p.internal_resistance_ohm),
        ("grdsw", p.internal_conductance_s),
        ("abulk0", p.zero_overdrive_bulk_factor),
        ("abulk", p.bulk_factor),
        ("noisebulk", p.noise_bulk_factor),
        ("denom", p.mobility_denominator),
        ("mobility", p.mobility_m2_per_vs),
        ("wvcox", p.velocity_oxide_width),
        ("esatl", p.saturation_field_length_v),
    ]
}

fn compare_value(label: &str, name: &str, actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() <= 2e-10 * expected.abs().max(1e-300),
        "{label}/{name}: {actual:.17e} != {expected:.17e}"
    );
}

fn compare(
    evaluator: &PreparedBsim4ChannelTransport,
    rows: &[(&str, f64); 43],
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
            let (reference, slope) = expected[10 + axis * 10 + index];
            assert_eq!(reference, format!("d{axis}_{name}"));
            let derivative = jet.coefficient(1);
            // Four-point central C difference, h=100 uV. Include a
            // cancellation allowance proportional to the physical value.
            let tolerance = 2e-10_f64.mul_add(value.abs(), 2e-6 * slope.abs());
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
fn exact_channel_transport_values_and_derivatives_match_independent_c() -> TestResult {
    let mut cases = 0;
    let mut points = 0;
    let mut comparisons = 0;
    for case in bsim4_fixture::cases(include_str!("fixtures/bsim4/channel_transport.tsv")) {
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
        let evaluator = instance.prepare_channel_transport(case.temperature)?;
        let (rows, remainder) = case.expected.as_chunks::<43>();
        for (index, row) in rows.iter().enumerate() {
            let label = format!("{}/{}/{index}", case.revision.version(), case.label);
            comparisons += compare(&evaluator, row, &label)?;
            points += 1;
        }
        assert_eq!(remainder, []);
        cases += 1;
    }
    assert_eq!(cases, 72);
    assert_eq!(points, 792);
    assert_eq!(comparisons, 30_960);
    Ok(())
}
