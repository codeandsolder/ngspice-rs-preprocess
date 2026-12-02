use model_compact_intrinsic::{
    Bsim4Bias, Bsim4ChargePoint, Bsim4InstanceDefaults, Bsim4ModelDefaults, ParameterValue,
    PreparedBsim4Charge,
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

const fn fields<S: Scalar>(p: Bsim4ChargePoint<S>) -> [(&'static str, S); 4] {
    [
        ("qg", p.gate),
        ("qd", p.drain),
        ("qs", p.source),
        ("qb", p.bulk),
    ]
}

fn conserve(values: [f64; 4], label: &str) {
    let magnitude = values.into_iter().map(f64::abs).sum::<f64>();
    assert!(
        values.into_iter().sum::<f64>().abs() <= 8. * f64::EPSILON * magnitude,
        "{label}: charge conservation {values:?}"
    );
}

fn compare(
    evaluator: &PreparedBsim4Charge,
    rows: &[(&str, f64); 19],
    label: &str,
    failures: &mut Vec<String>,
) -> TestResult<usize> {
    let [("vgs", g), ("vds", d), ("vbs", b), expected @ ..] = rows else {
        return Err("invalid C charge witness".into());
    };
    let voltages = [*g, *d, *b];
    let actual = evaluator.evaluate(bias(voltages), &mut GuardRecorder::disabled())?;
    let charges = fields(actual).map(|(_, q)| q);
    conserve(charges, label);
    let scale = charges.into_iter().map(f64::abs).sum::<f64>().max(1e-30);
    let tolerance = 2e-10 * scale;
    for ((name, value), (reference, expected)) in fields(actual).into_iter().zip(expected) {
        assert_eq!(name, *reference);
        if (value - expected).abs() > tolerance {
            failures.push(format!(
                "{label}/{name}: {value:.17e} != {expected:.17e}, tolerance {tolerance:.3e}"
            ));
        }
    }
    let mut comparisons = 4;
    for axis in 0..3 {
        let germ = std::array::from_fn::<_, 3, _>(|i| {
            Series::from_coefficients([voltages[i], f64::from(u8::from(i == axis))])
        });
        let [gate, drain, bulk] = germ;
        let mut trace = GuardTrace::default();
        let point = evaluator.evaluate(
            bias([gate?, drain?, bulk?]),
            &mut GuardRecorder::new(&mut trace),
        )?;
        conserve(fields(point).map(|(_, jet)| jet.coefficient(1)), label);
        for ((name, jet), (_, scalar)) in fields(point).into_iter().zip(fields(actual)) {
            if (jet.coefficient(0) - scalar).abs() > tolerance {
                failures.push(format!(
                    "{label}/{name}/germ center: {:.17e} != {scalar:.17e}",
                    jet.coefficient(0)
                ));
            }
        }
        // A central difference at exactly zero drain voltage crosses the
        // physical forward/reverse surface. Its slope is not a one-sided germ.
        if axis == 1 && *d == 0. {
            continue;
        }
        for (index, (name, jet)) in fields(point).into_iter().enumerate() {
            let (reference, slope) = expected[4 + axis * 4 + index];
            assert_eq!(reference, format!("d{axis}_{name}"));
            let derivative = jet.coefficient(1);
            let tolerance = 2e-10_f64.mul_add(scale, 2e-6 * slope.abs());
            if (derivative - slope).abs() > tolerance {
                failures.push(format!("{label}/{reference}: {derivative:.17e} != {slope:.17e}, tolerance {tolerance:.3e}"));
            }
            comparisons += 1;
        }
        assert!(!trace.records().is_empty());
    }
    Ok(comparisons)
}

#[test]
fn exact_intrinsic_charge_values_and_derivatives_match_independent_c() -> TestResult {
    let mut cases = 0;
    let mut failures = Vec::new();
    let mut points = 0;
    let mut comparisons = 0;
    for case in bsim4_fixture::cases(include_str!("fixtures/bsim4/charge.tsv")) {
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
        let group = model.prepare_native_charges(&[instance], case.temperature)?;
        let evaluator = group.first().ok_or("missing charge evaluator")?;
        let (rows, remainder) = case.expected.as_chunks::<19>();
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
        "{} charge differences:\n{}",
        failures.len(),
        failures.join("\n")
    );
    assert_eq!(cases, 112);
    assert_eq!(points, 1232);
    assert_eq!(comparisons, 19_264);
    Ok(())
}

#[test]
fn classical_body_transition_retains_both_directional_slopes() -> TestResult {
    let mut cases = 0;
    for case in bsim4_fixture::cases(include_str!("fixtures/bsim4/charge_body_boundary.tsv")) {
        let case = case?;
        let [length, width, nf] = case.geometry.ok_or("missing geometry")?;
        let model = Bsim4ModelDefaults::prepare(case.revision, case.model_inputs, 315.15)?;
        let instance = Bsim4InstanceDefaults::prepare(
            &model,
            [
                ("l", ParameterValue::Real(length)),
                ("w", ParameterValue::Real(width)),
                ("nf", ParameterValue::Real(nf)),
            ]
            .into_iter()
            .chain(case.instance_inputs),
            1.,
        )?;
        let group = model.prepare_native_charges(&[instance], case.temperature)?;
        let evaluator = group.first().ok_or("missing charge evaluator")?;
        let [("vgs", gate), ("vds", drain), ("vbs", bulk), expected @ ..] =
            case.expected.as_slice()
        else {
            return Err("invalid C boundary witness".into());
        };
        let mut slopes = [[0.; 4]; 2];
        for (index, direction) in [1., -1.].into_iter().enumerate() {
            let mut trace = GuardTrace::default();
            let point = evaluator.evaluate(
                bias([
                    Series::constant(*gate),
                    Series::constant(*drain),
                    Series::from_coefficients([*bulk, direction])?,
                ]),
                &mut GuardRecorder::new(&mut trace),
            )?;
            let branch = trace
                .records()
                .iter()
                .find(|guard| guard.site == 64)
                .ok_or("missing body transition guard")?;
            assert_eq!(branch.selected, direction < 0.);
            let magnitude = fields(point)
                .iter()
                .map(|(_, jet)| jet.coefficient(0).abs())
                .sum::<f64>();
            for (i, (name, jet)) in fields(point).into_iter().enumerate() {
                let (reference, slope) = expected[index * 4 + i];
                let prefix = if index == 0 { "d2_" } else { "negative_" };
                assert_eq!(reference, format!("{prefix}{name}"));
                let derivative = jet.coefficient(1) * direction;
                let tolerance = 2e-10_f64.mul_add(magnitude, 2e-6 * slope.abs());
                assert!(
                    (derivative - slope).abs() <= tolerance,
                    "{}/{}/{name}/{direction}: {derivative:.17e} != {slope:.17e}",
                    case.revision.version(),
                    case.label
                );
                slopes[index][i] = derivative;
            }
        }
        assert!((slopes[0][0] - slopes[1][0]).abs() > 1e-5 * slopes[0][0].abs());
        cases += 1;
    }
    assert_eq!(cases, 24);
    Ok(())
}
