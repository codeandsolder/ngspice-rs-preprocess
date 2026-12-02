use model_compact_intrinsic::{
    Bsim4Bias, Bsim4InstanceDefaults, Bsim4ModelDefaults, ParameterValue,
};
use model_kernel_api::taylor::arithmetic::Series;

mod bsim4_fixture;
use bsim4_fixture::TestResult;

fn close(label: &str, value: f64, reference: f64) {
    assert!(
        value.is_finite()
            && reference.is_finite()
            && (value - reference).abs() <= 2e-10 * value.abs().max(reference.abs()).max(1e-27),
        "{label}: {value:.17e} != {reference:.17e}"
    );
}

#[test]
fn exact_overlap_values_and_taylor_derivatives() -> TestResult {
    let mut cases = 0;
    let mut points = 0;
    for case in bsim4_fixture::cases(include_str!("fixtures/bsim4/overlap.tsv")) {
        let case = case?;
        let [length, width, nf] = case.geometry.ok_or("missing geometry")?;
        let model = Bsim4ModelDefaults::prepare(case.revision, case.model_inputs, 315.15)?;
        let instance = Bsim4InstanceDefaults::prepare(
            &model,
            [
                ("l", ParameterValue::Real(length)),
                ("w", ParameterValue::Real(width)),
                ("nf", ParameterValue::Real(nf)),
            ],
            1.,
        )?;
        let law = instance.prepare_overlap(case.temperature)?;
        let (rows, remainder) = case.expected.as_chunks::<9>();
        assert_eq!(remainder, [], "{}", case.label);
        for row in rows {
            let [
                ("vgs", g),
                ("vds", d),
                ("vbs", b),
                ("qd", qd),
                ("qs", qs),
                ("qb", qb),
                ("cd", cd),
                ("cs", cs),
                ("cb", cb),
            ] = row
            else {
                return Err("invalid overlap witness".into());
            };
            let bias = Bsim4Bias {
                gate: *g,
                drain: *d,
                bulk: *b,
            };
            let value = law.evaluate(bias)?;
            for (branch, charge, cap) in [
                (value.drain, *qd, *cd),
                (value.source, *qs, *cs),
                (value.bulk, *qb, *cb),
            ] {
                close("native overlap charge", branch.charge_c, charge);
                close("native overlap capacitance", branch.capacitance_f, cap);
            }
            for rate in [-0.031, 0.027] {
                let gate = Series::from_coefficients([*g, rate, -0.006, 0.001])?;
                let germ = law.evaluate(Bsim4Bias {
                    gate,
                    drain: Series::from_coefficients([*d, -0.013, 0.004, 0.002])?,
                    bulk: Series::from_coefficients([*b, 0.009, -0.002, 0.003])?,
                })?;
                for (branch, scalar, coeff) in [
                    (germ.drain, value.drain, [rate + 0.013, -0.01, -0.001]),
                    (germ.source, value.source, [rate, -0.006, 0.001]),
                    (germ.bulk, value.bulk, [rate - 0.009, -0.004, -0.002]),
                ] {
                    close(
                        "overlap Taylor center",
                        branch.charge_c.coefficient(0),
                        scalar.charge_c,
                    );
                    close(
                        "overlap Taylor capacitance",
                        branch.capacitance_f.coefficient(0),
                        scalar.capacitance_f,
                    );
                    for degree in 0_u32..3 {
                        let expected = (0..=degree)
                            .map(|k| {
                                branch.capacitance_f.coefficient(k as usize)
                                    * coeff[(degree - k) as usize]
                                    * f64::from(degree + 1 - k)
                            })
                            .sum::<f64>();
                        close(
                            "overlap Taylor chain rule",
                            branch.charge_c.coefficient((degree + 1) as usize)
                                * f64::from(degree + 1),
                            expected,
                        );
                    }
                }
            }
            points += 1;
        }
        cases += 1;
    }
    assert_eq!(cases, 102);
    assert_eq!(points, 918);
    Ok(())
}
