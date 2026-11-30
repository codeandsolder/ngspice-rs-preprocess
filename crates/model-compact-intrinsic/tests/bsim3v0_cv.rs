mod bsim3v0_common;
use bsim3v0_common::fixture;
use model_compact_intrinsic::{
    ModelError,
    bsim3v0::{Bsim3V0Bias, Bsim3V0InstanceSetup},
};
use model_kernel_api::taylor::{GuardRecorder, GuardTrace, arithmetic::Series};

type TestResult = Result<(), Box<dyn std::error::Error>>;

fn close(name: &str, actual: f64, expected: f64, rel: f64, abs: f64, bias: Bsim3V0Bias) {
    let tolerance = rel.mul_add(actual.abs().max(expected.abs()), abs);
    assert!(
        (actual - expected).abs() <= tolerance,
        "{name} {bias:?}: expected {expected:.17e}, actual {actual:.17e}, tolerance {tolerance:.17e}"
    );
}

/// Total physical terminal storage and its normalized voltage derivatives.
fn total(
    model: &Bsim3V0InstanceSetup,
    bias: Bsim3V0Bias,
) -> Result<([f64; 4], [[f64; 3]; 4]), ModelError> {
    let mut guards = GuardRecorder::disabled();
    let charge = model.evaluate_charges(bias, &mut guards)?;
    let junction = model.evaluate_junctions(bias.vbs - bias.vds, bias.vbs, &mut guards)?;
    let mut values = std::array::from_fn(|i| charge.intrinsic[i] + charge.overlap[i]);
    let mut jacobian = std::array::from_fn(|i| {
        std::array::from_fn(|j| charge.intrinsic_jacobian[i][j] + charge.overlap_jacobian[i][j])
    });
    values[0] -= junction.drain.charge_c;
    values[2] -= junction.source.charge_c;
    values[3] += junction.drain.charge_c + junction.source.charge_c;
    jacobian[0][0] += junction.drain.capacitance_f;
    jacobian[0][2] -= junction.drain.capacitance_f;
    jacobian[2][2] -= junction.source.capacitance_f;
    jacobian[3][0] -= junction.drain.capacitance_f;
    jacobian[3][2] += junction.drain.capacitance_f + junction.source.capacitance_f;
    Ok((values, jacobian))
}

fn check_conservation(values: [f64; 4], jacobian: [[f64; 3]; 4], bias: Bsim3V0Bias) {
    close("total Q", values.iter().sum(), 0., 0., 2e-29, bias);
    for column in 0..3 {
        close(
            "total dQ",
            jacobian.iter().map(|row| row[column]).sum(),
            0.,
            0.,
            2e-29,
            bias,
        );
    }
}

fn check_fixture(reference: &str) -> TestResult {
    let (inputs, output) = reference.split_once("\n--\n").ok_or("fixture")?;
    let model = fixture(inputs)?;
    let mut count = 0;
    for line in output.lines().filter(|line| !line.starts_with('#')) {
        let values: Vec<f64> = line
            .split_whitespace()
            .map(str::parse)
            .collect::<Result<_, _>>()?;
        let [
            vd,
            vg,
            vb,
            qg,
            qd,
            qb,
            qbd,
            qbs,
            ibd,
            ibs,
            cbd,
            cbs,
            rest @ ..,
        ]: &[f64] = values.as_slice()
        else {
            return Err("invalid row width".into());
        };
        assert_eq!(rest.len(), 15);
        let bias = Bsim3V0Bias {
            vds: *vd,
            vgs: *vg,
            vbs: *vb,
        };
        let (values, jacobian) = total(&model, bias)?;
        check_conservation(values, jacobian, bias);
        for (row, (name, expected)) in [(1, ("Qg", qg)), (0, ("Qd", qd)), (3, ("Qb", qb))] {
            close(name, values[row], *expected, 2e-10, 2e-28, bias);
        }
        // Independent differences of native charge, rather than its
        // separately hand-linearized capacitance matrix.
        for (row, reference) in [(1, &rest[0..3]), (0, &rest[3..6]), (3, &rest[6..9])] {
            for (&actual, &expected) in jacobian[row].iter().zip(reference) {
                close("dQ/dV", actual, expected, 3e-5, 2e-22, bias);
            }
        }
        let junction = model.evaluate_junctions(vb - vd, *vb, &mut GuardRecorder::disabled())?;
        for (name, actual, expected, rel, abs) in [
            ("Qbd", junction.drain.charge_c, *qbd, 2e-10, 1e-29),
            ("Qbs", junction.source.charge_c, *qbs, 2e-10, 1e-29),
            ("Cbd", junction.drain.capacitance_f, *cbd, 2e-10, 1e-29),
            ("Cbs", junction.source.capacitance_f, *cbs, 2e-10, 1e-29),
            ("Ibd", junction.drain.current_a, *ibd, 2e-10, 1e-28),
            ("Ibs", junction.source.current_a, *ibs, 2e-10, 1e-28),
        ] {
            close(name, actual, expected, rel, abs, bias);
        }
        for (voltage, actual, reference) in [
            (vb - vd, junction.drain.conductance_s, rest[11]),
            (*vb, junction.source.conductance_s, rest[14]),
        ] {
            // At a knee the physical one-sided derivative is zero for a
            // scalar exactly at the native capped branch, not a central FD.
            if voltage.abs().to_bits() == 0.5_f64.to_bits() {
                assert_eq!(actual, 0.);
            } else {
                close(
                    "junction physical derivative",
                    actual,
                    reference,
                    3e-5,
                    1e-26,
                    bias,
                );
            }
        }
        count += 1;
    }
    assert_eq!(count, 33);
    Ok(())
}

#[test]
fn native_v30_storage_and_junctions() -> TestResult {
    for case in [
        include_str!("fixtures/bsim3v0/abrupt-40-cv.txt"),
        include_str!("fixtures/bsim3v0/abrupt-50-cv.txt"),
        include_str!("fixtures/bsim3v0/abrupt-100-cv.txt"),
        include_str!("fixtures/bsim3v0/smooth-0-cv.txt"),
        include_str!("fixtures/bsim3v0/smooth-2-cv.txt"),
        include_str!("fixtures/bsim3v0/smooth-3-cv.txt"),
        include_str!("fixtures/bsim3v0/disabled-cv.txt"),
        include_str!("fixtures/bsim3v0/zero-area-cv.txt"),
        include_str!("fixtures/bsim3v0/zero-js-cv.txt"),
    ] {
        check_fixture(case)?;
    }
    Ok(())
}

#[test]
fn storage_germs_and_independent_physical_sites() -> TestResult {
    let (input, _) = include_str!("fixtures/bsim3v0/smooth-2-cv.txt")
        .split_once("\n--\n")
        .ok_or("fixture")?;
    let model = fixture(input)?;
    for (vd, slope) in [(0.8, 0.2), (-0.8, -0.2), (0., -0.2), (0., 0.2)] {
        let bias = Bsim3V0Bias {
            vds: Series::from_coefficients([vd, slope, 0.01, 0.])?,
            vgs: Series::from_coefficients([1.2, 0.1, -0.02, 0.])?,
            vbs: Series::from_coefficients([-0.5, 0.05, 0.03, 0.])?,
        };
        let mut trace = GuardTrace::default();
        let mut guards = GuardRecorder::new(&mut trace);
        let (current, charge) = model.evaluate_intrinsic(bias, &mut guards)?;
        let junction = model.evaluate_junctions(bias.vbs - bias.vds, bias.vbs, &mut guards)?;
        assert_eq!(current.reverse, vd < 0. || (vd == 0. && slope < 0.));
        let mut sites = std::collections::BTreeSet::new();
        assert!(trace.records().iter().all(|guard| sites.insert(guard.site)));
        for degree in 0..=3 {
            let qsum: f64 = charge
                .intrinsic
                .iter()
                .chain(&charge.overlap)
                .map(|q| q.coefficient(degree))
                .sum();
            assert!(qsum.abs() < 2e-29);
        }
        let at = |s: Series, time: f64| {
            (0..=s.order())
                .rev()
                .fold(0., |sum: f64, k| sum.mul_add(time, s.coefficient(k)))
        };
        for time in [1e-4, 2e-4] {
            let scalar = Bsim3V0Bias {
                vds: at(bias.vds, time),
                vgs: at(bias.vgs, time),
                vbs: at(bias.vbs, time),
            };
            let point = model.evaluate_charges(scalar, &mut GuardRecorder::disabled())?;
            let j = model.evaluate_junctions(
                scalar.vbs - scalar.vds,
                scalar.vbs,
                &mut GuardRecorder::disabled(),
            )?;
            for (germ, actual) in charge
                .intrinsic
                .iter()
                .chain(&charge.overlap)
                .zip(point.intrinsic.iter().chain(&point.overlap))
            {
                close("Q germ", at(*germ, time), *actual, 1e-9, 1e-27, scalar);
            }
            close(
                "Qbd germ",
                at(junction.drain.charge_c, time),
                j.drain.charge_c,
                1e-9,
                1e-27,
                scalar,
            );
            close(
                "Ibs germ",
                at(junction.source.current_a, time),
                j.source.current_a,
                1e-9,
                1e-27,
                scalar,
            );
        }
    }
    Ok(())
}
