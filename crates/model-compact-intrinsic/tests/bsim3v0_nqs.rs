mod bsim3v0_common;

use bsim3v0_common::fixture;
use model_compact_intrinsic::{
    MosPolarity,
    bsim3v0::{Bsim3V0InstanceSetup, NQS_STATE_SCALE, NqsPoint},
};
use model_kernel_api::taylor::{
    GuardRecorder,
    arithmetic::{Scalar, Series},
};

type TestResult = Result<(), Box<dyn std::error::Error>>;

fn close(name: &str, actual: f64, expected: f64, relative: f64, absolute: f64) {
    let tolerance = relative.mul_add(actual.abs().max(expected.abs()), absolute);
    assert!(
        (actual - expected).abs() <= tolerance,
        "{name}: {actual:.17e} != {expected:.17e}, tolerance {tolerance:.17e}"
    );
}

fn point(
    model: &Bsim3V0InstanceSetup,
    voltage: [f64; 4],
    deficit: f64,
) -> Result<NqsPoint, model_compact_intrinsic::ModelError> {
    Ok(model
        .nqs_sample(voltage, deficit, &mut GuardRecorder::disabled())?
        .0)
}

fn check_native(model: &Bsim3V0InstanceSetup, sign: f64, row: [f64; 15]) -> TestResult {
    let [
        vd,
        vg,
        vb,
        qcheq,
        rate,
        qd,
        qg,
        qs,
        qb,
        dqd,
        dqg,
        dqb,
        drd,
        drg,
        drb,
    ] = row;
    let voltage = [vd, vg, 0., vb].map(|v| sign * v);
    let point = point(model, voltage, 0.)?;
    let m = model.multiplier;
    let actual_rate = point.conductance[4][4] / (m * NQS_STATE_SCALE);
    close("native relaxation rate", actual_rate, rate, 1e-8, 1e-3);
    close(
        "native equilibrium charge",
        -point.charge[4] / (m * sign),
        qcheq,
        1e-8,
        1e-27,
    );
    for (actual, expected) in point.charge[..4].iter().zip([qd, qg, qs, qb]) {
        close(
            "native instantaneous storage",
            *actual / (m * sign),
            expected,
            1e-8,
            1e-27,
        );
    }
    for (j, expected) in [dqd, dqg, -(dqd + dqg + dqb), dqb].into_iter().enumerate() {
        close(
            "native equilibrium derivative",
            -point.capacitance[4][j] / m,
            expected,
            3e-5,
            1e-22,
        );
    }
    let partition = if vd < 0. {
        [0.6, -1., 0.4, 0.]
    } else {
        [0.4, -1., 0.6, 0.]
    };
    for (j, fraction) in partition.into_iter().enumerate() {
        close(
            "native fixed partition",
            point.conductance[j][4] / point.conductance[4][4],
            fraction,
            1e-15,
            1e-15,
        );
    }
    let deficit = 1e-6 * sign;
    let loaded = model
        .nqs_sample(voltage, deficit, &mut GuardRecorder::disabled())?
        .0;
    for (j, expected) in [drd, drg, -(drd + drg + drb), drb].into_iter().enumerate() {
        close(
            "native rate derivative",
            loaded.conductance[4][j] / (m * deficit * NQS_STATE_SCALE),
            expected * sign,
            3e-5,
            1e2,
        );
    }
    Ok(())
}

#[test]
fn native_nqs_charge_rate_and_partition() -> TestResult {
    for reference in [
        include_str!("fixtures/bsim3v0/nmos-cap1-nqs.txt"),
        include_str!("fixtures/bsim3v0/nmos-cap0-nqs.txt"),
        include_str!("fixtures/bsim3v0/nmos-cap2-nqs.txt"),
        include_str!("fixtures/bsim3v0/pmos-cap1-nqs.txt"),
        include_str!("fixtures/bsim3v0/pmos-cap0-nqs.txt"),
        include_str!("fixtures/bsim3v0/pmos-cap2-nqs.txt"),
    ] {
        let (inputs, output) = reference.split_once("\n--\n").ok_or("fixture")?;
        let model = fixture(inputs)?;
        assert!(model.nqs_enabled());
        let sign = if model.polarity == MosPolarity::Nmos {
            1.
        } else {
            -1.
        };
        let mut count = 0;
        for line in output.lines().filter(|l| !l.starts_with('#')) {
            let values: Vec<f64> = line
                .split_whitespace()
                .map(str::parse)
                .collect::<Result<_, _>>()?;
            check_native(&model, sign, values.try_into().map_err(|_| "row width")?)?;
            count += 1;
        }
        assert_eq!(count, 18);
    }
    Ok(())
}

fn augmented_derivatives(model: &Bsim3V0InstanceSetup, coords: [f64; 5]) -> TestResult {
    let evaluate = |coords: [f64; 5]| {
        point(
            model,
            [coords[0], coords[1], coords[2], coords[3]],
            coords[4],
        )
    };
    let center = evaluate(coords)?;
    for column in 0..5 {
        let step = if column == 4 { 1e-8 } else { 1e-5 };
        let mut lower = coords;
        let mut upper = coords;
        lower[column] -= step;
        upper[column] += step;
        let lo = evaluate(lower)?;
        let hi = evaluate(upper)?;
        for row in 0..5 {
            let derivative = (hi.current[row] - lo.current[row]) / (2. * step);
            let storage_derivative = (hi.charge[row] - lo.charge[row]) / (2. * step);
            let current_budget =
                64. * f64::EPSILON * hi.current[row].abs().max(lo.current[row].abs()) / step;
            let charge_budget =
                64. * f64::EPSILON * hi.charge[row].abs().max(lo.charge[row].abs()) / step;
            close(
                "augmented F derivative",
                center.conductance[row][column],
                derivative,
                4e-5,
                1e-15 + current_budget,
            );
            close(
                "augmented Q derivative",
                center.capacitance[row][column],
                storage_derivative,
                4e-5,
                1e-22 + charge_budget,
            );
        }
    }
    close(
        "terminal KCL",
        center.current[..4].iter().sum(),
        0.,
        0.,
        1e-17,
    );
    close(
        "terminal charge",
        center.charge[..4].iter().sum(),
        0.,
        0.,
        1e-27,
    );
    Ok(())
}

fn series_derivatives(model: &Bsim3V0InstanceSetup, coords: [f64; 5]) -> TestResult {
    let slope = [0.2, 0.4, -0.1, 0.03, 1e-7];
    let series = coords
        .into_iter()
        .zip(slope)
        .map(|(value, derivative)| Series::from_coefficients([value, derivative, 0., 0.]))
        .collect::<Result<Vec<_>, _>>()?;
    let (sample, _) = model.nqs_sample(
        [series[0], series[1], series[2], series[3]],
        series[4],
        &mut GuardRecorder::disabled(),
    )?;
    for row in 0..5 {
        let df = sample.conductance[row]
            .iter()
            .zip(slope)
            .map(|(derivative, s)| derivative.value() * s)
            .sum();
        let dq = sample.capacitance[row]
            .iter()
            .zip(slope)
            .map(|(derivative, s)| derivative.value() * s)
            .sum();
        close(
            "NQS Taylor F",
            sample.current[row].coefficient(1),
            df,
            1e-10,
            1e-18,
        );
        close(
            "NQS Taylor Q",
            sample.charge[row].coefficient(1),
            dq,
            1e-10,
            1e-26,
        );
    }
    Ok(())
}

fn ac_elimination(model: &Bsim3V0InstanceSetup, voltage: [f64; 4]) -> TestResult {
    let equilibrium = point(model, voltage, 0.)?;
    let rate = equilibrium.conductance[4][4] / equilibrium.capacitance[4][4];
    for omega in [0., rate * 1e-3, rate, rate * 1e3] {
        let ac = model.ac_admittance(voltage, omega)?;
        // Explicit complex Schur complement of the augmented physical
        // matrix, without calling the production elimination helper.
        let rr = equilibrium.conductance[4][4];
        let ri = omega * equilibrium.capacitance[4][4];
        let norm = rr.mul_add(rr, ri * ri);
        for i in 0..4 {
            for j in 0..4 {
                let left = equilibrium.conductance[i][4];
                let right = omega * equilibrium.capacitance[4][j];
                let product = left * right;
                let re = equilibrium.conductance[i][j] - product * ri / norm;
                let im = omega.mul_add(equilibrium.capacitance[i][j], -(product * rr / norm));
                close("AC Schur real", ac.real[i][j], re, 1e-13, 1e-16);
                close("AC Schur imag", ac.imaginary[i][j], im, 1e-13, 1e-16);
            }
        }
    }
    Ok(())
}

#[test]
fn augmented_nqs_derivatives_taylor_and_ac() -> TestResult {
    for polarity in ["nmos", "pmos"] {
        let sign = if polarity == "nmos" { 1. } else { -1. };
        let model = fixture(&format!(
            "m {polarity} 1\nm k1 .55\nm k2 -.03\nm vth0 {}\nm capmod 2\nm alpha0 2e-6\ni nqsmod 1\ni l 8e-7\ni w 2e-6\ni m 3\n",
            sign * 0.65
        ))?;
        for vd in [0.8, -0.4] {
            let voltage = [vd, 1.8, 0., -0.2].map(|v| sign * v);
            let coords = [voltage[0], voltage[1], voltage[2], voltage[3], sign * 1e-6];
            augmented_derivatives(&model, coords)?;
            series_derivatives(&model, coords)?;
            ac_elimination(&model, voltage)?;
        }
    }
    let disabled = fixture("m xpart -1\ni nqsmod 1\n")?;
    assert!(!disabled.nqs_enabled());
    assert!(point(&disabled, [0., 1., 0., 0.], 0.).is_err());
    Ok(())
}
