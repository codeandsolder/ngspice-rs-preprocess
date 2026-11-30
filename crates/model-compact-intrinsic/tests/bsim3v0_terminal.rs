mod bsim3v0_common;
use bsim3v0_common::fixture;
use model_compact_intrinsic::{
    MosPolarity,
    bsim3v0::{Bsim3V0Bias, Bsim3V0InstanceSetup, Bsim3V0TerminalSample},
};
use model_kernel_api::taylor::GuardRecorder;

type TestResult = Result<(), Box<dyn std::error::Error>>;

fn close(name: &str, actual: f64, expected: f64, rel: f64, abs: f64) {
    let tolerance = rel.mul_add(actual.abs().max(expected.abs()), abs);
    assert!(
        (actual - expected).abs() <= tolerance,
        "{name}: expected {expected:.17e}, actual {actual:.17e}, tolerance {tolerance:.17e}"
    );
}

fn noise_fixture(reference: &str) -> TestResult {
    let (inputs, output) = reference.split_once("\n--\n").ok_or("fixture")?;
    let instance = fixture(inputs)?;
    let mut count = 0;
    for line in output.lines().filter(|line| !line.starts_with('#')) {
        let values: Vec<f64> = line
            .split_whitespace()
            .map(str::parse)
            .collect::<Result<_, _>>()?;
        let [vds, vgs, vbs, frequency, rd, rs, id, flicker, total]: [f64; 9] =
            values.try_into().map_err(|_| "invalid row width")?;
        let bias = Bsim3V0Bias { vds, vgs, vbs };
        let noise = instance.noise_densities(bias)?;
        let thermal = 4. * 1.380_648_52e-23 * instance.temperature;
        let [a, b, c] = noise.flicker_factors;
        let observed = [
            thermal * noise.drain_conductance,
            thermal * noise.source_conductance,
            thermal * noise.channel,
            noise.flicker_numerator / (frequency.powf(noise.flicker_exponent) * a * b * c),
        ];
        for (i, (actual, expected)) in observed.into_iter().zip([rd, rs, id, flicker]).enumerate() {
            close(
                &format!("{inputs}\n{bias:?} {frequency} source {i}"),
                actual,
                expected,
                3e-7,
                1e-44,
            );
        }
        close("total", observed.iter().sum(), total, 3e-7, 1e-44);
        count += 1;
    }
    assert_eq!(count, 30);
    Ok(())
}

#[test]
fn native_noise_source_densities() -> TestResult {
    for case in [
        include_str!("fixtures/bsim3v0/basic-nmos-noise.txt"),
        include_str!("fixtures/bsim3v0/basic-pmos-noise.txt"),
        include_str!("fixtures/bsim3v0/basic-zero-noise.txt"),
        include_str!("fixtures/bsim3v0/physical-nmos-noise.txt"),
        include_str!("fixtures/bsim3v0/physical-pmos-noise.txt"),
        include_str!("fixtures/bsim3v0/physical-cold-noise.txt"),
    ] {
        noise_fixture(case)?;
    }
    Ok(())
}

fn evaluate(
    model: &Bsim3V0InstanceSetup,
    voltage: [f64; 4],
) -> Result<Bsim3V0TerminalSample, model_compact_intrinsic::ModelError> {
    model.terminal_sample(voltage, &mut GuardRecorder::disabled())
}

fn conservation(sample: &Bsim3V0TerminalSample) -> TestResult {
    let point = &sample.terminal;
    let storage = point.storage.as_ref().ok_or("storage")?;
    let current_scale = point.current.iter().map(|v| v.abs()).sum::<f64>();
    let charge_scale = storage.charge.iter().map(|v| v.abs()).sum::<f64>();
    close(
        "KCL",
        point.current.iter().sum(),
        0.,
        0.,
        64. * f64::EPSILON * current_scale,
    );
    close(
        "charge sum",
        storage.charge.iter().sum(),
        0.,
        0.,
        64. * f64::EPSILON * charge_scale,
    );
    for matrix in [&point.conductance, &storage.capacitance] {
        let scale = matrix.iter().flatten().map(|v| v.abs()).sum::<f64>();
        for row in matrix {
            close(
                "gauge",
                row.iter().sum(),
                0.,
                0.,
                64. * f64::EPSILON * scale,
            );
        }
        for column in 0..4 {
            close(
                "conservation",
                matrix.iter().map(|row| row[column]).sum(),
                0.,
                0.,
                64. * f64::EPSILON * scale,
            );
        }
    }
    Ok(())
}

#[test]
fn native_terminal_redistribution_and_physical_jacobian() -> TestResult {
    for reference in [
        include_str!("fixtures/bsim3v0/nmos-terminal.txt"),
        include_str!("fixtures/bsim3v0/pmos-terminal.txt"),
    ] {
        let (inputs, output) = reference.split_once("\n--\n").ok_or("fixture")?;
        let model = fixture(inputs)?;
        let sign = if model.polarity == MosPolarity::Nmos {
            1.
        } else {
            -1.
        };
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
                id,
                ig,
                is,
                ib,
                stamped_substrate,
                exact_substrate,
                excess_source_current,
            ]: [f64; 10] = values.try_into().map_err(|_| "row width")?;
            let voltage = [vd + 0.17, vg + 0.17, 0.17, vb + 0.17].map(|v| v * sign);
            let sample = evaluate(&model, voltage)?;
            // The native SPdp stamp contains +gbd in addition to the correct
            // channel and substrate terms. Verify the resulting KCL defect
            // independently, then remove this spurious source current.
            close(
                "native KCL defect",
                id + ig + is + ib,
                excess_source_current,
                1e-8,
                64. * f64::EPSILON * (id.abs() + is.abs() + ib.abs()),
            );
            let mut reference = [id, ig, is - excess_source_current, ib];
            // C stores Isub - Gbb*Vbseff - ... then stamps against VBS.
            // Remove the independently measured intercept discrepancy
            // on the actual source-side branch, not the later v3.3 drain.
            let low = if vd < 0. { 0 } else { 2 };
            let correction = sign * model.multiplier * (exact_substrate - stamped_substrate);
            reference[low] += correction;
            reference[3] -= correction;
            for (row, (actual, expected)) in
                sample.terminal.current.iter().zip(reference).enumerate()
            {
                close(
                    &format!("{inputs}\n{voltage:?} current row {row}"),
                    *actual,
                    expected,
                    2e-8,
                    1e-17,
                );
            }
            conservation(&sample)?;
            // Differentiate the actual conserved physical residual, including
            // Isub, rather than the native incomplete AC/Newton matrices.
            let step = 1e-5;
            for column in 0..4 {
                let mut lower = voltage;
                let mut upper = voltage;
                let mut lower_half = voltage;
                let mut upper_half = voltage;
                lower[column] -= step;
                upper[column] += step;
                lower_half[column] -= step * 0.5;
                upper_half[column] += step * 0.5;
                let low = evaluate(&model, lower)?.terminal;
                let high = evaluate(&model, upper)?.terminal;
                let low_half = evaluate(&model, lower_half)?.terminal;
                let high_half = evaluate(&model, upper_half)?.terminal;
                let low_half_storage = low_half.storage.ok_or("low half storage")?;
                let high_half_storage = high_half.storage.ok_or("high half storage")?;
                let low_storage = low.storage.ok_or("low storage")?;
                let high_storage = high.storage.ok_or("high storage")?;
                let storage = sample.terminal.storage.as_ref().ok_or("storage")?;
                for row in 0..4 {
                    // Richardson extrapolation suppresses the leading O(h²)
                    // central-difference error. Account for subtraction
                    // roundoff using the actual terminal-current scale.
                    let di_coarse = (high.current[row] - low.current[row]) / (2. * step);
                    let di_fine = (high_half.current[row] - low_half.current[row]) / step;
                    let di = 4.0_f64.mul_add(di_fine, -di_coarse) / 3.;
                    let dq_coarse =
                        (high_storage.charge[row] - low_storage.charge[row]) / (2. * step);
                    let dq_fine =
                        (high_half_storage.charge[row] - low_half_storage.charge[row]) / step;
                    let dq = 4.0_f64.mul_add(dq_fine, -dq_coarse) / 3.;
                    let roundoff_i =
                        64. * f64::EPSILON * high.current[row].abs().max(low.current[row].abs())
                            / step;
                    let roundoff_q = 64.
                        * f64::EPSILON
                        * high_storage.charge[row]
                            .abs()
                            .max(low_storage.charge[row].abs())
                        / step;
                    close(
                        &format!("current partial {voltage:?} [{row},{column}]"),
                        sample.terminal.conductance[row][column],
                        di,
                        3e-5,
                        1e-17 + roundoff_i,
                    );
                    close(
                        &format!("charge partial {voltage:?} [{row},{column}]"),
                        storage.capacitance[row][column],
                        dq,
                        3e-5,
                        1e-22 + roundoff_q,
                    );
                }
            }
            count += 1;
        }
        assert_eq!(count, 36);
    }
    Ok(())
}
