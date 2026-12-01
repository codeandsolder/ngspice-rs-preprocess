//! Source-selected v3.2.4 witnesses, using independently generated native data
//! only where explicit source and native physical policies coincide.
use super::{HspiceBsim3Artifact, SourceBsim3Model, close, compile, model, options, sample};
use anyhow::{Context, Result};
use model_kernel_api::{PointBuffer, ac::AcPoint};

#[test]
fn v324_source_matches_independent_native_dc_witnesses() -> Result<()> {
    let source = include_str!("../../../model-compact-intrinsic/tests/fixtures/bsim3v32-dc.tsv");
    let mut count = 0;
    for row in source.lines().filter(|row| row.starts_with("3.2.4 ")) {
        let mut fields = row.split_whitespace().skip(1);
        let sign: f64 = fields.next().context("sign")?.parse()?;
        let temp: f64 = fields.next().context("temperature")?.parse()?;
        let case: usize = fields.next().context("case")?.parse()?;
        let data = fields
            .map(str::parse::<f64>)
            .collect::<std::result::Result<Vec<_>, _>>()?;
        assert_eq!(data.len(), 18);
        let (length, width, lmlt, mobility, rdsw, lint, shift) = [
            (1e-6, 5e-6, 1., 1, 0., 0., 0.),
            (0.6e-6, 2e-6, 1.2, 2, 150., 1e-8, 0.02),
            (2e-6, 8e-6, 0.8, 3, 80., 2e-8, -0.02),
        ][case];
        let polarity = if sign > 0. { "NMOS" } else { "PMOS" };
        let mut card = model(&format!(
            ".model m {polarity} LEVEL=53 VERSION=3.24 ACM=10 TNOM=27 VTH0={} K1=0.5 K2=-0.02 TOX=8n MOBMOD={mobility} RDSW={rdsw} LMLT={lmlt} LINT={lint:e} WINT=10n DLC=20n DWC=15n LVTH0=0.03 WVTH0=-0.02 PVTH0=0.004 ALPHA0=1e-8 BETA0=0.1 JS=1e-4 JSW=2e-9 IJTH=1e-5",
            sign * 0.6
        ))?;
        let occurrence = compile(
            &mut card,
            &format!(
                "L={length:e} W={width:e} AD=2p AS=3p PD=7u PS=9u NRD=0 NRS=0 M=2 DELVTO={} MULU0=0.9",
                shift * sign
            ),
            options(1., temp + 273.15),
        )?;
        let voltage = [sign * data[0], sign * data[1], 0., sign * data[2]];
        let observed = sample(&occurrence, temp + 273.15, &voltage)?;
        for (actual, expected) in observed[..4].iter().zip(&data[13..17]) {
            assert!(
                (actual - expected).abs()
                    <= 3e-8_f64.mul_add(actual.abs().max(expected.abs()), 5e-17),
                "{row}: {actual:.17e} != {expected:.17e}"
            );
        }
        let physical_length = occurrence
            .artifact
            .descriptor()
            .parameters
            .iter()
            .find(|slot| slot.name == "l")
            .context("missing physical length")?
            .default;
        close(physical_length, length * lmlt, 1e-14, 0.);
        // Unlike native readback, the source geometry is transformed once.
        close(physical_length * lmlt, data[17], 1e-14, 0.);
        count += 1;
    }
    assert_eq!(count, 144);
    Ok(())
}

fn v324_charge_card(sign: f64, capmod: i32, xpart: f64, nqs: i32) -> Result<SourceBsim3Model> {
    let polarity = if sign > 0. { "NMOS" } else { "PMOS" };
    model(&format!(
        ".model m {polarity} LEVEL=53 VERSION=3.24 ACM=10 TNOM=27 VTH0={} K1=0.5 K2=-0.02 TOX=8n CAPMOD={capmod} XPART={xpart} NQSMOD={nqs} ALPHA0=1e-8 BETA0=0.1 CGSO=3e-10 CGDO=2e-10 CGSL=1e-10 CGDL=2e-10 JS=1e-4 CJ=5e-4 CJSW=1e-10 CJSWG=2e-10",
        sign * 0.6
    ))
}

fn v324_charge_artifact(
    sign: f64,
    temp: f64,
    capmod: i32,
    xpart: f64,
    nqs: i32,
) -> Result<HspiceBsim3Artifact> {
    compile(
        &mut v324_charge_card(sign, capmod, xpart, nqs)?,
        "L=1u W=5u AD=2p AS=3p PD=7u PS=9u NRD=0 NRS=0 M=2",
        options(1., temp + 273.15),
    )
}

#[test]
fn v324_source_matches_native_charge_and_independent_ac_derivatives() -> Result<()> {
    let mut count = 0;
    for row in include_str!("../../../model-compact-intrinsic/tests/fixtures/bsim3v32-cv.tsv")
        .lines()
        .filter(|row| row.starts_with("3.2.4 "))
    {
        let mut fields = row.split_whitespace().skip(1);
        let sign: f64 = fields.next().context("sign")?.parse()?;
        let temp: f64 = fields.next().context("temperature")?.parse()?;
        let capmod: i32 = fields.next().context("capmod")?.parse()?;
        let xpart: f64 = fields.next().context("xpart")?.parse()?;
        let numbers = fields
            .map(str::parse::<f64>)
            .collect::<std::result::Result<Vec<_>, _>>()?;
        assert_eq!(numbers.len(), 39);
        let device = v324_charge_artifact(sign, temp, capmod, xpart, 0)?;
        let voltage = [sign * numbers[0], sign * numbers[1], 0., sign * numbers[2]];
        let observed = sample(&device, temp + 273.15, &voltage)?;
        for (index, actual) in observed[4..8].iter().chain(&observed[24..]).enumerate() {
            let native_linear_column =
                index >= 4 && capmod == 1 && numbers[0] == 0. && index.is_multiple_of(2);
            let expected = numbers[3
                + index
                + if index < 4 || native_linear_column {
                    0
                } else {
                    16
                }];
            let relative = if index < 4 || native_linear_column {
                2e-8_f64
            } else {
                3e-6_f64
            };
            assert!(
                (actual - expected).abs()
                    <= relative.mul_add(actual.abs().max(expected.abs()), 1e-22),
                "{row}, index {index}: {actual:.17e} != {expected:.17e}"
            );
        }
        count += 1;
    }
    assert_eq!(count, 576);
    Ok(())
}

const NQS_AC: &str =
    include_str!("../../../model-compact-intrinsic/tests/fixtures/bsim3v32-nqs-ac.tsv");
const NQS_DERIVATIVES: &str =
    include_str!("../../../model-compact-intrinsic/tests/fixtures/bsim3v32-nqs-derivatives.tsv");
const NQS_TRANSIENT: &str =
    include_str!("../../../model-compact-intrinsic/tests/fixtures/bsim3v32-nqs-transient.tsv");

fn rows(source: &str) -> impl Iterator<Item = &str> {
    source.lines().filter(|row| row.starts_with("3.2.4 "))
}

fn numeric_fields(row: &str, skip: usize) -> Result<Vec<f64>> {
    Ok(row
        .split_whitespace()
        .skip(skip)
        .map(str::parse)
        .collect::<std::result::Result<_, _>>()?)
}

#[derive(Clone, Copy)]
struct Relaxation {
    rate: f64,
    partition: f64,
    signal: f64,
}

fn native_relaxation(row: &str) -> Result<Option<Relaxation>> {
    let v = numeric_fields(row, 9)?;
    let [frequency, data @ ..] = v.as_slice() else {
        anyhow::bail!("missing native AC frequency")
    };
    assert_eq!(data.len(), 18);
    let signal = data[8].abs();
    let gate = data[12] - data[2];
    Ok((signal > 1e-20 && gate.abs() > 1e-18).then(|| Relaxation {
        rate: std::f64::consts::TAU * frequency * data[9] / data[8],
        partition: (data[0] - data[10]) / gate,
        signal,
    }))
}

struct Admittance<'a> {
    real: &'a [f64; 25],
    imaginary: &'a [f64; 25],
}

impl Admittance<'_> {
    fn terminal_response(&self, terminal: usize, column: usize) -> [f64; 2] {
        let Self { real, imaginary } = self;
        let pole = [real[24], imaginary[24]];
        let denominator = pole[0].mul_add(pole[0], pole[1] * pole[1]);
        let right = [real[20 + column], imaginary[20 + column]];
        let left = [real[terminal * 5 + 4], imaginary[terminal * 5 + 4]];
        let product = [
            left[0].mul_add(right[0], -left[1] * right[1]),
            left[0].mul_add(right[1], left[1] * right[0]),
        ];
        let entry = terminal * 5 + column;
        [
            real[entry] - product[0].mul_add(pole[0], product[1] * pole[1]) / denominator,
            imaginary[entry] - product[1].mul_add(pole[0], -product[0] * pole[1]) / denominator,
        ]
    }
}

fn expected_response(
    terminal: usize,
    omega: f64,
    data: &[f64],
    reference: &[f64],
    native: Option<&Relaxation>,
) -> [f64; 2] {
    use model_compact_intrinsic::bsim3v33::NQS_STATE_SCALE;
    native.map_or_else(
        || [data[2 * terminal], data[2 * terminal + 1]],
        |native| {
            // Correct the historical native analytic gradient using
            // independent perturbed-charge derivatives.
            let x = omega / native.rate;
            let gradient = reference[0] / (2. * NQS_STATE_SCALE);
            let denom = x.mul_add(x, 1.);
            let state = [gradient * x * x / denom, gradient * x / denom];
            let factor = [native.partition, -1., 1. - native.partition, 0.][terminal];
            let gain = factor * 2. * NQS_STATE_SCALE * native.rate;
            [
                gain.mul_add(state[0], data[10 + 2 * terminal]),
                gain.mul_add(state[1], omega * reference[1 + terminal]),
            ]
        },
    )
}

fn relaxation_witnesses() -> Result<std::collections::BTreeMap<Vec<&'static str>, Relaxation>> {
    use std::collections::BTreeMap;
    let mut relaxation = BTreeMap::<Vec<&str>, Relaxation>::new();
    for row in rows(NQS_AC) {
        let key = row.split_whitespace().take(8).collect::<Vec<_>>();
        if let Some(value) = native_relaxation(row)?
            && relaxation
                .get(&key)
                .is_none_or(|old| value.signal > old.signal)
        {
            relaxation.insert(key, value);
        }
    }
    Ok(relaxation)
}

fn physical_admittance(
    device: &HspiceBsim3Artifact,
    voltage: &[f64; 5],
    omega: f64,
) -> Result<([f64; 25], [f64; 25])> {
    let layout = &device.artifact.descriptor().residual;
    let ac = layout.admittance().context("AC pattern")?;
    let mut real_slots = vec![0.; ac.slots()];
    let mut imaginary_slots = vec![0.; ac.slots()];
    device.artifact.evaluate_ac(
        &device.prepared,
        voltage,
        omega,
        &mut AcPoint {
            real: &mut real_slots,
            imaginary: &mut imaginary_slots,
        },
    )?;
    let mut real = [0.; 25];
    let mut imaginary = [0.; 25];
    for (slot, (row, column)) in ac.coordinates().enumerate() {
        real[row * 5 + column] = real_slots[slot];
        imaginary[row * 5 + column] = imaginary_slots[slot];
    }
    Ok((real, imaginary))
}

#[test]
fn source_nqs_admittance_matches_independent_native_witnesses() -> Result<()> {
    use std::collections::BTreeMap;
    let relaxation = relaxation_witnesses()?;
    let derivatives = rows(NQS_DERIVATIVES)
        .map(|row| {
            Ok((
                row.split_whitespace().take(9).collect::<Vec<_>>(),
                numeric_fields(row, 9)?,
            ))
        })
        .collect::<Result<BTreeMap<_, _>>>()?;
    let mut count = 0;
    for row in rows(NQS_AC) {
        let mut fields = row.split_whitespace().skip(1);
        let sign: f64 = fields.next().context("sign")?.parse()?;
        let temp: f64 = fields.next().context("temp")?.parse()?;
        let capmod: i32 = fields.next().context("capmod")?.parse()?;
        let xpart: f64 = fields.next().context("xpart")?.parse()?;
        let vds: f64 = fields.next().context("vds")?.parse()?;
        let vgs: f64 = fields.next().context("vgs")?.parse()?;
        let vbs: f64 = fields.next().context("vbs")?.parse()?;
        let column: usize = fields.next().context("column")?.parse()?;
        let frequency: f64 = fields.next().context("frequency")?.parse()?;
        let data = fields
            .map(str::parse::<f64>)
            .collect::<std::result::Result<Vec<_>, _>>()?;
        assert_eq!(data.len(), 18);
        let device = v324_charge_artifact(sign, temp, capmod, xpart, 1)?;
        let voltage = [sign * vds, sign * vgs, 0., sign * vbs, 0.];
        assert_eq!(
            device.artifact.metadata(&device.prepared)?.deficit_row,
            Some(4)
        );
        let omega = std::f64::consts::TAU * frequency;
        let layout = &device.artifact.descriptor().residual;
        let mut buffer = PointBuffer::new(device.artifact.descriptor())?;
        let mut point = buffer.point();
        device
            .artifact
            .evaluate(&device.prepared, &voltage, &mut point)?;
        let key = row.split_whitespace().take(9).collect::<Vec<_>>();
        let reference = &derivatives[&key];
        close(
            -layout.capacitance().value(point.capacitance, 4, column)?,
            reference[0],
            3e-6,
            1e-22,
        );
        for (terminal, expected) in reference[1..].iter().enumerate() {
            close(
                layout
                    .capacitance()
                    .value(point.capacitance, terminal, column)?,
                *expected,
                3e-6,
                1e-22,
            );
        }
        let (real, imaginary) = physical_admittance(&device, &voltage, omega)?;
        let native = relaxation.get(&key[..8]);
        if let Some(native) = native {
            close(
                layout.conductance().value(point.conductance, 4, 4)?
                    / layout.capacitance().value(point.capacitance, 4, 4)?,
                native.rate,
                1e-6,
                1e-6,
            );
            close(
                layout.conductance().value(point.conductance, 0, 4)?
                    / layout.conductance().value(point.conductance, 4, 4)?,
                native.partition,
                1e-6,
                1e-7,
            );
        }
        let admittance = Admittance {
            real: &real,
            imaginary: &imaginary,
        };
        for terminal in 0..4 {
            let response = admittance.terminal_response(terminal, column);
            let expected = expected_response(terminal, omega, &data, reference, native);
            for (actual, expected) in response.into_iter().zip(expected) {
                assert!(
                    (actual - expected).abs()
                        <= 3e-6_f64.mul_add(actual.abs().max(expected.abs()), 1e-11),
                    "{row}: {actual:.17e} != {expected:.17e}"
                );
            }
        }
        count += 1;
    }
    assert_eq!(count, 2304);
    Ok(())
}

#[test]
fn source_nqs_transient_matches_independent_native_ramps() -> Result<()> {
    let rows = rows(NQS_TRANSIENT).collect::<Vec<_>>();
    assert_eq!(rows.len(), 672);
    for ramp in rows.as_chunks::<7>().0 {
        let mut fields = ramp[0].split_whitespace().skip(1);
        let sign: f64 = fields.next().context("sign")?.parse()?;
        let temp: f64 = fields.next().context("temp")?.parse()?;
        let capmod: i32 = fields.next().context("capmod")?.parse()?;
        let xpart: f64 = fields.next().context("xpart")?.parse()?;
        let device = v324_charge_artifact(sign, temp, capmod, xpart, 1)?;
        let initial = numeric_fields(ramp[0], 6)?;
        let voltage_at = |time: f64| -> [f64; 5] {
            std::array::from_fn(|i| {
                if i < 4 {
                    initial[5 + i].mul_add(time - initial[0], initial[1 + i])
                } else {
                    0.
                }
            })
        };
        let mut time = 0.;
        let mut state = 0.;
        let layout = &device.artifact.descriptor().residual;
        let mut buffer = PointBuffer::new(device.artifact.descriptor())?;
        let mut point = buffer.point();
        device
            .artifact
            .evaluate(&device.prepared, &voltage_at(0.), &mut point)?;
        let mut previous_q = point.charge[4];
        let mut previous_f = point.current[4];
        for row in ramp {
            let values = numeric_fields(row, 6)?;
            assert_eq!(values.len(), 14);
            loop {
                if time >= values[0] {
                    break;
                }
                let next = (time + 0.25e-12_f64).min(values[0]);
                anyhow::ensure!(next > time, "unrepresentable transient reference step");
                let half = (next - time) * 0.5;
                device
                    .artifact
                    .evaluate(&device.prepared, &voltage_at(next), &mut point)?;
                let conductance = layout.conductance().value(point.conductance, 4, 4)?;
                let capacitance = layout.capacitance().value(point.capacitance, 4, 4)?;
                state = half.mul_add(-previous_f, previous_q - point.charge[4])
                    / half.mul_add(conductance, capacitance);
                previous_q = capacitance.mul_add(state, point.charge[4]);
                previous_f = conductance * state;
                time = next;
            }
            close(state, values[9], 4e-4, 2e-10);
            let mut voltage = voltage_at(time);
            voltage[4] = state;
            device
                .artifact
                .evaluate(&device.prepared, &voltage, &mut point)?;
            for terminal in 0..4 {
                let mut current = point.current[terminal];
                for (column, &rate) in values[5..9].iter().enumerate() {
                    current = layout
                        .capacitance()
                        .value(point.capacitance, terminal, column)?
                        .mul_add(rate, current);
                }
                close(current, -values[10 + terminal], 4e-4, 2e-9);
            }
        }
    }
    Ok(())
}
