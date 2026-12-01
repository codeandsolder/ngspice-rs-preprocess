//! Independent native complex multiport response after elimination of hidden nodes.
use super::{TestResult, close, prepare, samples};
use model_compact_intrinsic::{HiSimHvDevicePoint, HiSimHvNode, PreparedHiSimHvDevice};
use std::collections::BTreeMap;

type Key = (i32, i32, u64, usize, bool, [u64; 3]);
type Matrix = Vec<Vec<f64>>;

fn solve(mut a: Matrix, mut b: Vec<f64>) -> Result<Vec<f64>, &'static str> {
    let n = b.len();
    for (row, rhs) in a.iter_mut().zip(&mut b) {
        let scale = row.iter().fold(0_f64, |m, x| m.max(x.abs()));
        if scale == 0. {
            return Err("zero hidden equation");
        }
        for x in row {
            *x /= scale;
        }
        *rhs /= scale;
    }
    for k in 0..n {
        let pivot = (k..n)
            .max_by(|&i, &j| a[i][k].abs().total_cmp(&a[j][k].abs()))
            .ok_or("missing pivot")?;
        a.swap(k, pivot);
        b.swap(k, pivot);
        if a[k][k].abs() < 1e-30 {
            return Err("singular hidden response");
        }
        for i in k + 1..n {
            let ratio = a[i][k] / a[k][k];
            for j in k + 1..n {
                a[i][j] = (-ratio).mul_add(a[k][j], a[i][j]);
            }
            b[i] = (-ratio).mul_add(b[k], b[i]);
        }
    }
    let mut x = vec![0.; n];
    for i in (0..n).rev() {
        x[i] = (i + 1..n).fold(b[i], |rhs, j| (-a[i][j]).mul_add(x[j], rhs)) / a[i][i];
    }
    Ok(x)
}

fn response(
    device: &PreparedHiSimHvDevice,
    values: &[f64],
    temperature: f64,
    omega: f64,
    ports: usize,
    excitation: usize,
) -> TestResult<Vec<[f64; 2]>> {
    let point = device.evaluate(values, temperature)?;
    let drive = |row: usize| {
        [
            point.rows()[row].residual.gradient[excitation],
            omega * point.rows()[row].storage.gradient[excitation],
        ]
    };
    response_to_residual(device, &point, omega, ports, drive)
}

/// Solve a complex linear perturbation with clamped external coordinates.
/// The drive is an independent residual perturbation, either a Jacobian
/// column from an excited terminal or a conservative current-noise pair.
pub fn response_to_residual(
    device: &PreparedHiSimHvDevice,
    point: &HiSimHvDevicePoint,
    omega: f64,
    ports: usize,
    drive: impl Fn(usize) -> [f64; 2],
) -> TestResult<Vec<[f64; 2]>> {
    let rows = point.rows();
    let hidden = rows.len() - ports;
    let scales: Vec<_> = device.nodes()[ports..]
        .iter()
        .map(|node| match node {
            HiSimHvNode::InversionCharge | HiSimHvNode::BulkCharge => 1e-12,
            _ => 1.,
        })
        .collect();
    let entry = |i: usize, j: usize| {
        [
            rows[i].residual.gradient[j],
            omega * rows[i].storage.gradient[j],
        ]
    };
    let mut a = vec![vec![0.; 2 * hidden]; 2 * hidden];
    let mut b = vec![0.; 2 * hidden];
    for i in 0..hidden {
        let [re, im] = drive(i + ports);
        b[i] = -re;
        b[i + hidden] = -im;
        for (j, scale) in scales.iter().enumerate() {
            let [re, im] = entry(i + ports, j + ports).map(|v| v * scale);
            a[i][j] = re;
            a[i][j + hidden] = -im;
            a[i + hidden][j] = im;
            a[i + hidden][j + hidden] = re;
        }
    }
    let x = solve(a, b)?;
    Ok((0..ports)
        .map(|i| {
            let [mut re, mut im] = drive(i);
            for (j, scale) in scales.iter().enumerate() {
                let [gr, gi] = entry(i, j + ports).map(|v| v * scale);
                re += gr.mul_add(x[j], -gi * x[j + hidden]);
                im += gr.mul_add(x[j + hidden], gi * x[j]);
            }
            [re, im]
        })
        .collect())
}

const RAW: &str = include_str!("../fixtures/hisim-hv-device-ac-ngspice47.txt");
const CORRECTED: &str = include_str!("../fixtures/hisim-hv-device-ac-corrected-ngspice47.txt");

// The independent reference correction is specific to the reverse external
// drain bias with substrate-dependent drift. All other cases still use
// untouched ngspice 47 output. No numerical tolerances are changed.
fn reverse_drift(line: &str) -> bool {
    let mut fields = line.split_whitespace();
    fields.nth(3) == Some("3") && fields.next() == Some("1")
}

#[test]
fn native_device_ac_multiport() -> TestResult {
    let raw = RAW.lines().filter(|l| !l.starts_with('#'));
    let corrected = CORRECTED.lines().filter(|l| !l.starts_with('#'));
    check_ac(
        raw.filter(|line| !reverse_drift(line))
            .chain(corrected.filter(|line| reverse_drift(line))),
        5760,
    )
}

#[test]
fn native_reverse_substrate_derivative_witness() -> TestResult {
    let raw = RAW
        .lines()
        .filter(|l| !l.starts_with('#') && l.split_whitespace().nth(3) == Some("3"));
    let corrected = CORRECTED.lines().filter(|l| !l.starts_with('#'));
    let mut changed = 0;
    let mut count = 0;
    for (a, b) in raw.zip(corrected) {
        let a = a.split_whitespace().collect::<Vec<_>>();
        let b = b.split_whitespace().collect::<Vec<_>>();
        assert_eq!(&a[..11], &b[..11]);
        let differs = a[11..].iter().zip(&b[11..]).try_fold(
            false,
            |differs, (a, b)| -> Result<bool, std::num::ParseFloatError> {
                Ok(differs || !close(a.parse()?, b.parse()?, 5e-6, 1e-12))
            },
        )?;
        if differs {
            assert_eq!(a[4], "1", "correction changed forward branch");
            changed += 1;
        }
        count += 1;
    }
    assert_eq!(count, 864);
    assert!(
        changed > 0,
        "native derivative correction must be observable"
    );
    Ok(())
}

fn check_ac<'a>(lines: impl Iterator<Item = &'a str>, expected_count: usize) -> TestResult {
    let samples = samples()?;
    let dc: BTreeMap<Key, _> = samples
        .iter()
        .map(|s| {
            (
                (
                    s.family,
                    s.polarity,
                    s.temperature.to_bits(),
                    s.card,
                    s.reverse,
                    s.bias.map(f64::to_bits),
                ),
                s,
            )
        })
        .collect();
    let mut devices = BTreeMap::new();
    let mut failures = [0; 6];
    let mut max_error = [0_f64; 6];
    let mut count = 0;
    for line in lines {
        let mut f = line.split_whitespace();
        let mut field = || f.next().ok_or("missing AC field");
        let family = field()?.parse()?;
        let polarity = field()?.parse()?;
        let temperature = field()?.parse::<f64>()? + 273.15;
        let card = field()?.parse::<usize>()?;
        let reverse = field()?.parse::<u8>()? != 0;
        let bias = [
            field()?.parse::<f64>()?,
            field()?.parse()?,
            field()?.parse()?,
        ];
        let frequency = field()?.parse::<f64>()?;
        let excitation = field()?.parse::<usize>()?;
        let ports = field()?.parse::<usize>()?;
        let expected = f.map(str::parse::<f64>).collect::<Result<Vec<_>, _>>()?;
        assert_eq!(expected.len(), 2 * ports);
        let sample = dc
            .get(&(
                family,
                polarity,
                temperature.to_bits(),
                card,
                reverse,
                bias.map(f64::to_bits),
            ))
            .ok_or("missing native DC point")?;
        let device = match devices.entry((family, polarity, card)) {
            std::collections::btree_map::Entry::Occupied(e) => e.into_mut(),
            std::collections::btree_map::Entry::Vacant(e) => {
                e.insert(prepare(family, polarity, card)?)
            }
        };
        let actual = response(
            device,
            &sample.values,
            temperature,
            std::f64::consts::TAU * frequency,
            ports,
            excitation,
        )?;
        for (i, (actual, expected)) in actual
            .into_iter()
            .zip(expected.as_chunks::<2>().0)
            .enumerate()
        {
            for (part, (a, b)) in actual.into_iter().zip(expected.iter().copied()).enumerate() {
                if !close(a, b, 5e-6, 1e-12) {
                    failures[card] += 1;
                    let error = (a - b).abs();
                    if failures[card] <= 5 || error > max_error[card] {
                        eprintln!(
                            "family {family} pol {polarity} card {card} reverse {reverse} bias {bias:?} freq {frequency:e} input {excitation} output {i} part {part}: {a:e} != {b:e}"
                        );
                    }
                    max_error[card] = max_error[card].max(error);
                }
            }
        }
        count += 1;
    }
    eprintln!("native AC {count} excitations, failures {failures:?}, max errors {max_error:?}");
    assert_eq!(count, expected_count);
    assert_eq!(failures, [0; 6]);
    Ok(())
}
