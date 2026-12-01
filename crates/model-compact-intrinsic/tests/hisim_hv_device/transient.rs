//! Native accepted-time-grid transient witness for F + dQ/dt.
use super::{TestResult, prepare};
use model_compact_intrinsic::HiSimHvNode;

const REFERENCE: &str = include_str!("../fixtures/hisim-hv-device-transient-ngspice47.txt");
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct Key {
    family: i32,
    polarity: i32,
    temp: u64,
    card: usize,
    reverse: bool,
}
struct Sample {
    key: Key,
    previous_time: f64,
    time: f64,
    previous: Vec<f64>,
    coordinates: Vec<f64>,
    currents: Vec<f64>,
}

fn samples() -> TestResult<Vec<Sample>> {
    REFERENCE
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|line| {
            let mut f = line.split_whitespace();
            let mut field = || f.next().ok_or("short transient reference");
            let key = Key {
                family: field()?.parse()?,
                polarity: field()?.parse()?,
                temp: (field()?.parse::<f64>()? + 273.15).to_bits(),
                card: field()?.parse()?,
                reverse: field()?.parse::<u8>()? != 0,
            };
            let n = field()?.parse::<usize>()?;
            let ports = field()?.parse::<usize>()?;
            let previous_time = field()?.parse()?;
            let time = field()?.parse()?;
            let values = f.map(str::parse::<f64>).collect::<Result<Vec<_>, _>>()?;
            if values.len() != 2 * n + ports {
                return Err("invalid transient row".into());
            }
            Ok(Sample {
                key,
                previous_time,
                time,
                previous: values[..n].to_vec(),
                coordinates: values[n..2 * n].to_vec(),
                currents: values[2 * n..].to_vec(),
            })
        })
        .collect()
}

#[test]
fn native_backward_euler_residuals() -> TestResult {
    let samples = samples()?;
    let mut groups = 0;
    let mut steps = 0;
    let mut failures = [0; 6];
    let mut max_error = [0_f64; 6];
    let mut max_rel = [0_f64; 6];
    let mut state_defect = [0_f64; 6];
    let mut state_failures = [0; 6];
    let mut state_ratio = [0_f64; 6];
    for group in samples.chunk_by(|a, b| a.key == b.key) {
        let first = &group[0];
        let key = first.key;
        let temp = f64::from_bits(key.temp);
        let device = prepare(key.family, key.polarity, key.card)?;
        assert_eq!(device.nodes().len(), first.coordinates.len());
        for sample in group {
            let previous = device.evaluate(&sample.previous, temp)?;
            let dt = sample.time - sample.previous_time;
            assert!(dt > 0.);
            let point = device.evaluate(&sample.coordinates, temp)?;
            for (i, (row, last)) in point.rows().iter().zip(previous.rows()).enumerate() {
                let storage = (row.storage.value - last.storage.value) / dt;
                let actual = row.residual.value + storage;
                let expected = sample.currents.get(i).copied().unwrap_or(0.);
                let scale = row
                    .residual
                    .value
                    .abs()
                    .max(storage.abs())
                    .max(expected.abs());
                let roundoff =
                    64. * f64::EPSILON * row.storage.value.abs().max(last.storage.value.abs()) / dt;
                let tolerance = 5e-5f64.mul_add(scale, 1e-11 + roundoff);
                let error = (actual - expected).abs();
                if matches!(
                    device.nodes()[i],
                    HiSimHvNode::InversionCharge | HiSimHvNode::BulkCharge
                ) {
                    // The state equation is affine in its own coordinate.
                    // This is the exact charge correction required by BE,
                    // not a current tolerance on an arbitrarily stiff row.
                    let diagonal = row.residual.gradient[i] + row.storage.gradient[i] / dt;
                    let defect = error / diagonal.abs();
                    state_defect[key.card] = state_defect[key.card].max(defect);
                    assert!(sample.currents.get(i).is_none());
                    let charge_tolerance = 2e-7f64.mul_add(sample.coordinates[i].abs(), 1e-25);
                    state_ratio[key.card] = state_ratio[key.card].max(defect / charge_tolerance);
                    if defect > charge_tolerance {
                        state_failures[key.card] += 1;
                    }
                    continue;
                }
                if error > tolerance {
                    failures[key.card] += 1;
                    let ratio = error / tolerance;
                    if failures[key.card] <= 6 || ratio > max_rel[key.card] {
                        eprintln!(
                            "{key:?} t={:e} dt={dt:e} {:?}: actual={actual:e} expected={expected:e} F={:e} dQdt={storage:e} tolerance={tolerance:e}",
                            sample.time,
                            device.nodes()[i],
                            row.residual.value
                        );
                    }
                }
                max_error[key.card] = max_error[key.card].max(error);
                max_rel[key.card] = max_rel[key.card].max(error / tolerance);
            }
            steps += 1;
        }
        groups += 1;
    }
    eprintln!(
        "transient groups {groups} steps {steps} failures {failures:?} max_error {max_error:?} max_ratio {max_rel:?} state_defect {state_defect:?} state_failures {state_failures:?} state_ratio {state_ratio:?}"
    );
    assert_eq!(groups, 72);
    assert_eq!(steps, 9216);
    assert_eq!(failures, [0; 6]);
    assert_eq!(state_failures, [0; 6]);
    Ok(())
}
