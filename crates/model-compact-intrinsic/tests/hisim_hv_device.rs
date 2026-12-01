//! Native whole-device DC comparison at independently solved trial coordinates.
use model_compact_intrinsic::{
    BoundParameters, HISIM_HV_MAX_COORDINATES, HiSimHvNode, HiSimHvOptionalTerminal, ModelVariant,
    ParameterScope, ParameterType, ParameterValue, PreparedHiSimHvDevice, prepare_hisim_hv_device,
    prepare_hisim_hv_instance, prepare_hisim_hv_model,
};
use std::sync::Arc;

type TestResult<T = ()> = Result<T, Box<dyn std::error::Error>>;
const REFERENCE: &str = include_str!("fixtures/hisim-hv-device-ngspice47.txt");

fn recipe(
    family: i32,
    polarity: i32,
    card: usize,
) -> TestResult<(
    Arc<model_compact_intrinsic::PreparedHiSimHvModel>,
    model_compact_intrinsic::HiSimHvInstanceInput,
)> {
    let variant = if family == 1 {
        ModelVariant::HiSimHv1
    } else {
        ModelVariant::HiSimHv2
    };
    let mut raw = BoundParameters::bind(
        variant,
        ParameterScope::Model,
        [(
            if polarity == 1 { "nmos" } else { "pmos" },
            ParameterValue::Flag(true),
        )],
    )?;
    if family == 2 {
        raw.assign("cordrift", ParameterValue::Integer(0))?;
    }
    let prefix = format!("# card {card} ");
    let params = REFERENCE
        .lines()
        .find_map(|line| line.strip_prefix(&prefix))
        .ok_or("missing fixture card")?;
    for field in params.split_whitespace() {
        let (name, value) = field.split_once('=').ok_or("invalid fixture card")?;
        let spec = variant
            .parameter(ParameterScope::Model, name)
            .ok_or("unknown fixture parameter")?;
        let value = match spec.kind {
            ParameterType::Integer => ParameterValue::Integer(value.parse()?),
            ParameterType::Real => ParameterValue::Real(value.parse()?),
            _ => return Err("unsupported fixture parameter".into()),
        };
        raw.assign(name, value)?;
    }
    let model = Arc::new(prepare_hisim_hv_model(&raw)?);
    let raw = BoundParameters::bind(
        variant,
        ParameterScope::Instance,
        [
            ("l", 3e-6),
            ("w", 30e-6),
            ("m", 2.),
            ("nf", 2.),
            ("nrd", 2.),
            ("nrs", 1.),
            ("ad", 30e-12),
            ("as", 20e-12),
            ("pd", 20e-6),
            ("ps", 15e-6),
            ("ldrift1", 1.2e-6),
            ("ldrift2", 1.5e-6),
            ("ldrift1s", 0.8e-6),
            ("ldrift2s", 1.1e-6),
        ]
        .map(|(name, value)| (name, ParameterValue::Real(value))),
    )?;
    let fifth = if matches!(card, 2 | 3) {
        HiSimHvOptionalTerminal::Connected
    } else {
        HiSimHvOptionalTerminal::Absent
    };
    let sixth = if card == 3 {
        HiSimHvOptionalTerminal::Connected
    } else {
        HiSimHvOptionalTerminal::Absent
    };
    Ok((
        model,
        model_compact_intrinsic::HiSimHvInstanceInput {
            parameters: raw,
            fifth,
            sixth,
        },
    ))
}

fn prepare(family: i32, polarity: i32, card: usize) -> TestResult<PreparedHiSimHvDevice> {
    let (model, input) = recipe(family, polarity, card)?;
    let instance = prepare_hisim_hv_instance(&model, &input.parameters)?;
    Ok(prepare_hisim_hv_device(
        model,
        instance,
        input.fifth,
        input.sixth,
    )?)
}

struct Sample {
    family: i32,
    polarity: i32,
    temperature: f64,
    card: usize,
    reverse: bool,
    bias: [f64; 3],
    values: Vec<f64>,
    expected: Vec<f64>,
}

fn samples() -> Result<Vec<Sample>, Box<dyn std::error::Error>> {
    REFERENCE
        .lines()
        .filter(|line| !line.starts_with('#'))
        .map(|line| {
            let mut f = line.split_whitespace();
            let mut field = || f.next().ok_or("short reference row");
            let family = field()?.parse()?;
            let polarity = field()?.parse()?;
            let temperature = field()?.parse::<f64>()? + 273.15;
            let card = field()?.parse()?;
            let reverse = field()?.parse::<u8>()? != 0;
            let bias = [field()?.parse()?, field()?.parse()?, field()?.parse()?];
            let count = field()?.parse::<usize>()?;
            let currents = field()?.parse::<usize>()?;
            let numbers = f.map(str::parse::<f64>).collect::<Result<Vec<_>, _>>()?;
            if numbers.len() != count + currents {
                return Err("invalid reference count".into());
            }
            Ok(Sample {
                family,
                polarity,
                temperature,
                card,
                reverse,
                bias,
                values: numbers[..count].to_vec(),
                expected: numbers[count..].to_vec(),
            })
        })
        .collect()
}

fn is_electrical(node: HiSimHvNode, temperature: Option<HiSimHvNode>) -> bool {
    temperature != Some(node)
        && !matches!(node, HiSimHvNode::InversionCharge | HiSimHvNode::BulkCharge)
}

fn close(a: f64, b: f64, relative: f64, absolute: f64) -> bool {
    (a - b).abs() <= relative.mul_add(a.abs().max(b.abs()), absolute)
}

#[test]
fn native_dc_equations() -> TestResult {
    let samples = samples()?;
    let mut count = 0;
    let mut failures = [0; 6];
    let mut maximum = [0_f64; 6];
    let mut examples = [0; 6];
    let mut max_state_error = 0_f64;
    let mut max_state_residual = 0_f64;
    for sample in &samples {
        let device = prepare(sample.family, sample.polarity, sample.card)?;
        assert_eq!(
            device.nodes().len(),
            sample.values.len(),
            "card {}",
            sample.card
        );
        let point = device.evaluate(&sample.values, sample.temperature)?;
        let scale = sample
            .expected
            .iter()
            .take(4)
            .map(|v| v.abs())
            .fold(0., f64::max);
        for (index, (&node, row)) in device.nodes().iter().zip(point.rows()).enumerate() {
            if matches!(node, HiSimHvNode::InversionCharge | HiSimHvNode::BulkCharge) {
                // DC equilibrium is a charge equality, not electrical KCL.
                // Recover the target from the exact relaxation residual and
                // its charge-state diagonal (1/tau), and use the established
                // native channel-charge criterion in coulombs.
                let error = row.residual.value / row.residual.gradient[index];
                let native = sample.values[index];
                let target = native - error;
                max_state_error = max_state_error.max(error.abs());
                max_state_residual = max_state_residual.max(row.residual.value.abs());
                if !close(native, target, 2e-7, 1e-25) {
                    failures[sample.card] += 1;
                    if examples[sample.card] < 8 {
                        eprintln!(
                            "NQS target family {} pol {} card {} bias {:?} node {node:?}: {target:e} != {native:e}, charge error {error:e}",
                            sample.family, sample.polarity, sample.card, sample.bias
                        );
                        examples[sample.card] += 1;
                    }
                }
                continue;
            }
            let expected = sample.expected.get(index).copied().unwrap_or(0.);
            let actual = row.residual.value;
            let hidden = index >= sample.expected.len();
            let abs = if hidden {
                2e-6f64.mul_add(scale, 2e-15)
            } else if device.topology().temperature == Some(node) {
                1e-12
            } else {
                2e-15
            };
            if !close(actual, expected, 2e-6, abs) {
                failures[sample.card] += 1;
                maximum[sample.card] = maximum[sample.card].max((actual - expected).abs());
                if examples[sample.card] < 8 {
                    eprintln!(
                        "family {} pol {} card {} reverse {} bias {:?} node {node:?}: {actual:e} != {expected:e} diff {:e}",
                        sample.family,
                        sample.polarity,
                        sample.card,
                        sample.reverse,
                        sample.bias,
                        (actual - expected).abs()
                    );
                    examples[sample.card] += 1;
                }
            }
        }
        let electrical = || {
            device
                .nodes()
                .iter()
                .zip(point.rows())
                .filter(|(node, _)| is_electrical(**node, device.topology().temperature))
        };
        let current = electrical().map(|(_, r)| r.residual.value).sum::<f64>();
        let charge = electrical().map(|(_, r)| r.storage.value).sum::<f64>();
        assert!(current.abs() <= 1e-12f64.mul_add(scale.max(1e-20), 1e-16));
        assert!(charge.abs() <= 1e-26);
        count += 1;
    }
    eprintln!(
        "native DC {count} points; failures {failures:?}; maximum absolute residual errors {maximum:?}"
    );
    eprintln!(
        "NQS max equilibrium charge error {max_state_error:e} C; max relaxation residual {max_state_residual:e} A"
    );
    assert_eq!(failures, [0; 6]);
    assert_eq!(count, 928);
    Ok(())
}

#[test]
fn independent_full_coordinate_derivatives() -> TestResult {
    let mut count = 0;
    let mut failures = [0; 6];
    let mut examples = [0; 6];
    for sample in samples()?
        .iter()
        .filter(|s| s.bias.map(f64::to_bits) == [5_f64, 2., -0.5].map(f64::to_bits))
    {
        let device = prepare(sample.family, sample.polarity, sample.card)?;
        let point = device.evaluate(&sample.values, sample.temperature)?;
        for (column, &node) in device.nodes().iter().enumerate() {
            let step = match node {
                HiSimHvNode::InversionCharge | HiSimHvNode::BulkCharge => 1e-18,
                _ if device.topology().temperature == Some(node) => 1e-3,
                _ => 1e-5,
            };
            let mut plus = sample.values.clone();
            let mut minus = sample.values.clone();
            plus[column] += step;
            minus[column] -= step;
            let up = device.evaluate(&plus, sample.temperature)?;
            let down = device.evaluate(&minus, sample.temperature)?;
            for (row, (value, (a, b))) in point
                .rows()
                .iter()
                .zip(up.rows().iter().zip(down.rows()))
                .enumerate()
            {
                for (name, actual, expected, abs) in [
                    (
                        "F",
                        value.residual.gradient[column],
                        (a.residual.value - b.residual.value) / (2. * step),
                        1e-10,
                    ),
                    (
                        "Q",
                        value.storage.gradient[column],
                        (a.storage.value - b.storage.value) / (2. * step),
                        1e-21,
                    ),
                ] {
                    if !close(actual, expected, 2e-4, abs) {
                        failures[sample.card] += 1;
                        if examples[sample.card] < 6 {
                            eprintln!(
                                "family {} pol {} card {} reverse {} {name} row {:?} column {node:?}: analytic {actual:e} FD {expected:e}",
                                sample.family,
                                sample.polarity,
                                sample.card,
                                sample.reverse,
                                device.nodes()[row]
                            );
                            examples[sample.card] += 1;
                        }
                    }
                    count += 1;
                }
            }
        }
        for row in point.rows() {
            assert!(
                row.residual.gradient[device.nodes().len()..HISIM_HV_MAX_COORDINATES]
                    .iter()
                    .all(|v| *v == 0.)
            );
            assert!(
                row.storage.gradient[device.nodes().len()..HISIM_HV_MAX_COORDINATES]
                    .iter()
                    .all(|v| *v == 0.)
            );
        }
    }
    eprintln!("{count} derivative comparisons; failures {failures:?}");
    assert_eq!(failures, [0; 6]);
    assert!(count > 1000);
    Ok(())
}

#[path = "hisim_hv_device/ac.rs"]
mod ac;

#[test]
fn assembled_noise_preserves_equations() -> TestResult {
    for sample in samples()? {
        let device = prepare(sample.family, sample.polarity, sample.card)?;
        let plain = device.evaluate(&sample.values, sample.temperature)?;
        assert!(plain.channel_noise.is_none());
        let noisy = device.evaluate_with_noise(&sample.values, sample.temperature, 1e6)?;
        assert_eq!(plain.rows(), noisy.rows());
        assert_eq!(
            plain.series_noise_a2_per_hz.map(f64::to_bits),
            noisy.series_noise_a2_per_hz.map(f64::to_bits),
        );
        let channel = noisy.channel_noise.ok_or("missing requested noise")?;
        assert!(
            [channel.thermal, channel.flicker, channel.induced_gate]
                .into_iter()
                .chain(noisy.series_noise_a2_per_hz)
                .all(|v| v.is_finite() && v >= 0.)
        );
        assert!(
            device
                .evaluate_with_noise(&sample.values, sample.temperature, 0.)
                .is_err()
        );
    }
    Ok(())
}

#[path = "hisim_hv_device/artifact.rs"]
mod artifact;

#[path = "hisim_hv_device/transient.rs"]
mod transient;

#[path = "hisim_hv_device/noise.rs"]
mod noise;
