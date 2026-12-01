//! Independent noise transfer through the complete local AC equations.
use super::{TestResult, ac::response_to_residual, close, prepare, samples};
use model_compact_intrinsic::{HiSimHvDevicePoint, HiSimHvNode, PreparedHiSimHvDevice};

fn transfer(
    device: &PreparedHiSimHvDevice,
    point: &HiSimHvDevicePoint,
    ports: usize,
    output: usize,
    omega: f64,
    first: HiSimHvNode,
    second: HiSimHvNode,
) -> TestResult<f64> {
    let drive = |i: usize| {
        let node = device.nodes()[i];
        [
            f64::from(u8::from(node == first)) - f64::from(u8::from(node == second)),
            0.,
        ]
    };
    let [re, im] = response_to_residual(device, point, omega, ports, drive)?[output];
    Ok(re.mul_add(re, im * im))
}

#[test]
fn native_output_noise_transfer() -> TestResult {
    let dc = samples()?;
    let mut failures = [0; 6];
    let mut max_ratio = [0_f64; 6];
    let mut count = 0;
    for line in include_str!("../fixtures/hisim-hv-device-noise-ngspice47.txt")
        .lines()
        .filter(|l| !l.starts_with('#'))
    {
        let mut f = line.split_whitespace();
        let mut field = || f.next().ok_or("short noise transfer reference");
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
        let output = field()?.parse::<usize>()?;
        let frequency = field()?.parse::<f64>()?;
        let expected = f.map(str::parse::<f64>).collect::<Result<Vec<_>, _>>()?;
        assert_eq!(expected.len(), 5);
        let sample = dc
            .iter()
            .find(|s| {
                s.family == family
                    && s.polarity == polarity
                    && s.temperature.to_bits() == temperature.to_bits()
                    && s.card == card
                    && s.reverse == reverse
                    && s.bias.map(f64::to_bits) == bias.map(f64::to_bits)
            })
            .ok_or("missing native DC point")?;
        let device = prepare(family, polarity, card)?;
        let point = device.evaluate_with_noise(&sample.values, temperature, frequency)?;
        let t = device.topology();
        let noise = point.channel_noise.ok_or("channel noise")?;
        let omega = std::f64::consts::TAU * frequency;
        for (i, (density, first, second)) in [
            (
                point.series_noise_a2_per_hz[0],
                t.drain_prime,
                HiSimHvNode::External(0),
            ),
            (
                point.series_noise_a2_per_hz[1],
                t.source_prime,
                HiSimHvNode::External(2),
            ),
            (noise.thermal, t.drain_prime, t.source_prime),
            (noise.flicker, t.drain_prime, t.source_prime),
            (noise.induced_gate, t.drain_prime, t.source_prime),
        ]
        .into_iter()
        .enumerate()
        {
            let actual = density
                * transfer(
                    &device,
                    &point,
                    sample.expected.len(),
                    output,
                    omega,
                    first,
                    second,
                )?;
            let expected = expected[i];
            let error = (actual - expected).abs();
            let ratio = error / (5e-5f64.mul_add(actual.abs().max(expected.abs()), 1e-45));
            if !close(actual, expected, 5e-5, 1e-45) {
                failures[card] += 1;
                if failures[card] <= 6 || ratio > max_ratio[card] {
                    eprintln!(
                        "family={family} pol={polarity} card={card} reverse={reverse} bias={bias:?} port={output} freq={frequency:e} source={i}: {actual:e} vs {expected:e}"
                    );
                }
            }
            max_ratio[card] = max_ratio[card].max(ratio);
        }
        count += 1;
    }
    eprintln!(
        "complete native noise transfer {count} points, failures {failures:?}, max ratio {max_ratio:?}"
    );
    assert_eq!(count, 864);
    assert_eq!(failures, [0; 6]);
    Ok(())
}
