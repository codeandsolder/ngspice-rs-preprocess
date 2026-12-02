use ParameterValue::{Flag, Integer, Real};
use model_compact_intrinsic::{
    BoundParameters, ModelVariant, ParameterScope, ParameterValue, Soi3Artifact,
    Soi3CircuitDefaults, bind_soi3_instance, prepare_soi3_model, soi3_artifacts,
};
use model_kernel_api::{
    Binding, EquationKind, PointBuffer, TemperatureContext as Temp,
    batch::{BatchOutput, PreparedTile},
    noise::{Sink, Source},
    residual::{AbsoluteTolerance, Incidence},
};

type TestResult = Result<(), Box<dyn std::error::Error>>;
const CIRCUIT: Soi3CircuitDefaults = Soi3CircuitDefaults {
    temperature_kelvin: 300.15,
    length_m: 1e-4,
    width_m: 1e-4,
};
const GMIN: f64 = 1e-12;

fn artifacts(
    model: &[(&str, ParameterValue)],
    raw: &[(&BoundParameters, [u8; 16])],
) -> Result<Vec<Soi3Artifact>, Box<dyn std::error::Error>> {
    let source = BoundParameters::bind(
        ModelVariant::Soi3,
        ParameterScope::Model,
        [
            ("tof", Real(20e-9)),
            ("tob", Real(300e-9)),
            ("tb", Real(500e-9)),
            ("nsub", Real(1e16)),
            ("betabjt", Real(1e-12)),
            ("tauf", Real(1e-9)),
            ("taur", Real(2e-9)),
            ("kf", Real(1e-25)),
            ("af", Real(1.2)),
        ]
        .into_iter()
        .chain(model.iter().cloned()),
    )?;
    let model = prepare_soi3_model(&source, CIRCUIT.temperature_kelvin)?;
    Ok(soi3_artifacts(&model, raw, CIRCUIT, GMIN)?)
}

fn device(
    model: &[(&str, ParameterValue)],
    occurrence: &[(&str, ParameterValue)],
) -> Result<Soi3Artifact, Box<dyn std::error::Error>> {
    let raw = bind_soi3_instance(
        [
            ("l", Real(2e-6)),
            ("w", Real(10e-6)),
            ("m", Real(2.0)),
            ("rt", Real(100.0)),
            ("ct", Real(1e-12)),
        ]
        .into_iter()
        .chain(occurrence.iter().cloned()),
    )?;
    artifacts(model, &[(&raw, [1; 16])])?
        .pop()
        .ok_or_else(|| "missing device".into())
}

fn close(name: &str, actual: f64, expected: f64, rel: f64, abs: f64) {
    let tolerance = rel.mul_add(expected.abs(), abs);
    assert!(
        actual.is_finite() && expected.is_finite() && (actual - expected).abs() <= tolerance,
        "{name}: {actual:.17e} != {expected:.17e} (tolerance {tolerance:e})"
    );
}

#[derive(Debug)]
struct Evaluation {
    f: Vec<f64>,
    q: Vec<f64>,
    g: Vec<f64>,
    c: Vec<f64>,
    contributions: Vec<f64>,
    tolerances: Vec<AbsoluteTolerance>,
}

fn dense(pattern: &model_kernel_api::derivative::Pattern, values: &[f64]) -> Vec<f64> {
    let n = pattern.width();
    let mut result = vec![0.; n * n];
    for ((row, col), &value) in pattern.coordinates().zip(values) {
        result[row * n + col] = value;
    }
    result
}

fn evaluate(device: &Soi3Artifact, x: &[f64]) -> Result<Evaluation, model_kernel_api::Error> {
    let mut buffer = PointBuffer::new(device.0.descriptor())?;
    let mut point = buffer.point();
    device.0.evaluate(&device.1, x, &mut point)?;
    Ok(Evaluation {
        f: point.current.to_vec(),
        q: point.charge.to_vec(),
        g: dense(
            device.0.descriptor().residual.conductance(),
            point.conductance,
        ),
        c: dense(
            device.0.descriptor().residual.capacitance(),
            point.capacitance,
        ),
        contributions: point.residual.values.to_vec(),
        tolerances: point.residual.tolerances.to_vec(),
    })
}

fn verify_derivatives(device: &Soi3Artifact, x: &[f64]) -> TestResult {
    let actual = evaluate(device, x)?;
    let n = x.len();
    for col in 0..n {
        let h = match device.0.descriptor().equations[col].kind {
            EquationKind::Electrical => 1e-5,
            EquationKind::Thermal | EquationKind::Internal => 1e-3,
        };
        let mut hi = x.to_vec();
        let mut lo = x.to_vec();
        hi[col] += h;
        lo[col] -= h;
        let hi = evaluate(device, &hi)?;
        let lo = evaluate(device, &lo)?;
        for row in 0..n {
            for (name, jac, hi, lo, floor) in [
                ("F", &actual.g, &hi.f, &lo.f, 1e-15),
                ("Q", &actual.c, &hi.q, &lo.q, 1e-23),
            ] {
                let uncertainty = 64.0 * f64::EPSILON * (hi[row].abs() + lo[row].abs()) / (2.0 * h);
                close(
                    &format!("{name} [{row},{col}]"),
                    jac[row * n + col],
                    (hi[row] - lo[row]) / (2.0 * h),
                    2e-5,
                    floor + uncertainty,
                );
            }
        }
    }
    let mut shifted = x.to_vec();
    for (v, row) in shifted.iter_mut().zip(&device.0.descriptor().equations) {
        if row.kind == EquationKind::Electrical {
            *v += 0.125;
        }
    }
    let shifted = evaluate(device, &shifted)?;
    for (a, b) in actual.f.into_iter().zip(shifted.f) {
        close("gauge F", a, b, 1e-12, 1e-18);
    }
    for (a, b) in actual.q.into_iter().zip(shifted.q) {
        close("gauge Q", a, b, 1e-12, 1e-25);
    }
    Ok(())
}

#[test]
fn topology_and_physical_residual_jacobians() -> TestResult {
    let dev = device(
        &[
            ("rd", Real(10.0)),
            ("rs", Real(20.0)),
            ("cgbso", Real(4e-4)),
            ("cgfdo", Real(3e-10)),
            ("alpha0", Real(3e4)),
            ("vsat", Real(8e6)),
        ],
        &[
            ("as", Real(2e-12)),
            ("rt1", Real(200.0)),
            ("ct1", Real(2e-12)),
            ("rt2", Real(300.0)),
            ("ct2", Real(3e-12)),
            ("rt3", Real(400.0)),
            ("ct3", Real(4e-12)),
            ("rt4", Real(500.0)),
            ("ct4", Real(5e-12)),
        ],
    )?;
    let names: Vec<_> = dev
        .0
        .descriptor()
        .equations
        .iter()
        .map(|e| e.name.as_str())
        .collect();
    assert_eq!(
        names,
        [
            "drain",
            "front_gate",
            "source",
            "back_gate",
            "body",
            "thermal",
            "drain_prime",
            "source_prime",
            "thermal_1",
            "thermal_2",
            "thermal_3",
            "thermal_4"
        ]
    );
    assert!(
        dev.0.descriptor().equations[6..]
            .iter()
            .all(|e| e.binding == Binding::Hidden)
    );
    let x = [
        0.6, 1.7, 0.1, -0.3, 0.0, 30., 0.59, 0.11, 25., 20., 15., 10.,
    ];
    verify_derivatives(&dev, &x)?;
    let mut reverse = x;
    reverse.swap(0, 2);
    reverse.swap(6, 7);
    verify_derivatives(&dev, &reverse)?;
    let point = evaluate(&dev, &x)?;
    close("drain series current", point.f[0], 0.002, 1e-12, 0.0);
    close("source series current", point.f[2], -0.001, 1e-12, 0.0);
    close("thermal stage 1", point.f[8], -0.1 + 0.05, 1e-12, 0.0);
    close("thermal storage stage 1", point.q[8], 1e-11, 1e-12, 0.0);
    close("last thermal storage", point.q[11], 6e-11, 1e-12, 0.0);
    let descriptor = dev.0.descriptor();
    let mut flows = Vec::new();
    for (&incidence, &value) in descriptor.residual.terms().iter().zip(&point.contributions) {
        for (row, value) in incidence
            .bind(|row| Some(Some(row)), value)?
            .into_iter()
            .flatten()
        {
            if row == 8 {
                flows.push(value);
            }
        }
    }
    assert_eq!(flows.len(), 2);
    close("incoming heat", flows[0], -0.1, 1e-12, 0.0);
    close("outgoing heat", flows[1], 0.05, 1e-12, 0.0);
    assert_eq!(point.tolerances[6], AbsoluteTolerance::KCL);
    assert_eq!(
        point.tolerances[8],
        AbsoluteTolerance::Physical { floor: 0. }
    );
    verify_tile_parity(&dev, [x, reverse])
}

fn verify_tile_parity<const N: usize>(dev: &Soi3Artifact, points: [[f64; N]; 2]) -> TestResult {
    let descriptor = dev.0.descriptor();
    let tile = PreparedTile::new(
        &dev.0,
        &[(&[][..], Temp::uniform(CIRCUIT.temperature_kelvin)); 2],
    )?;
    let mut output = BatchOutput::new(descriptor, 2)?;
    let coordinates = points.concat();
    tile.evaluate(&coordinates, &mut output)?;
    for (lane, bias) in points.into_iter().enumerate() {
        let scalar = evaluate(dev, &bias)?;
        let batch = output.point(lane)?;
        assert_eq!(scalar.f, batch.current);
        assert_eq!(scalar.q, batch.charge);
        assert_eq!(
            scalar.g,
            dense(descriptor.residual.conductance(), batch.conductance)
        );
        assert_eq!(
            scalar.c,
            dense(descriptor.residual.capacitance(), batch.capacitance)
        );
        assert_eq!(scalar.contributions, batch.residual.values);
        assert_eq!(scalar.tolerances, batch.residual.tolerances);
    }
    Ok(())
}

#[test]
fn disabled_thermal_constraint_and_batch_identity() -> TestResult {
    let raw = bind_soi3_instance([
        ("l", Real(2e-6)),
        ("w", Real(10e-6)),
        ("rt", Real(0.0)),
        ("temp", Real(85.0)),
    ])?;
    let other = bind_soi3_instance([("l", Real(3e-6)), ("w", Real(8e-6)), ("rt", Real(100.0))])?;
    let devices = artifacts(&[], &[(&raw, [1; 16]), (&other, [2; 16])])?;
    let a = &devices[0];
    assert_eq!(a.0.descriptor().equations[6].kind, EquationKind::Internal);
    assert_eq!(a.0.descriptor().equations[6].name, "thermal_branch");
    let x = [0.6, 1.7, 0.1, -0.3, 0.0, 0., 0.0];
    let actual = evaluate(a, &x)?;
    close("thermal constraint", actual.f[6], 0.0, 0.0, 0.0);
    assert_eq!(actual.g[6 * 7 + 5], 1.0);
    assert_eq!(actual.g[5 * 7 + 6], 1.0);
    let mut solved = x;
    solved[6] = -actual.f[5];
    let balanced = evaluate(a, &solved)?;
    close("heat balance", balanced.f[5], 0.0, 0.0, 1e-20);
    let descriptor = a.0.descriptor();
    let mut thermal = Vec::new();
    for (&term, &value) in descriptor
        .residual
        .terms()
        .iter()
        .zip(&balanced.contributions)
    {
        if term == (Incidence::Owned { row: 5 }) {
            thermal.push(value);
        }
        if term == (Incidence::Owned { row: 6 }) {
            assert_eq!(value, 0.);
        }
    }
    assert_eq!(thermal.len(), 2);
    assert!(thermal[0].abs() > 0.);
    assert_eq!(thermal[0], -thermal[1]);
    verify_derivatives(a, &solved)?;
    assert!(a.0.prepare(&[], Temp::uniform(301.15)).is_err());
    let mut buffer = PointBuffer::new(a.0.descriptor())?;
    assert!(
        a.0.evaluate(&devices[1].1, &x, &mut buffer.point())
            .is_err()
    );
    Ok(())
}

#[derive(Default)]
struct Noise(Vec<(String, f64, [usize; 2])>);

impl Sink for Noise {
    fn push(&mut self, source: Source<'_>) -> model_kernel_api::Result<()> {
        let [a, b] = source.injections else {
            return Err(model_kernel_api::Error::Shape("noise injections"));
        };
        assert_eq!([a.re, b.re, a.im, b.im], [1.0, -1.0, 0.0, 0.0]);
        self.0
            .push((source.name.into(), source.density, [a.row, b.row]));
        Ok(())
    }
}

fn noise(
    device: &Soi3Artifact,
    x: &[f64],
    frequency: f64,
) -> Result<Noise, model_kernel_api::Error> {
    let mut sink = Noise::default();
    device
        .0
        .evaluate_noise(&device.1, x, frequency, &mut sink)?;
    Ok(sink)
}

#[test]
fn noise_sources_have_independent_physical_pairs() -> TestResult {
    let dev = device(&[("rd", Real(10.0)), ("rs", Real(20.0))], &[])?;
    let x = [0.6, 1.7, 0.1, -0.3, 0.0, 30., 0.59, 0.11];
    let n = noise(&dev, &x, 1000.0)?;
    assert_eq!(n.0.len(), 4);
    assert_eq!(n.0[0].2, [0, 6]);
    assert_eq!(n.0[1].2, [2, 7]);
    assert_eq!(n.0[2].2, [6, 7]);
    assert_eq!(n.0[3].2, [6, 7]);
    let factor = 4.0 * 1.380_648_52e-23 * 330.15 * 2.0;
    close("drain thermal", n.0[0].1, factor / 10.0, 1e-14, 0.0);
    close("source thermal", n.0[1].1, factor / 20.0, 1e-14, 0.0);
    Ok(())
}

#[cfg(target_os = "linux")]
mod oracle {
    use super::*;
    use std::{
        collections::BTreeMap,
        io::Write,
        process::{Command, Stdio},
    };

    fn simulate(deck: &str) -> Result<BTreeMap<String, f64>, Box<dyn std::error::Error>> {
        let directory = tempfile::tempdir()?;
        let mut child = Command::new("ngspice")
            .current_dir(directory.path())
            .args(["-b", "/dev/stdin"])
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()?;
        if let Some(mut stdin) = child.stdin.take() {
            stdin.write_all(deck.as_bytes())?;
        }
        let output = child.wait_with_output()?;
        let stdout = String::from_utf8(output.stdout)?;
        assert!(
            output.status.success() && stdout.contains("No. of Data Rows"),
            "{stdout}\n{}",
            String::from_utf8_lossy(&output.stderr)
        );
        Ok(stdout
            .lines()
            .filter_map(|line| {
                let (name, value) = line.split_once(" = ")?;
                Some((name.trim().to_owned(), value.trim().parse::<f64>().ok()?))
            })
            .collect())
    }

    fn deck(sign: f64, d: f64, s: f64, resistance: bool, mode: i32, control: &str) -> String {
        let polarity = if sign > 0.0 { "nsoi" } else { "psoi" };
        let series = if resistance { "rd=10 rs=20" } else { "" };
        format!(
            "* stdin wrapper\nSOI3 device oracle\n.model xsoi {polarity} level=60 tof=20n tob=300n tb=500n nsub=1e16 betabjt=1e-12 tauf=1n taur=2n kf=1e-25 af=1.2 nlev={mode} {series}\nVd d 0 {}\nVg g 0 {} AC 1\nVs s 0 {}\nVbg bg 0 {}\nVb b 0 0\nVt t 0 30\nM1 d g s bg b t xsoi l=2u w=10u m=2 rt=100 ct=1p rt1=200 ct1=2p rt2=300 ct2=3p\nHout out 0 Vd 1\n.options gmin=1e-12 reltol=1e-9 abstol=1e-18 vntol=1e-12\n.control\nset numdgt=16\n{control}\nquit\n.endc\n.end\n",
            sign * d,
            sign * 1.7,
            sign * s,
            -sign * 0.3
        )
    }

    fn fixture(
        sign: f64,
        resistance: bool,
        mode: i32,
    ) -> Result<Soi3Artifact, Box<dyn std::error::Error>> {
        let mut model = vec![("psoi", Flag(sign < 0.0)), ("nlev", Integer(mode))];
        if resistance {
            model.extend([("rd", Real(10.0)), ("rs", Real(20.0))]);
        }
        device(
            &model,
            &[
                ("rt1", Real(200.0)),
                ("ct1", Real(2e-12)),
                ("rt2", Real(300.0)),
                ("ct2", Real(3e-12)),
            ],
        )
    }

    fn value(r: &BTreeMap<String, f64>, key: &str) -> Result<f64, Box<dyn std::error::Error>> {
        r.get(key)
            .copied()
            .ok_or_else(|| format!("missing {key}: {r:?}").into())
    }

    #[test]
    #[ignore = "requires installed ngspice 47"]
    fn native_complete_dc_thermal_ladder_and_charge() -> TestResult {
        for (sign, d, s, resistance) in [
            (1.0, 0.6, 0.1, true),
            (-1.0, 0.6, 0.1, true),
            (1.0, 0.1, 0.6, true),
            (-1.0, 0.1, 0.6, false),
        ] {
            let dev = fixture(sign, resistance, 0)?;
            let r = simulate(&deck(
                sign,
                d,
                s,
                resistance,
                0,
                "op\nprint all\nac lin 1 1meg 1meg\nprint @m1[qgf] @m1[qd] @m1[qs] @m1[qbs] @m1[qbd]",
            ))?;
            let currents = [
                "vd#branch",
                "vg#branch",
                "vs#branch",
                "vbg#branch",
                "vb#branch",
                "vt#branch",
            ]
            .map(|key| value(&r, key));
            let [id, ig, is, ibg, ib, it] = currents;
            let (id, ig, is, ibg, ib, it) = (id?, ig?, is?, ibg?, ib?, it?);
            let mut x = vec![sign * d, sign * 1.7, sign * s, -sign * 0.3, 0.0, 30.];
            // Hidden prime voltages reconstructed independently from native
            // external current and the explicitly specified series resistors.
            let (dp, sp) = if resistance {
                let dp = (10.0 / 2.0_f64).mul_add(id, x[0]);
                let sp = (20.0 / 2.0_f64).mul_add(is, x[2]);
                x.extend([dp, sp]);
                (6, 7)
            } else {
                (0, 2)
            };
            x.extend([value(&r, "m1#tout1")?, value(&r, "m1#tout2")?]);
            let p = evaluate(&dev, &x)?;
            let mut expected = vec![-id, -ig, -is, -ibg, -ib, -it];
            if resistance {
                expected.extend([0.0, 0.0]);
            }
            expected.extend([0.0, 0.0]);
            // Physical residual excludes the extra native gmin RHS term.
            expected[dp] = (2.0 * GMIN).mul_add(-x[dp], expected[dp]);
            expected[sp] = (2.0 * GMIN).mul_add(-x[sp], expected[sp]);
            expected[4] = (2.0 * GMIN).mul_add(x[dp] + x[sp], expected[4]);
            for (row, (a, b)) in p.f.iter().zip(expected).enumerate() {
                close(&format!("native F row {row}"), *a, b, 2e-7, 1e-13);
            }
            close(
                "front gate stored charge",
                p.q[1],
                sign * value(&r, "@m1[qgf]")?,
                2e-7,
                1e-23,
            );
            let qd = sign * (value(&r, "@m1[qd]")? - value(&r, "@m1[qbd]")?);
            let qs = sign * (value(&r, "@m1[qs]")? - value(&r, "@m1[qbs]")?);
            // BJT storage is not exposed by the native QD/QS queries. The
            // test's tau is 1/2 ns and its reverse-biased currents are <pA.
            close("drain stored charge", p.q[dp], qd, 2e-7, 1e-21);
            close("source stored charge", p.q[sp], qs, 2e-7, 1e-21);
        }
        Ok(())
    }

    #[test]
    #[ignore = "requires installed ngspice 47"]
    fn native_complete_terminal_admittance() -> TestResult {
        use std::fmt::Write as _;
        const NODES: [&str; 6] = ["d", "g", "s", "bg", "b", "t"];
        const FREQUENCY: f64 = 1e6;
        let omega = std::f64::consts::TAU * FREQUENCY;
        for sign in [1.0, -1.0] {
            for (drain, source) in [(0.6, 0.1), (0.1, 0.6)] {
                let dev = device(&[("psoi", Flag(sign < 0.0))], &[])?;
                let x = [
                    sign * drain,
                    sign * 1.7,
                    sign * source,
                    -sign * 0.3,
                    0.0,
                    30.,
                ];
                let p = evaluate(&dev, &x)?;
                let polarity = if sign > 0.0 { "nsoi" } else { "psoi" };
                for col in 0..NODES.len() {
                    let mut deck = format!(
                        "* stdin wrapper\nSOI3 admittance oracle\n.model xsoi {polarity} level=60 tof=20n tob=300n tb=500n nsub=1e16 betabjt=1e-12 tauf=1n taur=2n kf=1e-25 af=1.2\n"
                    );
                    for (i, (node, bias)) in NODES.into_iter().zip(x).enumerate() {
                        let dc = bias;
                        let ac = u8::from(col == i);
                        writeln!(deck, "V{node} {node} 0 DC {dc} AC {ac}")?;
                    }
                    writeln!(
                        deck,
                        "M1 d g s bg b t xsoi l=2u w=10u m=2 rt=100 ct=1p\n.options gmin=1e-12 reltol=1e-9 abstol=1e-18 vntol=1e-12\n.control\nset numdgt=16\nac lin 1 {FREQUENCY} {FREQUENCY}"
                    )?;
                    for node in NODES {
                        writeln!(
                            deck,
                            "let real_{node} = -real(v{node}#branch)\nlet imag_{node} = -imag(v{node}#branch)\nprint real_{node} imag_{node}"
                        )?;
                    }
                    deck.push_str("quit\n.endc\n.end\n");
                    let result = simulate(&deck)?;
                    for (row, node) in NODES.into_iter().enumerate() {
                        let index = row * NODES.len() + col;
                        close(
                            &format!(
                                "native G sign={sign} d={drain} s={source} row={row} col={col}"
                            ),
                            p.g[index],
                            value(&result, &format!("real_{node}"))?,
                            2e-6,
                            2e-12,
                        );
                        close(
                            &format!(
                                "native C sign={sign} d={drain} s={source} row={row} col={col}"
                            ),
                            p.c[index],
                            value(&result, &format!("imag_{node}"))? / omega,
                            2e-6,
                            1e-23,
                        );
                    }
                }
            }
        }
        Ok(())
    }

    fn ramp_bias(sign: f64, reversed: bool, progress: f64) -> [f64; 6] {
        let moving = (-0.5_f64).mul_add(progress, 0.6);
        let (drain, source) = if reversed {
            (0.1, moving)
        } else {
            (moving, 0.1)
        };
        [
            sign * drain,
            sign * (0.7 + progress),
            sign * source,
            sign * 0.5_f64.mul_add(progress, -0.3),
            0.0,
            20.0_f64.mul_add(progress, 10.0),
        ]
    }

    fn ramp_integrals(
        dev: &Soi3Artifact,
        sign: f64,
        reversed: bool,
    ) -> Result<[f64; 6], Box<dyn std::error::Error>> {
        const STEPS: u32 = 1024;
        const FIRST: f64 = 0.2;
        const LAST: f64 = 0.8;
        let mut sums = [0.0; 6];
        for i in 0..=STEPS {
            let progress = (LAST - FIRST).mul_add(f64::from(i) / f64::from(STEPS), FIRST);
            let bias = ramp_bias(sign, reversed, progress);
            let point = evaluate(dev, &bias)?;
            let weight = if i == 0 || i == STEPS {
                1.0
            } else if i.is_multiple_of(2) {
                2.0
            } else {
                4.0
            };
            // The independent native DC/current stamp adds an extra gmin
            // branch not present in the physical constitutive residual.
            let extra_d = 2.0 * GMIN * bias[0];
            let extra_s = 2.0 * GMIN * bias[2];
            let extra = [extra_d, 0.0, extra_s, 0.0, -(extra_d + extra_s), 0.0];
            for ((sum, current), correction) in sums.iter_mut().zip(point.f).zip(extra) {
                *sum = (current + correction).mul_add(weight, *sum);
            }
        }
        let first = evaluate(dev, &ramp_bias(sign, reversed, FIRST))?;
        let last = evaluate(dev, &ramp_bias(sign, reversed, LAST))?;
        let interval = (LAST - FIRST) * 1e-6 / (3.0 * f64::from(STEPS));
        for ((sum, initial), final_charge) in sums.iter_mut().zip(first.q).zip(last.q) {
            *sum = sum.mul_add(interval, final_charge - initial);
        }
        Ok(sums)
    }

    #[test]
    #[ignore = "requires installed ngspice 47"]
    fn native_transient_terminal_charge_balance() -> TestResult {
        use std::fmt::Write as _;
        const NODES: [&str; 6] = ["d", "g", "s", "bg", "b", "t"];
        for sign in [1.0, -1.0] {
            for reversed in [false, true] {
                let dev = device(&[("psoi", Flag(sign < 0.0))], &[])?;
                let expected = ramp_integrals(&dev, sign, reversed)?;
                let polarity = if sign > 0.0 { "nsoi" } else { "psoi" };
                let mut deck = format!(
                    "* stdin wrapper\nSOI3 transient oracle\n.model xsoi {polarity} level=60 tof=20n tob=300n tb=500n nsub=1e16 betabjt=1e-12 tauf=1n taur=2n kf=1e-25 af=1.2\n"
                );
                let start = ramp_bias(sign, reversed, 0.0);
                let end = ramp_bias(sign, reversed, 1.0);
                for ((node, start), end) in NODES.into_iter().zip(start).zip(end) {
                    writeln!(deck, "V{node} {node} 0 PWL(0 {start} 1u {end})")?;
                }
                deck.push_str("M1 d g s bg b t xsoi l=2u w=10u m=2 rt=100 ct=1p\n.options gmin=1e-12 reltol=1e-9 abstol=1e-18 vntol=1e-12\n.control\nset numdgt=16\ntran .25n 1u 0 .25n\n");
                for node in NODES {
                    writeln!(
                        deck,
                        "meas tran q_{node} INTEG i(V{node}) FROM=0.2u TO=0.8u\nprint q_{node}"
                    )?;
                }
                deck.push_str("quit\n.endc\n.end\n");
                let reference = simulate(&deck)?;
                for (row, node) in NODES.into_iter().enumerate() {
                    let native = -value(&reference, &format!("q_{node}"))?;
                    println!(
                        "sign={sign} reversed={reversed} row={row}: physical={:.17e} native={native:.17e}",
                        expected[row]
                    );
                    close(
                        &format!("native integral sign={sign} reversed={reversed} row={row}"),
                        expected[row],
                        native,
                        2e-6,
                        1e-23,
                    );
                }
            }
        }
        Ok(())
    }

    #[test]
    #[ignore = "requires installed ngspice 47"]
    fn native_channel_and_flicker_noise() -> TestResult {
        for sign in [1.0, -1.0] {
            for mode in [0, 1, 2] {
                let dev = fixture(sign, false, mode)?;
                let x = [
                    sign * 0.6,
                    sign * 1.7,
                    sign * 0.1,
                    -sign * 0.3,
                    0.0,
                    30.,
                    25.,
                    15.,
                ];
                for frequency in [1000.0, 3000.0] {
                    let control = format!(
                        "set sqrnoise\nnoise v(out) Vg lin 1 {frequency} {frequency} 1\nsetplot noise1\nprint onoise_m1_id onoise_m1_1overf onoise_m1"
                    );
                    let r = simulate(&deck(sign, 0.6, 0.1, false, mode, &control))?;
                    let n = noise(&dev, &x, frequency)?;
                    close(
                        "native thermal channel noise",
                        n.0[0].1,
                        value(&r, "onoise_m1_id")?,
                        2e-7,
                        0.0,
                    );
                    close(
                        "native flicker noise",
                        n.0[1].1,
                        value(&r, "onoise_m1_1overf")?,
                        2e-7,
                        0.0,
                    );
                    close(
                        "native total noise",
                        n.0[0].1 + n.0[1].1,
                        value(&r, "onoise_m1")?,
                        2e-7,
                        0.0,
                    );
                }
            }
        }
        Ok(())
    }
}

#[test]
fn sub_ulp_ladder_and_constraint_use_original_rise_coordinates() -> TestResult {
    const STEP: f64 = f64::from_bits(950_u64 << 52);
    for resistance in [0., 100.] {
        let dev = device(&[], &[("rt", Real(resistance))])?;
        let temp = Temp {
            reference_kelvin: CIRCUIT.temperature_kelvin,
            ambient_rise: -STEP,
        };
        let candidate = dev.0.prepare(&[], temp)?;
        let mut x = vec![0.; dev.0.descriptor().equations.len()];
        x[5] = STEP;
        assert_eq!(
            (temp.reference_kelvin + x[5]).to_bits(),
            temp.reference_kelvin.to_bits()
        );
        let mut buffer = PointBuffer::new(dev.0.descriptor())?;
        dev.0.evaluate(&candidate, &x, &mut buffer.point())?;
        let point = buffer.point();
        let delta = 2. * STEP;
        if resistance > 0. {
            close(
                "sub-ULP cooling",
                point.current[5],
                delta * 2. / resistance,
                1e-14,
                0.,
            );
            close("sub-ULP storage", point.charge[5], delta * 2e-12, 1e-14, 0.);
        } else {
            close(
                "sub-ULP constraint",
                point.current[6],
                delta * 2.,
                1e-14,
                0.,
            );
        }
    }
    Ok(())
}

#[test]
fn sparse_support_covers_every_series_and_thermal_layout() -> TestResult {
    const RESISTANCES: [&str; 5] = ["rt", "rt1", "rt2", "rt3", "rt4"];
    const CAPACITANCES: [&str; 5] = ["ct", "ct1", "ct2", "ct3", "ct4"];
    for stages in 0_usize..=5 {
        let occurrence = RESISTANCES
            .into_iter()
            .zip(CAPACITANCES)
            .enumerate()
            .flat_map(|(i, (r, c))| {
                [
                    (r, Real(if i < stages { 100. } else { 0. })),
                    (c, Real(1e-12)),
                ]
            })
            .collect::<Vec<_>>();
        for rd in [0., 10.] {
            for rs in [0., 20.] {
                for sign in [-1., 1.] {
                    let dev = device(
                        &[
                            ("rd", Real(rd)),
                            ("rs", Real(rs)),
                            ("psoi", Flag(sign < 0.)),
                        ],
                        &occurrence,
                    )?;
                    let series = usize::from(rd > 0.) + usize::from(rs > 0.);
                    let desc = dev.0.descriptor();
                    let expected_g =
                        20 + 3 * series + if stages == 0 { 2 } else { 3 * (stages - 1) };
                    let expected_c = 27 + if stages == 0 { 0 } else { 3 * stages - 2 };
                    assert_eq!(desc.residual.conductance().slots(), expected_g);
                    assert_eq!(desc.residual.capacitance().slots(), expected_c);
                    assert!(
                        desc.residual
                            .conductance()
                            .coordinates()
                            .all(|(row, _)| row != 1 && row != 3)
                    );
                    let x = desc
                        .equations
                        .iter()
                        .map(|eq| match eq.name.as_str() {
                            "drain" | "drain_prime" => 0.6 * sign,
                            "front_gate" => 1.7 * sign,
                            "source" | "source_prime" => 0.1 * sign,
                            "back_gate" => -0.3 * sign,
                            "thermal_branch" => 0.,
                            _ if eq.kind == EquationKind::Thermal => 10.,
                            _ => 0.,
                        })
                        .collect::<Vec<_>>();
                    let mut out = PointBuffer::new(desc)?;
                    dev.0.evaluate(&dev.1, &x, &mut out.point())?;
                }
            }
        }
    }
    Ok(())
}
