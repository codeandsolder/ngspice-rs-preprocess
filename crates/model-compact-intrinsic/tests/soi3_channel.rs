use ParameterValue::{Flag, Real};
use model_compact_intrinsic::{
    BoundParameters, ModelError, ModelVariant, ParameterScope, ParameterValue, PreparedSoi3Channel,
    PreparedSoi3JunctionInstance, Soi3ChannelBias, Soi3ChannelPoint, Soi3CircuitDefaults,
    Soi3JunctionBias, bind_soi3_instance, prepare_soi3_channel, prepare_soi3_junction_batch,
    prepare_soi3_model,
};

type TestResult = Result<(), Box<dyn std::error::Error>>;
const CIRCUIT: Soi3CircuitDefaults = Soi3CircuitDefaults {
    temperature_kelvin: 300.15,
    length_m: 1e-4,
    width_m: 1e-4,
};
const GMIN: f64 = 1e-12;

fn prepare(
    extra: &[(&str, ParameterValue)],
    occurrence: &[(&str, ParameterValue)],
) -> Result<(PreparedSoi3Channel, PreparedSoi3JunctionInstance), ModelError> {
    let source = BoundParameters::bind(
        ModelVariant::Soi3,
        ParameterScope::Model,
        [
            ("tof", Real(20e-9)),
            ("tob", Real(300e-9)),
            ("tb", Real(500e-9)),
            ("nsub", Real(1e16)),
            ("betabjt", Real(1e-12)),
        ]
        .into_iter()
        .chain(extra.iter().cloned()),
    )?;
    let model = prepare_soi3_model(&source, CIRCUIT.temperature_kelvin)?;
    let raw = bind_soi3_instance(
        [
            ("l", Real(2e-6)),
            ("w", Real(10e-6)),
            ("m", Real(2.0)),
            ("rt", Real(100.0)),
        ]
        .into_iter()
        .chain(occurrence.iter().cloned()),
    )?;
    let mut instances = prepare_soi3_junction_batch(&model, [&raw], CIRCUIT)?;
    let instance = instances
        .pop()
        .ok_or(ModelError::InvalidPhysicalParameter("test occurrence"))?;
    let channel = prepare_soi3_channel(&model, instance.instance())?;
    Ok((channel, instance))
}

fn close(name: &str, actual: f64, expected: f64, relative: f64, absolute: f64) {
    let tolerance = relative.mul_add(expected.abs(), absolute);
    assert!(
        actual.is_finite() && expected.is_finite() && (actual - expected).abs() <= tolerance,
        "{name}: {actual:.17e} != {expected:.17e} (tolerance {tolerance:e})"
    );
}

fn field(point: Soi3ChannelPoint) -> [model_compact_intrinsic::Soi3ChannelDifferential; 11] {
    [
        point.current,
        point.drain_impact,
        point.source_impact,
        point.heat,
        point.mobility,
        point.source_surface,
        point.drain_surface,
        point.charge.front_gate,
        point.charge.drain,
        point.charge.source,
        point.charge.body,
    ]
}

fn point(x: [f64; 4]) -> Soi3ChannelBias {
    Soi3ChannelBias {
        front_gate: x[0],
        drain: x[1],
        source: x[2],
        temperature_rise: x[3],
    }
}

#[test]
fn physical_derivatives_and_orientation() -> TestResult {
    for alternative in [false, true] {
        let mut coefficients = vec![
            ("theta", Real(0.08)),
            ("vsat", Real(8e6)),
            ("sigma", Real(2e-8)),
            ("chifb", Real(8e-4)),
            ("chiphi", Real(5e-4)),
            ("deltaw", Real(1e-7)),
            ("deltal", Real(1e-7)),
            ("alpha0", Real(3e4)),
            ("lm", Real(1e-7)),
            ("lm1", Real(1e-8)),
            ("lm2", Real(1e-9)),
            ("chibeta", Real(1000.0)),
            ("mexp", Real(2.0)),
            ("rd", Real(5.0)),
            ("rs", Real(7.0)),
        ];
        if alternative {
            coefficients.extend([("lx", Real(1e-7)), ("vp", Real(0.5))]);
        } else {
            coefficients.push(("lambda", Real(1e-8)));
        }
        let (channel, _) = prepare(&coefficients, &[])?;
        for x in [
            [-0.8, 0.3, 0.1, 15.0],
            [0.2, 0.8, 0.1, 20.0],
            [2.0, 0.4, 0.1, 30.0],
            [2.5, 2.0, 0.0, 40.0],
            [1.5, -0.1, 0.2, 15.0],
        ] {
            let actual = field(channel.evaluate(point(x))?);
            for (i, h) in [1e-5, 1e-5, 1e-5, 1e-3].into_iter().enumerate() {
                let mut hi = x;
                let mut lo = x;
                hi[i] += h;
                lo[i] -= h;
                let hi = field(channel.evaluate(point(hi))?);
                let lo = field(channel.evaluate(point(lo))?);
                for (field, ((a, hi), lo)) in actual.into_iter().zip(hi).zip(lo).enumerate() {
                    let uncertainty =
                        64.0 * f64::EPSILON * (hi.value.abs() + lo.value.abs()) / (2.0 * h);
                    close(
                        &format!("channel derivative field={field} coordinate={i} bias={x:?}"),
                        a.gradient[i],
                        (hi.value - lo.value) / (2.0 * h),
                        2e-5,
                        uncertainty + if field >= 7 { 1e-25 } else { 1e-18 },
                    );
                }
            }
            let mut swapped = x;
            swapped.swap(1, 2);
            let reverse = channel.evaluate(point(swapped))?;
            let forward = channel.evaluate(point(x))?;
            let charges = [
                forward.charge.front_gate,
                forward.charge.drain,
                forward.charge.source,
                forward.charge.body,
            ];
            close(
                "charge conservation",
                charges.iter().map(|q| q.value).sum(),
                0.0,
                0.0,
                1e-26,
            );
            for i in 0..4 {
                close(
                    "charge Jacobian conservation",
                    charges.iter().map(|q| q.gradient[i]).sum(),
                    0.0,
                    0.0,
                    1e-26,
                );
            }
            close(
                "charge reversal",
                reverse.charge.drain.value,
                forward.charge.source.value,
                1e-13,
                1e-26,
            );
            close(
                "channel reversal",
                reverse.current.value,
                -forward.current.value,
                1e-13,
                0.0,
            );
            close(
                "heat reversal",
                reverse.heat.value,
                forward.heat.value,
                1e-13,
                0.0,
            );
            close(
                "impact reversal",
                reverse.drain_impact.value,
                forward.source_impact.value,
                1e-13,
                0.0,
            );
        }
    }
    Ok(())
}

#[test]
fn overlap_given_bit_precedence() -> TestResult {
    let (_, default) = prepare(&[("fmin", Real(0.25)), ("ld", Real(0.1e-6))], &[])?;
    let (_, overridden) = prepare(
        &[
            ("fmin", Real(0.25)),
            ("ld", Real(0.1e-6)),
            ("cgfso", Real(0.0)),
            ("cgfdo", Real(3e-10)),
            ("cgbso", Real(0.0)),
            ("cgbdo", Real(4e-4)),
            ("cgbbo", Real(5e-4)),
        ],
        &[("ad", Real(2e-12))],
    )?;
    let a = default.instance().overlap();
    let b = overridden.instance().overlap();
    close("front explicit zero", b.front[0], 0.0, 0.0, 0.0);
    close("front per width", b.front[1], 3e-15, 1e-14, 0.0);
    close("front body default", b.front[2], a.front[2], 0.0, 0.0);
    close("back explicit zero without area", b.back[0], 0.0, 0.0, 0.0);
    close("back explicit area", b.back[1], 8e-16, 1e-14, 0.0);
    close(
        "back factor without area uses default",
        b.back[2],
        a.back[2],
        0.0,
        0.0,
    );
    let (_, explicit_zero_area) = prepare(
        &[("fmin", Real(0.25)), ("cgbso", Real(4e-4))],
        &[("as", Real(0.0))],
    )?;
    close(
        "back explicit zero area",
        explicit_zero_area.instance().overlap().back[0],
        0.0,
        0.0,
        0.0,
    );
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
            output.status.success() && stdout.contains("No. of Data Rows : 1"),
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

    fn reference(
        card: &str,
        x: [f64; 4],
        sign: f64,
    ) -> Result<BTreeMap<String, f64>, Box<dyn std::error::Error>> {
        let polarity = if sign > 0.0 { "nsoi" } else { "psoi" };
        let deck = format!(
            "* stdin wrapper\nSOI3 channel oracle\n.model xsoi {polarity} level=60 tof=20n tob=300n tb=500n nsub=1e16 betabjt=1e-12 {card}\nVd d 0 {}\nVs s 0 {}\nVg g 0 {}\nVt t 0 {}\nM1 d g s 0 0 t xsoi l=2u w=10u m=2 rt=100\n.options gmin=1e-12 reltol=1e-9 abstol=1e-18 vntol=1e-12\n.control\nset numdgt=16\nop\nprint @m1[id] @m1[ibs] @m1[ibd] i(vt) i(vd) i(vs)\nac lin 1 1k 1k\nprint @m1[qgf] @m1[qd] @m1[qs]\nquit\n.endc\n.end\n",
            sign * x[1],
            sign * x[2],
            sign * x[0],
            x[3],
        );
        simulate(&deck)
    }

    fn junction(
        instance: &PreparedSoi3JunctionInstance,
        voltage: f64,
        rise: f64,
        drain: bool,
    ) -> Result<model_compact_intrinsic::Soi3JunctionPoint, ModelError> {
        let b = Soi3JunctionBias {
            voltage,
            temperature_rise: rise,
            gmin: GMIN,
        };
        if drain {
            instance.drain_junction(b)
        } else {
            instance.source_junction(b)
        }
    }

    fn verify(
        channel: PreparedSoi3Channel,
        instance: &PreparedSoi3JunctionInstance,
        card: &str,
        x: [f64; 4],
        sign: f64,
    ) -> TestResult {
        let native = reference(card, x, sign)?;
        let p = channel.evaluate(point(x))?;
        let source = junction(instance, -x[2], x[3], false)?;
        let drain = junction(instance, -x[1], x[3], true)?;
        // Native id query excludes the reverse impact branch, which is on source.
        let id = p.current.value - drain.diode.value + p.drain_impact.value + source.bipolar.value;
        close(
            "id",
            id * 2.0,
            *native.get("@m1[id]").ok_or("id")?,
            2e-7,
            1e-15,
        );
        let overlap = instance.instance().overlap();
        let front = [x[0] - x[2], x[0] - x[1], x[0]];
        let back = [-x[2], -x[1], 0.0];
        let fg: [f64; 3] = std::array::from_fn(|i| overlap.front[i] * front[i]);
        let bg: [f64; 3] = std::array::from_fn(|i| overlap.back[i] * back[i]);
        for (key, value) in [
            (
                "@m1[qgf]",
                p.charge.front_gate.value + fg.into_iter().sum::<f64>(),
            ),
            ("@m1[qd]", p.charge.drain.value - fg[1] - bg[1]),
            ("@m1[qs]", p.charge.source.value - fg[0] - bg[0]),
        ] {
            close(key, value * 2.0, *native.get(key).ok_or(key)?, 2e-7, 1e-23);
        }
        let rt = instance.instance().thermal_stages()[0].resistance;
        let heat = p.heat.value - x[3] / rt;
        close(
            "heat",
            heat * 2.0,
            *native.get("i(vt)").ok_or("i(vt)")?,
            2e-7,
            1e-12,
        );
        // External terminal currents include the native extra DC gmin RHS term.
        let drain_current = id - GMIN * -x[1];
        let source_current =
            -p.current.value - source.diode.value + p.source_impact.value + drain.bipolar.value
                - GMIN * -x[2];
        close(
            "drain terminal",
            -sign * 2.0 * drain_current,
            *native.get("i(vd)").ok_or("i(vd)")?,
            2e-7,
            1e-15,
        );
        close(
            "source terminal",
            -sign * 2.0 * source_current,
            *native.get("i(vs)").ok_or("i(vs)")?,
            2e-7,
            1e-15,
        );
        Ok(())
    }

    fn overlap_reference(
        model: &str,
        occurrence: &str,
        front: bool,
    ) -> Result<BTreeMap<String, f64>, Box<dyn std::error::Error>> {
        let (fg, bg) = if front { (1, 0) } else { (0, 1) };
        let deck = format!(
            "* stdin wrapper\nSOI3 overlap oracle\n.model xsoi nsoi level=60 tof=20n tob=300n tb=500n nsub=1e16 ld=0.1u fmin=0.25 {model}\nVd d 0 0.1\nVs s 0 0\nVb b 0 0\nVg g 0 0.8 AC {fg}\nVbg bg 0 0.2 AC {bg}\nM1 d g s bg b t xsoi l=2u w=10u m=2 rt=0 {occurrence}\n.control\nset numdgt=16\nop\nac lin 1 1meg 1meg\nprint imag(i(vs)) imag(i(vd)) imag(i(vb))\nquit\n.endc\n.end\n"
        );
        simulate(&deck)
    }

    #[test]
    #[ignore = "requires installed ngspice 47"]
    fn native_overlap_ac_difference() -> TestResult {
        let zero = "cgfso=0 cgfdo=0 cgfbo=0 cgbso=0 cgbdo=0 cgbbo=0";
        let base = [("ld", Real(0.1e-6)), ("fmin", Real(0.25))];
        for (card, extra, occurrence, areas) in [
            ("", vec![], "", vec![]),
            (
                "cgfso=0 cgfdo=3e-10 cgbso=0 cgbdo=4e-4 cgbbo=5e-4",
                vec![
                    ("cgfso", Real(0.0)),
                    ("cgfdo", Real(3e-10)),
                    ("cgbso", Real(0.0)),
                    ("cgbdo", Real(4e-4)),
                    ("cgbbo", Real(5e-4)),
                ],
                "ad=2p",
                vec![("ad", Real(2e-12))],
            ),
            (
                "cgbso=4e-4 cgbbo=5e-4",
                vec![("cgbso", Real(4e-4)), ("cgbbo", Real(5e-4))],
                "as=0 ab=3p",
                vec![("as", Real(0.0)), ("ab", Real(3e-12))],
            ),
        ] {
            let model: Vec<_> = base.iter().cloned().chain(extra).collect();
            let (_, instance) = prepare(&model, &areas)?;
            let overlap = instance.instance().overlap();
            for front in [true, false] {
                let active = overlap_reference(card, occurrence, front)?;
                let inactive = overlap_reference(zero, occurrence, front)?;
                let c = if front { overlap.front } else { overlap.back };
                for (key, c) in ["imag(i(vs))", "imag(i(vd))", "imag(i(vb))"]
                    .into_iter()
                    .zip(c)
                {
                    let actual = active.get(key).ok_or(key)? - inactive.get(key).ok_or(key)?;
                    close(
                        key,
                        actual,
                        std::f64::consts::TAU * 1e6 * 2.0 * c,
                        2e-8,
                        1e-18,
                    );
                }
            }
        }
        Ok(())
    }

    #[test]
    #[ignore = "requires installed ngspice 47"]
    fn native_channel_impact_and_heat() -> TestResult {
        for (card, coefficients) in [
            ("", vec![]),
            (
                "theta=0.08 vsat=8e6 sigma=2e-8 chifb=0.0008 chiphi=0.0005 deltaw=1e-7 deltal=1e-7 alpha0=3e4 lm=1e-7 lm1=1e-8 lm2=1e-9 chibeta=1000 mexp=2 lambda=1e-8",
                vec![
                    ("theta", Real(0.08)),
                    ("vsat", Real(8e6)),
                    ("sigma", Real(2e-8)),
                    ("chifb", Real(8e-4)),
                    ("chiphi", Real(5e-4)),
                    ("deltaw", Real(1e-7)),
                    ("deltal", Real(1e-7)),
                    ("alpha0", Real(3e4)),
                    ("lm", Real(1e-7)),
                    ("lm1", Real(1e-8)),
                    ("lm2", Real(1e-9)),
                    ("chibeta", Real(1000.0)),
                    ("mexp", Real(2.0)),
                    ("lambda", Real(1e-8)),
                ],
            ),
            (
                "theta=0.08 vsat=8e6 mexp=2 lx=1e-7 vp=0.5",
                vec![
                    ("theta", Real(0.08)),
                    ("vsat", Real(8e6)),
                    ("mexp", Real(2.0)),
                    ("lx", Real(1e-7)),
                    ("vp", Real(0.5)),
                ],
            ),
        ] {
            for sign in [1.0, -1.0] {
                let mut extra = coefficients.clone();
                extra.push(("psoi", Flag(sign < 0.0)));
                let (channel, instance) = prepare(&extra, &[])?;
                for x in [
                    [-0.5, 0.3, 0.1, 15.0],
                    [0.2, 0.8, 0.1, 20.0],
                    [2.0, 0.4, 0.1, 30.0],
                    [2.5, 2.0, 0.0, 40.0],
                    [1.5, -0.1, 0.2, 15.0],
                ] {
                    verify(channel, &instance, card, x, sign)?;
                }
            }
        }
        Ok(())
    }
}
