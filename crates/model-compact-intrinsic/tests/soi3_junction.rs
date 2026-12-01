use ParameterValue::{Flag, Integer, Real};
use model_compact_intrinsic::{
    BoundParameters, ModelError, ModelVariant, ParameterScope, ParameterValue,
    PreparedSoi3JunctionInstance, Soi3CircuitDefaults, Soi3JunctionBias, Soi3JunctionDifferential,
    Soi3JunctionPoint, bind_soi3_instance, prepare_soi3_junction_batch, prepare_soi3_model,
};

type TestResult = Result<(), Box<dyn std::error::Error>>;
const CIRCUIT: Soi3CircuitDefaults = Soi3CircuitDefaults {
    temperature_kelvin: 300.15,
    length_m: 1e-4,
    width_m: 1e-4,
};
const GMIN: f64 = 1e-12;

fn model(
    extra: &[(&str, ParameterValue)],
) -> Result<model_compact_intrinsic::PreparedSoi3Model, ModelError> {
    let source = BoundParameters::bind(
        ModelVariant::Soi3,
        ParameterScope::Model,
        [
            ("tof", Real(20e-9)),
            ("tob", Real(300e-9)),
            ("tb", Real(500e-9)),
            ("nsub", Real(1e16)),
            ("js", Real(1e-7)),
            ("js1", Real(0.0)),
            ("is1", Real(2e-12)),
            ("etad", Real(1.2)),
            ("etad1", Real(1.7)),
            ("cbd", Real(2e-15)),
            ("cbs", Real(3e-15)),
            ("betabjt", Real(1e-12)),
            ("tauf", Real(1e-9)),
            ("taur", Real(2e-9)),
        ]
        .into_iter()
        .chain(extra.iter().cloned()),
    )?;
    prepare_soi3_model(&source, CIRCUIT.temperature_kelvin)
}

fn occurrences() -> Result<[BoundParameters; 2], ModelError> {
    Ok([
        bind_soi3_instance([
            ("l", Real(2e-6)),
            ("w", Real(10e-6)),
            ("m", Real(2.0)),
            ("rt", Real(100.0)),
        ])?,
        bind_soi3_instance([
            ("l", Real(3e-6)),
            ("w", Real(8e-6)),
            ("rt", Real(0.0)),
            ("temp", Real(85.0)),
        ])?,
    ])
}

fn close(name: &str, actual: f64, expected: f64, relative: f64, absolute: f64) {
    let tolerance = relative.mul_add(expected.abs(), absolute);
    assert!(
        actual.is_finite() && expected.is_finite() && (actual - expected).abs() <= tolerance,
        "{name}: {actual:.17e} != {expected:.17e} (tolerance {tolerance:e})"
    );
}

const fn bias(voltage: f64, rise: f64) -> Soi3JunctionBias {
    Soi3JunctionBias {
        voltage,
        temperature_rise: rise,
        gmin: GMIN,
    }
}

#[test]
fn shared_activation_is_last_native_occurrence_not_local_temperature() -> TestResult {
    let [hot, cold] = occurrences()?;
    let model = model(&[("chid1", Real(9000.0))])?;
    let a = prepare_soi3_junction_batch(&model, [&hot, &cold], CIRCUIT)?;
    let b = prepare_soi3_junction_batch(&model, [&cold, &hot], CIRCUIT)?;
    assert_eq!(a[0].activation_kelvin(), a[1].activation_kelvin());
    assert_eq!(b[0].activation_kelvin(), b[1].activation_kelvin());
    assert_ne!(a[0].activation_kelvin(), b[1].activation_kelvin());
    close(
        "explicit chid1",
        a[0].activation_kelvin()[1],
        9000.0,
        0.0,
        0.0,
    );
    assert_ne!(
        a[0].source_junction(bias(0.2, 30.0))?,
        b[1].source_junction(bias(0.2, 30.0))?
    );
    Ok(())
}

const fn entries(point: Soi3JunctionPoint) -> [Soi3JunctionDifferential; 4] {
    [
        point.diode,
        point.bipolar,
        point.depletion,
        point.bipolar_storage,
    ]
}

fn verify_derivatives(
    evaluate: impl Fn(Soi3JunctionBias) -> Result<Soi3JunctionPoint, ModelError>,
    voltage: f64,
    rise: f64,
) -> TestResult {
    let hv = 1e-5;
    let ht = 1e-3;
    let actual = entries(evaluate(bias(voltage, rise))?);
    let vp = entries(evaluate(bias(voltage + hv, rise))?);
    let vm = entries(evaluate(bias(voltage - hv, rise))?);
    let tp = entries(evaluate(bias(voltage, rise + ht))?);
    let tm = entries(evaluate(bias(voltage, rise - ht))?);
    for (((a, vp), vm), (tp, tm)) in actual
        .into_iter()
        .zip(vp)
        .zip(vm)
        .zip(tp.into_iter().zip(tm))
    {
        close(
            "d/dV",
            a.voltage,
            (vp.value - vm.value) / (2.0 * hv),
            2e-6,
            8.0 * f64::EPSILON * (vp.value.abs() + vm.value.abs()) / (2.0 * hv),
        );
        close(
            "d/dT",
            a.temperature,
            (tp.value - tm.value) / (2.0 * ht),
            2e-6,
            8.0 * f64::EPSILON * (tp.value.abs() + tm.value.abs()) / (2.0 * ht),
        );
    }
    Ok(())
}

#[test]
fn derivatives_and_forward_knee_continuity() -> TestResult {
    let [hot, cold] = occurrences()?;
    for dvt in [0, 1] {
        let model = model(&[
            ("dvt", Integer(dvt)),
            ("mj", Real(0.37)),
            ("tauexp", Real(0.4)),
        ])?;
        let instances = prepare_soi3_junction_batch(&model, [&hot, &cold], CIRCUIT)?;
        let instance = &instances[0];
        let knee = instance.instance().temperature().junction.depletion_knee;
        for v in [-0.5, -0.02, 0.0, 0.17, knee, knee + 0.05] {
            for rise in [1.0, 30.0, 100.0] {
                verify_derivatives(|b| instance.source_junction(b), v, rise)?;
                verify_derivatives(|b| instance.drain_junction(b), v, rise)?;
            }
        }
        let low = instance
            .source_junction(bias(knee - 1e-10, 30.0))?
            .depletion;
        let high = instance
            .source_junction(bias(knee + 1e-10, 30.0))?
            .depletion;
        close("charge continuity", low.value, high.value, 1e-8, 1e-25);
        close(
            "capacitance continuity",
            low.voltage,
            high.voltage,
            1e-8,
            1e-25,
        );
        assert!(instance.source_junction(bias(0.1, -1.0)).is_err());
    }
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
            output.status.success() && stdout.matches("No. of Data Rows : 1").count() == 2,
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

    fn verify(
        references: &BTreeMap<String, f64>,
        instance: &PreparedSoi3JunctionInstance,
        name: &str,
        multiplier: f64,
        normalized_body: f64,
        rise: f64,
        sign: f64,
    ) -> TestResult {
        let source = instance.source_junction(bias(normalized_body, rise))?;
        let drain = instance.drain_junction(bias(normalized_body - 0.1, rise))?;
        for (prefix, point) in [("s", source), ("d", drain)] {
            for (key, actual) in [
                (format!("ib{prefix}"), point.diode.value),
                (format!("gb{prefix}"), point.diode.voltage),
                (format!("qb{prefix}"), point.depletion.value),
                (format!("capb{prefix}"), point.depletion.voltage),
            ] {
                let key = format!("@{name}[{key}]");
                close(
                    &key,
                    actual * multiplier,
                    *references.get(&key).ok_or(key.as_str())?,
                    2e-8,
                    1e-23,
                );
            }
        }
        // Native soi3load.c subtracts (gbs - gmin)*vbs in ieqbs while
        // stamping gbs, so the external DC residual contains another gmin*vbs.
        // The queried junction current contains gmin exactly once.
        let native_gmin_rhs = GMIN * (normalized_body + (normalized_body - 0.1));
        let body = sign
            * multiplier
            * (source.diode.value + drain.diode.value - source.bipolar.value - drain.bipolar.value
                + native_gmin_rhs);
        let key = if name == "m1" { "i(vb)" } else { "i(vb2)" };
        close(key, -body, *references.get(key).ok_or(key)?, 2e-6, 1e-15);
        Ok(())
    }

    fn compare(sign: f64, body: f64, rise: f64, dvt: i32, reverse: bool) -> TestResult {
        let polarity = if sign > 0.0 { "nsoi" } else { "psoi" };
        let model = model(&[
            ("psoi", Flag(sign < 0.0)),
            ("dvt", Integer(dvt)),
            ("chid1", Real(9000.0)),
        ])?;
        let [hot, cold] = occurrences()?;
        let order = if reverse {
            [&hot, &cold]
        } else {
            [&cold, &hot]
        };
        let prepared = prepare_soi3_junction_batch(&model, order, CIRCUIT)?;
        let (hot, cold) = if reverse {
            (&prepared[0], &prepared[1])
        } else {
            (&prepared[1], &prepared[0])
        };
        let cards = if reverse {
            "M2 d g 0 0 b2 t2 xsoi l=3u w=8u rt=0 temp=85\nM1 d g 0 0 b t xsoi l=2u w=10u m=2 rt=100"
        } else {
            "M1 d g 0 0 b t xsoi l=2u w=10u m=2 rt=100\nM2 d g 0 0 b2 t2 xsoi l=3u w=8u rt=0 temp=85"
        };
        let deck = format!(
            "* stdin wrapper\nSOI3 junction oracle\n.model xsoi {polarity} level=60 tof=20n tob=300n tb=500n nsub=1e16 js=1e-7 js1=0 is1=2p etad=1.2 etad1=1.7 cbd=2f cbs=3f betabjt=1e-12 tauf=1n taur=2n dvt={dvt} chid1=9000\nVd d 0 {}\nVg g 0 0\nVb b 0 {}\nVb2 b2 0 {}\nVt t 0 {rise}\n{cards}\n.options gmin=1e-12 reltol=1e-8 abstol=1e-18 vntol=1e-10\n.control\nset numdgt=16\nop\nprint @xsoi[chid] @xsoi[chid1] @m1[ibs] @m1[ibd] @m1[gbs] @m1[gbd] @m2[ibs] @m2[ibd] @m2[gbs] @m2[gbd] i(vb) i(vb2)\nac lin 1 1k 1k\nprint @m1[qbs] @m1[qbd] @m1[capbs] @m1[capbd] @m2[qbs] @m2[qbd] @m2[capbs] @m2[capbd]\nquit\n.endc\n.end\n",
            sign * 0.1,
            sign * body,
            sign * body,
        );
        let references = simulate(&deck)?;
        for (key, value) in ["@xsoi[chid]", "@xsoi[chid1]"]
            .into_iter()
            .zip(hot.activation_kelvin())
        {
            close(key, value, *references.get(key).ok_or(key)?, 2e-8, 0.0);
        }
        verify(&references, hot, "m1", 2.0, body, rise, sign)?;
        verify(&references, cold, "m2", 1.0, body, 0.0, sign)?;
        eprintln!(
            "{polarity}, body={body}, rise={rise}, dvt={dvt}, reverse={reverse}: 20 comparisons"
        );
        Ok(())
    }

    // Altering transit time alone isolates BJT storage from all intrinsic
    // MOS and PN depletion capacitances in the independent AC solution.
    fn storage_reference(
        sign: f64,
        thermal_drive: bool,
        transit: bool,
    ) -> Result<BTreeMap<String, f64>, Box<dyn std::error::Error>> {
        let polarity = if sign > 0.0 { "nsoi" } else { "psoi" };
        let (forward, reverse) = if transit { ("1u", "2u") } else { ("0", "0") };
        let (body_ac, thermal_ac) = if thermal_drive { (0, 1) } else { (1, 0) };
        let deck = format!(
            "* stdin wrapper\nSOI3 bipolar AC storage oracle\n.model xsoi {polarity} level=60 tof=20n tob=300n tb=500n nsub=1e16 js=1e-7 js1=0 is1=2p etad=1.2 etad1=1.7 cbd=2f cbs=3f betabjt=1e-12 tauf={forward} taur={reverse}\nVd d 0 {}\nVg g 0 0\nVb b 0 {} AC {body_ac}\nVt t 0 30 AC {thermal_ac}\nM1 d g 0 0 b t xsoi l=2u w=10u m=2 rt=100\n.options gmin=1e-12 reltol=1e-8 abstol=1e-18 vntol=1e-10\n.control\nset numdgt=16\nop\nac lin 1 1meg 1meg\nprint imag(i(vb)) imag(i(vd))\nquit\n.endc\n.end\n",
            sign * 0.1,
            sign * 0.25,
        );
        simulate(&deck)
    }

    #[test]
    #[ignore = "requires installed ngspice 47"]
    fn native_bipolar_storage_ac_difference() -> TestResult {
        let [hot, _] = occurrences()?;
        for sign in [1.0, -1.0] {
            let model = model(&[
                ("psoi", Flag(sign < 0.0)),
                ("tauf", Real(1e-6)),
                ("taur", Real(2e-6)),
            ])?;
            let instances = prepare_soi3_junction_batch(&model, [&hot], CIRCUIT)?;
            let source = instances[0]
                .source_junction(bias(0.25, 30.0))?
                .bipolar_storage;
            let drain = instances[0]
                .drain_junction(bias(0.15, 30.0))?
                .bipolar_storage;
            let omega_m = std::f64::consts::TAU * 1e6 * 2.0;
            for thermal_drive in [false, true] {
                let active = storage_reference(sign, thermal_drive, true)?;
                let inactive = storage_reference(sign, thermal_drive, false)?;
                let (s, d) = if thermal_drive {
                    (sign * source.temperature, sign * drain.temperature)
                } else {
                    (source.voltage, drain.voltage)
                };
                for (key, expected) in [
                    ("imag(i(vb))", -omega_m * (s + d)),
                    ("imag(i(vd))", omega_m * d),
                ] {
                    let actual = active.get(key).ok_or(key)? - inactive.get(key).ok_or(key)?;
                    close(key, actual, expected, 2e-8, 1e-18);
                }
            }
        }
        Ok(())
    }

    #[test]
    #[ignore = "requires installed ngspice 47"]
    fn native_junction_currents_charge_and_bipolar_transfer() -> TestResult {
        for (sign, body, rise, dvt, reverse) in [
            (1.0, -0.2, 30.0, 1, false),
            (1.0, 0.25, 30.0, 1, true),
            (-1.0, 0.25, 70.0, 0, false),
            (1.0, 0.45, 10.0, 1, false),
        ] {
            compare(sign, body, rise, dvt, reverse)?;
        }
        Ok(())
    }
}
