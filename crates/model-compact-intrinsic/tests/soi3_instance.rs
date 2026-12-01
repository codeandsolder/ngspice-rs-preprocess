use ParameterValue::{Real, RealVector};
use model_compact_intrinsic::{
    BoundParameters, ModelError, ModelVariant, ParameterScope, ParameterValue,
    PreparedSoi3Instance, Soi3CircuitDefaults, bind_soi3_instance, prepare_soi3_instance,
    prepare_soi3_model,
};

const CIRCUIT: Soi3CircuitDefaults = Soi3CircuitDefaults {
    temperature_kelvin: 300.15,
    length_m: 1e-4,
    width_m: 1e-4,
};

fn prepare(
    model: &[(&str, ParameterValue)],
    occurrence: &[(&str, ParameterValue)],
) -> Result<PreparedSoi3Instance, ModelError> {
    let source = BoundParameters::bind(
        ModelVariant::Soi3,
        ParameterScope::Model,
        [
            ("tof", Real(20e-9)),
            ("tob", Real(300e-9)),
            ("tb", Real(500e-9)),
            ("nsub", Real(1e16)),
        ]
        .into_iter()
        .chain(model.iter().cloned()),
    )?;
    let model = prepare_soi3_model(&source, CIRCUIT.temperature_kelvin)?;
    let instance = bind_soi3_instance(occurrence.iter().cloned())?;
    prepare_soi3_instance(&model, &instance, CIRCUIT)
}

fn value(instance: &PreparedSoi3Instance, name: &str) -> Option<ParameterValue> {
    let slot = ModelVariant::Soi3
        .parameter(ParameterScope::Instance, name)?
        .slot;
    instance.parameters().get_slot(slot).cloned()
}

fn real(instance: &PreparedSoi3Instance, name: &str) -> Result<f64, Box<dyn std::error::Error>> {
    match value(instance, name) {
        Some(Real(x)) => Ok(x),
        _ => Err(format!("missing {name}").into()),
    }
}

fn close(name: &str, actual: f64, expected: f64, relative: f64, absolute: f64) {
    let tolerance = relative.mul_add(expected.abs(), absolute);
    assert!(
        actual.is_finite() && expected.is_finite() && (actual - expected).abs() <= tolerance,
        "{name}: {actual:.17e} != {expected:.17e} (tolerance {tolerance:e})"
    );
}

#[test]
fn ordered_ic_and_raw_geometry_thermal_order() -> Result<(), Box<dyn std::error::Error>> {
    let instance = prepare(
        &[("kox", Real(0.0)), ("ld", Real(0.7e-6))],
        &[
            ("l", Real(1e-6)),
            ("w", Real(10e-6)),
            ("nrd", Real(0.0)),
            ("icvds", Real(9.0)),
            ("ic", RealVector(vec![1.0, 2.0, 3.0, 4.0])),
            ("icvgfs", Real(5.0)),
            ("ic", RealVector(vec![6.0])),
        ],
    )?;
    for (name, expected) in [
        ("icvds", 6.0),
        ("icvgfs", 5.0),
        ("icvgbs", 3.0),
        ("icvbs", 4.0),
        ("nrd", 1.0),
    ] {
        assert_eq!(value(&instance, name), Some(Real(expected)));
    }
    close(
        "corrected length",
        real(&instance, "l")?,
        2.4e-6,
        1e-14,
        0.0,
    );
    close(
        "effective length",
        instance.effective_length(),
        1e-6,
        1e-14,
        0.0,
    );
    close("raw area", instance.thermal_area(), 1e-11, 1e-14, 0.0);
    assert!(bind_soi3_instance([("ic", RealVector(vec![]))]).is_err());
    assert!(bind_soi3_instance([("ic", RealVector(vec![0.0; 5]))]).is_err());
    assert!(bind_soi3_instance([("ic", RealVector(vec![f64::NAN]))]).is_err());
    let defaults = prepare(&[("kox", Real(0.0))], &[])?;
    assert_eq!(value(&defaults, "l"), Some(Real(CIRCUIT.length_m)));
    assert_eq!(value(&defaults, "w"), Some(Real(CIRCUIT.width_m)));
    assert_eq!(value(&defaults, "ct"), Some(Real(0.0)));
    // Source setup calculates infinite RT for omitted dimensions without
    // self-heating disabled; reject the singular coefficient.
    assert!(prepare(&[], &[]).is_err());
    Ok(())
}

#[test]
fn series_precedence_and_thermal_prefix_are_independent() -> Result<(), Box<dyn std::error::Error>>
{
    let instance = prepare(
        &[
            ("rd", Real(0.0)),
            ("rsh", Real(12.0)),
            ("rdw", Real(20.0)),
            ("rta", Real(1e-8)),
            ("cta", Real(0.001)),
        ],
        &[
            ("l", Real(2e-6)),
            ("w", Real(10e-6)),
            ("nrs", Real(2.0)),
            ("rt1", Real(100.0)),
            ("rt3", Real(500.0)),
            ("temp", Real(85.0)),
        ],
    )?;
    assert!(instance.drain().prime_node);
    close(
        "explicit zero overrides sheet",
        instance.drain().conductance_s,
        0.0,
        0.0,
        0.0,
    );
    close(
        "sheet source",
        instance.source().conductance_s,
        1.0 / 24.0,
        1e-14,
        0.0,
    );
    assert_eq!(instance.thermal_nodes(), 2);
    close(
        "rta",
        instance.thermal_stages()[0].resistance,
        500.0,
        1e-14,
        0.0,
    );
    assert_eq!(
        value(&instance, "temp"),
        Some(Real(CIRCUIT.temperature_kelvin))
    );
    let disabled = prepare(
        &[("rta", Real(1e-8))],
        &[
            ("l", Real(2e-6)),
            ("w", Real(10e-6)),
            ("rt", Real(0.0)),
            ("temp", Real(85.0)),
        ],
    )?;
    assert_eq!(disabled.thermal_nodes(), 0);
    close(
        "temperature override",
        real(&disabled, "temp")?,
        358.15,
        1e-14,
        0.0,
    );
    Ok(())
}

#[cfg(target_os = "linux")]
mod oracle {
    use super::*;
    use std::io::Write;
    use std::process::{Command, Stdio};

    fn compare(
        model_card: &str,
        instance_card: &str,
        polarity: f64,
        model: &[(&str, ParameterValue)],
        occurrence: &[(&str, ParameterValue)],
    ) -> Result<(), Box<dyn std::error::Error>> {
        let prepared = prepare(model, occurrence)?;
        let deck = format!(
            "* stdin wrapper\nSOI3 occurrence oracle\n.model xsoi {model_card} level=60 tof=20n tob=300n tb=500n nsub=1e16\nVd d 0 {}\nVg g 0 {polarity}\nM1 d g 0 0 0 t xsoi {instance_card}\n.control\nop\nshow m1\nquit\n.endc\n.end\n",
            polarity * 0.01,
        );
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
            output.status.success()
                && stdout.contains("No. of Data Rows : 1")
                && stdout.contains("SOI3:"),
            "{stdout}\n{}",
            String::from_utf8_lossy(&output.stderr)
        );
        let m = real(&prepared, "m")?;
        let thermal = prepared.temperature();
        let mut count = 0;
        for line in stdout.lines() {
            let mut fields = line.split_whitespace();
            let (Some(name), Some(reference), None) = (fields.next(), fields.next(), fields.next())
            else {
                continue;
            };
            let Ok(reference) = reference.parse::<f64>() else {
                continue;
            };
            let actual = match name {
                "l" | "w" | "m" | "nrd" | "nrs" => real(&prepared, name)?,
                "temp" => real(&prepared, name)? - 273.15,
                "rt" | "rt1" | "rt2" | "rt3" | "rt4" => real(&prepared, name)? / m,
                "ct" | "ct1" | "ct2" | "ct3" | "ct4" => real(&prepared, name)? * m,
                "sourcecondu" => prepared.source().conductance_s * m,
                "drainconduc" => prepared.drain().conductance_s * m,
                "von" => thermal.threshold,
                "vfbf" => thermal.front_flat_band,
                "vfbb" => thermal.back_flat_band,
                "sourcevcrit" | "drainvcrit" => thermal.junction.critical_voltage,
                "cbd0" => thermal.junction.drain.zero_bias_f * m,
                "cbs0" => thermal.junction.source.zero_bias_f * m,
                _ => continue,
            };
            close(name, actual, reference, 1e-5, 1e-25);
            count += 1;
        }
        assert!(count >= 25, "only {count} comparisons: {stdout}");
        eprintln!("{model_card} / {instance_card}: {count} comparisons");
        Ok(())
    }

    #[test]
    #[ignore = "requires installed ngspice 47"]
    fn native_occurrence_preparation() -> Result<(), Box<dyn std::error::Error>> {
        compare(
            "nsoi kox=0 tnom=20 rsh=12",
            "l=2u w=10u m=2 nrd=2 nrs=3 temp=85",
            1.0,
            &[
                ("kox", Real(0.0)),
                ("tnom", Real(20.0)),
                ("rsh", Real(12.0)),
            ],
            &[
                ("l", Real(2e-6)),
                ("w", Real(10e-6)),
                ("m", Real(2.0)),
                ("nrd", Real(2.0)),
                ("nrs", Real(3.0)),
                ("temp", Real(85.0)),
            ],
        )?;
        compare(
            "psoi rta=1e-8 cta=0.001 fmin=0.25 rdw=12 rsw=20 cj=0.001 cbd=2f",
            "l=2u w=10u m=3 rt1=100 ct1=2p temp=65",
            -1.0,
            &[
                ("psoi", ParameterValue::Flag(true)),
                ("rta", Real(1e-8)),
                ("cta", Real(0.001)),
                ("fmin", Real(0.25)),
                ("rdw", Real(12.0)),
                ("rsw", Real(20.0)),
                ("cj", Real(0.001)),
                ("cbd", Real(2e-15)),
            ],
            &[
                ("l", Real(2e-6)),
                ("w", Real(10e-6)),
                ("m", Real(3.0)),
                ("rt1", Real(100.0)),
                ("ct1", Real(2e-12)),
                ("temp", Real(65.0)),
            ],
        )?;
        compare(
            "nsoi kox=0 ld=0.7u js=0 is=1p",
            "l=1u w=10u",
            1.0,
            &[
                ("kox", Real(0.0)),
                ("ld", Real(0.7e-6)),
                ("js", Real(0.0)),
                ("is", Real(1e-12)),
            ],
            &[("l", Real(1e-6)), ("w", Real(10e-6))],
        )?;
        Ok(())
    }
}
