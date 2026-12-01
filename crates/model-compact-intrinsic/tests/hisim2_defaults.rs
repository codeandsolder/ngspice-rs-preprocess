//! `HiSIM2` source-card setup tests and independent native reference comparisons.

use model_compact_intrinsic::{
    BoundParameters, ModelError, ModelVariant, MosPolarity, ParameterScope, ParameterType,
    ParameterValue, PreparedHiSim2Model, prepare_hisim2_model,
};

fn prepare(inputs: &[(&str, ParameterValue)]) -> Result<PreparedHiSim2Model, ModelError> {
    let source = BoundParameters::bind(
        ModelVariant::HiSim2,
        ParameterScope::Model,
        inputs.iter().map(|(name, value)| (*name, value.clone())),
    )?;
    prepare_hisim2_model(&source)
}

fn param<'a>(model: &'a PreparedHiSim2Model, name: &str) -> Option<&'a ParameterValue> {
    let slot = ModelVariant::HiSim2
        .parameter(ParameterScope::Model, name)?
        .slot;
    model.parameters().get_slot(slot)
}

#[test]
fn all_numeric_model_slots_prepared() -> Result<(), ModelError> {
    let model = prepare(&[])?;
    for spec in ModelVariant::HiSim2.parameters(ParameterScope::Model) {
        if spec.kind != ParameterType::Flag {
            assert!(
                model.parameters().get_slot(spec.slot).is_some(),
                "{}",
                spec.name
            );
        }
    }
    assert_eq!(model.polarity(), MosPolarity::Nmos);
    assert_eq!(
        param(&model, "version"),
        Some(&ParameterValue::Integer(280))
    );
    assert_eq!(param(&model, "tnom"), Some(&ParameterValue::Real(27.0)));
    Ok(())
}

#[test]
fn physical_modes_and_explicit_values() -> Result<(), ModelError> {
    let model = prepare(&[
        ("pmos", ParameterValue::Flag(true)),
        ("coddlt", ParameterValue::Integer(0)),
        ("corecip", ParameterValue::Integer(0)),
        ("sc2", ParameterValue::Real(0.25)),
        ("noise", ParameterValue::Integer(0)),
        ("tnom", ParameterValue::Real(42.0)),
    ])?;
    assert_eq!(model.polarity(), MosPolarity::Pmos);
    for (name, value) in [
        ("bb", 1.0),
        ("mueph1", 9e3),
        ("vgsmin", 5.0),
        ("ddltslp", 0.0),
        ("ddltict", 10.0),
        ("sc2", 0.25),
        ("tnom", 42.0),
    ] {
        assert_eq!(
            param(&model, name),
            Some(&ParameterValue::Real(value)),
            "{name}"
        );
    }
    assert_eq!(param(&model, "noise"), Some(&ParameterValue::Integer(1)));
    let sc2 = ModelVariant::HiSim2
        .parameter(ParameterScope::Model, "sc2")
        .unwrap()
        .slot;
    let default_model = prepare(&[("sc2", ParameterValue::Real(0.25))])?;
    assert_eq!(
        param(&default_model, "sc2"),
        Some(&ParameterValue::Real(0.0))
    );
    assert!(default_model.explicitly_given(sc2));
    let depletion = prepare(&[
        ("codep", ParameterValue::Integer(1)),
        ("corsrd", ParameterValue::Integer(1)),
        ("corecip", ParameterValue::Integer(1)),
        ("nsubc", ParameterValue::Real(8e16)),
        ("ndepm", ParameterValue::Real(1e14)),
    ])?;
    assert_eq!(
        param(&depletion, "corsrd"),
        Some(&ParameterValue::Integer(-1))
    );
    assert_eq!(
        param(&depletion, "corecip"),
        Some(&ParameterValue::Integer(0))
    );
    assert_eq!(param(&depletion, "vfbc"), Some(&ParameterValue::Real(0.2)));
    assert_eq!(
        param(&depletion, "nsubc"),
        Some(&ParameterValue::Real(8e16))
    );
    assert_eq!(
        param(&depletion, "ndepm"),
        Some(&ParameterValue::Real(5e15))
    );
    assert_eq!(
        prepare(&[("version", ParameterValue::Integer(270))]),
        Err(ModelError::UnknownHiSim2Version(270))
    );
    assert!(matches!(
        prepare(&[("coddlt", ParameterValue::Integer(2))]),
        Err(ModelError::InvalidSelector { .. })
    ));
    Ok(())
}

#[cfg(target_os = "linux")]
mod native {
    use super::*;
    use std::{
        fmt::Write as _,
        io::Write,
        process::{Command, Stdio},
    };

    fn compare(
        card: &str,
        gate: f64,
        inputs: &[(&str, ParameterValue)],
    ) -> Result<(), Box<dyn std::error::Error>> {
        let model = prepare(inputs)?;
        let mut circuit = format!(
            "* wrapper\n* HiSIM2 2.8.0 native setup\n.model x {card} level=68\nVd d 0 {gate}\nVg g 0 {gate}\nM1 d g 0 0 x l=10u w=50u\n.control\nset numdgt=16\nop\n"
        );
        for spec in ModelVariant::HiSim2.parameters(ParameterScope::Model) {
            if spec.kind != ParameterType::Flag {
                writeln!(circuit, "print @x[{}]", spec.name)?;
            }
        }
        circuit.push_str("quit\n.endc\n.end\n");
        let directory = tempfile::tempdir()?;
        let mut child = Command::new("ngspice")
            .args(["-b", "/dev/stdin"])
            .current_dir(directory.path())
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()?;
        child
            .stdin
            .take()
            .ok_or("missing piped ngspice stdin")?
            .write_all(circuit.as_bytes())?;
        let output = child.wait_with_output()?;
        let stdout = String::from_utf8(output.stdout)?;
        assert!(
            output.status.success()
                && stdout.contains("2.80 is selected for VERSION")
                && stdout.contains("No. of Data Rows : 1"),
            "{stdout}\n{}",
            String::from_utf8_lossy(&output.stderr)
        );
        let mut count = 0;
        for line in stdout.lines() {
            let Some((name, value)) = line.trim().split_once(" = ") else {
                continue;
            };
            let Some(name) = name
                .strip_prefix("@x[")
                .and_then(|name| name.strip_suffix(']'))
            else {
                continue;
            };
            let reference = value.parse::<f64>()?;
            let spec = ModelVariant::HiSim2
                .parameter(ParameterScope::Model, name)
                .ok_or_else(|| format!("unknown native scalar: {name}"))?;
            let actual = match model.parameters().get_slot(spec.slot) {
                Some(ParameterValue::Real(value)) => *value,
                Some(ParameterValue::Integer(value)) => f64::from(*value),
                _ => return Err(format!("missing native scalar: {name}").into()),
            };
            assert!(
                (actual - reference).abs() <= 1e-14 * reference.abs().max(1e-99),
                "{card}: {name} prepared {actual:e}, native {reference:e}"
            );
            count += 1;
        }
        eprintln!("{card}: {count} independent model scalar comparisons");
        assert_eq!(count, 544);
        Ok(())
    }

    #[test]
    #[ignore = "requires installed native ngspice 47"]
    fn native_model_setup() -> Result<(), Box<dyn std::error::Error>> {
        compare("nmos", 1.0, &[])?;
        compare(
            "pmos coddlt=0 corecip=0 sc2=0.25 tnom=42",
            -1.0,
            &[
                ("pmos", ParameterValue::Flag(true)),
                ("coddlt", ParameterValue::Integer(0)),
                ("corecip", ParameterValue::Integer(0)),
                ("sc2", ParameterValue::Real(0.25)),
                ("tnom", ParameterValue::Real(42.0)),
            ],
        )?;
        compare(
            "nmos codep=1 corecip=1 corsrd=1 nsubc=8e16 ndepm=1e14",
            1.0,
            &[
                ("codep", ParameterValue::Integer(1)),
                ("corecip", ParameterValue::Integer(1)),
                ("corsrd", ParameterValue::Integer(1)),
                ("nsubc", ParameterValue::Real(8e16)),
                ("ndepm", ParameterValue::Real(1e14)),
            ],
        )?;
        compare(
            "nmos version=280 noise=0 sc2=0.25 nsubpfac=0.1 nsubpdlt=0.2",
            1.0,
            &[
                ("version", ParameterValue::Integer(280)),
                ("noise", ParameterValue::Integer(0)),
                ("sc2", ParameterValue::Real(0.25)),
                ("nsubpfac", ParameterValue::Real(0.1)),
                ("nsubpdlt", ParameterValue::Real(0.2)),
            ],
        )?;
        Ok(())
    }
}
