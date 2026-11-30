use model_compact_intrinsic::{
    BoundParameters, ModelError, ModelVariant, MosPolarity, ParameterScope, ParameterValue,
    PreparedSoi3Model, Soi3ChannelLengthModulation, prepare_soi3_model,
};

fn prepare(inputs: &[(&str, ParameterValue)]) -> Result<PreparedSoi3Model, ModelError> {
    let source = BoundParameters::bind(
        ModelVariant::Soi3,
        ParameterScope::Model,
        [
            ("tof", ParameterValue::Real(20e-9)),
            ("tob", ParameterValue::Real(300e-9)),
            ("tb", ParameterValue::Real(500e-9)),
        ]
        .into_iter()
        .chain(inputs.iter().cloned()),
    )?;
    prepare_soi3_model(&source, 300.15)
}

fn value(model: &PreparedSoi3Model, name: &str) -> Option<ParameterValue> {
    let slot = ModelVariant::Soi3
        .parameter(ParameterScope::Model, name)?
        .slot;
    model.parameters().get_slot(slot).cloned()
}

#[test]
fn nominal_defaults_and_ordered_overrides() -> Result<(), ModelError> {
    use ParameterValue::{Flag, Real};
    let model = prepare(&[("nsub", Real(1e16)), ("etad", Real(0.0))])?;
    assert_eq!(model.polarity(), MosPolarity::Nmos);
    assert_eq!(value(&model, "u0"), Some(Real(600.0)));
    assert_eq!(value(&model, "etad"), Some(Real(1.0)));
    assert_eq!(value(&model, "chid"), None);
    assert_eq!(value(&model, "tnom"), Some(Real(300.15)));
    let alternate = prepare(&[
        ("psoi", Flag(true)),
        ("nsub", Real(1e16)),
        ("uo", Real(200.0)),
        ("u0", Real(300.0)),
        ("vtex", Real(-0.4)),
        ("delta0", Real(-1.0)),
        ("vdex", Real(-0.1)),
        ("lx", Real(1e-7)),
        ("vp", Real(0.1)),
        ("mexp", Real(2.0)),
    ])?;
    assert_eq!(alternate.polarity(), MosPolarity::Pmos);
    assert_eq!(value(&alternate, "u0"), Some(Real(300.0)));
    assert_eq!(value(&alternate, "delta0"), Some(Real(0.0)));
    assert_eq!(value(&alternate, "vdex"), Some(Real(0.1)));
    assert_eq!(
        alternate.channel_length_modulation(),
        Soi3ChannelLengthModulation::LxVp
    );
    let explicit = prepare(&[
        ("lx", Real(1e-7)),
        ("vp", Real(0.1)),
        ("mexp", Real(2.0)),
        ("lambda", Real(0.0)),
        ("vto", Real(0.4)),
        ("vtex", Real(0.9)),
    ])?;
    assert_eq!(
        explicit.channel_length_modulation(),
        Soi3ChannelLengthModulation::Lambda
    );
    assert_eq!(value(&explicit, "vfbf"), Some(Real(0.4)));
    Ok(())
}

#[test]
fn invalid_film_doping_and_polarity() {
    use ParameterValue::{Flag, Real};
    assert_eq!(
        prepare(&[("tof", Real(0.0))]),
        Err(ModelError::InvalidPhysicalParameter("tof"))
    );
    assert_eq!(
        prepare(&[("nsub", Real(1.0))]),
        Err(ModelError::InvalidPhysicalParameter("nsub"))
    );
    assert_eq!(
        prepare(&[("nsoi", Flag(true)), ("psoi", Flag(true))]),
        Err(ModelError::ConflictingPolarity)
    );
}

#[cfg(target_os = "linux")]
mod oracle {
    use super::*;
    use std::io::Write;
    use std::process::{Command, Stdio};

    fn compare(
        card: &str,
        sign: f64,
        inputs: &[(&str, ParameterValue)],
    ) -> Result<(), Box<dyn std::error::Error>> {
        let mut inputs = inputs.to_vec();
        inputs.push(("kox", ParameterValue::Real(0.0)));
        let model = prepare(&inputs)?;
        let deck = format!(
            "* stdin wrapper\nSOI3 reference\n.model xsoi {card} level=60 tof=20n tob=300n tb=500n kox=0\nVd d 0 {}\nVg g 0 {sign}\nM1 d g 0 0 0 t xsoi l=2u w=10u\n.control\nop\nshowmod m1\nquit\n.endc\n.end\n",
            sign * 0.1,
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
                && stdout.contains("SOI3 models"),
            "{stdout}\n{}",
            String::from_utf8_lossy(&output.stderr)
        );
        let mut count = 0;
        let mut mismatches = Vec::new();
        for line in stdout.lines() {
            let mut fields = line.split_whitespace();
            let (Some(name), Some(reference), None) = (fields.next(), fields.next(), fields.next())
            else {
                continue;
            };
            let Ok(reference) = reference.parse::<f64>() else {
                continue;
            };
            if matches!(name, "chid" | "chid1") {
                continue;
            }
            let actual = match value(&model, name) {
                Some(ParameterValue::Real(x)) if name == "tnom" => x - 273.15,
                Some(ParameterValue::Real(x)) => x,
                Some(ParameterValue::Integer(x)) => f64::from(x),
                _ => continue,
            };
            count += 1;
            if !actual.is_finite() || (actual - reference).abs() > reference.abs().max(1e-30) * 1e-5
            {
                mismatches.push(format!("{name}: {actual:e} != {reference:e}"));
            }
        }
        assert!(count >= 75, "{card}: only {count} numeric parameters");
        assert!(mismatches.is_empty(), "{card}: {mismatches:?}");
        eprintln!("{card}: {count} independent comparisons");
        Ok(())
    }

    #[test]
    #[ignore = "requires installed ngspice 47"]
    fn native_model_preparation() -> Result<(), Box<dyn std::error::Error>> {
        use ParameterValue::{Flag, Integer, Real};
        compare("nsoi nsub=1e16", 1.0, &[("nsub", Real(1e16))])?;
        compare(
            "psoi nsub=1e16 tpg=0 nssf=1e10 nqff=3e10 nqfb=2e10 tnom=40 etad=0",
            -1.0,
            &[
                ("psoi", Flag(true)),
                ("nsub", Real(1e16)),
                ("tpg", Integer(0)),
                ("nssf", Real(1e10)),
                ("nqff", Real(3e10)),
                ("nqfb", Real(2e10)),
                ("tnom", Real(40.0)),
                ("etad", Real(0.0)),
            ],
        )?;
        compare(
            "nsoi nsub=1e16 vtex=0.4 vdex=-0.1 delta0=-1",
            1.0,
            &[
                ("nsub", Real(1e16)),
                ("vtex", Real(0.4)),
                ("vdex", Real(-0.1)),
                ("delta0", Real(-1.0)),
            ],
        )?;
        compare(
            "nsoi nsub=1e16 vto=0.4 vfbf=0.2 vtex=0.8 kp=8e-5",
            1.0,
            &[
                ("nsub", Real(1e16)),
                ("vto", Real(0.4)),
                ("vfbf", Real(0.2)),
                ("vtex", Real(0.8)),
                ("kp", Real(8e-5)),
            ],
        )?;
        Ok(())
    }
}
