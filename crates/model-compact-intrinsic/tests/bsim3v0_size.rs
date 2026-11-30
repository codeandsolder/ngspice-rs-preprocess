use model_compact_intrinsic::{
    ModelVariant, MosPolarity, ParameterScope, ParameterType, ParameterValue,
    bsim3v0::{Bsim3V0InstanceSetup, Bsim3V0ModelSetup, size_dependent_names},
};

type TestResult = Result<(), Box<dyn std::error::Error>>;

fn fixture(input: &str) -> Result<Bsim3V0InstanceSetup, Box<dyn std::error::Error>> {
    let mut nominal = 300.15;
    let mut temperature = 300.15;
    let mut polarity = MosPolarity::Nmos;
    let mut model = Vec::new();
    let mut instance = Vec::new();
    for line in input.lines().filter(|line| !line.starts_with('#')) {
        let mut words = line.split_whitespace();
        let kind = words.next().ok_or("input scope")?;
        if kind == "t" {
            nominal = words.next().ok_or("nominal temperature")?.parse()?;
            temperature = words.next().ok_or("temperature")?.parse()?;
            continue;
        }
        let (scope, destination) = match kind {
            "m" => (ParameterScope::Model, &mut model),
            "i" => (ParameterScope::Instance, &mut instance),
            _ => return Err(format!("invalid scope {kind}").into()),
        };
        let name = words.next().ok_or("parameter name")?;
        let spec = ModelVariant::Bsim3V0
            .parameter(scope, name)
            .ok_or("schema")?;
        let value = match spec.kind {
            ParameterType::Real => ParameterValue::Real(words.next().ok_or("scalar")?.parse()?),
            ParameterType::Integer => {
                ParameterValue::Integer(words.next().ok_or("selector")?.parse()?)
            }
            ParameterType::Flag => ParameterValue::Flag(words.next().ok_or("flag")? == "1"),
            ParameterType::RealVector => ParameterValue::RealVector(
                words.by_ref().map(str::parse).collect::<Result<_, _>>()?,
            ),
            ParameterType::Text => return Err("unexpected text value".into()),
        };
        if scope == ParameterScope::Model && value == ParameterValue::Flag(true) {
            polarity = match name {
                "nmos" => MosPolarity::Nmos,
                "pmos" => MosPolarity::Pmos,
                _ => return Err("unknown polarity flag".into()),
            };
        }
        assert!(words.next().is_none(), "{line}");
        destination.push((name, value));
    }
    let prepared = Bsim3V0ModelSetup::prepare(model, polarity, nominal)?;
    Ok(prepared.prepare_instance(instance, temperature)?)
}

fn coefficient(prepared: &Bsim3V0InstanceSetup, name: &str) -> Option<f64> {
    Some(match name {
        "length" => prepared.geometry.length,
        "width" => prepared.geometry.width,
        "multiplier" => prepared.multiplier,
        "nqsmod" => f64::from(prepared.nqs_mod),
        "ad" => prepared.drain.area,
        "as" => prepared.source.area,
        "pd" => prepared.drain.perimeter,
        "ps" => prepared.source.perimeter,
        "nrd" => prepared.drain.squares,
        "nrs" => prepared.source.squares,
        "drain_conductance" => prepared.drain.series_conductance,
        "source_conductance" => prepared.source.series_conductance,
        "icvds" => prepared.initial_voltages[0],
        "icvgs" => prepared.initial_voltages[1],
        "icvbs" => prepared.initial_voltages[2],
        "off" => f64::from(u8::from(prepared.off)),
        "polarity" => match prepared.polarity {
            MosPolarity::Nmos => 1.,
            MosPolarity::Pmos => -1.,
        },
        "pb" => prepared.pb,
        "pbsw" => prepared.pbsw,
        "vtm" => prepared.thermal_voltage,
        "vcrit" => prepared.vcrit,
        "factor1" => prepared.factor1,
        _ => return prepared.pparam(name),
    })
}

fn check_fixture(reference: &str) -> TestResult {
    let (inputs, output) = reference.split_once("\n--\n").ok_or("fixture separator")?;
    let prepared = fixture(inputs)?;
    assert_eq!(prepared, fixture(inputs)?);
    let mut checked = std::collections::BTreeSet::new();
    for line in output.lines() {
        let (name, value) = line.split_once(' ').ok_or("reference row")?;
        let expected: f64 = value.parse()?;
        let actual =
            coefficient(&prepared, name).ok_or_else(|| format!("unknown coefficient {name}"))?;
        let tolerance = 2e-12 * expected.abs().max(actual.abs()).max(1e-30);
        assert!(
            actual.is_finite() && (actual - expected).abs() <= tolerance,
            "{name}: expected {expected:.17e}, actual {actual:.17e}"
        );
        assert!(checked.insert(name), "duplicate {name}");
    }
    for name in size_dependent_names() {
        assert!(
            checked.contains(name),
            "missing size-dependent parameter {name}"
        );
    }
    assert_eq!(checked.len(), 125);
    Ok(())
}

#[test]
fn native_v30_size_and_temperature_reference() -> TestResult {
    for case in [
        include_str!("fixtures/bsim3v0/default-size.txt"),
        include_str!("fixtures/bsim3v0/derived-size.txt"),
        include_str!("fixtures/bsim3v0/positive-k2-size.txt"),
        include_str!("fixtures/bsim3v0/binned-size.txt"),
    ] {
        check_fixture(case)?;
    }
    Ok(())
}

#[test]
fn independent_occurrences_and_invalid_geometry() -> TestResult {
    use ParameterValue::{Real, RealVector};
    let model = Bsim3V0ModelSetup::prepare([("rsh", Real(25.))], MosPolarity::Nmos, 300.15)?;
    let first = model.prepare_instance([("nrd", Real(2.))], 300.15)?;
    let second = model.prepare_instance([("nrd", Real(5.))], 300.15)?;
    assert_eq!(first.geometry, second.geometry);
    assert_eq!(first.drain.series_conductance, 0.02);
    assert_eq!(second.drain.series_conductance, 0.008);
    for input in [
        ("l", Real(0.)),
        ("w", Real(-1e-6)),
        ("m", Real(0.)),
        ("ic", RealVector(vec![])),
        ("ic", RealVector(vec![0.; 4])),
    ] {
        assert!(model.prepare_instance([input], 300.15).is_err());
    }
    let model = Bsim3V0ModelSetup::prepare([("dlc", Real(1e-6))], MosPolarity::Nmos, 300.15)?;
    assert!(model.prepare_instance([("l", Real(1e-6))], 300.15).is_err());
    assert!(model.prepare_instance([], 0.).is_err());
    Ok(())
}

#[test]
fn native_body_effect_warnings_are_ordered() -> TestResult {
    use ParameterValue::Real;
    use model_compact_intrinsic::bsim3v0::Bsim3V0BodyWarning;
    let model = Bsim3V0ModelSetup::prepare(
        [
            ("k2", Real(0.1)),
            ("gamma2", Real(0.3)),
            ("nsub", Real(1e17)),
            ("vbx", Real(-0.2)),
        ],
        MosPolarity::Nmos,
        300.15,
    )?;
    let instance = model.prepare_instance([], 300.15)?;
    assert_eq!(
        instance.warnings(),
        [
            Bsim3V0BodyWarning::MissingK1,
            Bsim3V0BodyWarning::IgnoredBodyParameter("nsub"),
            Bsim3V0BodyWarning::IgnoredBodyParameter("vbx"),
            Bsim3V0BodyWarning::IgnoredBodyParameter("gamma2"),
        ]
    );
    Ok(())
}
