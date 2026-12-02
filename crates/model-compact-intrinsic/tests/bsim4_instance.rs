use model_compact_intrinsic::{
    Bsim4InstanceDefaults, Bsim4ModelDefaults, Bsim4Revision, ParameterType, ParameterValue,
};

type TestResult = Result<(), Box<dyn std::error::Error>>;

fn revision(value: &str) -> Result<Bsim4Revision, Box<dyn std::error::Error>> {
    Ok(match value {
        "5" => Bsim4Revision::V450,
        "6" => Bsim4Revision::V464,
        "7" => Bsim4Revision::V470,
        _ => return Err(format!("unknown revision {value}").into()),
    })
}

fn model(revision: Bsim4Revision) -> Result<Bsim4ModelDefaults, Box<dyn std::error::Error>> {
    let real = [
        ("rbdb", 51.),
        ("rbsb", 52.),
        ("rbpb", 53.),
        ("rbps", 54.),
        ("rbpd", 55.),
        ("xgw", 1.5e-7),
        ("ngcon", 2.),
        ("dmcg", 2e-7),
    ];
    let integer = [
        ("rbodymod", 2),
        ("rgatemod", 3),
        ("geomod", 5),
        ("rgeomod", 1),
        ("trnqsmod", 1),
        ("acnqsmod", 1),
    ];
    Ok(Bsim4ModelDefaults::prepare(
        revision,
        real.into_iter()
            .map(|(key, value)| (key, ParameterValue::Real(value)))
            .chain(
                integer
                    .into_iter()
                    .map(|(key, value)| (key, ParameterValue::Integer(value))),
            ),
        300.15,
    )?)
}

#[test]
fn exact_native_instance_setup_matches_c() -> TestResult {
    let mut cases = 0;
    let mut comparisons = 0;
    for case in include_str!("fixtures/bsim4/instance.tsv")
        .split("case ")
        .skip(1)
    {
        let mut lines = case.lines();
        let header: Vec<_> = lines
            .next()
            .ok_or("case header")?
            .split_whitespace()
            .collect();
        let [version, label, scale] = header.as_slice() else {
            return Err("invalid header".into());
        };
        let model = model(revision(version)?)?;
        let scale = scale.parse::<f64>()?;
        let mut inputs = Vec::new();
        let mut expected = Vec::new();
        for line in lines {
            let fields: Vec<_> = line.split_whitespace().collect();
            match fields.as_slice() {
                ["input", key, kind, values @ ..] => {
                    let value = match *kind {
                        "real" => ParameterValue::Real(values[0].parse()?),
                        "integer" => ParameterValue::Integer(values[0].parse()?),
                        "flag" => ParameterValue::Flag(values[0] == "1"),
                        "vector" => ParameterValue::RealVector(
                            values.iter().map(|v| v.parse()).collect::<Result<_, _>>()?,
                        ),
                        _ => return Err(format!("unknown kind {kind}").into()),
                    };
                    inputs.push((*key, value));
                }
                ["field", key, value, given] => {
                    expected.push((*key, value.parse::<f64>()?, *given == "1"));
                }
                _ => return Err(format!("invalid row {line}").into()),
            }
        }
        let instance = Bsim4InstanceDefaults::prepare(&model, inputs, scale)?;
        for (key, value, given) in expected {
            let actual = instance.get(key).ok_or("known field")?;
            assert!(
                (actual - value).abs() <= 8. * f64::EPSILON * value.abs().max(1e-300),
                "{version}/{label}/{key}: {actual} != {value}"
            );
            assert_eq!(
                instance.is_given(key),
                Some(given),
                "{version}/{label}/{key}"
            );
            comparisons += 1;
        }
        if *label == "resets" {
            assert_eq!(instance.resets().len(), 5);
        }
        cases += 1;
    }
    assert_eq!(cases, 21);
    assert_eq!(comparisons, 805);
    Ok(())
}

#[test]
fn native_occurrence_retains_geometry_and_initial_condition_provenance() -> TestResult {
    for revision in [
        Bsim4Revision::V450,
        Bsim4Revision::V464,
        Bsim4Revision::V470,
    ] {
        let model = model(revision)?;
        let instance = Bsim4InstanceDefaults::prepare(
            &model,
            [
                ("ad", ParameterValue::Real(0.)),
                ("nrd", ParameterValue::Real(0.)),
                ("ic", ParameterValue::RealVector(vec![0.])),
            ],
            1.,
        )?;
        let [drain, source] = instance.diffusion_overrides();
        assert_eq!(drain.area_m2, Some(0.));
        assert_eq!(drain.squares, Some(0.));
        assert_eq!(source.area_m2, None);
        assert_eq!(source.squares, None);
        assert_eq!(instance.get("nrs"), Some(1.));
        assert_eq!(instance.initial_conditions(), [Some(0.), None, None]);
        assert_eq!(
            instance.bin()?.size.dc_length_m.to_bits(),
            5e-6f64.to_bits()
        );
        assert_eq!(
            revision.instance_parameter_type("wnflag"),
            (revision == Bsim4Revision::V470).then_some(ParameterType::Integer),
        );
        assert_eq!(
            revision.instance_parameters().count(),
            if revision == Bsim4Revision::V470 {
                38
            } else {
                37
            }
        );
        assert!(
            Bsim4InstanceDefaults::prepare(
                &model,
                [("ic", ParameterValue::RealVector(vec![]))],
                1.
            )
            .is_err()
        );
        assert!(
            Bsim4InstanceDefaults::prepare(&model, [("nf", ParameterValue::Integer(1))], 1.)
                .is_err()
        );
        assert!(
            Bsim4InstanceDefaults::prepare(&model, [("l", ParameterValue::Real(f64::MAX))], 2.)
                .is_err()
        );
    }
    Ok(())
}
