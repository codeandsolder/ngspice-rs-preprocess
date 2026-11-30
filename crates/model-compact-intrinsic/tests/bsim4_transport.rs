use model_compact_intrinsic::{
    Bsim4ModelDefaults, Bsim4Revision, Bsim4ThermalTransport, ParameterValue,
};

type TestResult = Result<(), Box<dyn std::error::Error>>;

fn field(model: &Bsim4ThermalTransport, name: &str) -> Option<f64> {
    let mobility = model.mobility;
    let resistance = model.resistance;
    let offsets = model.offsets;
    Some(match name {
        "abulkcvfactor" => model.bulk_cv_factor,
        "ua" => mobility.degradation[0],
        "ub" => mobility.degradation[1],
        "uc" => mobility.degradation[2],
        "ud" => mobility.degradation[3],
        "vsattemp" => mobility.saturation_velocity_m_per_s,
        "rds0" => resistance.internal[0],
        "rdswmin" => resistance.internal[1],
        "rd0" => resistance.external[0][0],
        "rdwmin" => resistance.external[0][1],
        "rs0" => resistance.external[1][0],
        "rswmin" => resistance.external[1][1],
        "u0" => mobility.low_field_si,
        "u0temp" => mobility.operating_low_field_si,
        "eu" => mobility.field_exponent,
        "ucs" => mobility.coulomb_scattering?,
        "vfbsdoff" => offsets.source_drain_flatband_v,
        "voff" => offsets.subthreshold_v,
        "nfactor" => offsets.subthreshold_factor,
        "voffcv" => offsets.capacitance_v,
        "eta0" => offsets.dibl,
        "tfactor" => model.velocity_limit.map_or(0., |limit| limit.factor),
        "lc" => model.velocity_limit.map_or(0., |limit| limit.length_m),
        _ => return None,
    })
}

#[test]
fn exact_transport_matches_native_thermal_stage() -> TestResult {
    let mut cases = 0;
    let mut comparisons = 0;
    let mut clamps = 0;
    for case in include_str!("fixtures/bsim4/transport.tsv")
        .split("case ")
        .skip(1)
    {
        let mut lines = case.lines();
        let header: Vec<_> = lines
            .next()
            .ok_or("case header")?
            .split_whitespace()
            .collect();
        let [version, id, temperature, length, width, fingers] = header.as_slice() else {
            return Err("invalid header".into());
        };
        let revision = match *version {
            "5" => Bsim4Revision::V450,
            "6" => Bsim4Revision::V464,
            "7" => Bsim4Revision::V470,
            _ => return Err(format!("invalid version {version}").into()),
        };
        let mut inputs = Vec::new();
        let mut expected = Vec::new();
        for line in lines {
            let columns: Vec<_> = line.split_whitespace().collect();
            match columns.as_slice() {
                ["input", name, kind, value] => {
                    let parameter = match *kind {
                        "real" => ParameterValue::Real(value.parse()?),
                        "integer" => ParameterValue::Integer(value.parse()?),
                        "flag" => ParameterValue::Flag(*value == "1"),
                        _ => return Err(format!("invalid input {line}").into()),
                    };
                    inputs.push((*name, parameter));
                }
                ["field", name, value] => expected.push((*name, value.parse::<f64>()?)),
                _ => return Err(format!("invalid fixture {line}").into()),
            }
        }
        let model = Bsim4ModelDefaults::prepare(revision, inputs, 315.15)?;
        let prepared = model.prepare_transport(
            length.parse()?,
            width.parse()?,
            fingers.parse()?,
            temperature.parse()?,
        )?;
        for (name, value) in expected {
            let actual = field(&prepared, name).ok_or("unknown physical output")?;
            assert!(
                (actual - value).abs() <= 64. * f64::EPSILON * value.abs().max(1e-300),
                "{version}/{id}/{name}: {actual:.17e} != {value:.17e}"
            );
            comparisons += 1;
        }
        clamps += prepared
            .resistance
            .external_clamped
            .into_iter()
            .flatten()
            .filter(|x| *x)
            .count();
        cases += 1;
    }
    assert_eq!(cases, 72);
    assert_eq!(comparisons, 1636);
    assert!(clamps > 0);
    Ok(())
}

#[test]
fn release_specific_temperature_semantics_are_explicit() -> TestResult {
    for revision in [
        Bsim4Revision::V450,
        Bsim4Revision::V464,
        Bsim4Revision::V470,
    ] {
        let model =
            Bsim4ModelDefaults::prepare(revision, [("tempmod", ParameterValue::Integer(3))], 300.)?;
        let transport = model.prepare_transport(1e-6, 4e-6, 2., 350.)?;
        assert_eq!(
            model.get("tempmod"),
            Some(if revision == Bsim4Revision::V450 {
                0.
            } else {
                3.
            })
        );
        assert_eq!(
            transport.mobility.coulomb_scattering.is_some(),
            revision != Bsim4Revision::V450
        );
        assert!(transport.velocity_limit.is_none());
        for temp in [0., -1., f64::INFINITY, f64::NAN] {
            assert!(model.prepare_transport(1e-6, 4e-6, 2., temp).is_err());
        }
    }
    Ok(())
}
