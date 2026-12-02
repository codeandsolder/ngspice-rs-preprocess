use model_compact_intrinsic::{
    Bsim4ModelDefaults, Bsim4Revision, Bsim4ThermalTransport, ParameterValue,
};

mod bsim4_fixture;

use bsim4_fixture::TestResult;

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
    for case in bsim4_fixture::cases(include_str!("fixtures/bsim4/transport.tsv")) {
        let case = case?;
        assert_eq!(
            case.instance_inputs,
            [] as [(&str, model_compact_intrinsic::ParameterValue); 0]
        );
        let version = case.revision.version();
        let id = case.label;
        let model = Bsim4ModelDefaults::prepare(case.revision, case.model_inputs, 315.15)?;
        let [length, width, fingers] = case.geometry.ok_or("missing geometry")?;
        let prepared = model.prepare_transport(length, width, fingers, case.temperature)?;
        for (name, value) in case.expected {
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
