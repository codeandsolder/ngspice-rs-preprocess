use model_compact_intrinsic::{
    Bsim4InstanceDefaults, Bsim4ModelDefaults, Bsim4NativeChannel, Bsim4Revision, ParameterValue,
};

mod bsim4_fixture;

use bsim4_fixture::TestResult;

fn field(model: &Bsim4NativeChannel, name: &str) -> Option<f64> {
    let local = model.local;
    let layout = model.layout;
    Some(match name {
        "vth0" => local.threshold_v,
        "vfb" => local.flatband_v,
        "k2" => local.k2,
        "eta0" => local.dibl,
        "vsattemp" => local.saturation_velocity_m_per_s,
        "u0temp" => local.mobility_m2_per_vs,
        "k2ox" => local.k2_oxide_scaled,
        "vbsc" => local.body_bias_limit_v,
        "vtfbphi1" => local.flatband_surface_factors_v[0],
        "vtfbphi2" => local.flatband_surface_factors_v[1],
        "vfbzb" => local.zero_bias_flatband_v,
        "sca" => layout.well_coefficients[0],
        "scb" => layout.well_coefficients[1],
        "scc" => layout.well_coefficients[2],
        "sc" => layout.well_coefficients[3],
        "stress_mobility" => layout.stress_mobility_factor,
        "stress_velocity" => layout.stress_velocity_factor,
        "well_mobility" => layout.well_mobility_factor,
        "stress_active" => f64::from(u8::from(layout.stress_active)),
        _ => return None,
    })
}

#[test]
fn native_occurrence_channel_matches_c() -> TestResult {
    let mut cases = 0;
    let mut comparisons = 0;
    for case in bsim4_fixture::cases(include_str!("fixtures/bsim4/native_channel.tsv")) {
        let case = case?;
        let [length, width, fingers] = case.geometry.ok_or("missing geometry")?;
        let model = Bsim4ModelDefaults::prepare(case.revision, case.model_inputs, 315.15)?;
        let instance = Bsim4InstanceDefaults::prepare(
            &model,
            [
                ("l", ParameterValue::Real(length)),
                ("w", ParameterValue::Real(width)),
                ("nf", ParameterValue::Real(fingers)),
            ]
            .into_iter()
            .chain(case.instance_inputs),
            1.,
        )?;
        let channel = instance.prepare_native_channel(case.temperature)?;
        for (name, expected) in case.expected {
            let actual = field(&channel, name).ok_or("unknown physical output")?;
            let floor = match name {
                "vth0" | "vfb" | "k2" | "eta0" | "k2ox" | "vtfbphi1" | "vtfbphi2" | "vfbzb" => 1.,
                _ => 1e-300,
            };
            assert!(
                (actual - expected).abs() <= 128. * f64::EPSILON * expected.abs().max(floor),
                "{}/{}/{name}: {actual:.17e} != {expected:.17e}",
                case.revision.version(),
                case.label
            );
            comparisons += 1;
        }
        cases += 1;
    }
    assert_eq!(cases, 90);
    assert_eq!(comparisons, 1710);
    Ok(())
}

#[test]
fn native_mobility_override_and_wpe_clamps_are_explicit() -> TestResult {
    for revision in [
        Bsim4Revision::V450,
        Bsim4Revision::V464,
        Bsim4Revision::V470,
    ] {
        let model = Bsim4ModelDefaults::prepare(
            revision,
            [
                ("wpemod", ParameterValue::Real(1.)),
                ("ku0we", ParameterValue::Real(-3.)),
                ("kvth0we", ParameterValue::Real(0.1)),
            ],
            300.,
        )?;
        let instance = Bsim4InstanceDefaults::prepare(
            &model,
            [
                ("sca", ParameterValue::Real(1.)),
                ("scb", ParameterValue::Real(-0.2)),
                ("mulu0", ParameterValue::Real(1.5)),
            ],
            1.,
        )?;
        let channel = instance.prepare_native_channel(330.)?;
        assert!(channel.layout.well_mobility_clamped);
        assert_eq!(
            channel.layout.well_clamped[1],
            revision != Bsim4Revision::V450
        );
        assert_eq!(
            channel.local.mobility_m2_per_vs.to_bits(),
            (channel.size.transport.mobility.operating_low_field_si * 1.5).to_bits()
        );
        assert!((channel.local.threshold_v - channel.size.body.threshold_v).abs() > 0.09);
    }
    Ok(())
}
