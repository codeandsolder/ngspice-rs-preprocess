use model_compact_intrinsic::{
    Bsim4Electrostatics, Bsim4ModelDefaults, Bsim4Revision, ParameterValue,
};

mod bsim4_fixture;

use bsim4_fixture::TestResult;

fn field(model: &Bsim4Electrostatics, name: &str) -> Option<f64> {
    let depletion = model.depletion;
    let body = model.body;
    let bias = model.bias;
    let tunneling = model.gate_tunneling;
    Some(match name {
        "cgdo" => model.overlap_capacitances_f[0],
        "cgso" => model.overlap_capacitances_f[1],
        "cgbo" => model.overlap_capacitances_f[2],
        "ndep" => depletion.doping_per_cm3,
        "phi" => depletion.surface_potential_v,
        "sqrtphi" => depletion.sqrt_surface_potential,
        "phis3" => depletion.surface_potential_power_3_2,
        "xdep0" => depletion.depletion_width_m,
        "sqrtxdep0" => depletion.sqrt_depletion_width,
        "litl" => depletion.lateral_length_m,
        "vbi" => depletion.built_in_potential_v,
        "vfbsd" => depletion.source_drain_flatband_v,
        "cdep0" => depletion.depletion_capacitance_f_per_m2,
        "ldeb" => depletion.debye_length_m,
        "acde" => depletion.accumulation_coefficient,
        "gamma1" => body.gamma1,
        "gamma2" => body.gamma2,
        "vbx" => body.vbx_v,
        "vbm" => body.vbm_v,
        "k1" => body.k1,
        "k2" => body.k2,
        "vfb" => body.flatband_v,
        "vth0" => body.threshold_v,
        "k1ox" => bias.k1_oxide_scaled,
        "theta0vb0" => bias.theta0vb0,
        "thetarout" => bias.theta_rout,
        "mstar" => bias.inversion_smoothing,
        "mstarcv" => bias.cv_inversion_smoothing?,
        "voffcbn" => bias.subthreshold_offset_v,
        "voffcbncv" => bias.cv_offset_v?,
        "vfbzbfactor" => bias.zero_bias_flatband_factor_v,
        "toxratio" => tunneling.oxide_ratio,
        "toxratioedge" => tunneling.edge_oxide_ratio,
        "aechvb" => tunneling.channel_prefactor,
        "bechvb" => tunneling.channel_exponent,
        "aechvbedge" | "aechvbedges" => tunneling.edge_prefactors[1],
        "aechvbedged" => tunneling.edge_prefactors[0],
        "bechvbedge" => tunneling.edge_exponent,
        _ => return None,
    })
}

#[test]
fn size_level_electrostatics_matches_native_c() -> TestResult {
    let mut cases = 0;
    let mut comparisons = 0;
    for case in bsim4_fixture::cases(include_str!("fixtures/bsim4/electrostatics.tsv")) {
        let case = case?;
        assert_eq!(
            case.instance_inputs,
            [] as [(&str, model_compact_intrinsic::ParameterValue); 0]
        );
        let version = case.revision.version();
        let id = case.label;
        let model = Bsim4ModelDefaults::prepare(case.revision, case.model_inputs, 315.15)?;
        let [length, width, fingers] = case.geometry.ok_or("missing geometry")?;
        let prepared = model.prepare_electrostatics(length, width, fingers, case.temperature)?;
        for (name, value) in case.expected {
            let actual = field(&prepared, name).ok_or("unknown physical output")?;
            // These equations include subtractive cancellation in the
            // body-effect calculation. A small absolute floor is only
            // meaningful for voltages and their derived dimensionless
            // factors, never for small capacitance or geometric measures.
            let floor = match name {
                "vbx" | "vbm" | "k1" | "k2" | "vfb" | "vth0" | "vfbzbfactor" | "k1ox" => 1.,
                _ => 1e-300,
            };
            assert!(
                (actual - value).abs() <= 128. * f64::EPSILON * value.abs().max(floor),
                "{version}/{id}/{name}: {actual:.17e} != {value:.17e}"
            );
            comparisons += 1;
        }
        cases += 1;
    }
    assert_eq!(cases, 86);
    assert_eq!(comparisons, 3_196);
    Ok(())
}

#[test]
fn invalid_depletion_is_not_silently_clamped() -> TestResult {
    let model = Bsim4ModelDefaults::prepare(
        Bsim4Revision::V470,
        [("ndep", ParameterValue::Real(0.))],
        300.,
    )?;
    assert!(model.prepare_electrostatics(1e-6, 4e-6, 2., 300.).is_err());
    Ok(())
}

#[test]
fn occurrence_primaries_precede_dependent_channel_coefficients() -> TestResult {
    use model_compact_intrinsic::{Bsim4ChannelModifiers, MosPolarity};

    for case in bsim4_fixture::cases(include_str!("fixtures/bsim4/electrostatics.tsv")) {
        let case = case?;
        let model = Bsim4ModelDefaults::prepare(case.revision, case.model_inputs, 315.15)?;
        let [length, width, fingers] = case.geometry.ok_or("missing geometry")?;
        let native = model.prepare_electrostatics(length, width, fingers, case.temperature)?;
        let primary =
            model.prepare_primary_electrostatics(length, width, fingers, case.temperature)?;
        let base = primary.coefficients();
        assert_eq!(primary.size(), native.transport.binned.size);
        let modifiers = Bsim4ChannelModifiers {
            threshold_shift_v: 0.125,
            mobility_multiplier: 1.5,
            body_effect_shift_sqrt_v: 0.25,
            subthreshold_factor_shift: -0.125,
        };
        let modified = modifiers.apply(base)?;
        let prepared = primary.complete_modified(modified)?;
        let sign: f64 = if model.polarity() == MosPolarity::Nmos {
            1.
        } else {
            -1.
        };
        let near = |actual: f64, expected: f64| {
            assert!(
                (actual - expected).abs() <= 128. * f64::EPSILON * expected.abs().max(1e-30),
                "{actual:.17e} != {expected:.17e}"
            );
        };
        near(prepared.body.threshold_v, base.threshold_voltage_v + 0.125);
        near(
            prepared.body.flatband_v,
            sign.mul_add(0.125, native.body.flatband_v),
        );
        near(prepared.body.k1, base.body_effect_sqrt_v + 0.25);
        near(
            prepared.transport.mobility.operating_low_field_si,
            1.5 * base.mobility_m2_per_vs,
        );
        near(
            prepared.transport.offsets.subthreshold_factor,
            base.subthreshold_factor - 0.125,
        );
        let oxide = native.material.oxide;
        let ratio = oxide.electrical_thickness_m / oxide.mobility_reference_thickness_m;
        near(
            prepared.bias.k1_oxide_scaled,
            (base.body_effect_sqrt_v + 0.25) * ratio,
        );
        let pocket = (1.
            + native.transport.binned.get("lpe0").ok_or("missing LPE0")?
                / native.transport.binned.size.dc_length_m)
            .sqrt();
        let delta =
            0.25 * native.depletion.sqrt_surface_potential * ratio.mul_add(pocket - 1., -1.);
        near(
            prepared.bias.zero_bias_flatband_factor_v,
            native.bias.zero_bias_flatband_factor_v + delta,
        );
        assert_eq!(prepared.transport.binned, native.transport.binned);
        assert_eq!(
            prepared.overlap_capacitances_f,
            native.overlap_capacitances_f
        );
        assert_eq!(
            model.prepare_electrostatics(length, width, fingers, case.temperature)?,
            native
        );
    }
    Ok(())
}
