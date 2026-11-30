use model_compact_intrinsic::{
    Bsim4Electrostatics, Bsim4ModelDefaults, Bsim4Revision, ParameterValue,
};

type TestResult = Result<(), Box<dyn std::error::Error>>;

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
    for case in include_str!("fixtures/bsim4/electrostatics.tsv")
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
        let prepared = model.prepare_electrostatics(
            length.parse()?,
            width.parse()?,
            fingers.parse()?,
            temperature.parse()?,
        )?;
        for (name, value) in expected {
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
