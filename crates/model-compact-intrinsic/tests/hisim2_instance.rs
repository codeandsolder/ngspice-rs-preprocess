//! Independent source setup witnesses for HiSIM2 occurrence preparation.
use model_compact_intrinsic::{
    BoundParameters, ModelError, ModelVariant, ParameterScope, ParameterType, ParameterValue,
    PreparedHiSim2Instance, prepare_hisim2_instance, prepare_hisim2_model,
};

type TestResult = Result<(), Box<dyn std::error::Error>>;

fn source(
    scope: ParameterScope,
    values: &[(&str, ParameterValue)],
) -> Result<BoundParameters, ModelError> {
    BoundParameters::bind(
        ModelVariant::HiSim2,
        scope,
        values.iter().map(|(name, value)| (*name, value.clone())),
    )
}

fn compare(actual: f64, expected: f64, label: &str) {
    assert!(
        (actual - expected).abs() <= 2e-13 * expected.abs().max(actual.abs()),
        "{label}: actual={actual:.17e}, expected={expected:.17e}"
    );
}

fn value(instance: &PreparedHiSim2Instance, name: &str) -> f64 {
    let g = instance.geometry();
    let r = instance.resistance();
    let t = instance.temperature();
    match name {
        "gate_length_m" => g.gate_length_m,
        "gate_width_per_finger_m" => g.gate_width_per_finger_m,
        "effective_length_m" => g.effective_length_m,
        "effective_width_per_finger_m" => g.effective_width_per_finger_m,
        "effective_width_m" => g.effective_width_m,
        "drain_prime" => f64::from(u8::from(r.series_prime[0])),
        "source_prime" => f64::from(u8::from(r.series_prime[1])),
        "gate_prime" => f64::from(u8::from(r.gate_prime)),
        "body_network" => f64::from(u8::from(r.body_conductance_s.is_some())),
        "rd" => r.series_resistance_ohm[0],
        "rs" => r.series_resistance_ohm[1],
        "gd" => r.series_conductance_s[0],
        "gs" => r.series_conductance_s[1],
        "internal_gd" => r.internal_noise_conductance_s[0],
        "internal_gs" => r.internal_noise_conductance_s[1],
        "gg" => r.gate_conductance_s,
        "gbdb" => r.body_conductance_s.unwrap_or_default()[0],
        "gbpb" => r.body_conductance_s.unwrap_or_default()[1],
        "gbps" => r.body_conductance_s.unwrap_or_default()[2],
        "gbsb" => r.body_conductance_s.unwrap_or_default()[3],
        "gbpd" => r.body_conductance_s.unwrap_or_default()[4],
        "nominal_kelvin" => t.nominal_kelvin,
        "thermal_voltage_v" => t.thermal_voltage_v,
        "nominal_thermal_voltage_v" => t.nominal_thermal_voltage_v,
        "nominal_bandgap_ev" => t.nominal_bandgap_ev,
        "bandgap_ev" => t.bandgap_ev,
        "sqrt_bandgap" => t.sqrt_bandgap,
        "intrinsic_carrier_density_m3" => t.intrinsic_carrier_density_m3,
        "saturation_velocity_m_s" => t.saturation_velocity_m_s,
        "junction_inverse_thermal_voltage" => t.junction_inverse_thermal_voltage,
        "junction_temperature_factor" => t.junction_temperature_factor,
        "gate_tunneling_sqrt" => t.gate_tunneling_energy_powers[0],
        "gate_tunneling_power" => t.gate_tunneling_energy_powers[1],
        "drain_saturation_a" => t.junctions[0].saturation_a,
        "drain_secondary_saturation_a" => t.junctions[0].secondary_saturation_a,
        "drain_forward_knee_v" => t.junctions[0].forward_knee_v,
        "drain_forward_knee_exp" => t.junctions[0].forward_knee_exp,
        "source_saturation_a" => t.junctions[1].saturation_a,
        "source_secondary_saturation_a" => t.junctions[1].secondary_saturation_a,
        "source_forward_knee_v" => t.junctions[1].forward_knee_v,
        "source_forward_knee_exp" => t.junctions[1].forward_knee_exp,
        _ => {
            let name = name.strip_prefix("bin:").unwrap();
            let slot = ModelVariant::HiSim2
                .parameter(ParameterScope::Model, name)
                .unwrap()
                .slot;
            instance.binned_model_slot(slot).unwrap()
        }
    }
}

fn prepare_fixture(
    fixture: &str,
) -> Result<(PreparedHiSim2Instance, &str), Box<dyn std::error::Error>> {
    let (input, output) = fixture.split_once("--\n").unwrap();
    let mut lines = input.lines();
    let temperature = lines
        .next()
        .unwrap()
        .strip_prefix("temperature ")
        .unwrap()
        .parse::<f64>()?;
    let mut model = Vec::new();
    let mut occurrence = Vec::new();
    for line in lines {
        let mut fields = line.split_whitespace();
        let scope = fields.next().unwrap();
        let name = fields.next().unwrap();
        let raw = fields.next().unwrap();
        let (scope, destination) = if scope == "m" {
            (ParameterScope::Model, &mut model)
        } else {
            (ParameterScope::Instance, &mut occurrence)
        };
        let spec = ModelVariant::HiSim2.parameter(scope, name).unwrap();
        let parameter = match spec.kind {
            ParameterType::Real => ParameterValue::Real(raw.parse()?),
            ParameterType::Integer => ParameterValue::Integer(raw.parse()?),
            ParameterType::Flag => ParameterValue::Flag(raw.parse::<f64>()? != 0.),
            _ => panic!("unexpected field: {name}"),
        };
        destination.push((name, parameter));
    }
    let model = prepare_hisim2_model(&source(ParameterScope::Model, &model)?)?;
    let instance = prepare_hisim2_instance(
        &model,
        &source(ParameterScope::Instance, &occurrence)?,
        temperature,
    )?;
    Ok((instance, output))
}

fn witness(fixture: &str) -> TestResult {
    let (instance, output) = prepare_fixture(fixture)?;
    let mut count = 0;
    for line in output.lines() {
        let (name, expected) = line.split_once(' ').unwrap();
        compare(value(&instance, name), expected.parse()?, name);
        count += 1;
    }
    assert_eq!(count, 113);
    Ok(())
}

#[test]
fn source_setup_and_temperature_witnesses() -> TestResult {
    for fixture in [
        include_str!("fixtures/hisim2/default.txt"),
        include_str!("fixtures/hisim2/external.txt"),
        include_str!("fixtures/hisim2/dense_binning.txt"),
        include_str!("fixtures/hisim2/depletion.txt"),
    ] {
        witness(fixture)?;
    }
    Ok(())
}

#[test]
fn occurrence_given_bits_temperature_and_initial_state() -> TestResult {
    let model = prepare_hisim2_model(&source(
        ParameterScope::Model,
        &[("corbnet", ParameterValue::Integer(1))],
    )?)?;
    let occurrence = source(
        ParameterScope::Instance,
        &[
            ("temp", ParameterValue::Real(40.)),
            ("dtemp", ParameterValue::Real(5.)),
            ("ic", ParameterValue::RealVector(vec![0.4, 0.5])),
            ("corbnet", ParameterValue::Integer(0)),
        ],
    )?;
    let prepared = prepare_hisim2_instance(&model, &occurrence, 400.)?;
    compare(prepared.temperature_kelvin(), 318.15, "temperature");
    assert_eq!(prepared.initial_conditions(), [Some(0.4), Some(0.5), None]);
    assert!(prepared.resistance().body_conductance_s.is_none());
    let temperature_slot = ModelVariant::HiSim2
        .parameter(ParameterScope::Instance, "temp")
        .unwrap()
        .slot;
    assert!(prepared.explicitly_given(temperature_slot));
    let prepared = prepare_hisim2_instance(
        &model,
        &source(
            ParameterScope::Instance,
            &[("dtemp", ParameterValue::Real(-5.))],
        )?,
        400.,
    )?;
    compare(prepared.temperature_kelvin(), 395., "inherited temperature");
    assert!(!prepared.explicitly_given(temperature_slot));
    assert!(prepared.resistance().body_conductance_s.is_some());
    assert!(
        prepare_hisim2_instance(
            &model,
            &source(
                ParameterScope::Instance,
                &[("nf", ParameterValue::Real(0.))]
            )?,
            300.
        )
        .is_err()
    );
    Ok(())
}

#[test]
fn explicit_initial_conditions_preserve_component_presence() -> TestResult {
    let model = prepare_hisim2_model(&source(ParameterScope::Model, &[])?)?;
    for (fields, expected) in [
        (None, [None; 3]),
        (Some(vec![0.]), [Some(0.), None, None]),
        (Some(vec![0.1, 0.]), [Some(0.1), Some(0.), None]),
        (
            Some(vec![0.1, 0.2, -0.3]),
            [Some(0.1), Some(0.2), Some(-0.3)],
        ),
    ] {
        let inputs = fields
            .map(|values| ("ic", ParameterValue::RealVector(values)))
            .into_iter()
            .collect::<Vec<_>>();
        let bound = source(ParameterScope::Instance, &inputs)?;
        let prepared = prepare_hisim2_instance(&model, &bound, 300.15)?;
        assert_eq!(prepared.initial_conditions(), expected);
        let slot = ModelVariant::HiSim2
            .parameter(ParameterScope::Instance, "ic")
            .ok_or("IC slot")?
            .slot;
        assert_eq!(prepared.explicitly_given(slot), !inputs.is_empty());
    }
    for count in [0, 4] {
        let invalid = source(
            ParameterScope::Instance,
            &[("ic", ParameterValue::RealVector(vec![0.; count]))],
        )?;
        assert_eq!(
            prepare_hisim2_instance(&model, &invalid, 300.15),
            Err(ModelError::InvalidInitialConditions(count))
        );
    }
    Ok(())
}

#[test]
fn native_junction_current_charge_and_derivatives() -> TestResult {
    for fixture in [
        include_str!("fixtures/hisim2/junction_nmos.txt"),
        include_str!("fixtures/hisim2/junction_pmos.txt"),
        include_str!("fixtures/hisim2/junction_depletion.txt"),
        include_str!("fixtures/hisim2/junction_zero.txt"),
    ] {
        let (instance, output) = prepare_fixture(fixture)?;
        let mut count = 0;
        for line in output.lines() {
            let values = line
                .split_whitespace()
                .map(str::parse::<f64>)
                .collect::<Result<Vec<_>, _>>()?;
            let [gmin, bd, bs, ibd, ibs, gbd, gbs, qbd, qbs, capbd, capbs] = values.as_slice()
            else {
                panic!("unexpected junction fixture row");
            };
            let drain = instance.junctions()[0].evaluate(*bd, *gmin)?;
            let source = instance.junctions()[1].evaluate(*bs, *gmin)?;
            for (name, actual, expected, floor) in [
                ("ibd", drain.current.value, *ibd, 1e-24),
                ("ibs", source.current.value, *ibs, 1e-24),
                ("gbd", drain.current.voltage, *gbd, 1e-24),
                ("gbs", source.current.voltage, *gbs, 1e-24),
                ("qbd", drain.charge.value, *qbd, 1e-28),
                ("qbs", source.charge.value, *qbs, 1e-28),
                ("capbd", drain.charge.voltage, *capbd, 1e-28),
                ("capbs", source.charge.voltage, *capbs, 1e-28),
            ] {
                assert!(
                    (actual - expected).abs() <= floor + 2e-11 * expected.abs(),
                    "{name} at bd={bd}, bs={bs}: {actual:.17e} != {expected:.17e}"
                );
                count += 1;
            }
        }
        assert_eq!(count, 96);
    }
    Ok(())
}

#[test]
fn junction_derivatives_match_constitutive_laws() -> TestResult {
    let (instance, _) = prepare_fixture(include_str!("fixtures/hisim2/junction_nmos.txt"))?;
    let step = 1e-6;
    for junction in instance.junctions() {
        for voltage in [-3.0, -0.5, -0.02, 0.02, 0.5, 0.85, 1.5] {
            let point = junction.evaluate(voltage, 1e-12)?;
            let lower = junction.evaluate(voltage - step, 1e-12)?;
            let upper = junction.evaluate(voltage + step, 1e-12)?;
            for (derivative, finite_difference, floor) in [
                (
                    point.current.voltage,
                    (upper.current.value - lower.current.value) / (2.0 * step),
                    1e-20,
                ),
                (
                    point.charge.voltage,
                    (upper.charge.value - lower.charge.value) / (2.0 * step),
                    1e-24,
                ),
            ] {
                assert!(
                    (derivative - finite_difference).abs() <= floor + 1e-7 * derivative.abs(),
                    "derivative at {voltage}: {derivative:.17e} != {finite_difference:.17e}"
                );
            }
        }
        let zero = junction.evaluate(0., 0.)?;
        assert_eq!(zero.current.value, 0.);
        assert_eq!(zero.charge.value, 0.);
    }
    Ok(())
}

fn channel_value(instance: &PreparedHiSim2Instance, name: &str) -> f64 {
    let c = instance.channel();
    match name {
        "nsubc" => c.doping.channel_m3,
        "nsubp" => c.doping.pocket_m3,
        "nsub" => c.doping.substrate_m3,
        "ptovr0" => c.doping.pocket_overlap_log,
        "muecb0" => c.mobility.coulomb[0],
        "muecb1" => c.mobility.coulomb[1],
        "mueph1" => c.mobility.phonon_reference,
        "mueph" => c.mobility.phonon,
        "mphn0" => c.mobility.phonon_temperature[0],
        "mphn1" => c.mobility.phonon_temperature[1],
        "muesr" => c.mobility.roughness,
        "ndep_o_esi" => c.mobility.effective_field[0],
        "ninv_o_esi" => c.mobility.effective_field[1],
        "ninvd" => c.mobility.inversion_length,
        "qnsub" => c.electrostatics.charge_density[0],
        "qnsub_esi" => c.electrostatics.charge_density[1],
        "cnst0" => c.electrostatics.bulk_charge[0],
        "cnst1" => c.electrostatics.bulk_charge[1],
        "pb2" => c.electrostatics.bulk_potentials_v[0],
        "pb20" => c.electrostatics.bulk_potentials_v[1],
        "pb2c" => c.electrostatics.bulk_potentials_v[2],
        "pb2over" => c.electrostatics.overlap[0],
        "cnst0over" => c.electrostatics.overlap[1],
        "wdpl" => c.electrostatics.depletion_width[0],
        "wdplp" => c.electrostatics.depletion_width[1],
        "ptovr" => c.electrostatics.pocket_overlap_v,
        "costi00" => c.electrostatics.sti[0],
        "costi0" => c.electrostatics.sti[1],
        "costi1" => c.electrostatics.sti[2],
        "cecox" => c.electrostatics.oxide_permittivity,
        "cnstpgd" => c.electrostatics.poly_depletion,
        "ndepm" => c.depletion_mode.map_or(0., |d| d.doping_m3),
        "Pb2n" => c.depletion_mode.map_or(0., |d| d.potentials_v[0]),
        "Vbipn" => c.depletion_mode.map_or(0., |d| d.potentials_v[1]),
        "depmphn0" => c.depletion_mode.map_or(0., |d| d.phonon_temperature[0]),
        "depmphn1" => c.depletion_mode.map_or(0., |d| d.phonon_temperature[1]),
        "depvmax" => c.depletion_mode.map_or(0., |d| d.velocity_m_s),
        "depleak" => c.depletion_mode.map_or(0., |d| d.leakage),
        "depmue0" => c.depletion_mode.map_or(0., |d| d.mobility[0][0]),
        "depmue1" => c.depletion_mode.map_or(0., |d| d.mobility[0][1]),
        "depmueback0" => c.depletion_mode.map_or(0., |d| d.mobility[1][0]),
        "depmueback1" => c.depletion_mode.map_or(0., |d| d.mobility[1][1]),
        "depvdsef1" => c.depletion_mode.map_or(0., |d| d.drain_bias[0]),
        "depvdsef2" => c.depletion_mode.map_or(0., |d| d.drain_bias[1]),
        _ => panic!("unknown channel fixture value: {name}"),
    }
}

#[test]
fn native_layout_and_channel_material_preparation() -> TestResult {
    for fixture in [
        include_str!("fixtures/hisim2/channel_default.txt"),
        include_str!("fixtures/hisim2/channel_stress.txt"),
        include_str!("fixtures/hisim2/channel_dfm.txt"),
        include_str!("fixtures/hisim2/channel_depletion.txt"),
    ] {
        let (instance, output) = prepare_fixture(fixture)?;
        let mut count = 0;
        for line in output.lines() {
            let (name, expected) = line.split_once(' ').unwrap();
            let name = name.strip_prefix("channel:").unwrap();
            compare(channel_value(&instance, name), expected.parse()?, name);
            count += 1;
        }
        assert_eq!(count, 44);
    }
    Ok(())
}

#[test]
fn native_transport_preparation() -> TestResult {
    for fixture in [
        include_str!("fixtures/hisim2/transport_default.txt"),
        include_str!("fixtures/hisim2/transport_modifiers.txt"),
        include_str!("fixtures/hisim2/transport_sc3_n.txt"),
        include_str!("fixtures/hisim2/transport_sc3_p.txt"),
        include_str!("fixtures/hisim2/transport_sc3_unchanged.txt"),
    ] {
        let (instance, output) = prepare_fixture(fixture)?;
        let t = &instance.channel().transport;
        let mut count = 0;
        for line in output.lines() {
            let (name, expected) = line.split_once(' ').unwrap();
            let actual = match name.strip_prefix("transport:").unwrap() {
                "clmmod" => t.channel_modulation,
                "lgatesm" => t.short_channel_length_m,
                "dVthsm" => t.short_channel_threshold_v,
                "wsti" => t.sti_width_m,
                "ddlt" => t.drain_transition,
                "vg2const" => t.substrate_current[0],
                "xvbs" => t.substrate_current[1],
                "xgate" => t.substrate_current[2],
                "xsub1" => t.substrate_current[3],
                "xsub2" => t.substrate_current[4],
                "cfrng" => t.fringing_capacitance_f,
                "cqyb0" => t.lateral_charge,
                "ptl0" => t.parasitic_channel[0],
                "pt40" => t.parasitic_channel[1],
                "gdl0" => t.parasitic_channel[2],
                "sc3" => t.effective_sc3,
                _ => panic!("unexpected transport quantity {name}"),
            };
            compare(actual, expected.parse()?, name);
            count += 1;
        }
        assert_eq!(count, 16);
    }
    Ok(())
}

#[test]
fn native_bias_confinement_and_symmetry() -> TestResult {
    use model_compact_intrinsic::HiSim2BodyBiasRegion;
    for fixture in [
        include_str!("fixtures/hisim2/bias_nmos.txt"),
        include_str!("fixtures/hisim2/bias_pmos.txt"),
        include_str!("fixtures/hisim2/bias_depletion.txt"),
        include_str!("fixtures/hisim2/bias_low_doping.txt"),
    ] {
        let (instance, output) = prepare_fixture(fixture)?;
        let mut count = 0;
        for line in output.lines() {
            let values = line
                .split_whitespace()
                .map(str::parse::<f64>)
                .collect::<Result<Vec<_>, _>>()?;
            let [
                body,
                drain,
                confined,
                slope,
                curvature,
                region,
                voltage,
                drain_slope,
                body_slope,
            ] = values.as_slice()
            else {
                panic!("unexpected bias fixture row");
            };
            let b = instance.bias().confine_body(*body)?;
            let s = instance.bias().symmetry(b, *drain)?;
            compare(b.confined_v, *confined, "confined body voltage");
            compare(b.evaluation_slope, *slope, "native body evaluation slope");
            compare(b.curvature, *curvature, "body confinement curvature");
            let flag = match b.region {
                HiSim2BodyBiasRegion::ReverseExtrapolation => -1.,
                HiSim2BodyBiasRegion::Direct => 0.,
                HiSim2BodyBiasRegion::ForwardConfinement => 1.,
            };
            assert_eq!(flag, *region);
            compare(s.voltage, *voltage, "symmetry voltage");
            compare(s.drain_slope, *drain_slope, "symmetry drain derivative");
            compare(s.body_slope, *body_slope, "native symmetry body derivative");
            count += 1;
        }
        assert_eq!(count, 11);
    }
    Ok(())
}

#[test]
fn body_confinement_and_symmetry_derivatives_follow_their_laws() -> TestResult {
    let (instance, _) = prepare_fixture(include_str!("fixtures/hisim2/bias_depletion.txt"))?;
    let bias = instance.bias();
    let step = 1e-5;
    for v in [-12., -2., 0.5, 0.8, 1.2] {
        let b = bias.confine_body(v)?;
        let upper = bias.confine_body(v + step)?;
        let lower = bias.confine_body(v - step)?;
        let numerical = (upper.confined_v - lower.confined_v) / (2. * step);
        assert!((numerical - b.slope).abs() < 1e-7);
        let numerical = (upper.slope - lower.slope) / (2. * step);
        assert!((numerical - b.curvature).abs() < 1e-6);
        for drain in [0.02, 0.1, 0.4] {
            let s = bias.symmetry(b, drain)?;
            let plus = bias.symmetry(b, drain + step)?;
            let minus = bias.symmetry(b, drain - step)?;
            let numerical = (plus.voltage - minus.voltage) / (2. * step);
            assert!((numerical - s.drain_slope).abs() < 1e-7);
            let plus = bias.symmetry(upper, drain)?;
            let minus = bias.symmetry(lower, drain)?;
            let numerical = (plus.voltage - minus.voltage) / (2. * step);
            assert!((numerical - s.body_slope).abs() < 1e-7);
        }
    }
    Ok(())
}
