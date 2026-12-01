//! Independent source setup witnesses for `HiSIM2` occurrence preparation.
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

fn value(instance: &PreparedHiSim2Instance, name: &str) -> Result<f64, Box<dyn std::error::Error>> {
    let g = instance.geometry();
    let r = instance.resistance();
    let t = instance.temperature();
    Ok(match name {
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
            let name = name
                .strip_prefix("bin:")
                .ok_or_else(|| format!("unknown witness field: {name}"))?;
            let slot = ModelVariant::HiSim2
                .parameter(ParameterScope::Model, name)
                .ok_or_else(|| format!("unknown binned parameter: {name}"))?
                .slot;
            instance
                .binned_model_slot(slot)
                .ok_or_else(|| format!("missing binned parameter: {name}"))?
        }
    })
}

fn prepare_fixture(
    fixture: &str,
) -> Result<(PreparedHiSim2Instance, &str), Box<dyn std::error::Error>> {
    let (input, output) = fixture
        .split_once("--\n")
        .ok_or("missing witness section separator")?;
    let mut lines = input.lines();
    let temperature = lines
        .next()
        .ok_or("missing witness temperature")?
        .strip_prefix("temperature ")
        .ok_or("invalid witness temperature")?
        .parse::<f64>()?;
    let mut model = Vec::new();
    let mut occurrence = Vec::new();
    for line in lines {
        let mut fields = line.split_whitespace();
        let scope = fields.next().ok_or("missing parameter scope")?;
        let name = fields.next().ok_or("missing parameter name")?;
        let raw = fields.next().ok_or("missing parameter value")?;
        let (scope, destination) = match scope {
            "m" => (ParameterScope::Model, &mut model),
            "i" => (ParameterScope::Instance, &mut occurrence),
            _ => return Err(format!("unknown witness scope: {scope}").into()),
        };
        let spec = ModelVariant::HiSim2
            .parameter(scope, name)
            .ok_or_else(|| format!("unknown parameter: {name}"))?;
        let parameter = match spec.kind {
            ParameterType::Real => ParameterValue::Real(raw.parse()?),
            ParameterType::Integer => ParameterValue::Integer(raw.parse()?),
            ParameterType::Flag => ParameterValue::Flag(raw.parse::<f64>()? != 0.),
            _ => return Err(format!("unexpected field: {name}").into()),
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
        let (name, expected) = line
            .split_once(' ')
            .ok_or("missing witness value separator")?;
        compare(value(&instance, name)?, expected.parse()?, name);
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
            let [
                gmin,
                bd,
                bs,
                ibd,
                ibs,
                gbd,
                gbs,
                qbd,
                qbs,
                drain_capacitance,
                source_capacitance,
            ] = values.as_slice()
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
                ("capbd", drain.charge.voltage, *drain_capacitance, 1e-28),
                ("capbs", source.charge.voltage, *source_capacitance, 1e-28),
            ] {
                assert!(
                    (actual - expected).abs() <= 2e-11_f64.mul_add(expected.abs(), floor),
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
                    (derivative - finite_difference).abs()
                        <= 1e-7_f64.mul_add(derivative.abs(), floor),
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

fn channel_value(
    instance: &PreparedHiSim2Instance,
    name: &str,
) -> Result<f64, Box<dyn std::error::Error>> {
    let c = instance.channel();
    Ok(match name {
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
        _ => return Err(format!("unknown channel fixture value: {name}").into()),
    })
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
            compare(channel_value(&instance, name)?, expected.parse()?, name);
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

#[test]
fn native_gate_electrostatics() -> TestResult {
    for fixture in [
        include_str!("fixtures/hisim2/gate_default.txt"),
        include_str!("fixtures/hisim2/gate_pmos.txt"),
        include_str!("fixtures/hisim2/gate_depletion.txt"),
        include_str!("fixtures/hisim2/gate_cutoff.txt"),
        include_str!("fixtures/hisim2/gate_qme2_zero.txt"),
        include_str!("fixtures/hisim2/gate_constant.txt"),
    ] {
        let (instance, output) = prepare_fixture(fixture)?;
        let mut count = 0;
        for line in output.lines() {
            let values = line
                .split_whitespace()
                .map(str::parse::<f64>)
                .collect::<Result<Vec<_>, _>>()?;
            assert_eq!(values.len(), 71);
            let bias = [values[0], values[1], values[2]];
            let point = instance.gate().evaluate(bias)?;
            let mut actual = Vec::new();
            for f in [point.symmetry_saturation_v, point.symmetry_weight] {
                actual.extend([f.value, f.gradient[0], f.gradient[1], f.gradient[2]]);
            }
            actual.push(f64::from(u8::from(point.quantum_active)));
            actual.push(point.quantum_threshold_v);
            for f in [
                point.oxide_thickness_m,
                point.oxide_capacitance_f_m2,
                point.inverse_oxide_capacitance,
                point.poisson_scale_v,
                point.poisson_scale_squared,
                point.minimum_surface_potential_v,
            ] {
                actual.extend([f.value, f.gradient[0], f.gradient[1], f.gradient[2]]);
            }
            assert_eq!(actual.len(), 34);
            for (index, (got, expected)) in actual.into_iter().zip(&values[37..]).enumerate() {
                // The native smoothing expressions subtract nearly equal terms.
                // Compare at the quantity's physical scale, not relative to
                // a derivative that is tending to zero.
                let field_index = if index < 8 {
                    index / 4 * 4
                } else if index < 10 {
                    index
                } else {
                    10 + (index - 10) / 4 * 4
                };
                let scale = if field_index < 8 {
                    1.
                } else {
                    values[37 + field_index].abs()
                };
                let tolerance = 2e-13 * expected.abs().max(got.abs()).max(scale);
                assert!(
                    (got - expected).abs() <= tolerance,
                    "high-precision gate reference index {index}, bias {bias:?}: {got:.17e} != {expected:.17e}"
                );
                // The original C uses cancellation-prone smoothing. Retain its
                // exact observation and budget only the independently measured
                // difference from the 80-digit evaluation of the same equations.
                let native = values[3 + index];
                assert!(
                    (got - native).abs() <= tolerance + (native - expected).abs(),
                    "native gate reference index {index}, bias {bias:?}"
                );
                count += 1;
            }
        }
        assert_eq!(count, 408);
    }
    Ok(())
}

#[test]
fn gate_electrostatic_derivatives_follow_their_laws() -> TestResult {
    let (instance, _) = prepare_fixture(include_str!("fixtures/hisim2/gate_depletion.txt"))?;
    let gate = instance.gate();
    let step = 1e-5;
    let fields = |p: model_compact_intrinsic::HiSim2GatePoint| {
        [
            p.symmetry_saturation_v,
            p.symmetry_weight,
            p.oxide_thickness_m,
            p.oxide_capacitance_f_m2,
            p.inverse_oxide_capacitance,
            p.poisson_scale_v,
            p.poisson_scale_squared,
            p.minimum_surface_potential_v,
        ]
    };
    for bias in [
        [-0.7, 0.1, -2.],
        [-0.3, 0.05, 0.1],
        [0.1, 0.4, 1.2],
        [0., 1.2, 4.],
    ] {
        let point = fields(gate.evaluate(bias)?);
        for i in 0..3 {
            let mut plus = bias;
            let mut minus = bias;
            plus[i] += step;
            minus[i] -= step;
            for (index, ((p, hi), lo)) in point
                .iter()
                .zip(fields(gate.evaluate(plus)?))
                .zip(fields(gate.evaluate(minus)?))
                .enumerate()
            {
                let derivative = (hi.value - lo.value) / (2. * step);
                let scale = p.value.abs().max(p.gradient[i].abs());
                assert!(
                    (derivative - p.gradient[i]).abs() <= 2e-8 * scale,
                    "field {index} coordinate {i} at {bias:?}: {derivative:.17e} != {:.17e}",
                    p.gradient[i]
                );
            }
        }
    }
    Ok(())
}

#[test]
fn native_channel_end_poisson_equations() -> TestResult {
    use model_compact_intrinsic::{HiSim2PoissonInput, HiSim2SurfaceZone};
    for (fixture, expected_rows) in [
        (include_str!("fixtures/hisim2/poisson_nmos.txt"), 35),
        (include_str!("fixtures/hisim2/poisson_pmos.txt"), 35),
        (include_str!("fixtures/hisim2/poisson_reciprocal.txt"), 125),
        (include_str!("fixtures/hisim2/poisson_low_doping.txt"), 35),
    ] {
        let (instance, output) = prepare_fixture(fixture)?;
        let poisson = instance.poisson().unwrap();
        let mut count = 0;
        for line in output.lines() {
            let fields = line.split_whitespace().collect::<Vec<_>>();
            assert_eq!(fields.len(), 27);
            let values = fields[4..]
                .iter()
                .map(|x| x.parse::<f64>())
                .collect::<Result<Vec<_>, _>>()?;
            let input = HiSim2PoissonInput {
                body: values[0],
                effective_drain: values[1],
                effective_gate: values[2],
                poisson_scale: values[3],
                minimum_surface_potential: values[4],
            };
            let point = poisson
                .evaluate(input)
                .unwrap_or_else(|error| panic!("{error} at {line}"));
            let zone = match point.zone {
                HiSim2SurfaceZone::Accumulation => 0.,
                HiSim2SurfaceZone::Depletion => 1.,
                HiSim2SurfaceZone::Transition => 2.,
                HiSim2SurfaceZone::Inversion => 3.,
            };
            assert_eq!(values[22], 1., "native root must have converged");
            assert_eq!(zone, values[21], "native region at {line}");
            assert!(
                (point.potential_v - values[17]).abs() <= 2e-13f64.mul_add(values[17].abs(), 1e-12),
                "potential at {line}: {:.17e} != {:.17e}",
                point.potential_v,
                values[17]
            );
            // The original accumulation derivative differentiates Psa but
            // holds Ps0_min fixed even when QME makes it bias-dependent.
            // Compare that original partial separately; the complete
            // constitutive derivative includes the missing chain term and
            // is independently finite-difference tested below.
            for i in 0..3 {
                let gradient = point.partials[0].mul_add(
                    f64::from(u8::from(i == 0)),
                    (1..4)
                        .map(|k| point.partials[k] * values[5 + (k - 1) * 3 + i])
                        .sum::<f64>(),
                );
                let expected = values[18 + i];
                assert!(
                    (gradient - expected).abs() <= 2e-11 * expected.abs().max(1.),
                    "derivative {i} at {line}: {gradient:.17e} != {expected:.17e}"
                );
            }
            count += 1;
        }
        assert_eq!(count, expected_rows);
    }
    Ok(())
}

#[test]
fn poisson_independent_coordinate_partials() -> TestResult {
    use model_compact_intrinsic::HiSim2PoissonInput;
    let (instance, _) = prepare_fixture(include_str!("fixtures/hisim2/poisson_nmos.txt"))?;
    let poisson = instance.poisson().unwrap();
    let from = |x: [f64; 5]| HiSim2PoissonInput {
        body: x[0],
        effective_drain: x[1],
        effective_gate: x[2],
        poisson_scale: x[3],
        minimum_surface_potential: x[4],
    };
    for coordinates in [
        [-0.3, 0.2, -1.5, 0.08, 0.24],
        [0., 0.1, 0.02, 0.08, 0.24],
        [-0.1, 0.2, 0.15, 0.08, 0.24],
        [-0.3, 0.5, 1.8, 0.08, 0.24],
        [0.2, 0.01, 4., 0.02, 0.16],
    ] {
        let point = poisson.evaluate(from(coordinates))?;
        for i in 0..5 {
            let step = 1e-6 * coordinates[i].abs().max(0.01);
            let mut plus = coordinates;
            let mut minus = coordinates;
            plus[i] += step;
            minus[i] -= step;
            let derivative = (poisson.evaluate(from(plus))?.potential_v
                - poisson.evaluate(from(minus))?.potential_v)
                / (2. * step);
            assert!(
                (derivative - point.partials[i]).abs() <= 3e-7 * point.partials[i].abs().max(1.),
                "independent coordinate {i} at {coordinates:?}: {derivative:.17e} != {:.17e}",
                point.partials[i]
            );
        }
    }
    Ok(())
}

#[test]
fn native_polysilicon_and_effective_drain() -> TestResult {
    use model_compact_intrinsic::{HiSim2BiasDifferential, HiSim2DrainInput};
    for (fixture, rows) in [
        (include_str!("fixtures/hisim2/post_default.txt"), 25),
        (include_str!("fixtures/hisim2/post_nmos.txt"), 25),
        (include_str!("fixtures/hisim2/post_pmos.txt"), 25),
        (include_str!("fixtures/hisim2/post_depletion.txt"), 13),
        (include_str!("fixtures/hisim2/post_reciprocal.txt"), 84),
    ] {
        let (instance, output) = prepare_fixture(fixture)?;
        let mut count = 0;
        for line in output.lines() {
            let fields = line.split_whitespace().collect::<Vec<_>>();
            let values = fields[4..]
                .iter()
                .map(|x| x.parse::<f64>())
                .collect::<Result<Vec<_>, _>>()?;
            let field = |i| HiSim2BiasDifferential {
                value: values[i],
                gradient: [values[i + 1], values[i + 2], values[i + 3]],
            };
            let compare_field = |point: HiSim2BiasDifferential, i: usize| {
                for (offset, actual) in [
                    point.value,
                    point.gradient[0],
                    point.gradient[1],
                    point.gradient[2],
                ]
                .into_iter()
                .enumerate()
                {
                    let expected = values[i + offset];
                    let scale = if offset == 0 {
                        expected.abs().max(actual.abs())
                    } else {
                        expected.abs().max(1.)
                    };
                    // The native smooth-zero/upper formulas subtract terms on
                    // the voltage scale, even when the result tends to zero.
                    // Bound that subtraction roundoff separately from relative
                    // error in the actual result.
                    let subtraction_scale = if fields[3] == "post:poly" {
                        1.
                    } else {
                        values[1].abs().max(values[5].abs()).max(values[0]).max(1.)
                    };
                    let roundoff = 32. * f64::EPSILON * subtraction_scale;
                    assert!(
                        (actual - expected).abs() <= 2e-12f64.mul_add(scale, roundoff),
                        "post-gate field {i}:{offset} at {line}: {actual:.17e} != {expected:.17e}"
                    );
                }
            };
            match fields[3] {
                "post:poly" => {
                    assert_eq!(values.len(), 8);
                    compare_field(instance.poly_depletion().evaluate(field(0))?, 4);
                }
                "post:drain" => {
                    assert_eq!(values.len(), 21);
                    let point = instance
                        .effective_drain()
                        .unwrap()
                        .evaluate(HiSim2DrainInput {
                            drain_v: values[0],
                            shifted_effective_gate_v: field(1),
                            shifted_body_v: field(5),
                            inverse_oxide_capacitance: field(9),
                        })?;
                    compare_field(point.saturation_v, 13);
                    compare_field(point.effective_v, 17);
                }
                _ => panic!("unexpected post-gate fixture"),
            }
            count += 1;
        }
        assert_eq!(count, rows);
    }
    Ok(())
}

#[test]
fn post_gate_derivatives_follow_their_laws() -> TestResult {
    use model_compact_intrinsic::{HiSim2BiasDifferential, HiSim2DrainInput};
    let (instance, _) = prepare_fixture(include_str!("fixtures/hisim2/post_nmos.txt"))?;
    let poly = instance.poly_depletion();
    let drain = instance.effective_drain().unwrap();
    let step = 1e-5;
    let input = |bias: [f64; 3]| HiSim2DrainInput {
        drain_v: bias[1],
        shifted_effective_gate_v: HiSim2BiasDifferential {
            value: bias[2],
            gradient: [0., 0., 1.],
        },
        shifted_body_v: HiSim2BiasDifferential {
            value: bias[0],
            gradient: [1., 0., 0.],
        },
        inverse_oxide_capacitance: instance
            .gate()
            .evaluate(bias)
            .unwrap()
            .inverse_oxide_capacitance,
    };
    for bias in [
        [-0.8, 0.01, -4.],
        [-0.2, 0.02, -0.5],
        [-0.1, 0.1, 0.8],
        [0., 0.4, 1.7],
        [0.1, 5., 4.],
    ] {
        let a = input(bias);
        let point = drain.evaluate(a)?;
        let p = poly.evaluate(a.shifted_effective_gate_v)?;
        for i in 0..3 {
            let mut plus = bias;
            let mut minus = bias;
            plus[i] += step;
            minus[i] -= step;
            let hi = input(plus);
            let lo = input(minus);
            let hi_d = drain.evaluate(hi)?;
            let lo_d = drain.evaluate(lo)?;
            for (field, upper, lower) in [
                (point.saturation_v, hi_d.saturation_v, lo_d.saturation_v),
                (point.effective_v, hi_d.effective_v, lo_d.effective_v),
                (
                    p,
                    poly.evaluate(hi.shifted_effective_gate_v)?,
                    poly.evaluate(lo.shifted_effective_gate_v)?,
                ),
            ] {
                let difference = (upper.value - lower.value) / (2. * step);
                assert!(
                    (difference - field.gradient[i]).abs()
                        <= 2e-7 * field.gradient[i].abs().max(1.)
                );
            }
        }
    }
    Ok(())
}

#[test]
fn native_threshold_corrections() -> TestResult {
    use model_compact_intrinsic::HiSim2ThresholdInput;
    for (fixture, rows) in [
        (include_str!("fixtures/hisim2/threshold_default.txt"), 13),
        (include_str!("fixtures/hisim2/threshold_direct.txt"), 13),
        (
            include_str!("fixtures/hisim2/threshold_direct_quantum.txt"),
            13,
        ),
        (include_str!("fixtures/hisim2/threshold_reciprocal.txt"), 43),
        (
            include_str!("fixtures/hisim2/threshold_reciprocal_quantum.txt"),
            44,
        ),
        (include_str!("fixtures/hisim2/threshold_depletion.txt"), 13),
        (include_str!("fixtures/hisim2/threshold_binned.txt"), 13),
    ] {
        let (instance, output) = prepare_fixture(fixture)?;
        let threshold = instance.threshold();
        let mut count = 0;
        for line in output.lines() {
            let values = line
                .split_whitespace()
                .map(str::parse::<f64>)
                .collect::<Result<Vec<_>, _>>()?;
            assert_eq!(values.len(), 19);
            let quantum = values[3] != 0.;
            assert_eq!(threshold.reciprocal(), values[4] != 0.);
            let coordinates = [values[5], values[6], values[7], values[8], values[9]];
            let input = |x: [f64; 5]| HiSim2ThresholdInput {
                shifted_body_v: x[0],
                shifted_drain_v: x[1],
                inverse_oxide_capacitance: x[2],
                minimum_surface_v: x[3],
                reciprocal_surface_v: x[4],
            };
            let fields = |point: model_compact_intrinsic::HiSim2ThresholdPoint| {
                [
                    point.short_channel,
                    point.pocket,
                    point.narrow_width,
                    point.reduction,
                    point.threshold,
                ]
            };
            let result = threshold.evaluate(input(coordinates), quantum)?;
            let actual = fields(result);
            for (i, (field, expected)) in actual.iter().zip(&values[10..15]).enumerate() {
                let tolerance = 3e-12 * expected.abs().max(field.value.abs()).max(1.);
                assert!(
                    (field.value - expected).abs() <= tolerance,
                    "threshold field {i} at {line}: {:.17e} != {expected:.17e}",
                    field.value
                );
            }
            if threshold.reciprocal() {
                assert!(
                    (result.reduction.partials[4] - values[18]).abs()
                        <= 3e-12 * values[18].abs().max(1.),
                    "reciprocal derivative at {line}: {:.17e} != {:.17e}",
                    result.reduction.partials[4],
                    values[18]
                );
            }
            // Native bias Jacobians omit certain cross terms. Check the
            // complete independent-coordinate derivatives of the value law.
            for i in 0..5 {
                let step = 1e-6 * coordinates[i].abs().max(0.01);
                let mut plus = coordinates;
                let mut minus = coordinates;
                plus[i] += step;
                minus[i] -= step;
                let hi = fields(threshold.evaluate(input(plus), quantum)?);
                let lo = fields(threshold.evaluate(input(minus), quantum)?);
                for (j, ((field, hi), lo)) in actual.iter().zip(hi).zip(lo).enumerate() {
                    let numerical = (hi.value - lo.value) / (2. * step);
                    let tolerance = 5e-7 * field.partials[i].abs().max(1.);
                    assert!(
                        (numerical - field.partials[i]).abs() <= tolerance,
                        "threshold field {j}, coordinate {i} at {line}: {numerical:.17e} != {:.17e}",
                        field.partials[i]
                    );
                }
            }
            count += 1;
        }
        assert_eq!(count, rows);
    }
    Ok(())
}

fn enhancement_fields(
    point: model_compact_intrinsic::HiSim2EnhancementPoint,
) -> [model_compact_intrinsic::HiSim2BiasDifferential; 8] {
    [
        point.threshold_reduction,
        point.threshold,
        point.effective_gate,
        point.effective_drain,
        point.source,
        point.drain,
        point.difference,
        point.symmetric_surface,
    ]
}

#[test]
fn native_coupled_enhancement_electrostatics() -> TestResult {
    use model_compact_intrinsic::{HiSim2EnhancementInput, HiSim2SurfaceZone};
    let mut maximum_native_error = [0_f64; 2];
    let mut maximum_derivative_error = 0_f64;
    for fixture in [
        include_str!("fixtures/hisim2/coupled_default.txt"),
        include_str!("fixtures/hisim2/coupled_direct.txt"),
        include_str!("fixtures/hisim2/coupled_direct_quantum.txt"),
        include_str!("fixtures/hisim2/coupled_reciprocal.txt"),
        include_str!("fixtures/hisim2/coupled_reciprocal_quantum.txt"),
        include_str!("fixtures/hisim2/coupled_binned.txt"),
    ] {
        let (instance, output) = prepare_fixture(fixture)?;
        let law = instance.enhancement().unwrap();
        let mut count = 0;
        for line in output.lines() {
            let v = line
                .split_whitespace()
                .map(str::parse::<f64>)
                .collect::<Result<Vec<_>, _>>()?;
            assert_eq!(v.len(), 19);
            let bias = [v[6], v[7], v[8]];
            let confined = instance.bias().confine_body(v[0])?;
            let input = |bias: [f64; 3]| -> Result<HiSim2EnhancementInput, ModelError> {
                Ok(HiSim2EnhancementInput {
                    bias,
                    symmetry: instance.bias().symmetry(confined, bias[1])?,
                })
            };
            let prepared = input(bias)?;
            assert!((prepared.symmetry.voltage - v[9]).abs() <= 2e-13);
            let result = law
                .evaluate(prepared)
                .unwrap_or_else(|e| panic!("{e} at {line}"));
            let zone = match result.zone {
                HiSim2SurfaceZone::Accumulation => -1.,
                HiSim2SurfaceZone::Depletion => 1.,
                HiSim2SurfaceZone::Transition => 2.,
                HiSim2SurfaceZone::Inversion => 3.,
            };
            assert_eq!(zone, v[4], "native region at {line}");
            let actual = enhancement_fields(result);
            // Although the original outer solve allows a 4e-7 V update,
            // these native witnesses converge to sub-picovolt agreement.
            let tolerance = 3e-12;
            for (i, (field, expected)) in actual.iter().zip(&v[11..]).enumerate() {
                if (i == 7 && v[3] == 0.)
                    || (i == 3 && result.zone == HiSim2SurfaceZone::Accumulation)
                {
                    continue;
                }
                let mode = usize::from(v[3] != 0.);
                maximum_native_error[mode] =
                    maximum_native_error[mode].max((field.value - expected).abs());
                assert!(
                    (field.value - expected).abs() <= tolerance * expected.abs().max(1.),
                    "coupled field {i} at {line}: {:.17e} != {expected:.17e}",
                    field.value
                );
            }
            // Finite differences of the fully converged coupled value law,
            // not the original finite-iteration handwritten Jacobian.
            for i in 0..3 {
                if i == 1 && bias[i] == 0. {
                    continue;
                }
                let step = 1e-6 * bias[i].abs().max(0.01);
                let mut plus = bias;
                let mut minus = bias;
                plus[i] += step;
                minus[i] -= step;
                let hi = enhancement_fields(law.evaluate(input(plus)?)?);
                let lo = enhancement_fields(law.evaluate(input(minus)?)?);
                for (j, ((field, hi), lo)) in actual.iter().zip(hi).zip(lo).enumerate() {
                    let numerical = (hi.value - lo.value) / (2. * step);
                    maximum_derivative_error = maximum_derivative_error.max(
                        (numerical - field.gradient[i]).abs() / field.gradient[i].abs().max(1.),
                    );
                    assert!(
                        (numerical - field.gradient[i]).abs()
                            <= 3e-6 * field.gradient[i].abs().max(1.),
                        "coupled field {j}, coordinate {i} at {line}: {numerical:.17e} != {:.17e}",
                        field.gradient[i]
                    );
                }
            }
            count += 1;
        }
        assert_eq!(count, 25);
    }
    println!(
        "maximum native absolute errors (direct, reciprocal) {maximum_native_error:?} V; maximum scaled finite-difference error {maximum_derivative_error:e}"
    );
    Ok(())
}

#[test]
fn native_channel_charge_integrals() -> TestResult {
    use model_compact_intrinsic::{HiSim2ChannelChargeInput, HiSim2SurfaceZone};
    let mut max_error = [0_f64; 8];
    let mut comparisons = 0;
    for (fixture, rows) in [
        (include_str!("fixtures/hisim2/charge_binned.txt"), 25),
        (include_str!("fixtures/hisim2/charge_default.txt"), 40),
        (include_str!("fixtures/hisim2/charge_direct.txt"), 25),
        (
            include_str!("fixtures/hisim2/charge_direct_quantum.txt"),
            25,
        ),
        (include_str!("fixtures/hisim2/charge_low_doping.txt"), 33),
        (
            include_str!("fixtures/hisim2/charge_pmos_transition.txt"),
            33,
        ),
        (include_str!("fixtures/hisim2/charge_reciprocal.txt"), 25),
        (
            include_str!("fixtures/hisim2/charge_reciprocal_quantum.txt"),
            25,
        ),
    ] {
        let (instance, output) = prepare_fixture(fixture)?;
        let law = instance.channel_charge().unwrap();
        let mut count = 0;
        for line in output.lines() {
            let v = line
                .split_whitespace()
                .map(str::parse::<f64>)
                .collect::<Result<Vec<_>, _>>()?;
            assert_eq!(v.len(), 25);
            let x = [v[4], v[5], v[6], v[7], v[8]];
            let input = |a: [f64; 5]| HiSim2ChannelChargeInput {
                body_v: a[0],
                effective_gate_v: a[1],
                oxide_capacitance: a[2],
                source_v: a[3],
                difference_v: a[4],
            };
            let result = law
                .evaluate(input(x))
                .unwrap_or_else(|e| panic!("{e} at {line}"));
            let zone = match result.zone {
                HiSim2SurfaceZone::Accumulation => -1.,
                HiSim2SurfaceZone::Depletion => 1.,
                HiSim2SurfaceZone::Transition => 2.,
                HiSim2SurfaceZone::Inversion => 3.,
            };
            assert_eq!(zone, v[3], "native region at {line}");
            let fields = |p: model_compact_intrinsic::HiSim2ChannelChargePoint| {
                [
                    p.source_bulk,
                    p.source_inversion,
                    p.bulk,
                    p.inversion,
                    p.drain_fraction,
                    p.current_density_factor,
                    p.drift_diffusion,
                    p.transition_weight,
                ]
            };
            let actual = fields(result);
            for (i, (field, expected)) in actual.iter().zip(&v[17..]).enumerate() {
                if result.zone == HiSim2SurfaceZone::Accumulation && i < 2 {
                    continue;
                }
                let scale = field.value.abs().max(expected.abs());
                // Source moment and transport formulas combine cancelling
                // terms. Bound roundoff on their native dimensional scale.
                let floor = match i {
                    0..=3 => 1e-16,
                    5 => 1e-13,
                    6 => 1e-14,
                    _ => 1e-15,
                };
                let error = (field.value - expected).abs();
                max_error[i] = max_error[i].max(error);
                assert!(
                    error <= 5e-11f64.mul_add(scale, floor),
                    "charge field {i} at {line}: {:.17e} != {expected:.17e}",
                    field.value
                );
                // Retain original C witnesses and separately measure their
                // rounding error against the independent 100-digit law.
                let native = v[9 + i];
                if !(result.zone == HiSim2SurfaceZone::Accumulation && (i == 5 || i == 7))
                    && !(result.zone != HiSim2SurfaceZone::Transition && i == 7)
                {
                    assert!(
                        (field.value - native).abs()
                            <= 5e-11f64.mul_add(scale, floor) + (native - expected).abs(),
                        "native charge field {i} at {line}"
                    );
                }
                comparisons += 1;
            }
            count += 1;
        }
        assert_eq!(count, rows);
    }
    println!("{comparisons} native charge values; maximum absolute errors {max_error:?}");
    Ok(())
}

#[test]
fn channel_charge_independent_partials_and_symmetry() -> TestResult {
    use model_compact_intrinsic::{HiSim2ChannelChargeInput, HiSim2SurfaceZone};
    let (instance, _) = prepare_fixture(include_str!("fixtures/hisim2/charge_default.txt"))?;
    let law = instance.channel_charge().unwrap();
    let make_input = |x: [f64; 5]| HiSim2ChannelChargeInput {
        body_v: x[0],
        effective_gate_v: x[1],
        oxide_capacitance: x[2],
        source_v: x[3],
        difference_v: x[4],
    };
    let fields = |p: model_compact_intrinsic::HiSim2ChannelChargePoint| {
        [
            p.source_bulk,
            p.source_inversion,
            p.bulk,
            p.inversion,
            p.drain_fraction,
            p.current_density_factor,
            p.drift_diffusion,
            p.transition_weight,
        ]
    };
    let vt = instance.temperature().thermal_voltage_v;
    let cox = instance
        .gate()
        .evaluate([-0.2, 0.1, 1.])?
        .oxide_capacitance_f_m2
        .value;
    let mut max_error = 0_f64;
    let mut comparisons = 0;
    for (body, chi, gate, drop) in [
        (-0.3, -4_f64, -0.8, 0.),
        (-0.1, 1.5, 0.2, vt * 0.1),
        (0., 4., 0.4, vt * 0.3),
        (0.1, 4.7, 0.5, vt * 0.6),
        (-0.3, 25., 1.5, vt * 2.),
        (0., 45., 1.8, vt * 8.),
        (0., 55., 2.8, vt * 0.05),
    ] {
        let x = [body, gate, cox, chi.mul_add(vt, body), drop];
        let point = law.evaluate(make_input(x))?;
        let actual = fields(point);
        for i in 0..5 {
            // Accumulation is independent of the surface-potential difference;
            // it is constrained to zero at this physical boundary.
            if i == 4 && point.zone == HiSim2SurfaceZone::Accumulation {
                continue;
            }
            let step = 1e-6 * x[i].abs().max(0.01);
            let mut plus = x;
            let mut minus = x;
            plus[i] += step;
            minus[i] -= step;
            let hi = fields(law.evaluate(make_input(plus))?);
            let lo = fields(law.evaluate(make_input(minus))?);
            for (j, ((field, hi), lo)) in actual.iter().zip(hi).zip(lo).enumerate() {
                let derivative = (hi.value - lo.value) / (2. * step);
                let scale = field.partials[i]
                    .abs()
                    .max(field.value.abs() / x[i].abs().max(0.01))
                    .max(1e-15);
                let error = (derivative - field.partials[i]).abs() / scale;
                max_error = max_error.max(error);
                assert!(
                    error <= 5e-6,
                    "charge derivative {j}:{i} at {x:?}: {derivative:.17e} != {:.17e}; scaled error {error:e}",
                    field.partials[i]
                );
                comparisons += 1;
            }
        }
        let symmetric = law.evaluate(make_input([x[0], x[1], x[2], x[3], 0.]))?;
        assert_eq!(symmetric.drain_fraction.value, 0.5);
        assert_eq!(symmetric.drift_diffusion.value, 0.);
        if symmetric.zone != HiSim2SurfaceZone::Accumulation {
            assert!(
                (symmetric.inversion.value - symmetric.source_inversion.value).abs()
                    <= 4. * f64::EPSILON * symmetric.source_inversion.value.abs()
            );
            assert_eq!(
                symmetric.drift_diffusion.partials[4],
                symmetric.current_density_factor.value
            );
        }
    }
    println!("{comparisons} independent charge partials; max scaled error {max_error:e}");
    Ok(())
}

fn conduction_witness_input(
    v: &[f64],
) -> Result<model_compact_intrinsic::HiSim2ConductionInput, Box<dyn std::error::Error>> {
    use model_compact_intrinsic::{
        HiSim2BiasDifferential, HiSim2ConductionInput, HiSim2SurfaceZone, HiSim2SymmetryAddition,
    };
    let field = |value| HiSim2BiasDifferential {
        value,
        gradient: [0.; 3],
    };
    let zone = match v[3] {
        1. => HiSim2SurfaceZone::Depletion,
        2. => HiSim2SurfaceZone::Transition,
        3. => HiSim2SurfaceZone::Inversion,
        other => return Err(format!("unknown conduction zone {other}").into()),
    };
    Ok(HiSim2ConductionInput {
        bias: [v[4], v[5], v[6]],
        symmetry: HiSim2SymmetryAddition {
            voltage: v[7],
            drain_slope: v[8],
            body_slope: 0.,
        },
        source: field(v[9]),
        difference: field(v[10]),
        oxide_capacitance: field(v[11]),
        source_inversion: field(v[12]),
        bulk: field(v[13]),
        inversion: field(v[14]),
        drift_diffusion: field(v[15]),
        transition_weight: field(if zone == HiSim2SurfaceZone::Inversion {
            1.
        } else {
            v[16]
        }),
        symmetry_weight: field(v[17]),
        zone,
    })
}

#[test]
fn native_channel_conduction() -> TestResult {
    use model_compact_intrinsic::HiSim2SurfaceZone;
    let mut max_error = [0_f64; 10];
    let mut comparisons = 0;
    for (fixture, rows) in [
        (include_str!("fixtures/hisim2/conduction_binned.txt"), 24),
        (include_str!("fixtures/hisim2/conduction_default.txt"), 38),
        (include_str!("fixtures/hisim2/conduction_direct.txt"), 24),
        (
            include_str!("fixtures/hisim2/conduction_direct_quantum.txt"),
            24,
        ),
        (
            include_str!("fixtures/hisim2/conduction_low_doping.txt"),
            32,
        ),
        (
            include_str!("fixtures/hisim2/conduction_pmos_transition.txt"),
            32,
        ),
        (
            include_str!("fixtures/hisim2/conduction_reciprocal.txt"),
            24,
        ),
        (
            include_str!("fixtures/hisim2/conduction_reciprocal_quantum.txt"),
            24,
        ),
        (include_str!("fixtures/hisim2/conduction_disabled.txt"), 13),
        (include_str!("fixtures/hisim2/conduction_density.txt"), 13),
        (include_str!("fixtures/hisim2/conduction_inversion.txt"), 13),
        (include_str!("fixtures/hisim2/conduction_ptl.txt"), 13),
        (include_str!("fixtures/hisim2/conduction_gdl.txt"), 13),
        (include_str!("fixtures/hisim2/conduction_combined.txt"), 13),
    ] {
        let (instance, output) = prepare_fixture(fixture)?;
        let law = instance.conduction().unwrap();
        let mut count = 0;
        for line in output.lines() {
            let v = line
                .split_whitespace()
                .map(str::parse::<f64>)
                .collect::<Result<Vec<_>, _>>()?;
            assert_eq!(v.len(), 37);
            let input = conduction_witness_input(&v)?;
            let zone = input.zone;
            let result = law
                .evaluate(&input)
                .unwrap_or_else(|e| panic!("{e} at {line}"));
            let actual = [
                result.pinch_off,
                result.length_reduction,
                result.channel_length,
                result.transverse_field,
                result.universal_mobility,
                result.longitudinal_field,
                result.mobility,
                result.drift_current,
                result.parasitic_current,
                result.current,
            ];
            let expected = v[27..37].iter().copied();
            for (i, (field, expected)) in actual.iter().zip(expected).enumerate() {
                if i == 0 && zone == HiSim2SurfaceZone::Depletion {
                    continue;
                }
                let scale = field.value.abs().max(expected.abs());
                let floor = match i {
                    0 => 1e-12,
                    1 | 2 => 1e-20,
                    3 | 5 => 1e-9,
                    4 | 6 => 1e-16,
                    _ => 1e-18,
                };
                let error = (field.value - expected).abs();
                max_error[i] = max_error[i].max(error);
                assert!(
                    error <= 5e-10f64.mul_add(scale, floor),
                    "conduction field {i} at {line}: {:.17e} != {expected:.17e}",
                    field.value
                );
                comparisons += 1;
            }
            count += 1;
        }
        assert_eq!(count, rows);
    }
    println!(
        "{comparisons} native-input, high-precision conduction values; maximum absolute errors {max_error:?}"
    );
    Ok(())
}

#[test]
fn coupled_channel_conduction_derivatives() -> TestResult {
    use model_compact_intrinsic::{
        HiSim2ChannelChargeInput, HiSim2ConductionInput, HiSim2EnhancementInput,
    };
    let mut comparisons = 0;
    let mut max_error = 0_f64;
    for fixture in [
        include_str!("fixtures/hisim2/conduction_default.txt"),
        include_str!("fixtures/hisim2/conduction_density.txt"),
        include_str!("fixtures/hisim2/conduction_inversion.txt"),
        include_str!("fixtures/hisim2/conduction_combined.txt"),
    ] {
        let (instance, _) = prepare_fixture(fixture)?;
        let electrostatics = instance.enhancement().unwrap();
        let charge = instance.channel_charge().unwrap();
        let conduction = instance.conduction().unwrap();
        let evaluate = |bias: [f64; 3]| -> Result<_, ModelError> {
            let confined = instance.bias().confine_body(bias[0])?;
            let input = HiSim2EnhancementInput {
                bias,
                symmetry: instance.bias().symmetry(confined, bias[1])?,
            };
            let point = electrostatics.evaluate(input)?;
            let charges = charge.evaluate(HiSim2ChannelChargeInput {
                body_v: bias[0],
                effective_gate_v: point.effective_gate.value,
                oxide_capacitance: point.gate.oxide_capacitance_f_m2.value,
                source_v: point.source.value,
                difference_v: point.difference.value,
            })?;
            let transport = conduction.evaluate(&HiSim2ConductionInput::from_channel(
                input, &point, &charges,
            ))?;
            Ok([
                transport.pinch_off,
                transport.length_reduction,
                transport.channel_length,
                transport.transverse_field,
                transport.universal_mobility,
                transport.longitudinal_field,
                transport.mobility,
                transport.drift_current,
                transport.parasitic_current,
                transport.current,
            ])
        };
        for bias in [
            [-0.3, 0.07, -0.6],
            [-0.3, 0.2, 0.1],
            [-0.3, 0.5, 1.7],
            [0., 0.4, 1.],
            [0., 1.5, 2.5],
            [0., 0.001, 2.],
        ] {
            let actual = evaluate(bias)?;
            for i in 0..3 {
                let step = 1e-6 * bias[i].abs().max(0.01);
                let mut plus = bias;
                let mut minus = bias;
                plus[i] += step;
                minus[i] -= step;
                let hi = evaluate(plus)?;
                let lo = evaluate(minus)?;
                for (j, ((field, hi), lo)) in actual.iter().zip(hi).zip(lo).enumerate() {
                    let derivative = (hi.value - lo.value) / (2. * step);
                    let scale = field.gradient[i]
                        .abs()
                        .max(field.value.abs() / bias[i].abs().max(0.01))
                        .max(1e-18);
                    let error = (derivative - field.gradient[i]).abs() / scale;
                    max_error = max_error.max(error);
                    assert!(
                        error <= 1e-5,
                        "conduction derivative {j}:{i} at {bias:?}: {derivative:.17e} != {:.17e}; scaled error {error:e}",
                        field.gradient[i]
                    );
                    comparisons += 1;
                }
            }
        }
        let zero = evaluate([0., 0., 1.5])?;
        assert_eq!(zero[1].value, 0.);
        assert_eq!(zero[9].value, 0.);
    }
    println!("{comparisons} coupled conduction derivatives; maximum scaled error {max_error:e}");
    Ok(())
}

#[test]
fn native_sti_edge_channel() -> TestResult {
    use model_compact_intrinsic::{HiSim2BiasDifferential, HiSim2StiInput, HiSim2SymmetryAddition};
    let mut max_error = [0_f64; 9];
    let mut count = 0;
    let mut recovered = 0;
    for fixture in [
        include_str!("fixtures/hisim2/sti_default.txt"),
        include_str!("fixtures/hisim2/sti_reciprocal.txt"),
        include_str!("fixtures/hisim2/sti_quantum.txt"),
        include_str!("fixtures/hisim2/sti_pmos.txt"),
        include_str!("fixtures/hisim2/sti_geometry.txt"),
        include_str!("fixtures/hisim2/sti_weak.txt"),
        include_str!("fixtures/hisim2/sti_hot.txt"),
    ] {
        let (instance, output) = prepare_fixture(fixture)?;
        let law = instance.sti().unwrap();
        let mut rows = 0;
        for line in output.lines() {
            let v = line
                .split_whitespace()
                .map(str::parse::<f64>)
                .collect::<Result<Vec<_>, _>>()?;
            assert_eq!(v.len(), 27);
            let field = |value| HiSim2BiasDifferential {
                value,
                gradient: [0.; 3],
            };
            let point = law
                .evaluate(&HiSim2StiInput {
                    bias: [v[3], v[4], v[5]],
                    symmetry: HiSim2SymmetryAddition {
                        voltage: v[6],
                        drain_slope: v[7],
                        body_slope: 0.,
                    },
                    inverse_oxide_capacitance: field(v[8]),
                    mobility: field(v[9]),
                    channel_length: field(v[10]),
                })
                .unwrap_or_else(|e| panic!("{e}: {line}"));
            let fields = [
                point.threshold_reduction,
                point.effective_gate,
                point.depletion_surface,
                point.inversion_surface,
                point.surface,
                point.inversion_charge,
                point.saturation_voltage,
                point.drain_factor,
                point.current,
            ];
            let expected = [
                v[11], v[12], v[13], v[14], v[15], v[25], v[24], v[17], v[26],
            ];
            for (i, (field, expected)) in fields.iter().zip(expected).enumerate() {
                let scale = field.value.abs().max(expected.abs());
                // Current/charge compare to high precision, not to the
                // rounded native subtraction of two almost equal roots.
                let floor = if i == 5 || i == 8 { 0. } else { 2e-13 };
                let error = (field.value - expected).abs();
                max_error[i] = max_error[i].max(error);
                assert!(
                    error <= 5e-10f64.mul_add(scale, floor),
                    "STI field {i} at {line}: {:.17e} != {expected:.17e}",
                    field.value
                );
                count += 1;
            }
            if v[16] == 0. && v[25] > 0. {
                assert!(point.inversion_charge.value > 0.);
                recovered += 1;
            }
            rows += 1;
        }
        assert_eq!(rows, 36);
    }
    assert!(recovered > 0);
    println!(
        "{count} native-input STI values; {recovered} recovered zeroed charges; maximum absolute errors {max_error:?}"
    );
    Ok(())
}

#[test]
fn coupled_sti_derivatives() -> TestResult {
    use model_compact_intrinsic::{
        HiSim2ChannelChargeInput, HiSim2ConductionInput, HiSim2EnhancementInput, HiSim2StiInput,
    };
    let mut count = 0;
    let mut max_error = 0_f64;
    for fixture in [
        include_str!("fixtures/hisim2/sti_default.txt"),
        include_str!("fixtures/hisim2/sti_quantum.txt"),
        include_str!("fixtures/hisim2/sti_weak.txt"),
        include_str!("fixtures/hisim2/sti_geometry.txt"),
        include_str!("fixtures/hisim2/sti_pmos.txt"),
    ] {
        let (instance, _) = prepare_fixture(fixture)?;
        let law = instance.sti().unwrap();
        let electrostatics = instance.enhancement().unwrap();
        let charge = instance.channel_charge().unwrap();
        let conduction = instance.conduction().unwrap();
        let evaluate = |bias: [f64; 3]| -> Result<_, ModelError> {
            let symmetry = instance
                .bias()
                .symmetry(instance.bias().confine_body(bias[0])?, bias[1])?;
            let input = HiSim2EnhancementInput { bias, symmetry };
            let electro = electrostatics.evaluate(input)?;
            let charges = charge.evaluate(HiSim2ChannelChargeInput {
                body_v: bias[0],
                effective_gate_v: electro.effective_gate.value,
                oxide_capacitance: electro.gate.oxide_capacitance_f_m2.value,
                source_v: electro.source.value,
                difference_v: electro.difference.value,
            })?;
            let transport = conduction.evaluate(&HiSim2ConductionInput::from_channel(
                input, &electro, &charges,
            ))?;
            let point = law.evaluate(&HiSim2StiInput {
                bias,
                symmetry,
                inverse_oxide_capacitance: electro.gate.inverse_oxide_capacitance,
                mobility: transport.mobility,
                channel_length: transport.channel_length,
            })?;
            Ok([
                point.threshold_reduction,
                point.effective_gate,
                point.depletion_surface,
                point.inversion_surface,
                point.surface,
                point.inversion_charge,
                point.saturation_voltage,
                point.drain_factor,
                point.current,
            ])
        };
        for bias in [
            [-0.3, 0.07, -0.6],
            [-0.3, 0.2, 0.1],
            [-0.3, 0.5, 1.7],
            [0., 0.4, 1.],
            [0., 1.5, 2.5],
            [0., 0.001, 2.],
        ] {
            let fields = evaluate(bias)?;
            for i in 0..3 {
                let step = 1e-6 * bias[i].abs().max(0.01);
                let mut plus = bias;
                let mut minus = bias;
                plus[i] += step;
                minus[i] -= step;
                let hi = evaluate(plus)?;
                let lo = evaluate(minus)?;
                for (j, ((field, hi), lo)) in fields.iter().zip(hi).zip(lo).enumerate() {
                    let slope = (hi.value - lo.value) / (2. * step);
                    let scale = field.gradient[i]
                        .abs()
                        .max(field.value.abs() / bias[i].abs().max(0.01))
                        .max(1e-280);
                    let error = (slope - field.gradient[i]).abs() / scale;
                    max_error = max_error.max(error);
                    assert!(
                        error <= 2e-5,
                        "STI derivative {j}:{i} at {bias:?}: {slope:.17e} != {:.17e}; scaled error {error:e}",
                        field.gradient[i]
                    );
                    count += 1;
                }
            }
        }
        assert_eq!(evaluate([0., 0., 1.5])?[8].value, 0.);
    }
    println!("{count} independent coupled STI derivatives; maximum scaled error {max_error:e}");
    Ok(())
}

fn assert_series_equations(
    point: &model_compact_intrinsic::HiSim2ChannelSolution,
    bias: [f64; 3],
    resistance: [f64; 3],
) {
    for (i, (field, r)) in point.internal_bias.iter().zip(resistance).enumerate() {
        let residual = r.mul_add(point.current.value, field.value - bias[i]);
        let scale = bias[i]
            .abs()
            .max(field.value.abs())
            .max((r * point.current.value).abs())
            .max(1e-300);
        assert!(
            residual.abs() <= 5e-12 * scale,
            "series residual {resistance:?} {bias:?} {i}: {residual:e}"
        );
    }
}

fn assert_zero_drain_conductance(
    evaluate: impl Fn([f64; 3]) -> Result<model_compact_intrinsic::HiSim2ChannelSolution, ModelError>,
) -> TestResult {
    let zero = evaluate([0., 0., 1.5])?;
    let tiny = evaluate([0., 1e-9, 1.5])?;
    assert_eq!(zero.current.value, 0.);
    let slope = tiny.current.value / 1e-9;
    assert!(
        (slope - zero.current.gradient[1]).abs()
            <= 2e-6 * slope.abs().max(zero.current.gradient[1].abs()),
        "zero drain conductance: {slope:e} != {:e}",
        zero.current.gradient[1]
    );
    Ok(())
}

#[test]
fn enhancement_series_resistance_residual_and_jacobian() -> TestResult {
    use model_compact_intrinsic::{HiSim2ChannelInput, HiSim2Orientation, HiSim2SeriesMode};
    let mut max_error = 0_f64;
    let mut comparisons = 0;
    for (mode, rd, rs, sti) in [
        (0, 100., 300., false),
        (-1, 100., 300., false),
        (1, 100., 300., false),
        (1, 0., 300., true),
        (1, 100., 0., true),
        (2, 100., 300., false),
        (2, 100., 300., true),
        (1, 1e8, 0., false),
        (1, 1e6, 3e6, true),
    ] {
        let fixture = format!(
            "temperature 315.15\nm corsrd {mode}\nm corecip 1\nm rsh 1\ni nrd {rd}\ni nrs {rs}\ni l 4e-7\ni w 2e-6\nm coisti {}\nm wsti 1e-8\nm scsti1 .1\nm scsti2 .05\n--\n",
            i32::from(sti)
        );
        let (instance, _) = prepare_fixture(&fixture)?;
        let law = instance.enhancement_channel().unwrap();
        for orientation in [HiSim2Orientation::Normal, HiSim2Orientation::Reverse] {
            let evaluate = |bias: [f64; 3]| -> Result<_, ModelError> {
                law.evaluate(HiSim2ChannelInput {
                    body: instance.bias().confine_body(bias[0])?,
                    drain_v: bias[1],
                    gate_v: bias[2],
                    orientation,
                })
            };
            let series = instance.resistance();
            let source = if orientation == HiSim2Orientation::Normal {
                rs
            } else {
                rd
            };
            let resistance: [f64; 3] = if series.mode == HiSim2SeriesMode::Implicit {
                [source, rd + rs, source]
            } else {
                [0.; 3]
            };
            for bias in [
                [-0.3, 0.07, -0.6],
                [-0.3, 0.2, 0.1],
                [-0.3, 0.5, 1.7],
                [0., 0.4, 1.],
                [0., 1.5, 2.5],
                [0., 0.001, 2.],
                [0., 0.1, -3.],
            ] {
                let point = evaluate(bias)?;
                assert_series_equations(&point, bias, resistance);
                let fields = |point: model_compact_intrinsic::HiSim2ChannelSolution| {
                    [
                        point.current,
                        point.internal_bias[0],
                        point.internal_bias[1],
                        point.internal_bias[2],
                        point.external_differential(point.intrinsic.electrostatics.source),
                    ]
                };
                let actual = fields(point);
                for i in 0..3 {
                    let step = 1e-6 * bias[i].abs().max(0.01);
                    let mut plus = bias;
                    let mut minus = bias;
                    plus[i] += step;
                    minus[i] -= step;
                    let hi = fields(evaluate(plus)?);
                    let lo = fields(evaluate(minus)?);
                    for (j, ((field, hi), lo)) in actual.iter().zip(hi).zip(lo).enumerate() {
                        let slope = (hi.value - lo.value) / (2. * step);
                        let scale = field.gradient[i]
                            .abs()
                            .max(field.value.abs() / bias[i].abs().max(0.01))
                            .max(1e-280);
                        let error = (slope - field.gradient[i]).abs() / scale;
                        max_error = max_error.max(error);
                        assert!(
                            error <= 5e-5,
                            "series derivative {mode}:{orientation:?} RD={rd} RS={rs} {bias:?} {j}:{i}: {slope:.17e} != {:.17e}; scaled error {error:e}",
                            field.gradient[i]
                        );
                        comparisons += 1;
                    }
                }
            }
            assert_zero_drain_conductance(&evaluate)?;
        }
    }
    println!(
        "{comparisons} series-resistance derivative checks; maximum scaled error {max_error:e}"
    );
    Ok(())
}

fn fixture_orientation(
    value: f64,
) -> Result<model_compact_intrinsic::HiSim2Orientation, Box<dyn std::error::Error>> {
    use model_compact_intrinsic::HiSim2Orientation;
    match value {
        1. => Ok(HiSim2Orientation::Normal),
        -1. => Ok(HiSim2Orientation::Reverse),
        other => Err(format!("unknown native orientation {other}").into()),
    }
}

#[test]
fn native_enhancement_series_solution() -> TestResult {
    use model_compact_intrinsic::HiSim2ChannelInput;
    let mut max_error = [0_f64; 4];
    let mut comparisons = 0;
    for fixture in [
        include_str!("fixtures/hisim2/series_ignored.txt"),
        include_str!("fixtures/hisim2/series_external.txt"),
        include_str!("fixtures/hisim2/series_implicit.txt"),
        include_str!("fixtures/hisim2/series_source.txt"),
        include_str!("fixtures/hisim2/series_drain.txt"),
        include_str!("fixtures/hisim2/series_correction.txt"),
        include_str!("fixtures/hisim2/series_correction_sti.txt"),
        include_str!("fixtures/hisim2/series_quantum_pmos.txt"),
    ] {
        let (instance, output) = prepare_fixture(fixture)?;
        let law = instance.enhancement_channel().unwrap();
        let mut rows = 0;
        for line in output.lines() {
            let v = line
                .split_whitespace()
                .map(str::parse::<f64>)
                .collect::<Result<Vec<_>, _>>()?;
            assert_eq!(v.len(), 28);
            let orientation = fixture_orientation(v[1])?;
            let point = law
                .evaluate(HiSim2ChannelInput {
                    body: instance.bias().confine_body(v[5])?,
                    drain_v: v[6],
                    gate_v: v[7],
                    orientation,
                })
                .unwrap_or_else(|e| panic!("{e}: {line}"));
            let actual = [
                point.internal_bias[0].value,
                point.internal_bias[1].value,
                point.internal_bias[2].value,
                point.current.value,
            ];
            // CORSRD=2 performs a single post-evaluation Newton update
            // without re-evaluating the channel. The actual current-law
            // coordinates are the confined external biases in this mode.
            let expected = if matches!(v[0], 2.) {
                [v[8], v[9], v[10], v[14]]
            } else {
                [v[11], v[12], v[13], v[14]]
            };
            // Bound by the native 5e-13 V surface/series iteration tolerance
            // and its 1e-15 A early-exit current tolerance, plus the observed
            // residual of its actual internal resistance equations.
            let residual = if matches!(v[0], 1.) {
                (v[18].mul_add(v[14], v[11]) - v[8])
                    .abs()
                    .max(((v[18] + v[19]).mul_add(v[14], v[12]) - v[9]).abs())
                    .max((v[18].mul_add(v[14], v[13]) - v[10]).abs())
            } else {
                0.
            };
            for (i, (value, expected)) in actual.into_iter().zip(expected).enumerate() {
                let error = (value - expected).abs();
                max_error[i] = max_error[i].max(error);
                let scale = value.abs().max(expected.abs());
                let floor = if i == 3 { 2e-15 } else { 1e-12 + residual };
                assert!(
                    error <= 1e-10f64.mul_add(scale, floor),
                    "native series field {i}: {value:.17e} != {expected:.17e}: {line}"
                );
                comparisons += 1;
            }
            rows += 1;
        }
        assert_eq!(rows, 54);
    }
    println!(
        "{comparisons} native enhancement series values; maximum absolute errors {max_error:?}"
    );
    Ok(())
}

fn assert_intrinsic_charge_conservation(
    actual: &[model_compact_intrinsic::HiSim2BiasDifferential; 5],
) {
    // Sum terminal charges (not the auxiliary total inversion).
    for i in 0..4 {
        let components = [actual[0], actual[2], actual[3], actual[4]];
        let values = components.map(|q| if i == 3 { q.value } else { q.gradient[i] });
        assert!(
            values.into_iter().sum::<f64>().abs()
                <= 16. * f64::EPSILON * values.into_iter().map(f64::abs).sum::<f64>()
        );
    }
}

#[test]
fn intrinsic_terminal_charge_integration() -> TestResult {
    use model_compact_intrinsic::{HiSim2ChannelInput, HiSim2IntrinsicChargePoint};
    let fields = |point: HiSim2IntrinsicChargePoint| {
        [
            point.bulk,
            point.inversion,
            point.drain,
            point.source,
            point.gate,
        ]
    };
    let mut max_error = 0_f64;
    let mut max_gradient = 0_f64;
    let mut comparisons = 0;
    let mut derivatives = 0;
    for fixture in [
        include_str!("fixtures/hisim2/series_ignored.txt"),
        include_str!("fixtures/hisim2/series_external.txt"),
        include_str!("fixtures/hisim2/series_implicit.txt"),
        include_str!("fixtures/hisim2/series_source.txt"),
        include_str!("fixtures/hisim2/series_drain.txt"),
        include_str!("fixtures/hisim2/series_correction.txt"),
        include_str!("fixtures/hisim2/series_correction_sti.txt"),
        include_str!("fixtures/hisim2/series_quantum_pmos.txt"),
    ] {
        let (instance, output) = prepare_fixture(fixture)?;
        let law = instance.enhancement_channel().unwrap();
        for line in output.lines() {
            let v = line
                .split_whitespace()
                .map(str::parse::<f64>)
                .collect::<Result<Vec<_>, _>>()?;
            assert_eq!(v.len(), 28);
            let orientation = fixture_orientation(v[1])?;
            let evaluate = |bias: [f64; 3]| -> Result<_, ModelError> {
                let solution = law.evaluate(HiSim2ChannelInput {
                    body: instance.bias().confine_body(bias[0])?,
                    drain_v: bias[1],
                    gate_v: bias[2],
                    orientation,
                })?;
                Ok(fields(instance.intrinsic_terminal_charges(&solution)))
            };
            let bias = [v[5], v[6], v[7]];
            let actual = evaluate(bias)?;
            for (i, (field, &expected)) in actual.iter().zip(&v[23..]).enumerate() {
                let error = (field.value - expected).abs();
                max_error = max_error.max(error);
                assert!(
                    error <= 5e-10f64.mul_add(field.value.abs().max(expected.abs()), 2e-26),
                    "terminal charge field {i}: {:?} != {expected:e}: {line}",
                    field.value
                );
                comparisons += 1;
            }
            assert_intrinsic_charge_conservation(&actual);
            for i in 0..3 {
                if i == 1 && bias[i] == 0. {
                    continue;
                }
                let step = 1e-6 * bias[i].abs().max(0.01);
                let mut plus = bias;
                let mut minus = bias;
                plus[i] += step;
                minus[i] -= step;
                let hi = evaluate(plus)?;
                let lo = evaluate(minus)?;
                for (j, ((field, hi), lo)) in actual.iter().zip(hi).zip(lo).enumerate() {
                    let slope = (hi.value - lo.value) / (2. * step);
                    let scale = field.gradient[i]
                        .abs()
                        .max(field.value.abs() / bias[i].abs().max(0.01))
                        .max(1e-280);
                    let error = (slope - field.gradient[i]).abs() / scale;
                    max_gradient = max_gradient.max(error);
                    assert!(
                        error <= 5e-5,
                        "terminal charge Jacobian {j}:{i} {bias:?} {orientation:?}: {slope:e} != {:e}; {error:e}",
                        field.gradient[i]
                    );
                    derivatives += 1;
                }
            }
        }
    }
    println!(
        "{comparisons} native terminal-charge values, max absolute error {max_error:e} C; {derivatives} derivatives, max scaled error {max_gradient:e}"
    );
    Ok(())
}

#[test]
fn native_impact_ionization_and_bulk_feedback() -> TestResult {
    use model_compact_intrinsic::{
        HiSim2BiasDifferential, HiSim2EnhancementInput, HiSim2ImpactInput, HiSim2SurfaceZone,
        HiSim2SymmetryAddition,
    };
    let mut comparisons = 0;
    let mut max_error = [0_f64; 5];
    for fixture in [
        include_str!("fixtures/hisim2/impact_plain.txt"),
        include_str!("fixtures/hisim2/impact_disabled.txt"),
        include_str!("fixtures/hisim2/impact_no_feedback.txt"),
        include_str!("fixtures/hisim2/impact_low_density.txt"),
        include_str!("fixtures/hisim2/impact_binned.txt"),
        include_str!("fixtures/hisim2/impact_quantum_pmos.txt"),
        include_str!("fixtures/hisim2/impact_series_sti.txt"),
    ] {
        let (instance, output) = prepare_fixture(fixture)?;
        for line in output.lines() {
            let v = line
                .split_whitespace()
                .map(str::parse::<f64>)
                .collect::<Result<Vec<_>, _>>()?;
            assert_eq!(v.len(), 40);
            let d = |value| HiSim2BiasDifferential {
                value,
                gradient: [0.; 3],
            };
            let zone = if v[11] != 0. {
                HiSim2SurfaceZone::Depletion
            } else if matches!(v[12], 2.) {
                HiSim2SurfaceZone::Transition
            } else {
                HiSim2SurfaceZone::Inversion
            };
            let input = HiSim2ImpactInput {
                bias: HiSim2EnhancementInput {
                    bias: [v[13], v[14], v[15]],
                    symmetry: HiSim2SymmetryAddition {
                        voltage: v[16],
                        drain_slope: v[17],
                        body_slope: 0.,
                    },
                },
                effective_gate: d(v[18]),
                source: d(v[19]),
                symmetric_surface: d(v[20]),
                difference: d(v[21]),
                threshold_reduction: d(v[22]),
                current: d(v[23]),
                mobility: d(v[24]),
                channel_length: d(v[25]),
                zone,
            };
            let actual = if let Some(law) = instance.impact() {
                let p = law.evaluate(&input)?;
                [
                    p.saturation.value,
                    p.ionization_voltage.value,
                    p.substrate_current.value,
                    p.body_shift.value,
                    p.channel_correction.value,
                ]
            } else {
                [0.; 5]
            };
            let expected = [v[26], v[27], v[28], v[29], v[30]];
            for (i, (a, b)) in actual.into_iter().zip(expected).enumerate() {
                let error = (a - b).abs();
                max_error[i] = max_error[i].max(error);
                // Native moment subtraction in IBPC can lose relative precision
                // for tiny surface drops. Its absolute rounding scale is set
                // by the two un-subtracted moment terms and their coefficient.
                let floor = if i < 2 {
                    2e-13
                } else if i == 4 {
                    if v[31] > 0. && v[32] > 0. && v[25] > 0. {
                        32. * f64::EPSILON
                            * (v[35] / v[31]).abs().max((v[36] / v[32]).abs())
                            * (v[29] * v[37] * v[24] * v[39] / v[25]).abs()
                    } else {
                        0.
                    }
                } else {
                    0.
                };
                assert!(
                    error <= 5e-9f64.mul_add(a.abs().max(b.abs()), floor),
                    "impact {i}: {a:e} != {b:e}, bound {floor:e}: {line}"
                );
                comparisons += 1;
            }
        }
    }
    println!("{comparisons} native impact values, maximum errors {max_error:?}");
    Ok(())
}

#[test]
fn impact_coupled_bias_derivatives() -> TestResult {
    use model_compact_intrinsic::{HiSim2ChannelInput, HiSim2Orientation};
    let mut comparisons = 0;
    let mut max_error = 0_f64;
    for fixture in [
        include_str!("fixtures/hisim2/impact_plain.txt"),
        include_str!("fixtures/hisim2/impact_low_density.txt"),
        include_str!("fixtures/hisim2/impact_binned.txt"),
        include_str!("fixtures/hisim2/impact_quantum_pmos.txt"),
        include_str!("fixtures/hisim2/impact_series_sti.txt"),
    ] {
        let (instance, _) = prepare_fixture(fixture)?;
        let channel = instance.enhancement_channel().unwrap();
        let impact = instance.impact().unwrap();
        for orientation in [HiSim2Orientation::Normal, HiSim2Orientation::Reverse] {
            let eval = |bias: [f64; 3]| -> Result<_, ModelError> {
                let state = channel.evaluate(HiSim2ChannelInput {
                    body: instance.bias().confine_body(bias[0])?,
                    drain_v: bias[1],
                    gate_v: bias[2],
                    orientation,
                })?;
                let p = impact.evaluate_channel(&state)?;
                Ok([
                    p.saturation,
                    p.ionization_voltage,
                    p.substrate_current,
                    p.body_shift,
                    p.channel_correction,
                ])
            };
            for bias in [
                [-0.3, 0.07, -0.6],
                [-0.3, 0.5, 1.7],
                [0., 0.4, 1.],
                [0., 1.5, 2.5],
                [0., 0.001, 2.],
                [-0.6, 4., 5.],
            ] {
                let actual = eval(bias)?;
                for i in 0..3 {
                    let step = 1e-7 * bias[i].abs().max(0.01);
                    let mut plus = bias;
                    let mut minus = bias;
                    plus[i] += step;
                    minus[i] -= step;
                    let hi = eval(plus)?;
                    let lo = eval(minus)?;
                    for (j, ((field, hi), lo)) in actual.iter().zip(hi).zip(lo).enumerate() {
                        let slope = (hi.value - lo.value) / (2. * step);
                        let scale = field.gradient[i]
                            .abs()
                            .max(field.value.abs() / bias[i].abs().max(0.01))
                            .max(1e-280);
                        let error = (slope - field.gradient[i]).abs() / scale;
                        max_error = max_error.max(error);
                        assert!(
                            error <= 5e-5,
                            "impact derivative {j}:{i} {bias:?} {orientation:?}: {slope:e} != {:e}; {error:e}",
                            field.gradient[i]
                        );
                        comparisons += 1;
                    }
                }
            }
        }
    }
    println!("{comparisons} coupled impact derivatives, maximum scaled error {max_error:e}");
    Ok(())
}

const fn leakage_fields(
    point: model_compact_intrinsic::HiSim2LeakagePoint,
) -> [model_compact_intrinsic::HiSim2BiasDifferential; 6] {
    [
        point.channel_gate,
        point.source_gate,
        point.drain_gate,
        point.body_gate,
        point.drain_body,
        point.source_body,
    ]
}

#[test]
fn native_gate_tunneling_and_induced_leakage() -> TestResult {
    use model_compact_intrinsic::{
        HiSim2BiasDifferential, HiSim2EnhancementInput, HiSim2LeakageInput, HiSim2SymmetryAddition,
    };
    let mut comparisons = 0;
    let mut errors = [0_f64; 6];
    let mut coupled_comparisons = 0;
    let mut coupled_errors = [0_f64; 6];
    for fixture in [
        include_str!("fixtures/hisim2/leakage_plain.txt"),
        include_str!("fixtures/hisim2/leakage_disabled.txt"),
        include_str!("fixtures/hisim2/leakage_gate_only.txt"),
        include_str!("fixtures/hisim2/leakage_induced_only.txt"),
        include_str!("fixtures/hisim2/leakage_nonunit.txt"),
        include_str!("fixtures/hisim2/leakage_quantum_pmos.txt"),
        include_str!("fixtures/hisim2/leakage_series.txt"),
        include_str!("fixtures/hisim2/leakage_depletion.txt"),
    ] {
        let (instance, output) = prepare_fixture(fixture)?;
        for line in output.lines() {
            let v = line
                .split_whitespace()
                .map(str::parse::<f64>)
                .collect::<Result<Vec<_>, _>>()?;
            assert_eq!(v.len(), 43);
            let d = |value| HiSim2BiasDifferential {
                value,
                gradient: [0.; 3],
            };
            let point = instance.leakage().evaluate(&HiSim2LeakageInput {
                bias: HiSim2EnhancementInput {
                    bias: [v[0], v[1], v[2]],
                    symmetry: HiSim2SymmetryAddition {
                        voltage: v[3],
                        drain_slope: v[4],
                        body_slope: 0.,
                    },
                },
                channel_active: v[5] == 0.,
                inversion_overdrive: v[7],
                inversion_charge: d(v[8]),
                longitudinal_field: d(v[9]),
                symmetric_surface: d(v[10]),
                threshold_reduction: d(v[11]),
                poly_depletion: d(v[12]),
                short_pocket_reduction: d(v[13]),
                inverse_oxide: d(v[14]),
            })?;
            let fields = leakage_fields(point);
            for (i, (a, &b)) in fields.iter().zip(&v[15..21]).enumerate() {
                let error = (a.value - b).abs();
                errors[i] = errors[i].max(error);
                assert!(
                    error <= 5e-9f64.mul_add(a.value.abs().max(b.abs()), 1e-32),
                    "leakage {i}: {:e} != {b:e}, {line}",
                    a.value
                );
                comparisons += 1;
            }
            if let Some(channel) = instance.enhancement_channel() {
                let state = channel.evaluate(model_compact_intrinsic::HiSim2ChannelInput {
                    body: instance.bias().confine_body(v[39])?,
                    drain_v: v[40],
                    gate_v: v[41],
                    orientation: if v[42] > 0. {
                        model_compact_intrinsic::HiSim2Orientation::Normal
                    } else {
                        model_compact_intrinsic::HiSim2Orientation::Reverse
                    },
                })?;
                let coupled = leakage_fields(instance.leakage().evaluate_channel(&state)?);
                for (i, (a, &b)) in coupled.iter().zip(&v[15..21]).enumerate() {
                    let error = (a.value - b).abs();
                    coupled_errors[i] = coupled_errors[i].max(error);
                    assert!(
                        error <= 2e-7f64.mul_add(a.value.abs().max(b.abs()), 1e-30),
                        "coupled leakage {i}: {:e} != {b:e}, {line}",
                        a.value
                    );
                    coupled_comparisons += 1;
                }
            }
            // Direct overlap terms depend only on the local gate/diffusion
            // voltages, so the native derivatives are independent witnesses.
            for i in [1, 2] {
                for (a, &b) in fields[i].gradient.iter().zip(&v[21 + 3 * i..24 + 3 * i]) {
                    assert!(
                        (*a - b).abs() <= 2e-12f64.mul_add(a.abs().max(b.abs()), 1e-32),
                        "overlap derivative {i}: {a:e} != {b:e}: {line}"
                    );
                    comparisons += 1;
                }
            }
        }
    }
    println!(
        "{comparisons} native leakage and direct-overlap derivative comparisons; max absolute current errors {errors:?}"
    );
    println!(
        "{coupled_comparisons} end-to-end native leakage values; maximum absolute errors {coupled_errors:?}"
    );
    Ok(())
}

#[test]
fn coupled_leakage_derivatives() -> TestResult {
    use model_compact_intrinsic::{HiSim2ChannelInput, HiSim2Orientation};
    let mut comparisons = 0;
    let mut max_error = 0_f64;
    for fixture in [
        include_str!("fixtures/hisim2/leakage_plain.txt"),
        include_str!("fixtures/hisim2/leakage_gate_only.txt"),
        include_str!("fixtures/hisim2/leakage_induced_only.txt"),
        include_str!("fixtures/hisim2/leakage_nonunit.txt"),
        include_str!("fixtures/hisim2/leakage_quantum_pmos.txt"),
        include_str!("fixtures/hisim2/leakage_series.txt"),
    ] {
        let (instance, _) = prepare_fixture(fixture)?;
        let channel = instance.enhancement_channel().unwrap();
        let leakage = instance.leakage();
        for orientation in [HiSim2Orientation::Normal, HiSim2Orientation::Reverse] {
            let eval = |bias: [f64; 3]| -> Result<_, ModelError> {
                let state = channel.evaluate(HiSim2ChannelInput {
                    body: instance.bias().confine_body(bias[0])?,
                    drain_v: bias[1],
                    gate_v: bias[2],
                    orientation,
                })?;
                Ok(leakage_fields(leakage.evaluate_channel(&state)?))
            };
            for bias in [
                [-0.3, 0.07, -0.6],
                [-0.3, 0.5, 1.7],
                [0.0, 0.4, 1.],
                [0.0, 1.5, 2.5],
                [-0.6, 4., 5.],
                [-0.8, 2., -2.],
                [-0.1, 0.2, -0.3],
            ] {
                let actual = eval(bias)?;
                for i in 0..3 {
                    let step = 1e-7 * bias[i].abs().max(0.01);
                    let mut plus = bias;
                    let mut minus = bias;
                    plus[i] += step;
                    minus[i] -= step;
                    let hi = eval(plus)?;
                    let lo = eval(minus)?;
                    for (j, ((field, hi), lo)) in actual.iter().zip(hi).zip(lo).enumerate() {
                        let slope = (hi.value - lo.value) / (2. * step);
                        let scale = field.gradient[i]
                            .abs()
                            .max(field.value.abs() / bias[i].abs().max(0.01))
                            .max(1e-280);
                        let error = (slope - field.gradient[i]).abs() / scale;
                        max_error = max_error.max(error);
                        assert!(
                            error <= 2e-5,
                            "leakage derivative {j}:{i} {bias:?} {orientation:?}: {slope:e} != {:e}; {error:e}",
                            field.gradient[i]
                        );
                        comparisons += 1;
                    }
                }
            }
        }
    }
    println!("{comparisons} coupled leakage derivatives, maximum scaled error {max_error:e}");
    Ok(())
}

fn assert_physical_conservation<const N: usize>(residual: &[f64; N], matrix: &[[f64; N]; N]) {
    let scale = residual[..6].iter().map(|v| v.abs()).sum::<f64>();
    assert!(residual[..6].iter().sum::<f64>().abs() <= 16. * f64::EPSILON * scale);
    for row in matrix {
        let scale = row[..6].iter().map(|v| v.abs()).sum::<f64>();
        assert!(row[..6].iter().sum::<f64>().abs() <= 16. * f64::EPSILON * scale);
    }
    for col in 0..N {
        let scale = matrix[..6].iter().map(|row| row[col].abs()).sum::<f64>();
        assert!(
            matrix[..6].iter().map(|row| row[col]).sum::<f64>().abs() <= 16. * f64::EPSILON * scale
        );
    }
}

fn assert_core_conservation(point: &model_compact_intrinsic::HiSim2CorePoint) {
    assert_physical_conservation(&point.current, &point.conductance);
    assert_physical_conservation(&point.charge, &point.capacitance);
}

const CORE_FIXTURES: [&str; 6] = [
    include_str!("fixtures/hisim2/core_plain.txt"),
    include_str!("fixtures/hisim2/core_disabled.txt"),
    include_str!("fixtures/hisim2/core_external.txt"),
    include_str!("fixtures/hisim2/core_implicit.txt"),
    include_str!("fixtures/hisim2/core_corrected_pmos.txt"),
    include_str!("fixtures/hisim2/core_nonunit.txt"),
];

#[test]
fn native_physical_core_residual() -> TestResult {
    use model_compact_intrinsic::HiSim2BodyBiasRegion;
    let mut count = 0;
    let mut max_error = [0_f64; 2];
    let mut extrapolated = 0;
    let mut failures = 0;
    for (card, fixture) in CORE_FIXTURES.into_iter().enumerate() {
        let mut bad = Vec::new();
        let (instance, rows) = prepare_fixture(fixture)?;
        let core = instance.enhancement_core().unwrap();
        for row in rows.lines() {
            let values = row
                .split_whitespace()
                .map(str::parse::<f64>)
                .collect::<Result<Vec<_>, _>>()?;
            assert_eq!(values.len(), 35);
            let voltages: [f64; 6] = values[..6].try_into()?;
            let [source, drain, drop, channel_scale, substrate_scale]: [f64; 5] =
                values[18..23].try_into()?;
            // Native subtracts the absolute channel-end potentials to form
            // Pds. The Rust law solves that difference directly. Account
            // for the native conditioning only on affected current branches.
            let drop_roundoff = if drop > 0. {
                (32. * f64::EPSILON * (source.abs() + drain.abs()) / drop).min(1.)
            } else {
                0.
            };
            let sign = if fixture.contains("m pmos 1\n") {
                -1.
            } else {
                1.
            };
            let high = if sign * (voltages[0] - voltages[2]) >= 0. {
                0
            } else {
                2
            };
            let point = match core.evaluate(voltages, 1e-12) {
                Ok(point) => point,
                Err(error) => {
                    println!("native card {card} error {error:?}: {row}");
                    failures += 1;
                    continue;
                }
            };
            assert_core_conservation(&point);
            if point.body_region == HiSim2BodyBiasRegion::ReverseExtrapolation {
                extrapolated += 1;
            }
            for (kind, actual) in [point.current, point.charge].into_iter().enumerate() {
                for (i, (a, &b)) in actual
                    .into_iter()
                    .zip(&values[6 + 6 * kind..12 + 6 * kind])
                    .enumerate()
                {
                    let err = (a - b).abs();
                    max_error[kind] = max_error[kind].max(err);
                    let floor = 1e-28
                        + if kind == 0 {
                            drop_roundoff
                                * match i {
                                    0 | 2 => {
                                        channel_scale + if i == high { substrate_scale } else { 0. }
                                    }
                                    3 => substrate_scale,
                                    _ => 0.,
                                }
                        } else {
                            0.
                        };
                    if err > 2e-7f64.mul_add(a.abs().max(b.abs()), floor) {
                        failures += 1;
                        bad.push((
                            err / (a.abs().max(b.abs()).max(floor)),
                            kind,
                            i,
                            point.body_region,
                            a,
                            b,
                            row,
                        ));
                    }
                    count += 1;
                }
            }
        }
        bad.sort_by(|a, b| b.0.total_cmp(&a.0));
        println!(
            "native card {card}: {} mismatches; worst {:?}",
            bad.len(),
            &bad[..bad.len().min(7)]
        );
    }
    println!(
        "{count} native physical current/charge comparisons; {extrapolated} extrapolated states; max absolute errors {max_error:?}"
    );
    assert_eq!(failures, 0);
    Ok(())
}

#[test]
fn core_exact_external_jacobians() -> TestResult {
    use model_compact_intrinsic::HiSim2BodyBiasRegion;
    let mut count = 0;
    let mut forward_count = 0;
    let mut max_error = [0_f64; 2];
    let mut failures = 0;
    for (card, fixture) in CORE_FIXTURES.into_iter().enumerate() {
        let mut bad = Vec::new();
        let (instance, _) = prepare_fixture(fixture)?;
        let core = instance.enhancement_core().unwrap();
        let sign: f64 = if fixture.contains("m pmos 1\n") {
            -1.
        } else {
            1.
        };
        for direction in [-1., 1.] {
            for [body, drain, gate] in [
                [-0.6, 0.07, -0.6],
                [-0.3, 0.5, 1.7],
                [0., 0.4, 1.],
                [0.39, 1.5, 2.5],
                [0.42, 0.02, 1.2],
                [0.55, 0.06, 1.5],
                [0.72, 0.05, 1.8],
                [1.3, 0.5, 2.],
                [-0.8, 2., -2.],
            ] {
                let vds = direction * drain;
                let vgs = if direction > 0. { gate } else { gate - drain };
                let vbs = if direction > 0. { body } else { body - drain };
                let voltage = [vds, vgs, 0., vbs, vds - 0.2, -0.1].map(|v| sign.mul_add(v, 0.37));
                let point = core.evaluate(voltage, 1e-12)?;
                assert_core_conservation(&point);
                assert_ne!(
                    point.body_region,
                    HiSim2BodyBiasRegion::ReverseExtrapolation
                );
                if point.body_region == HiSim2BodyBiasRegion::ForwardConfinement {
                    forward_count += 1;
                }
                for col in 0..6 {
                    let step = 1e-7 * voltage[col].abs().max(0.1);
                    let mut high = voltage;
                    let mut low = voltage;
                    high[col] += step;
                    low[col] -= step;
                    let hi = core.evaluate(high, 1e-12)?;
                    let lo = core.evaluate(low, 1e-12)?;
                    for (kind, (v, m, h, l)) in [
                        (point.current, point.conductance, hi.current, lo.current),
                        (point.charge, point.capacitance, hi.charge, lo.charge),
                    ]
                    .into_iter()
                    .enumerate()
                    {
                        for i in 0..6 {
                            let fd = (h[i] - l[i]) / (2. * step);
                            let scale = m[i][col]
                                .abs()
                                .max(v[i].abs() / voltage[col].abs().max(0.1))
                                .max(1e-280);
                            let error = (fd - m[i][col]).abs() / scale;
                            max_error[kind] = max_error[kind].max(error);
                            if error > 5e-5 {
                                failures += 1;
                                bad.push((
                                    error,
                                    kind,
                                    i,
                                    col,
                                    point.body_region,
                                    voltage,
                                    fd,
                                    m[i][col],
                                ));
                            }
                            count += 1;
                        }
                    }
                }
            }
        }
        bad.sort_by(|a, b| b.0.total_cmp(&a.0));
        println!(
            "derivative card {card}: {} mismatches; worst {:?}",
            bad.len(),
            &bad[..bad.len().min(7)]
        );
    }
    println!(
        "{count} physical voltage derivative checks, {forward_count} forward-confinement states; maximum scaled errors {max_error:?}"
    );
    assert_eq!(failures, 0);
    Ok(())
}

#[test]
fn core_series_reverse_convergence() -> TestResult {
    use model_compact_intrinsic::{HiSim2ChannelInput, HiSim2Orientation};
    let (instance, _) = prepare_fixture(CORE_FIXTURES[3])?;
    let channel = instance.enhancement_channel().unwrap();
    let [drain, source] = instance.resistance().series_resistance_ohm;
    for (orientation, rs) in [
        (HiSim2Orientation::Normal, source),
        (HiSim2Orientation::Reverse, drain),
    ] {
        let input = HiSim2ChannelInput {
            body: instance.bias().confine_body(-10.5)?,
            drain_v: 4.,
            gate_v: 5.,
            orientation,
        };
        let state = channel.evaluate(input)?;
        let current = state.current.value;
        for ((bias, external), r) in state
            .internal_bias
            .into_iter()
            .zip([input.body.confined_v, input.drain_v, input.gate_v])
            .zip([rs, source + drain, rs])
        {
            let residual = current.mul_add(r, bias.value) - external;
            let scale = bias.value.abs() + external.abs() + (current * r).abs();
            assert!(
                residual.abs() <= 128. * f64::EPSILON * scale,
                "{orientation:?}: series equation residual {residual:e}"
            );
        }
        println!(
            "{orientation:?}: current {current:.17e}, biases {:?}",
            state.internal_bias.map(|b| b.value)
        );
    }
    Ok(())
}

const ADDITIONAL_FIXTURES: [&str; 10] = [
    include_str!("fixtures/hisim2/additional_doped.txt"),
    include_str!("fixtures/hisim2/additional_linear.txt"),
    include_str!("fixtures/hisim2/additional_undoped.txt"),
    include_str!("fixtures/hisim2/additional_analytic.txt"),
    include_str!("fixtures/hisim2/additional_smoothed.txt"),
    include_str!("fixtures/hisim2/additional_lateral.txt"),
    include_str!("fixtures/hisim2/additional_lateral_body.txt"),
    include_str!("fixtures/hisim2/additional_implicit.txt"),
    include_str!("fixtures/hisim2/additional_corrected.txt"),
    include_str!("fixtures/hisim2/additional_zero_length.txt"),
];

#[test]
fn additional_terminal_charge_reference() -> TestResult {
    let mut count = 0;
    let mut failures = 0;
    let mut max_error = 0_f64;
    let mut max_original_difference = 0_f64;
    for (card, fixture) in ADDITIONAL_FIXTURES.into_iter().enumerate() {
        let (instance, rows) = prepare_fixture(fixture)?;
        let core = instance.enhancement_core().unwrap();
        let base = fixture.split_once("--\n").unwrap().0;
        let (baseline, _) = prepare_fixture(&format!("{base}m coadov 0\nm coqy 0\n--\n"))?;
        let baseline = baseline.enhancement_core().unwrap();
        let mut bad = Vec::new();
        for row in rows.lines() {
            let v = row
                .split_whitespace()
                .map(str::parse::<f64>)
                .collect::<Result<Vec<_>, _>>()?;
            assert_eq!(v.len(), 20);
            let volts: [f64; 6] = v[..6].try_into()?;
            let [source, drain, drop, field_drop, factor, partition]: [f64; 6] =
                v[10..16].try_into()?;
            // Native Idd uses the difference of two separately rounded
            // absolute surface potentials. The port solves the drop directly.
            // Propagate only that measured uncertainty through the lateral
            // law: its smoothed potential limit has slope at most one.
            let lateral_roundoff = if drop > 0. && factor != 0. {
                8. * f64::EPSILON * (source.abs() + drain.abs()) / drop * field_drop.abs() * factor
            } else {
                0.
            };
            let sign = if fixture.contains("m pmos 1\n") {
                -1.
            } else {
                1.
            };
            let normal = sign * (volts[0] - volts[2]) >= 0.;
            let drain_partition = if normal { partition } else { 1. - partition };
            let lateral_partition = [drain_partition.abs(), 1., (1. - drain_partition).abs(), 0.];
            let a = match core.evaluate(volts, 1e-12) {
                Ok(point) => point,
                Err(error) => {
                    println!("additional card {card} error {error:?}: {row}");
                    failures += 1;
                    continue;
                }
            };
            let b = baseline.evaluate(volts, 1e-12)?;
            assert_core_conservation(&a);
            for i in 0..4 {
                let actual = a.charge[i] - b.charge[i];
                let expected = v[6 + i];
                let error = (actual - expected).abs();
                let rounding = 16. * f64::EPSILON * (a.charge[i].abs() + b.charge[i].abs());
                let bound = lateral_roundoff.mul_add(
                    lateral_partition[i],
                    2e-8f64.mul_add(expected.abs().max(actual.abs()), rounding) + 1e-28,
                );
                max_error = max_error.max(error);
                max_original_difference = max_original_difference.max((v[16 + i] - expected).abs());
                if error > bound {
                    failures += 1;
                    bad.push((error, i, actual, expected, row));
                }
                count += 1;
            }
        }
        bad.sort_by(|a, b| b.0.total_cmp(&a.0));
        println!(
            "additional card {card}: {} mismatches; worst {:?}",
            bad.len(),
            &bad[..bad.len().min(4)]
        );
    }
    println!(
        "{count} additional charge comparisons; max absolute error {max_error:e}; max reference correction {max_original_difference:e}"
    );
    assert_eq!(failures, 0);
    Ok(())
}

#[test]
fn additional_terminal_charge_jacobians() -> TestResult {
    use model_compact_intrinsic::HiSim2BodyBiasRegion;
    let mut count = 0;
    let mut failures = 0;
    let mut maximum = 0_f64;
    for (card, fixture) in ADDITIONAL_FIXTURES.into_iter().enumerate() {
        let (instance, _) = prepare_fixture(fixture)?;
        let core = instance.enhancement_core().unwrap();
        let sign: f64 = if fixture.contains("m pmos 1\n") {
            -1.
        } else {
            1.
        };
        let mut bad = Vec::new();
        for direction in [-1., 1.] {
            for [body, drain, gate] in [
                [-0.6, 0.07, -0.6],
                [-0.3, 0.5, 1.7],
                [0., 0.4, 1.],
                [0.39, 1.5, 2.5],
                [0.42, 0.02, 1.2],
                [0.55, 0.06, 1.5],
                [0.72, 0.05, 1.8],
                [1.3, 0.5, 2.],
                [-0.8, 2., -2.],
            ] {
                let vds = direction * drain;
                let vgs = if direction > 0. { gate } else { gate - drain };
                let vbs = if direction > 0. { body } else { body - drain };
                let voltage = [vds, vgs, 0., vbs, vds - 0.2, -0.1].map(|v| sign.mul_add(v, 0.37));
                let point = core.evaluate(voltage, 1e-12)?;
                assert_ne!(
                    point.body_region,
                    HiSim2BodyBiasRegion::ReverseExtrapolation
                );
                assert_core_conservation(&point);
                for col in 0..6 {
                    let step = 1e-6 * voltage[col].abs().max(0.1);
                    let mut high = voltage;
                    let mut low = voltage;
                    high[col] += step;
                    low[col] -= step;
                    let hi = core.evaluate(high, 1e-12)?;
                    let lo = core.evaluate(low, 1e-12)?;
                    for i in 0..6 {
                        let fd = (hi.charge[i] - lo.charge[i]) / (2. * step);
                        let slope = point.capacitance[i][col];
                        let scale = slope
                            .abs()
                            .max(point.charge[i].abs() / voltage[col].abs().max(0.1))
                            .max(1e-280);
                        let error = (fd - slope).abs() / scale;
                        maximum = maximum.max(error);
                        if error > 5e-5 {
                            failures += 1;
                            bad.push((error, i, col, voltage, fd, slope));
                        }
                        count += 1;
                    }
                }
            }
        }
        bad.sort_by(|a, b| b.0.total_cmp(&a.0));
        println!(
            "additional derivative card {card}: {} mismatches; worst {:?}",
            bad.len(),
            &bad[..bad.len().min(4)]
        );
    }
    println!("{count} additional physical charge derivative checks; max scaled error {maximum:e}");
    assert_eq!(failures, 0);
    Ok(())
}

const NQS_FIXTURES: [&str; 6] = [
    include_str!("fixtures/hisim2/nqs_default.txt"),
    include_str!("fixtures/hisim2/nqs_pmos.txt"),
    include_str!("fixtures/hisim2/nqs_implicit.txt"),
    include_str!("fixtures/hisim2/nqs_quantum.txt"),
    include_str!("fixtures/hisim2/nqs_zero.txt"),
    include_str!("fixtures/hisim2/nqs_zero_diffusion.txt"),
];

fn assert_nqs_relaxation_equations(
    sample: &model_compact_intrinsic::HiSim2NqsSample,
    point: &model_compact_intrinsic::HiSim2NqsPoint,
    dt: f64,
    previous: [f64; 2],
    rates: [f64; 2],
) {
    use model_compact_intrinsic::HISIM2_NQS_STATE_SCALE as SCALE;
    let equilibrium = sample.equilibrium.map(|q| q.value);
    let delay = sample.delay.map(|q| q.value);
    for i in 0..2 {
        let residual = point.current[i + 6];
        let storage = point.charge[i + 6];
        if dt > 0. {
            let rate = (storage - previous[i]) / dt;
            assert!(
                (residual + rate).abs()
                    <= 2e-10f64.mul_add(
                        residual.abs() + rate.abs(),
                        64. * f64::EPSILON * (storage.abs() + previous[i].abs()) / dt
                    )
            );
        }
        let algebraic = point.current[i + 8];
        let roundoff = 64.
            * f64::EPSILON
            * delay[i].mul_add(rates[i].abs(), storage.abs() + equilibrium[i].abs())
            / SCALE;
        let cancellation = if dt > 0. {
            64. * f64::EPSILON * delay[i] / dt * (storage.abs() + previous[i].abs()) / SCALE
        } else {
            0.
        };
        assert!(
            algebraic.abs() <= roundoff + cancellation + 1e-28,
            "card state {i}: {algebraic:e} with bound {:e}; dt {dt:e}, delay {:e}, equilibrium {:e}, previous {:e}",
            roundoff + cancellation + 1e-28,
            delay[i],
            equilibrium[i],
            previous[i]
        );
    }
}

#[test]
fn native_hisim2_nqs_relaxation() -> TestResult {
    use model_compact_intrinsic::HISIM2_NQS_STATE_SCALE as SCALE;
    let mut count = 0;
    let mut failures = 0;
    let mut worst = 0_f64;
    for (card, fixture) in NQS_FIXTURES.into_iter().enumerate() {
        let (instance, rows) = prepare_fixture(fixture)?;
        let core = instance.enhancement_core().unwrap();
        let mut bad = Vec::new();
        for row in rows.lines() {
            let v = row
                .split_whitespace()
                .map(str::parse::<f64>)
                .collect::<Result<Vec<_>, _>>()?;
            assert_eq!(v.len(), 35);
            let voltages: [f64; 6] = v[..6].try_into()?;
            let dt = v[6];
            let previous: [f64; 2] = v[7..9].try_into()?;
            let sample = core.nqs_sample(voltages, 1e-12)?;
            let equilibrium = sample.equilibrium.map(|q| q.value);
            let delay = sample.delay.map(|q| q.value);
            let charges: [f64; 2] = std::array::from_fn(|i| {
                if dt == 0. || delay[i] == 0. {
                    equilibrium[i]
                } else {
                    equilibrium[i].mul_add(
                        dt / (dt + delay[i]),
                        previous[i] * (delay[i] / (dt + delay[i])),
                    )
                }
            });
            let rates = if dt == 0. {
                [0.; 2]
            } else {
                std::array::from_fn(|i| (previous[i] - equilibrium[i]) / (dt + delay[i]))
            };
            let state = [charges[0] / SCALE, charges[1] / SCALE, rates[0], rates[1]];
            let point = sample.evaluate(state)?;
            assert_nqs_relaxation_equations(&sample, &point, dt, previous, rates);
            let actual = [
                delay[0],
                delay[1],
                sample.drain_fraction.value,
                equilibrium[0],
                equilibrium[1],
                state[0] * SCALE,
                state[1] * SCALE,
                point.charge[0],
                point.charge[1],
                point.charge[2],
                point.charge[3],
                point.charge[4],
                point.charge[5],
            ];
            for (index, (a, b)) in actual.into_iter().zip(&v[9..22]).enumerate() {
                let error = (a - b).abs();
                let floor = match index {
                    0 | 1 => 1e-49,
                    2 => 1e-14,
                    _ => 1e-28,
                };
                let scaled = error / (a.abs().max(b.abs()) + floor);
                worst = worst.max(scaled);
                if error > 2e-7f64.mul_add(a.abs().max(b.abs()), floor) {
                    failures += 1;
                    bad.push((scaled, index, a, *b, row));
                }
                count += 1;
            }
        }
        bad.sort_by(|a, b| b.0.total_cmp(&a.0));
        println!(
            "NQS card {card}: {} mismatches; worst {:?}",
            bad.len(),
            &bad[..bad.len().min(5)]
        );
    }
    println!("{count} NQS native comparisons; maximum scaled error {worst:e}");
    assert_eq!(failures, 0);
    Ok(())
}

#[test]
fn hisim2_nqs_external_and_state_jacobians() -> TestResult {
    use model_compact_intrinsic::HiSim2BodyBiasRegion;
    let mut count = 0;
    let mut max_error = 0_f64;
    let mut failures = 0;
    for (card, fixture) in NQS_FIXTURES.into_iter().enumerate() {
        let (instance, _) = prepare_fixture(fixture)?;
        let core = instance.enhancement_core().unwrap();
        let sign: f64 = if fixture.contains("m pmos 1\n") {
            -1.
        } else {
            1.
        };
        let mut bad = Vec::new();
        for direction in [-1., 1.] {
            for [body, drain, gate] in [
                [-0.6, 0.07, -0.6],
                [-0.3, 0.5, 1.7],
                [0., 0.4, 1.],
                [0.39, 1.5, 2.5],
                [0.42, 0.02, 1.2],
                [0.55, 0.06, 1.5],
                [0.72, 0.05, 1.8],
                [1.3, 0.5, 2.],
                [-0.8, 2., -2.],
            ] {
                let vds = direction * drain;
                let vgs = if direction > 0. { gate } else { gate - drain };
                let vbs = if direction > 0. { body } else { body - drain };
                let voltage = [vds, vgs, 0., vbs, vds - 0.2, -0.1].map(|v| sign.mul_add(v, 0.37));
                let sample = core.nqs_sample(voltage, 1e-12)?;
                let eq = sample.equilibrium_state();
                let dc = sample.evaluate(eq)?;
                let qs = core.evaluate(voltage, 1e-12)?;
                assert_ne!(dc.body_region, HiSim2BodyBiasRegion::ReverseExtrapolation);
                for (a, b) in dc.charge[..6].iter().zip(qs.charge) {
                    assert!(
                        (a - b).abs() <= (16. * f64::EPSILON).mul_add(a.abs().max(b.abs()), 1e-28)
                    );
                }
                let state = [
                    sign.mul_add(-2e-6, eq[0]),
                    sign.mul_add(3e-6, eq[1]),
                    sign * 2e-4,
                    -sign * 3e-4,
                ];
                let point = sample.evaluate(state)?;
                let values: [f64; 10] =
                    std::array::from_fn(|i| if i < 6 { voltage[i] } else { state[i - 6] });
                assert_physical_conservation(&point.current, &point.conductance);
                assert_physical_conservation(&point.charge, &point.capacitance);
                let evaluate = |x: [f64; 10]| {
                    core.nqs_sample(x[..6].try_into().unwrap(), 1e-12)?
                        .evaluate(x[6..].try_into().unwrap())
                };
                for col in 0..10 {
                    let step = 1e-7 * values[col].abs().max(if col < 6 { 0.1 } else { 1e-5 });
                    let mut high = values;
                    let mut low = values;
                    high[col] += step;
                    low[col] -= step;
                    let hi = evaluate(high)?;
                    let lo = evaluate(low)?;
                    for (kind, (v, m, h, l)) in [
                        (point.current, point.conductance, hi.current, lo.current),
                        (point.charge, point.capacitance, hi.charge, lo.charge),
                    ]
                    .into_iter()
                    .enumerate()
                    {
                        for i in 0..10 {
                            let fd = (h[i] - l[i]) / (2. * step);
                            let scale = m[i][col]
                                .abs()
                                .max(
                                    v[i].abs()
                                        / values[col].abs().max(if col < 6 { 0.1 } else { 1e-5 }),
                                )
                                .max(1e-280);
                            let error = (fd - m[i][col]).abs() / scale;
                            max_error = max_error.max(error);
                            if error > 5e-5 {
                                failures += 1;
                                bad.push((error, kind, i, col, values, fd, m[i][col]));
                            }
                            count += 1;
                        }
                    }
                }
            }
        }
        bad.sort_by(|a, b| b.0.total_cmp(&a.0));
        println!(
            "NQS derivatives card {card}: {} mismatches; worst {:?}",
            bad.len(),
            &bad[..bad.len().min(4)]
        );
    }
    println!("{count} NQS voltage/state derivative checks; maximum scaled error {max_error:e}");
    assert_eq!(failures, 0);
    Ok(())
}
