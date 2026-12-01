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

fn witness(fixture: &str) -> TestResult {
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
    let mut count = 0;
    for line in output.lines() {
        let (name, expected) = line
            .split_once(' ')
            .ok_or("missing witness value separator")?;
        compare(value(&instance, name)?, expected.parse()?, name);
        count += 1;
    }
    assert_eq!(count, 93);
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
