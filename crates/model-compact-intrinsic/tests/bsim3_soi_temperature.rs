//! Native complete setup/temperature/model-check witnesses.
use std::collections::BTreeMap;

use model_compact_intrinsic::{
    BoundParameters, Bsim3SoiPreparedOccurrence, ModelError, ModelVariant, ParameterScope,
    ParameterValue, prepare_bsim3_soi_model, prepare_bsim3_soi_occurrence,
};

mod bsim3_soi_common;
use bsim3_soi_common::from_fixture;
type TestResult = Result<(), Box<dyn std::error::Error>>;

fn slots(parameters: &BoundParameters, name: &str) -> Result<f64, Box<dyn std::error::Error>> {
    let spec = parameters
        .variant()
        .parameter(parameters.scope(), name)
        .ok_or("unknown parameter")?;
    match parameters.get_slot(spec.slot) {
        Some(ParameterValue::Real(v)) => Ok(*v),
        _ => Err(format!("missing real parameter {name}").into()),
    }
}

fn derived(prepared: &Bsim3SoiPreparedOccurrence) -> BTreeMap<&'static str, f64> {
    let material = &prepared.material;
    let transport = &prepared.transport;
    let electrostatics = &prepared.electrostatics;
    let junction = &prepared.junction;
    let [drain, source] = junction.diffusion_charge;
    let mut values = BTreeMap::from([
        ("model:cox", material.oxide_capacitance),
        ("model:cbox", material.box_capacitance),
        ("model:csi", material.film_capacitance),
        ("model:qsi", material.film_charge),
        ("model:eg0", material.nominal_bandgap),
        ("model:vtm", material.thermal_voltage),
        ("model:vcrit", material.critical_voltage),
        ("model:factor1", material.length_factor),
        ("size:uatemp", transport.nominal_mobility_coefficients()[0]),
        ("size:ubtemp", transport.nominal_mobility_coefficients()[1]),
        ("size:uctemp", transport.nominal_mobility_coefficients()[2]),
        ("size:u0temp", transport.mobility),
        ("size:vsattemp", transport.saturation_velocity),
        ("size:rds0denom", transport.resistance_denominator),
        ("size:rds0", transport.intrinsic_resistance),
        ("size:rth", transport.thermal_resistance),
        ("size:cth", transport.thermal_capacitance),
        ("size:rbody", transport.body_resistance),
        ("size:cgdo", transport.overlap_capacitance[0]),
        ("size:cgso", transport.overlap_capacitance[1]),
        ("size:cgeo", transport.overlap_capacitance[2]),
        ("size:jbjt", junction.bipolar_density),
        ("size:jdif", junction.diffusion_density),
        ("size:jrec", junction.recombination_density),
        ("size:jtun", junction.tunnelling_density),
        ("size:vfbb", electrostatics.back_flat_band),
        ("size:phi", electrostatics.phi),
        ("size:sqrtPhi", electrostatics.sqrt_phi),
        ("size:phis3", electrostatics.phi_three_halves),
        ("size:Xdep0", electrostatics.depletion_depth),
        ("size:sqrtXdep0", electrostatics.sqrt_depletion_depth),
        ("size:litl", electrostatics.characteristic_length),
        ("size:vbi", electrostatics.built_in_voltage),
        ("size:cdep0", electrostatics.depletion_capacitance),
        ("size:vbsc", electrostatics.body_voltage_limit),
        ("size:vfb", electrostatics.flat_band),
        ("size:theta0vb0", electrostatics.theta_body),
        ("size:thetaRout", electrostatics.theta_output),
        ("size:sdt1", junction.charge_transition),
        ("size:st2", source.lower_coefficient),
        ("size:st3", source.upper_coefficient),
        ("size:dt2", drain.lower_coefficient),
        ("size:dt3", drain.upper_coefficient),
        ("inst:rbodyext", transport.external_body_resistance),
        ("inst:drainConductance", transport.series_conductance[0]),
        ("inst:sourceConductance", transport.series_conductance[1]),
        ("inst:csbox", source.box_capacitance),
        ("inst:csmin", source.minimum_capacitance),
        ("inst:cdbox", drain.box_capacitance),
        ("inst:cdmin", drain.minimum_capacitance),
        ("inst:st4", source.integration_constant),
        ("inst:dt4", drain.integration_constant),
    ]);
    if let Some(fd) = material.fd_film {
        values.extend([
            ("model:csieff", fd.effective_capacitance),
            ("model:qsieff", fd.effective_charge),
            ("model:csit", fd.front_series_capacitance),
            ("model:cboxt", fd.back_series_capacitance),
            ("model:nfb", fd.backgate_coupling),
            ("model:adice", fd.drain_charge_effect),
            ("size:csesw", source.edge_capacitance),
            ("size:cdesw", drain.edge_capacitance),
        ]);
    } else {
        values.extend([
            ("inst:csesw", source.edge_capacitance),
            ("inst:cdesw", drain.edge_capacitance),
        ]);
    }
    if let Some(v) = junction.minimum_substrate_current {
        values.insert("inst:minIsub", v);
    }
    if let Some(v) = junction.high_injection {
        values.insert("size:ahli0", v);
    }
    if let Some(v) = transport.oxide_ratio {
        values.insert("size:oxideRatio", v);
    }
    if let Some(pd) = prepared.pd {
        values.extend([
            ("size:k1eff", electrostatics.effective_k1),
            ("size:arfabjt", pd.bipolar_transport_factor),
            ("size:lratio", pd.bipolar_length_ratio),
            ("size:lratiodif", pd.diffusion_length_ratio),
            ("size:vearly", pd.early_voltage),
            ("size:vfbzb", pd.zero_bias_flat_band),
            ("size:ldeb", pd.debye_length),
        ]);
    }
    values
}

fn compare(variant: ModelVariant, fixture: &str) -> TestResult {
    let (input, output) = fixture.split_once("---\n").ok_or("separator")?;
    let (temp, input) = input.split_once('\n').ok_or("header")?;
    let temperature = temp
        .strip_prefix("# ambient Kelvin ")
        .ok_or("ambient")?
        .parse()?;
    let (model, instance) = from_fixture(variant, input)?;
    let source = prepare_bsim3_soi_model(&model, 300.15)?;
    let p = prepare_bsim3_soi_occurrence(&source, &instance, temperature, 4)?;
    let mut values = derived(&p);
    let mut mismatches = Vec::new();
    let mut count = 0;
    for line in output.lines() {
        let (key, value) = line.split_once('\t').ok_or("reference record")?;
        let expected = value.parse::<f64>()?;
        let actual = if let Some(value) = values.remove(key) {
            value
        } else {
            let (scope, name) = key.split_once(':').ok_or("reference scope")?;
            match (scope, name) {
                ("model", "GatesidewallJctPotential") => slots(p.model_parameters(), "pbswg")?,
                ("size", "npeak") => slots(p.size_parameters(), "nch")?,
                ("inst", "drainPerimeter") => slots(p.instance_parameters(), "pd")?,
                ("inst", "sourcePerimeter") => slots(p.instance_parameters(), "ps")?,
                ("model", name) => slots(p.model_parameters(), name)?,
                ("size", name) => slots(p.size_parameters(), name)?,
                _ => return Err(format!("unmapped {key}").into()),
            }
        };
        // Tight relative tolerance, with no arbitrary absolute floor. Cancellation
        // in near-zero native flat-band expressions is covered by source order.
        if !actual.is_finite()
            || (actual - expected).abs() > 1e-13 * actual.abs().max(expected.abs())
        {
            mismatches.push(format!("{key}: {actual:.17e} vs {expected:.17e}"));
        }
        count += 1;
    }
    assert!(values.is_empty(), "unobserved coefficients {values:?}");
    assert_eq!(
        count,
        if variant == ModelVariant::Bsim3SoiPd {
            89
        } else {
            86
        }
    );
    assert!(
        mismatches.is_empty(),
        "{variant:?}: {}",
        mismatches.join("\n")
    );
    Ok(())
}

fn three(fd_dd: &str, pd: &str) -> TestResult {
    for variant in [ModelVariant::Bsim3SoiFd, ModelVariant::Bsim3SoiDd] {
        compare(variant, fd_dd)?;
    }
    compare(ModelVariant::Bsim3SoiPd, pd)
}

#[test]
fn native_nominal() -> TestResult {
    three(
        include_str!("fixtures/bsim3-soi-temperature/fd-dd-default.txt"),
        include_str!("fixtures/bsim3-soi-temperature/57-default.txt"),
    )
}
#[test]
fn native_hot() -> TestResult {
    three(
        include_str!("fixtures/bsim3-soi-temperature/fd-dd-hot.txt"),
        include_str!("fixtures/bsim3-soi-temperature/57-hot.txt"),
    )
}
#[test]
fn native_cold_pmos() -> TestResult {
    three(
        include_str!("fixtures/bsim3-soi-temperature/fd-dd-cold_p.txt"),
        include_str!("fixtures/bsim3-soi-temperature/57-cold_p.txt"),
    )
}
#[test]
fn native_model_check() -> TestResult {
    three(
        include_str!("fixtures/bsim3-soi-temperature/fd-dd-check_clamp.txt"),
        include_str!("fixtures/bsim3-soi-temperature/57-check_clamp.txt"),
    )
}
#[test]
fn native_derived_doping() -> TestResult {
    three(
        include_str!("fixtures/bsim3-soi-temperature/fd-dd-gamma_derived.txt"),
        include_str!("fixtures/bsim3-soi-temperature/57-gamma_derived.txt"),
    )
}
#[test]
fn native_pd_bipolar_capmod3() -> TestResult {
    compare(
        ModelVariant::Bsim3SoiPd,
        include_str!("fixtures/bsim3-soi-temperature/57-cap3.txt"),
    )
}

#[test]
fn invalid_temperature_and_model_checks() -> TestResult {
    for variant in [
        ModelVariant::Bsim3SoiFd,
        ModelVariant::Bsim3SoiDd,
        ModelVariant::Bsim3SoiPd,
    ] {
        let instance = BoundParameters::bind(variant, ParameterScope::Instance, [])?;
        let model = prepare_bsim3_soi_model(
            &BoundParameters::bind(variant, ParameterScope::Model, [])?,
            300.15,
        )?;
        for temperature in [0.0, -1.0, f64::INFINITY, f64::NAN] {
            assert_eq!(
                prepare_bsim3_soi_occurrence(&model, &instance, temperature, 4),
                Err(ModelError::InvalidPhysicalParameter("ambient temperature"))
            );
        }
        let model = prepare_bsim3_soi_model(
            &BoundParameters::bind(
                variant,
                ParameterScope::Model,
                [("pclm", ParameterValue::Real(-1.0))],
            )?,
            300.15,
        )?;
        assert_eq!(
            prepare_bsim3_soi_occurrence(&model, &instance, 300.15, 4),
            Err(ModelError::InvalidPhysicalParameter("pclm"))
        );
    }
    Ok(())
}

#[test]
fn pd_layout_does_not_alias_between_occurrences() -> TestResult {
    let variant = ModelVariant::Bsim3SoiPd;
    let model = prepare_bsim3_soi_model(
        &BoundParameters::bind(
            variant,
            ParameterScope::Model,
            [
                ("rth0", ParameterValue::Real(0.001)),
                ("cth0", ParameterValue::Real(1e-6)),
                ("rbody", ParameterValue::Real(100.0)),
                ("dwbc", ParameterValue::Real(1e-7)),
            ],
        )?,
        300.15,
    )?;
    let first = BoundParameters::bind(variant, ParameterScope::Instance, [])?;
    let second = BoundParameters::bind(
        variant,
        ParameterScope::Instance,
        [
            ("nbc", ParameterValue::Real(1.0)),
            ("nseg", ParameterValue::Real(3.0)),
            ("frbody", ParameterValue::Real(1.5)),
        ],
    )?;
    let a = prepare_bsim3_soi_occurrence(&model, &first, 300.15, 4)?;
    let b = prepare_bsim3_soi_occurrence(&model, &second, 300.15, 4)?;
    assert!(b.transport.thermal_resistance > a.transport.thermal_resistance);
    assert!(b.transport.thermal_capacitance < a.transport.thermal_capacitance);
    assert_ne!(
        a.transport.overlap_capacitance,
        b.transport.overlap_capacitance
    );
    assert_eq!(a, prepare_bsim3_soi_occurrence(&model, &first, 300.15, 4)?);
    Ok(())
}

#[test]
fn native_binned_and_explicit_body_effect() -> TestResult {
    three(
        include_str!("fixtures/bsim3-soi-temperature/fd-dd-binned.txt"),
        include_str!("fixtures/bsim3-soi-temperature/57-binned.txt"),
    )
}

#[test]
fn native_opposite_substrate_polarity() -> TestResult {
    three(
        include_str!("fixtures/bsim3-soi-temperature/fd-dd-opposite.txt"),
        include_str!("fixtures/bsim3-soi-temperature/57-opposite.txt"),
    )
}

#[test]
fn native_pd_exponential_tails() -> TestResult {
    compare(
        ModelVariant::Bsim3SoiPd,
        include_str!("fixtures/bsim3-soi-temperature/57-exp-tails.txt"),
    )
}
