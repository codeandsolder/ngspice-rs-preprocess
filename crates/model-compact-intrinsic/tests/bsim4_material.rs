use model_compact_intrinsic::{Bsim4Material, Bsim4ModelDefaults, Bsim4Revision, ParameterValue};

mod bsim4_fixture;

use bsim4_fixture::TestResult;

fn field(material: Bsim4Material, name: &str) -> Option<f64> {
    let oxide = material.oxide;
    let sub = material.semiconductor;
    Some(match name {
        "electrical" => oxide.electrical_thickness_m,
        "reference" => oxide.mobility_reference_thickness_m,
        "physical" => oxide.physical?.thickness_m,
        "coxe" => oxide.electrical_capacitance_f_per_m2,
        "coxp" => oxide.physical?.capacitance_f_per_m2,
        "epsrox" => oxide.electrical_permittivity_f_per_m,
        "epssub" => sub.permittivity_f_per_m,
        "ni" => sub.intrinsic_concentration_per_cm3,
        "eg0" => sub.nominal_bandgap_ev,
        "eg" => sub.operating_bandgap_ev,
        "vtm0" => sub.nominal_thermal_voltage_v,
        "vtm" => sub.operating_thermal_voltage_v,
        "factor" => sub.characteristic_length_factor,
        "cgdo" => material.overlap_per_m[0],
        "cgso" => material.overlap_per_m[1],
        "cgbo" => material.overlap_per_m[2],
        _ => return None,
    })
}

#[test]
fn material_preparation_matches_native_c() -> TestResult {
    let mut cases = 0;
    let mut comparisons = 0;
    for case in bsim4_fixture::cases(include_str!("fixtures/bsim4/material.tsv")) {
        let case = case?;
        assert_eq!(
            case.instance_inputs,
            [] as [(&str, model_compact_intrinsic::ParameterValue); 0]
        );
        let version = case.revision.version();
        let id = case.label;
        let model = Bsim4ModelDefaults::prepare(case.revision, case.model_inputs, 315.15)?;
        assert!(case.geometry.is_none());
        let material = model.prepare_material(case.temperature)?;
        let physical_expected = case.expected.iter().any(|(name, _)| *name == "physical");
        assert_eq!(material.oxide.physical.is_some(), physical_expected);
        for (name, value) in case.expected {
            let actual = field(material, name).ok_or("unknown physical output")?;
            assert!(
                (actual - value).abs() <= 64. * f64::EPSILON * value.abs().max(1e-300),
                "{version}/{id}/{name}: {actual:.17e} != {value:.17e}"
            );
            comparisons += 1;
        }
        cases += 1;
    }
    assert_eq!(cases, 108);
    assert_eq!(comparisons, 1704);
    Ok(())
}

#[test]
fn thickness_reconciliation_and_deferred_eot_are_explicit() -> TestResult {
    for revision in [
        Bsim4Revision::V450,
        Bsim4Revision::V464,
        Bsim4Revision::V470,
    ] {
        let model = Bsim4ModelDefaults::prepare(
            revision,
            [
                ("toxe", ParameterValue::Real(3e-9)),
                ("toxp", ParameterValue::Real(2e-9)),
                ("dtox", ParameterValue::Real(0.)),
            ],
            300.,
        )?;
        let material = model.prepare_material(300.)?;
        assert!(material.oxide.ignored_thickness_difference);
        let invalid = Bsim4ModelDefaults::prepare(
            revision,
            [
                ("toxe", ParameterValue::Real(2e-9)),
                ("dtox", ParameterValue::Real(3e-9)),
            ],
            300.,
        )?;
        assert!(invalid.prepare_material(300.).is_err());
        assert!(model.prepare_material(0.).is_err());
        if revision != Bsim4Revision::V450 {
            let custom = Bsim4ModelDefaults::prepare(
                revision,
                [("mtrlmod", ParameterValue::Integer(1))],
                300.,
            )?;
            assert!(custom.prepare_material(300.)?.oxide.physical.is_none());
        }
    }
    Ok(())
}
