//! Independent full-precision ngspice 47 model-card setup witnesses.
use std::collections::BTreeSet;

use model_compact_intrinsic::{
    BoundParameters, ModelError, ModelVariant, MosPolarity, ParameterScope, ParameterValue,
    PreparedBsim3SoiModel, prepare_bsim3_soi_model,
};

type TestResult = Result<(), Box<dyn std::error::Error>>;
const FAMILIES: [ModelVariant; 3] = [
    ModelVariant::Bsim3SoiFd,
    ModelVariant::Bsim3SoiDd,
    ModelVariant::Bsim3SoiPd,
];

fn get<'a>(model: &'a PreparedBsim3SoiModel, name: &str) -> Option<&'a ParameterValue> {
    model
        .parameters()
        .variant()
        .parameter(ParameterScope::Model, name)
        .and_then(|spec| model.parameters().get_slot(spec.slot))
}
fn prepare(
    variant: ModelVariant,
    inputs: &[(&str, ParameterValue)],
) -> Result<PreparedBsim3SoiModel, ModelError> {
    prepare_bsim3_soi_model(
        &BoundParameters::bind(variant, ParameterScope::Model, inputs.iter().cloned())?,
        300.15,
    )
}
fn reference(variant: ModelVariant, inputs: &[(&str, ParameterValue)], rows: &str) -> TestResult {
    let model = prepare(variant, inputs)?;
    let mut matched = 0;
    let mut covered = BTreeSet::new();
    let mut deferred = BTreeSet::new();
    let mut differences = Vec::new();
    for row in rows.lines() {
        let (name, expected) = row.split_once('\t').ok_or("invalid reference row")?;
        let expected = expected.parse::<f64>()?;
        let actual = if name == "@diffusion_temperature_exponent" {
            model.diffusion_temperature_exponent()
        } else {
            let slot = variant
                .parameter(ParameterScope::Model, name)
                .ok_or_else(|| format!("unknown native readback {name}"))?
                .slot;
            match model.parameters().get_slot(slot) {
                Some(ParameterValue::Real(value)) => {
                    covered.insert(slot);
                    *value
                }
                Some(ParameterValue::Integer(value)) => {
                    covered.insert(slot);
                    f64::from(*value)
                }
                // These fields have no setup default; zero-initialized C
                // storage is not a derived value or a user-given parameter.
                None => {
                    assert_eq!(expected, 0.0, "{name}");
                    deferred.insert(name);
                    continue;
                }
                _ => return Err(format!("non-numeric readback {name}").into()),
            }
        };
        // Original C setup output is printed with 17 significant digits.
        let tolerance = 2e-15 * expected.abs().max(actual.abs());
        if !actual.is_finite() || (actual - expected).abs() > tolerance {
            differences.push(format!("{name}: {actual:.17e} vs {expected:.17e}"));
        }
        matched += 1;
    }
    let pd = variant == ModelVariant::Bsim3SoiPd;
    assert_eq!(matched, if pd { 460 } else { 384 });
    assert_eq!(
        deferred,
        BTreeSet::from([
            "gamma1", "gamma2", "vbx", "k1", "k2", "vsdfb", "vsdth", "csdmin"
        ])
    );
    let all_numeric_slots: BTreeSet<_> = variant
        .parameters(ParameterScope::Model)
        .iter()
        .filter_map(|spec| {
            matches!(
                model.parameters().get_slot(spec.slot),
                Some(ParameterValue::Real(_) | ParameterValue::Integer(_))
            )
            .then_some(spec.slot)
        })
        .collect();
    assert_eq!(covered, all_numeric_slots);
    assert_eq!(covered.len(), if pd { 458 } else { 381 });
    assert!(
        differences.is_empty(),
        "{variant:?}: {}",
        differences.join("\n")
    );
    Ok(())
}

#[test]
fn registered_default_readback_matches_native_families() -> TestResult {
    for (variant, rows) in FAMILIES.into_iter().zip([
        include_str!("fixtures/bsim3-soi-defaults/fd-dd-default.tsv"),
        include_str!("fixtures/bsim3-soi-defaults/fd-dd-default.tsv"),
        include_str!("fixtures/bsim3-soi-defaults/57-default.tsv"),
    ]) {
        reference(variant, &[], rows)?;
    }
    Ok(())
}
#[test]
fn polarity_and_mobility_three_readback_matches_native_families() -> TestResult {
    for (variant, rows) in FAMILIES.into_iter().zip([
        include_str!("fixtures/bsim3-soi-defaults/fd-dd-p_mob3.tsv"),
        include_str!("fixtures/bsim3-soi-defaults/fd-dd-p_mob3.tsv"),
        include_str!("fixtures/bsim3-soi-defaults/57-p_mob3.tsv"),
    ]) {
        reference(
            variant,
            &[
                ("pmos", ParameterValue::Flag(true)),
                ("mobmod", ParameterValue::Integer(3)),
            ],
            rows,
        )?;
    }
    Ok(())
}
#[test]
fn explicit_overlap_and_nominal_temperature_match_native_families() -> TestResult {
    let inputs = [
        ("tox", 4e-9),
        ("tsi", 150e-9),
        ("lint", 10e-9),
        ("wint", 20e-9),
        ("drout", 0.8),
        ("cgdl", 3e-11),
        ("cgsl", 5e-11),
        ("dlc", 40e-9),
        ("tnom", 48.0),
        ("xbjt", 3.0),
    ]
    .map(|(name, value)| (name, ParameterValue::Real(value)));
    for (variant, rows) in FAMILIES.into_iter().zip([
        include_str!("fixtures/bsim3-soi-defaults/fd-dd-explicit_overlap.tsv"),
        include_str!("fixtures/bsim3-soi-defaults/fd-dd-explicit_overlap.tsv"),
        include_str!("fixtures/bsim3-soi-defaults/57-explicit_overlap.tsv"),
    ]) {
        reference(variant, &inputs, rows)?;
    }
    Ok(())
}
#[test]
fn inherited_overlap_and_doping_normalization_match_native_families() -> TestResult {
    let inputs = [
        ("tox", 4e-9),
        ("tsi", 150e-9),
        ("lint", 10e-9),
        ("wint", 20e-9),
        ("drout", 0.8),
        ("cgdl", 3e-11),
        ("cgsl", 5e-11),
        ("nch", 1.7e23),
        ("ngate", 1e25),
        ("xdif", 3.0),
    ]
    .map(|(name, value)| (name, ParameterValue::Real(value)));
    for (variant, rows) in FAMILIES.into_iter().zip([
        include_str!("fixtures/bsim3-soi-defaults/fd-dd-implicit_overlap.tsv"),
        include_str!("fixtures/bsim3-soi-defaults/fd-dd-implicit_overlap.tsv"),
        include_str!("fixtures/bsim3-soi-defaults/57-implicit_overlap.tsv"),
    ]) {
        reference(variant, &inputs, rows)?;
    }
    Ok(())
}
#[test]
fn diffusion_temperature_exponent_preserves_internal_identity() -> TestResult {
    for variant in FAMILIES {
        let model = prepare(variant, &[("xdif", ParameterValue::Real(3.0))])?;
        let pd = variant == ModelVariant::Bsim3SoiPd;
        assert_eq!(
            model.diffusion_temperature_exponent(),
            if pd { 3.0 } else { 2.0 }
        );
        assert_eq!(
            get(&model, "xbjt"),
            Some(&ParameterValue::Real(if pd { 1.0 } else { 3.0 }))
        );
        assert_eq!(model.parameters().variant(), variant);
        assert_eq!(model.polarity(), MosPolarity::Nmos);
        let alias = variant
            .parameter(ParameterScope::Model, "xdif")
            .ok_or("missing xdif")?;
        assert!(model.explicitly_given(alias.slot));
        let gamma = variant
            .parameter(ParameterScope::Model, "gamma1")
            .ok_or("missing gamma1")?;
        assert_eq!(model.parameters().get_slot(gamma.slot), None);
        assert!(!model.explicitly_given(gamma.slot));
    }
    Ok(())
}

#[test]
fn invalid_inputs_and_given_aliases_are_not_silently_reinterpreted() -> TestResult {
    for variant in FAMILIES {
        let given = [
            ("vth0", ParameterValue::Real(0.6)),
            ("vtho", ParameterValue::Real(0.0)),
            ("cgdo", ParameterValue::Real(0.0)),
        ];
        let model = prepare(variant, &given)?;
        assert_eq!(get(&model, "vth0"), Some(&ParameterValue::Real(0.0)));
        assert_eq!(get(&model, "cgdo"), Some(&ParameterValue::Real(0.0)));
        assert_eq!(
            prepare(variant, &[("tox", ParameterValue::Real(0.0))]),
            Err(ModelError::InvalidPhysicalParameter("tox"))
        );
        assert_eq!(
            prepare(variant, &[("tox", ParameterValue::Real(f64::from_bits(1)))]),
            Err(ModelError::NonFinite("cf".to_owned()))
        );
        assert_eq!(
            prepare(variant, &[("tnom", ParameterValue::Real(-274.0))]),
            Err(ModelError::InvalidNominalTemperature)
        );
        assert_eq!(
            prepare(
                variant,
                &[
                    ("nmos", ParameterValue::Flag(true)),
                    ("pmos", ParameterValue::Flag(true))
                ]
            ),
            Err(ModelError::ConflictingPolarity)
        );
        let source = BoundParameters::bind(variant, ParameterScope::Model, [])?;
        assert_eq!(
            prepare_bsim3_soi_model(&source, 0.0),
            Err(ModelError::InvalidNominalTemperature)
        );
    }
    assert_eq!(
        prepare(
            ModelVariant::Bsim3SoiPd,
            &[("ddmod", ParameterValue::Integer(1))]
        ),
        Err(ModelError::InvalidPhysicalParameter("ddmod"))
    );
    assert_eq!(
        prepare(ModelVariant::BsimSoi, &[]),
        Err(ModelError::WrongModelScope)
    );
    Ok(())
}
