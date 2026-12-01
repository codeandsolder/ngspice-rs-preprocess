//! Independent pre-temperature native size-binning and occurrence geometry checks.
use std::collections::{BTreeMap, BTreeSet};

use model_compact_intrinsic::{
    BoundParameters, Bsim3SoiOccurrenceGeometry, ModelError, ModelVariant, ParameterScope,
    ParameterType, ParameterValue, prepare_bsim3_soi_geometry, prepare_bsim3_soi_model,
};

type TestResult = Result<(), Box<dyn std::error::Error>>;
const FAMILIES: [ModelVariant; 3] = [
    ModelVariant::Bsim3SoiFd,
    ModelVariant::Bsim3SoiDd,
    ModelVariant::Bsim3SoiPd,
];

fn from_fixture(
    variant: ModelVariant,
    input: &str,
) -> Result<(BoundParameters, BoundParameters), Box<dyn std::error::Error>> {
    let mut model = Vec::new();
    let mut instance = Vec::new();
    for line in input.lines() {
        let mut words = line.split_whitespace();
        let (scope, dst) = match words.next() {
            Some("m") => (ParameterScope::Model, &mut model),
            Some("i") => (ParameterScope::Instance, &mut instance),
            _ => return Err("invalid reference scope".into()),
        };
        let name = words.next().ok_or("missing reference name")?;
        let text = words.next().ok_or("missing reference value")?;
        assert!(words.next().is_none());
        let spec = variant
            .parameter(scope, name)
            .ok_or_else(|| format!("unknown reference input {name}"))?;
        let value = match spec.kind {
            ParameterType::Real => ParameterValue::Real(text.parse()?),
            ParameterType::Integer => ParameterValue::Integer(text.parse()?),
            ParameterType::Flag => ParameterValue::Flag(text.parse::<i32>()? != 0),
            _ => return Err("non-scalar input in geometry fixture".into()),
        };
        dst.push((name, value));
    }
    Ok((
        BoundParameters::bind(variant, ParameterScope::Model, model)?,
        BoundParameters::bind(variant, ParameterScope::Instance, instance)?,
    ))
}

fn dimensions(prepared: &Bsim3SoiOccurrenceGeometry) -> BTreeMap<&'static str, f64> {
    let g = prepared.geometry();
    let mut out = BTreeMap::from([
        ("drawn_l", g.drawn.length_m),
        ("drawn_w", g.drawn.width_m),
        ("dc_l", g.dc.length_m),
        ("dc_w", g.dc.width_m),
        ("cv_l", g.cv.length_m),
        ("cv_w", g.cv.width_m),
        ("bulk_cv_factor", g.bulk_cv_factor),
    ]);
    if let Some(pd) = g.pd {
        out.extend([
            ("diode_d", pd.diode_width_m[0]),
            ("diode_s", pd.diode_width_m[1]),
            ("diode_cv_d", pd.diode_cv_width_m[0]),
            ("diode_cv_s", pd.diode_cv_width_m[1]),
            ("body_cv_l", pd.body_cv_length_m),
            ("backgate_cv_l", pd.backgate_cv_length_m),
        ]);
    }
    out
}

fn compare(variant: ModelVariant, fixture: &str) -> TestResult {
    let (input, output) = fixture
        .split_once("---\n")
        .ok_or("missing fixture separator")?;
    let (model, instance) = from_fixture(variant, input)?;
    let prepared_model = prepare_bsim3_soi_model(&model, 300.15)?;
    let prepared = prepare_bsim3_soi_geometry(&prepared_model, &instance)?;
    assert_eq!(prepared.parameters().variant(), variant);
    let mut geometry = dimensions(&prepared);
    let mut covered = BTreeSet::new();
    let mut inst_covered = BTreeSet::new();
    let mut mismatches = Vec::new();
    for line in output.lines() {
        let (key, text) = line.split_once('\t').ok_or("invalid fixture result")?;
        let expected = text.parse::<f64>()?;
        let actual = if let Some(name) = key.strip_prefix("bin:") {
            let spec = variant
                .parameter(ParameterScope::Model, name)
                .ok_or("unknown reference bin")?;
            assert!(covered.insert(spec.slot), "duplicate reference bin {name}");
            prepared
                .raw_binned_model_slot(spec.slot)
                .ok_or("missing bin")?
        } else if let Some(name) = key.strip_prefix("inst:") {
            let spec = variant
                .parameter(ParameterScope::Instance, name)
                .ok_or("unknown reference instance field")?;
            assert!(inst_covered.insert(spec.slot));
            assert_eq!(
                prepared.explicitly_given(spec.slot),
                instance.get_slot(spec.slot).is_some()
            );
            match prepared.parameters().get_slot(spec.slot) {
                Some(ParameterValue::Real(value)) => *value,
                Some(ParameterValue::Integer(value)) => f64::from(*value),
                Some(ParameterValue::Flag(value)) => f64::from(u8::from(*value)),
                _ => return Err(format!("missing instance field {name}").into()),
            }
        } else {
            geometry.remove(key).ok_or("unknown geometry result")?
        };
        let tolerance = 2e-15 * actual.abs().max(expected.abs());
        if !actual.is_finite() || (actual - expected).abs() > tolerance {
            mismatches.push(format!("{key}: {actual:.17e} vs {expected:.17e}"));
        }
    }
    let pd = variant == ModelVariant::Bsim3SoiPd;
    assert_eq!(covered.len(), if pd { 89 } else { 79 });
    assert_eq!(inst_covered.len(), if pd { 22 } else { 15 });
    assert!(geometry.is_empty());
    let all_bins: BTreeSet<_> = variant
        .parameters(ParameterScope::Model)
        .iter()
        .filter_map(|spec| {
            prepared
                .raw_binned_model_slot(spec.slot)
                .is_some()
                .then_some(spec.slot)
        })
        .collect();
    assert_eq!(covered, all_bins);
    let all_defaults: BTreeSet<_> = variant
        .parameters(ParameterScope::Instance)
        .iter()
        .filter_map(|spec| {
            prepared
                .parameters()
                .get_slot(spec.slot)
                .is_some()
                .then_some(spec.slot)
        })
        .collect();
    assert_eq!(inst_covered, all_defaults);
    assert!(
        mismatches.is_empty(),
        "{variant:?}: {}",
        mismatches.join("\n")
    );
    Ok(())
}

fn three(fd_dd: &str, pd: &str) -> TestResult {
    for (variant, fixture) in FAMILIES.into_iter().zip([fd_dd, fd_dd, pd]) {
        compare(variant, fixture)?;
    }
    Ok(())
}

#[test]
fn native_defaults() -> TestResult {
    three(
        include_str!("fixtures/bsim3-soi-geometry/fd-dd-default.txt"),
        include_str!("fixtures/bsim3-soi-geometry/57-default.txt"),
    )
}
#[test]
fn native_layout() -> TestResult {
    three(
        include_str!("fixtures/bsim3-soi-geometry/fd-dd-layout.txt"),
        include_str!("fixtures/bsim3-soi-geometry/57-layout.txt"),
    )
}
#[test]
fn all_native_bins_in_metre_units() -> TestResult {
    three(
        include_str!("fixtures/bsim3-soi-geometry/fd-dd-dense0.txt"),
        include_str!("fixtures/bsim3-soi-geometry/57-dense0.txt"),
    )
}
#[test]
fn all_native_bins_in_micrometre_units() -> TestResult {
    three(
        include_str!("fixtures/bsim3-soi-geometry/fd-dd-dense1.txt"),
        include_str!("fixtures/bsim3-soi-geometry/57-dense1.txt"),
    )
}

#[test]
fn initial_conditions_preserve_explicit_components() -> TestResult {
    for variant in FAMILIES {
        let model = prepare_bsim3_soi_model(
            &BoundParameters::bind(variant, ParameterScope::Model, [])?,
            300.15,
        )?;
        for count in 1..=5 {
            let values = [0.1, 0.2, 0.3, 0.4, 0.5];
            let source = BoundParameters::bind(
                variant,
                ParameterScope::Instance,
                [("ic", ParameterValue::RealVector(values[..count].to_vec()))],
            )?;
            let prepared = prepare_bsim3_soi_geometry(&model, &source)?;
            let expected = std::array::from_fn(|index| (index < count).then_some(values[index]));
            assert_eq!(prepared.initial_conditions(), expected);
        }
        let invalid = BoundParameters::bind(
            variant,
            ParameterScope::Instance,
            [("ic", ParameterValue::RealVector(vec![0.0; 6]))],
        )?;
        assert_eq!(
            prepare_bsim3_soi_geometry(&model, &invalid),
            Err(ModelError::InvalidInitialConditions(6))
        );
    }
    Ok(())
}

#[test]
fn invalid_geometry_is_rejected_before_binning() -> TestResult {
    for variant in FAMILIES {
        let model = prepare_bsim3_soi_model(
            &BoundParameters::bind(
                variant,
                ParameterScope::Model,
                [("lint", ParameterValue::Real(0.7e-6))],
            )?,
            300.15,
        )?;
        let source = BoundParameters::bind(
            variant,
            ParameterScope::Instance,
            [("l", ParameterValue::Real(1e-6))],
        )?;
        assert_eq!(
            prepare_bsim3_soi_geometry(&model, &source),
            Err(ModelError::InvalidPhysicalParameter("effective length"))
        );
        let source = BoundParameters::bind(
            variant,
            ParameterScope::Instance,
            [("m", ParameterValue::Real(0.0))],
        )?;
        assert_eq!(
            prepare_bsim3_soi_geometry(&model, &source),
            Err(ModelError::InvalidPhysicalParameter("m"))
        );
    }
    let variant = ModelVariant::Bsim3SoiPd;
    let model = prepare_bsim3_soi_model(
        &BoundParameters::bind(variant, ParameterScope::Model, [])?,
        300.15,
    )?;
    let invalid = BoundParameters::bind(
        variant,
        ParameterScope::Instance,
        [("nseg", ParameterValue::Real(0.0))],
    )?;
    assert_eq!(
        prepare_bsim3_soi_geometry(&model, &invalid),
        Err(ModelError::InvalidPhysicalParameter("nseg"))
    );
    let wrong = BoundParameters::bind(ModelVariant::Bsim3SoiFd, ParameterScope::Instance, [])?;
    assert_eq!(
        prepare_bsim3_soi_geometry(&model, &wrong),
        Err(ModelError::WrongModelScope)
    );
    Ok(())
}
