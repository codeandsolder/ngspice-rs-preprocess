use model_compact_intrinsic::{
    BoundParameters, ModelVariant, MosPolarity, ParameterScope, ParameterValue,
    bsim3v0::Bsim3V0ModelSetup,
};

type TestResult = Result<(), Box<dyn std::error::Error>>;

fn compare(model: &Bsim3V0ModelSetup, reference: &str) -> TestResult {
    let mut count = 0;
    for line in reference.lines() {
        let (name, expected) = line.split_once('\t').ok_or("reference row")?;
        let expected: f64 = expected.parse()?;
        let spec = ModelVariant::Bsim3V0
            .parameter(ParameterScope::Model, name)
            .ok_or("model schema")?;
        let actual = match model.get_slot(spec.slot) {
            Some(ParameterValue::Real(value)) => *value,
            Some(ParameterValue::Integer(value)) => f64::from(*value),
            _ => return Err(format!("missing scalar {name}").into()),
        };
        let tolerance = 2e-13 * expected.abs().max(1e-30);
        assert!(
            actual.is_finite() && (actual - expected).abs() <= tolerance,
            "{name}: expected {expected:.17e}, actual {actual:.17e}"
        );
        count += 1;
    }
    assert_eq!(count, 352);
    Ok(())
}

#[test]
fn native_v30_defaults() -> TestResult {
    let source = BoundParameters::bind(ModelVariant::Bsim3V0, ParameterScope::Model, [])?;
    let model = Bsim3V0ModelSetup::prepare(&source, MosPolarity::Nmos, 300.15)?;
    compare(&model, include_str!("fixtures/bsim3v0/nmos-defaults.tsv"))?;
    Ok(())
}

#[test]
fn native_v30_explicit_setters_and_dependent_defaults() -> TestResult {
    use ParameterValue::{Integer, Real};
    let source = BoundParameters::bind(
        ModelVariant::Bsim3V0,
        ParameterScope::Model,
        [
            ("mobmod", Integer(3)),
            ("tnom", Real(55.)),
            ("tox", Real(20e-9)),
            ("nch", Real(1.8e23)),
            ("ngate", Real(1.5e25)),
            ("u0", Real(250.)),
            ("lu0", Real(2.)),
            ("wu0", Real(3.)),
            ("pu0", Real(4.)),
            ("drout", Real(0.7)),
            ("dlc", Real(30e-9)),
            ("lint", Real(10e-9)),
            ("wint", Real(20e-9)),
            ("cgsl", Real(1e-8)),
            ("cgdl", Real(1e-11)),
            ("vtho", Real(-0.8)),
            ("lvtho", Real(0.002)),
        ],
    )?;
    let model = Bsim3V0ModelSetup::prepare(&source, MosPolarity::Pmos, 300.15)?;
    compare(&model, include_str!("fixtures/bsim3v0/pmos-explicit.tsv"))?;
    let slot = ModelVariant::Bsim3V0
        .parameter(ParameterScope::Model, "nch")
        .ok_or("nch slot")?
        .slot;
    assert_eq!(model.given(slot), Some(&Real(1.8e23)));
    Ok(())
}

#[test]
fn invalid_schema_and_physical_inputs_are_rejected() -> TestResult {
    for (variant, scope, temperature) in [
        (ModelVariant::Bsim3V33, ParameterScope::Model, 300.15),
        (ModelVariant::Bsim3V0, ParameterScope::Instance, 300.15),
        (ModelVariant::Bsim3V0, ParameterScope::Model, f64::NAN),
    ] {
        let source = BoundParameters::bind(variant, scope, [])?;
        assert!(Bsim3V0ModelSetup::prepare(&source, MosPolarity::Nmos, temperature).is_err());
    }
    let source = BoundParameters::bind(
        ModelVariant::Bsim3V0,
        ParameterScope::Model,
        [("tox", ParameterValue::Real(0.))],
    )?;
    assert!(Bsim3V0ModelSetup::prepare(&source, MosPolarity::Nmos, 300.15).is_err());
    Ok(())
}
