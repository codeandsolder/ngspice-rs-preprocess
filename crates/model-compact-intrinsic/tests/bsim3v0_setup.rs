use model_compact_intrinsic::{
    ModelVariant, MosPolarity, ParameterScope, ParameterValue, bsim3v0::Bsim3V0ModelSetup,
};

type TestResult = Result<(), Box<dyn std::error::Error>>;

fn compare(model: &Bsim3V0ModelSetup, reference: &str, expected_count: usize) -> TestResult {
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
    assert_eq!(count, expected_count);
    Ok(())
}

#[test]
fn native_v30_defaults() -> TestResult {
    let model = Bsim3V0ModelSetup::prepare([], MosPolarity::Nmos, 300.15)?;
    compare(
        &model,
        include_str!("fixtures/bsim3v0/nmos-defaults.tsv"),
        352,
    )?;
    Ok(())
}

#[test]
fn native_v30_explicit_setters_and_dependent_defaults() -> TestResult {
    use ParameterValue::{Integer, Real};
    let model = Bsim3V0ModelSetup::prepare(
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
        MosPolarity::Pmos,
        300.15,
    )?;
    compare(
        &model,
        include_str!("fixtures/bsim3v0/pmos-explicit.tsv"),
        352,
    )?;
    let slot = ModelVariant::Bsim3V0
        .parameter(ParameterScope::Model, "nch")
        .ok_or("nch slot")?
        .slot;
    assert_eq!(model.given(slot), Some(&Real(1.8e23)));
    Ok(())
}

#[test]
fn invalid_schema_and_physical_inputs_are_rejected() {
    for inputs in [
        vec![("version", ParameterValue::Text("3.3".into()))],
        vec![("tox", ParameterValue::Real(0.))],
        vec![("tox", ParameterValue::Integer(2))],
        vec![("l", ParameterValue::Real(1.))],
    ] {
        assert!(Bsim3V0ModelSetup::prepare(inputs, MosPolarity::Nmos, 300.15).is_err());
    }
    assert!(Bsim3V0ModelSetup::prepare([], MosPolarity::Nmos, f64::NAN).is_err());
}

#[test]
fn narrow_width_setters_follow_native_order_and_given_bits() -> TestResult {
    use ParameterValue::Real;
    for (inputs, reference) in [
        (
            vec![
                ("ldvt0w", Real(0.1)),
                ("ldvt1", Real(0.2)),
                ("ldvt1w", Real(0.3)),
                ("ldvt2w", Real(0.4)),
                ("ldvt2", Real(0.5)),
            ],
            include_str!("fixtures/bsim3v0/setters-a.tsv"),
        ),
        (
            vec![
                ("ldvt0", Real(0.6)),
                ("ldvt0w", Real(0.1)),
                ("ldvt1w", Real(0.3)),
                ("ldvt1", Real(0.2)),
                ("ldvt2", Real(0.5)),
                ("ldvt2w", Real(0.4)),
            ],
            include_str!("fixtures/bsim3v0/setters-b.tsv"),
        ),
        (
            vec![("ldvt1w", Real(0.3)), ("ldvt2w", Real(0.4))],
            include_str!("fixtures/bsim3v0/setters-c.tsv"),
        ),
    ] {
        let model = Bsim3V0ModelSetup::prepare(inputs, MosPolarity::Nmos, 300.15)?;
        compare(&model, reference, 6)?;
        let slot = ModelVariant::Bsim3V0
            .parameter(ParameterScope::Model, "ldvt1w")
            .ok_or("slot")?
            .slot;
        assert!(model.is_given(slot));
        assert_eq!(model.given(slot), Some(&Real(0.3)));
    }
    Ok(())
}

#[test]
fn ordered_polarity_flags_share_the_native_type_bit() -> TestResult {
    use ParameterValue::Flag;
    let model = Bsim3V0ModelSetup::prepare(
        [
            ("pmos", Flag(true)),
            ("nmos", Flag(true)),
            ("pmos", Flag(false)),
        ],
        MosPolarity::Pmos,
        300.15,
    )?;
    assert_eq!(model.polarity(), MosPolarity::Nmos);
    for (name, effective) in [("nmos", true), ("pmos", false)] {
        let slot = ModelVariant::Bsim3V0
            .parameter(ParameterScope::Model, name)
            .ok_or("flag")?
            .slot;
        assert!(model.is_given(slot));
        assert_eq!(model.get_slot(slot), Some(&Flag(effective)));
    }
    Ok(())
}
