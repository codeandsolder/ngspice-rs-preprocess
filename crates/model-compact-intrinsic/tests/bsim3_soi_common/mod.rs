//! Shared typed fixture input parser.
use model_compact_intrinsic::{
    BoundParameters, ModelVariant, ParameterScope, ParameterType, ParameterValue,
};

pub fn from_fixture(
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
