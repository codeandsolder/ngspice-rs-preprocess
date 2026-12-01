use model_compact_intrinsic::{
    ModelVariant, MosPolarity, ParameterScope, ParameterType, ParameterValue,
    bsim3v0::{Bsim3V0InstanceSetup, Bsim3V0ModelSetup},
};

pub fn fixture(input: &str) -> Result<Bsim3V0InstanceSetup, Box<dyn std::error::Error>> {
    let mut nominal = 300.15;
    let mut temperature = 300.15;
    let mut polarity = MosPolarity::Nmos;
    let mut model = Vec::new();
    let mut instance = Vec::new();
    for line in input.lines().filter(|line| !line.starts_with('#')) {
        let mut words = line.split_whitespace();
        let kind = words.next().ok_or("input scope")?;
        if kind == "t" {
            nominal = words.next().ok_or("nominal temperature")?.parse()?;
            temperature = words.next().ok_or("temperature")?.parse()?;
            continue;
        }
        let (scope, destination) = match kind {
            "m" => (ParameterScope::Model, &mut model),
            "i" => (ParameterScope::Instance, &mut instance),
            _ => return Err(format!("invalid scope {kind}").into()),
        };
        let name = words.next().ok_or("parameter name")?;
        let spec = ModelVariant::Bsim3V0
            .parameter(scope, name)
            .ok_or("schema")?;
        let value = match spec.kind {
            ParameterType::Real => ParameterValue::Real(words.next().ok_or("scalar")?.parse()?),
            ParameterType::Integer => {
                ParameterValue::Integer(words.next().ok_or("selector")?.parse()?)
            }
            ParameterType::Flag => ParameterValue::Flag(words.next().ok_or("flag")? == "1"),
            ParameterType::RealVector => ParameterValue::RealVector(
                words.by_ref().map(str::parse).collect::<Result<_, _>>()?,
            ),
            ParameterType::Text => return Err("unexpected text value".into()),
        };
        if scope == ParameterScope::Model && value == ParameterValue::Flag(true) {
            polarity = match name {
                "nmos" => MosPolarity::Nmos,
                "pmos" => MosPolarity::Pmos,
                _ => return Err("unknown polarity flag".into()),
            };
        }
        assert!(words.next().is_none(), "{line}");
        destination.push((name, value));
    }
    let prepared = Bsim3V0ModelSetup::prepare(model, polarity, nominal)?;
    Ok(prepared.prepare_instance(instance, temperature)?)
}
