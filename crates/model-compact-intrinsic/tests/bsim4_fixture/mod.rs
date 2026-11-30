//! Shared typed reader for the independent BSIM4 preparation witnesses.

use model_compact_intrinsic::{Bsim4Revision, ParameterValue};

pub type TestResult<T = ()> = Result<T, Box<dyn std::error::Error>>;

pub struct Case<'a> {
    pub revision: Bsim4Revision,
    pub label: &'a str,
    pub temperature: f64,
    pub geometry: Option<[f64; 3]>,
    pub model_inputs: Vec<(&'a str, ParameterValue)>,
    pub instance_inputs: Vec<(&'a str, ParameterValue)>,
    pub expected: Vec<(&'a str, f64)>,
}

fn parameter(kind: &str, value: &str) -> TestResult<ParameterValue> {
    match kind {
        "real" => Ok(ParameterValue::Real(value.parse()?)),
        "integer" => Ok(ParameterValue::Integer(value.parse()?)),
        "flag" => Ok(ParameterValue::Flag(value == "1")),
        _ => Err(format!("invalid input type {kind}").into()),
    }
}

fn parse(case: &str) -> TestResult<Case<'_>> {
    let mut lines = case.lines();
    let header: Vec<_> = lines
        .next()
        .ok_or("case header")?
        .split_whitespace()
        .collect();
    let [version, label, temperature, dimensions @ ..] = header.as_slice() else {
        return Err("invalid header".into());
    };
    let revision = match *version {
        "5" => Bsim4Revision::V450,
        "6" => Bsim4Revision::V464,
        "7" => Bsim4Revision::V470,
        _ => return Err(format!("invalid version {version}").into()),
    };
    let geometry = match dimensions {
        [] => None,
        [length, width, fingers] => Some([length.parse()?, width.parse()?, fingers.parse()?]),
        _ => return Err("invalid geometry header".into()),
    };
    let mut result = Case {
        revision,
        label,
        temperature: temperature.parse()?,
        geometry,
        model_inputs: Vec::new(),
        instance_inputs: Vec::new(),
        expected: Vec::new(),
    };
    for line in lines {
        let columns: Vec<_> = line.split_whitespace().collect();
        match columns.as_slice() {
            ["input", name, kind, value] => {
                result.model_inputs.push((name, parameter(kind, value)?));
            }
            ["instance", name, kind, value] => {
                result.instance_inputs.push((name, parameter(kind, value)?));
            }
            ["field", name, value] => result.expected.push((name, value.parse()?)),
            _ => return Err(format!("invalid fixture {line}").into()),
        }
    }
    Ok(result)
}

pub fn cases(text: &str) -> impl Iterator<Item = TestResult<Case<'_>>> {
    text.split("case ").skip(1).map(parse)
}
