use anyhow::{Context, Result, ensure};
use model_normalize_ngspice::{
    bjt_card::{BjtPolarity, BjtThermalConvention, ClassicBjtFamily},
    linked_source::RootKind,
    model_card::{instance_fields, positional_prefix},
    parameter_scope::{
        ModelLibrary,
        topology::{Limits, Node},
    },
};
use std::{collections::BTreeMap, fs, path::Path};

// The three fixtures are fixed-bias, forward-active, ideal Gummel–Poon
// transistors. Stock ngspice cannot execute the explicitly selected legacy
// model, and substituting its native BJT would change the physical law.
// Bind the emitted model and instance parameters in their actual lexical
// occurrence, then evaluate the independent ideal transport equation.
pub fn measured_classic_bjt_temperatures(
    bundle: &ngspice_rs_preprocess::PreparedBundle,
    fixtures: &Path,
    name: &str,
    abs: f64,
    rel: f64,
) -> Result<()> {
    let linked = crate::prepared_diode::linked_source(bundle)?;
    let source = ModelLibrary::parse_linked(&linked, RootKind::Deck)?;
    let topology = source.instantiate(Limits::default())?;
    let text = std::str::from_utf8(&linked.bytes)?;
    let FixtureBias {
        cards,
        ambient,
        voltages,
    } = fixture_bias(&source, text)?;
    let mut currents = std::collections::BTreeMap::new();
    for frame in &topology.frames {
        let overrides = frame
            .overrides
            .iter()
            .map(|(key, value)| (frame.declaration, key.as_str(), *value))
            .collect::<Vec<_>>();
        for card in &cards[frame.declaration] {
            let (prefix, tail) = positional_prefix(card);
            ensure!(
                prefix.len() == 5,
                "expected three-terminal fixture BJT: {card}"
            );
            let (saturation, nominal) =
                model_parameters(&source, frame.declaration, prefix[4].0, &overrides)?;
            let mut temperature = ambient;
            for parameter in instance_fields(tail, 2)? {
                ensure!(
                    parameter.name.eq_ignore_ascii_case("temp"),
                    "unexpected fixture instance field {}",
                    parameter.name
                );
                temperature = source.evaluate_scalar(
                    frame.declaration,
                    parameter.expression.as_deref().context("missing TEMP")?,
                    &overrides,
                )?;
            }
            let kelvin = temperature + 273.15;
            let ratio = kelvin / (nominal + 273.15);
            // Historical SPICE k and q, default EG=1.11, XTI=3 and NF=1.
            let vt = (1.380_622_6e-23 / 1.602_191_8e-19) * kelvin;
            let isat = saturation * ratio.powi(3) * (1.11 * (ratio - 1.0) / vt).exp();
            let voltage = |name: &str| -> Result<(&str, f64)> {
                let name = name.to_ascii_lowercase();
                let global = match frame.ports.get(&name) {
                    Some(Node::Global(global)) => global.as_str(),
                    None if frame.declaration == 0 || name == "0" => name.as_str(),
                    _ => anyhow::bail!("fixture terminal is not a fixed global node: {name}"),
                };
                if global == "0" {
                    return Ok(("", 0.));
                }
                let (source, value) = voltages.get(global).context("unbiased fixture terminal")?;
                Ok((source.as_str(), *value))
            };
            let (collector_source, collector) = voltage(prefix[1].0)?;
            let (_, base) = voltage(prefix[2].0)?;
            let (_, emitter) = voltage(prefix[3].0)?;
            // These fixtures use forward-active ideal GP transport. Check
            // the actual emitted bias and the reverse exponential bound.
            let vbe = base - emitter;
            let vbc = base - collector;
            ensure!(vbe > 0. && vbc < -20. * vt, "fixture is not forward active");
            let current = -isat * (vbe / vt).exp_m1();
            ensure!(
                currents
                    .insert(format!("i({collector_source})"), current)
                    .is_none(),
                "fixture collector source is shared"
            );
        }
    }
    compare_currents(fixtures, name, currents, abs, rel)
}

struct FixtureBias<'a> {
    cards: Vec<Vec<&'a str>>,
    ambient: f64,
    voltages: BTreeMap<String, (String, f64)>,
}

fn fixture_bias<'a>(source: &ModelLibrary, text: &'a str) -> Result<FixtureBias<'a>> {
    let mut cards = vec![Vec::new(); source.scopes.len()];
    let mut ambient = None;
    let mut voltages = std::collections::BTreeMap::new();
    for (index, line) in text.lines().enumerate().skip(1) {
        let line = line.trim();
        if line
            .get(..5)
            .is_some_and(|s| s.eq_ignore_ascii_case(".temp"))
        {
            ambient = Some(source.evaluate_scalar(0, line[5..].trim(), &[])?);
        }
        let scope = source
            .scopes
            .iter()
            .enumerate()
            .rev()
            .find(|(_, scope)| {
                scope.parent.is_some()
                    && scope.source_line < index + 1
                    && index + 1 < scope.end_line
            })
            .map_or(0, |(id, _)| id);
        match line.as_bytes().first().map(u8::to_ascii_uppercase) {
            Some(b'Q') => cards[scope].push(line),
            Some(b'V') => {
                // These fixtures contain independent DC sources to ground.
                let fields = line.split_whitespace().collect::<Vec<_>>();
                let [source_name, node, "0", value] = fields.as_slice() else {
                    anyhow::bail!("unsupported fixture bias source {line}");
                };
                ensure!(scope == 0, "non-root fixture bias source {line}");
                let source_name = source_name.to_ascii_lowercase();
                let node = node.to_ascii_lowercase();
                let value = source.evaluate_scalar(0, value, &[])?;
                ensure!(
                    voltages.insert(node, (source_name, value)).is_none(),
                    "duplicate fixture bias source"
                );
            }
            _ => {}
        }
    }
    let ambient = ambient.context("missing fixture ambient temperature")?;
    Ok(FixtureBias {
        cards,
        ambient,
        voltages,
    })
}

fn model_parameters(
    source: &ModelLibrary,
    declaration: usize,
    model_name: &str,
    overrides: &[(usize, &str, f64)],
) -> Result<(f64, f64)> {
    let mut scope = declaration;
    let model =
        loop {
            if let Some(model) = source.models.iter().find(|model| {
                model.scope == scope && model.card.name.eq_ignore_ascii_case(model_name)
            }) {
                break model;
            }
            scope = source.scopes[scope]
                .parent
                .context("missing fixture BJT model")?;
        };
    ensure!(
        ClassicBjtFamily::parse(&model.card.family)
            == Some(ClassicBjtFamily {
                polarity: BjtPolarity::Npn,
                thermal: BjtThermalConvention::Legacy,
            }),
        "legacy BJT selection was lost"
    );
    let mut saturation = None;
    let mut nominal = 27.0;
    for parameter in &model.card.parameters {
        let value = source.evaluate_scalar(
            model.scope,
            parameter
                .expression
                .as_deref()
                .context("missing BJT model value")?,
            overrides,
        )?;
        match parameter.name.to_ascii_lowercase().as_str() {
            "is" => saturation = Some(value),
            "tnom" => nominal = value,
            "bf" => ensure!(
                value.to_bits() == 100.0_f64.to_bits(),
                "unexpected fixture BF"
            ),
            "level" => ensure!(
                value.to_bits() == 1.0_f64.to_bits(),
                "unexpected fixture LEVEL"
            ),
            other => anyhow::bail!("fixture transport equation cannot evaluate {other}"),
        }
    }
    Ok((saturation.context("missing fixture IS")?, nominal))
}

fn compare_currents(
    fixtures: &Path,
    name: &str,
    mut currents: BTreeMap<String, f64>,
    abs: f64,
    rel: f64,
) -> Result<()> {
    let csv = fs::read_to_string(fixtures.join(format!("{name}.csv")))?;
    let mut rows = csv.lines();
    let columns = rows
        .next()
        .context("missing BJT reference columns")?
        .split(',')
        .skip(1);
    let expected = rows
        .next()
        .context("missing BJT reference row")?
        .split(',')
        .skip(1)
        .map(str::parse::<f64>)
        .collect::<std::result::Result<Vec<_>, _>>()?;
    ensure!(
        currents.len() == expected.len(),
        "BJT temperature reference shape"
    );
    for (column, expected) in columns.zip(expected) {
        let actual = currents
            .remove(&column.to_ascii_lowercase())
            .context("missing measured collector source")?;
        ensure!(
            (actual - expected).abs() <= rel.mul_add(expected.abs(), abs),
            "legacy BJT transport {column}: {actual} vs {expected}"
        );
    }
    ensure!(currents.is_empty(), "unmeasured fixture collector source");
    Ok(())
}
