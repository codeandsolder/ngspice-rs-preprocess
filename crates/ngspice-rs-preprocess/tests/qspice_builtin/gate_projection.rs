//! Native gate projection preserves source binding and identities.
use super::{linker, near};
use anyhow::{Context, Result, bail};
use model_normalize_ngspice::{
    linked_source::RootKind,
    model_card::{ModelCard, parse_assignments, parse_model_cards},
    param_expression::SpiceExpression,
    qspice::builtin_device::{BoundGate, GateKind, builtin_devices},
};
use model_preprocess_command::WorkBudget;
use ngspice_rs_preprocess::{
    Cancellation, InputFormat, ModelTarget, Options, PreparedBundle, Provenance, Request,
    SourceInput, prepare,
};
use std::{collections::BTreeMap, fs, path::Path};

fn prepared(path: &Path) -> Result<PreparedBundle> {
    prepare(
        &Request {
            format: InputFormat::QspiceLibrary,
            input: SourceInput::File(path.to_owned()),
            libraries: Vec::new(),
            search_paths: Vec::new(),
        },
        &Options {
            model_target: ModelTarget::PreparedSolverV1,
            ..Options::default()
        },
        &Cancellation::default(),
    )
}

fn native_values(
    model: &ModelCard,
    declarations: &str,
    source: &BTreeMap<&str, f64>,
) -> Result<BTreeMap<String, f64>> {
    let locals = parse_assignments(declarations.trim_start_matches(".param"))?
        .into_iter()
        .map(|parameter| {
            let expression = parameter.expression.context("missing lexical expression")?;
            let value = SpiceExpression::parse(&expression)?.evaluate(|name| {
                source
                    .get(name)
                    .copied()
                    .with_context(|| format!("unbound {name}"))
            })?;
            Ok((parameter.name, value))
        })
        .collect::<Result<BTreeMap<_, _>>>()?;
    model
        .parameters
        .iter()
        .map(|parameter| {
            let expression = parameter
                .expression
                .as_deref()
                .context("missing model value")?;
            let value = SpiceExpression::parse(expression)?.evaluate(|name| {
                locals
                    .get(name)
                    .copied()
                    .with_context(|| format!("unbound generated value {name}"))
            })?;
            Ok((parameter.name.clone(), value))
        })
        .collect()
}

fn compare_bound(actual: &BTreeMap<String, f64>, expected: &BoundGate<'_>) {
    let operation = match expected.layout.kind {
        GateKind::And => 0.,
        GateKind::Or => 1.,
        GateKind::ExactlyOne => 3.,
    };
    for (name, value) in [
        ("operation", operation),
        ("source_resistance", expected.output.source_resistance),
        ("sink_resistance", expected.output.sink_resistance),
        ("impedance_multiplier", expected.output.impedance_multiplier),
        ("cap_upper", expected.output.cap_positive),
        ("cap_lower", expected.output.cap_negative),
        ("rise_delay", expected.timing.rise_delay),
        ("fall_delay", expected.timing.fall_delay),
        ("rise_time", expected.timing.rise_time),
        ("fall_time", expected.timing.fall_time),
        ("timetol", expected.timing.time_tolerance.unwrap_or(0.)),
        ("threshold_offset", expected.threshold.unwrap()),
        ("ic", f64::from(u8::from(expected.initial.unwrap()))),
        ("minimum_supply", expected.minimum_supply),
        ("off_upper_scale", 0.1),
        ("off_lower_scale", 5.),
        ("damping_scale", 1.),
    ] {
        near(actual[name], value);
    }
    assert_eq!(actual.len(), 17);
}

#[test]
fn gate_projection_preserves_lexical_occurrences_and_all_attribute_validation() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let path = dir.path().join("gates.lib");
    let source = format!(
        "\u{feff}.param __qspice_gate_value=99 a__qspice_gate=12\r\n.subckt FIRST dd ss q a b params: p=0 fall=0 delay=1n\r\n¥G dd ss q 0 a ¥ b ¥ ¥{} XOR RSRC=11 ROUT={{p}} RSINK=0 TRISE=2n TFALL={{fall}} TD1={{delay}}\r\n+ TD2=0 CAPVDD={{p}} CAPVSS=-1n ZMULT=0 UVLO=-1 REF=1 IC={{p}} TTOL={{fall}} M={{p+1}} TEMP={{p+2}}\r\n.ends FIRST\r\n",
        " ¥".repeat(7)
    );
    fs::write(&path, source)?;
    let linked = linker().link(&path)?;
    let budget = WorkBudget::default();
    let devices = builtin_devices(&linked, RootKind::Include, &budget)?;
    let [device] = devices.as_slice() else {
        bail!("expected a gate");
    };
    let recipe = device.gate_recipe(&budget)?;
    let output = prepared(&path)?;
    let [identity] = output.device_identities.as_slice() else {
        bail!("expected one renamed device");
    };
    assert_eq!(identity.scope, ["first"]);
    assert_eq!(identity.declared, "¥G");
    assert_ne!(identity.linked.to_ascii_lowercase(), "a__qspice_gate");
    let text = std::str::from_utf8(&output.primary.bytes)?;
    let Provenance::Native { lines, .. } = &output.primary.provenance else {
        bail!("missing provenance");
    };
    assert_eq!(text.lines().count(), lines.len());
    let mut lexical = None;
    for (line, origin) in text.lines().zip(lines) {
        if line.starts_with(&identity.linked) {
            assert!(
                line.contains("%vd(dd ss) %v[q 0] %v[a null b null null]"),
                "{line}"
            );
            assert_eq!(origin.line, 3);
        } else if line.starts_with(".param __qspice_gate_value_") {
            assert_eq!(origin.line, 3);
            lexical = Some(line);
        } else if line.contains("rail_powered_gate(") {
            assert_eq!(origin.line, 3);
        }
    }
    let lexical = lexical.context("missing generated lexical parameter bindings")?;
    let cards = parse_model_cards(&output.primary.bytes)?;
    let [model] = cards.as_slice() else {
        bail!("expected one projected model");
    };
    assert_eq!(model.family, "rail_powered_gate");
    for (p, fall, delay) in [(0., 0., 1e-9), (20., 4e-9, 2e-6), (-0.5, -1., -1e-9)] {
        let scope = BTreeMap::from([("p", p), ("fall", fall), ("delay", delay)]);
        let bound = recipe.resolve(
            &mut |name: &str| scope.get(name).copied().context("unknown source symbol"),
            &budget,
        )?;
        let actual = native_values(model, lexical, &scope)?;
        compare_bound(&actual, &bound);
    }
    // Both documented no-op attributes are eagerly validated, not discarded.
    assert!(lexical.contains("{p+1}"), "{lexical}");
    assert!(lexical.contains("{p+2}"), "{lexical}");
    assert!(
        !lexical.contains("=11"),
        "superseded alias escaped: {lexical}"
    );
    Ok(())
}

#[test]
fn projection_rejects_reserved_slots_and_unrepresentable_literal_null() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let path = dir.path().join("gates.lib");
    for (ports, error) in [
        (
            format!("dd ss q null a{} AND", " ¥".repeat(11)),
            "unrepresentable native port terminal null",
        ),
        (
            format!("dd ss q ¥ a{} bad{} AND", " ¥".repeat(4), " ¥".repeat(6)),
            "unqualified connected reserved gate slot",
        ),
        (
            format!("dd ss q ¥ a{} NAND", " ¥".repeat(11)),
            "unqualified gate selector NAND",
        ),
    ] {
        fs::write(&path, format!("\u{feff}* source\n¥G {ports}\n"))?;
        let Err(diagnostic) = prepared(&path) else {
            bail!("invalid source admitted: {ports}");
        };
        assert!(format!("{diagnostic:#}").contains(error), "{diagnostic:#}");
    }
    Ok(())
}
