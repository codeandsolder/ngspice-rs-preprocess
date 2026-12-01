//! Source-only specialized built-in grammar, not electrical qualification.
use anyhow::{Context, Result, bail};
use model_normalize_ngspice::{
    linked_source::{RootKind, SourceDialect, SourceLinker},
    qspice::{
        Feature, Unsupported,
        builtin_device::{
            BuiltinClass, BuiltinLayout, BuiltinPort, TransformerWinding, builtin_devices,
        },
    },
};
use model_preprocess_command::WorkBudget;
use ngspice_rs_preprocess::{Cancellation, InputFormat, Options, Request, SourceInput, prepare};
use std::{fmt::Write as _, fs, path::Path};

fn linker() -> SourceLinker {
    SourceLinker {
        dialect: SourceDialect::Qspice,
        ..SourceLinker::default()
    }
}

fn prepare_library(path: &Path) -> Result<()> {
    prepare(
        &Request {
            format: InputFormat::QspiceLibrary,
            input: SourceInput::File(path.to_owned()),
            libraries: Vec::new(),
            search_paths: Vec::new(),
        },
        &Options::default(),
        &Cancellation::default(),
    )
    .map(|_| ())
}

#[test]
fn legacy_encoding_occurrence_scope_and_unused_ports() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("root.lib");
    let child = dir.path().join("child.lib");
    fs::write(&root, b".subckt first a b\n.lib child.lib chosen\n.ends first\n.subckt second a b\n.lib child.lib chosen\n.ends second\n")?;
    // The standalone marker is not a ground connection or the named net ¥7.
    // The selected library contains 16 source slots, with continuation fields.
    fs::write(
        &child,
        b".lib unused\n\xa5bad\n.endl unused\n.lib chosen\n\xa5\xb4U1 vdd 0 out \xa57 a b \xa5 \xa5\n+ \xa5 \xa5 \xa5 \xa5 \xa5 \xa5 \xa5 \xa5 AND\n+ TTOL={2 * scale} ROUT=10 ROUT=20\n.endl chosen\n",
    )?;
    let linked = linker().link(&root)?;
    let devices = builtin_devices(&linked, RootKind::Include, &WorkBudget::default())?;
    let [first, second] = devices.as_slice() else {
        bail!("expected two source occurrences");
    };
    assert_eq!(first.origin.path, child.canonicalize()?);
    assert_eq!(first.origin.line, 5);
    assert_ne!(first.origin.visit, second.origin.visit);
    assert_ne!(first.origin.scope, second.origin.scope);
    assert_eq!(first.instance, "¥´U1");
    let BuiltinLayout::Fixed {
        class,
        ports,
        selector,
    } = &first.layout
    else {
        bail!("expected fixed layout");
    };
    assert_eq!(*class, BuiltinClass::Function);
    assert_eq!(selector, "AND");
    assert_eq!(ports.len(), 16);
    assert_eq!(
        ports.get(..7).context("missing port slots")?,
        [
            BuiltinPort::Node("vdd".to_owned()),
            BuiltinPort::Node("0".to_owned()),
            BuiltinPort::Node("out".to_owned()),
            BuiltinPort::Node("¥7".to_owned()),
            BuiltinPort::Node("a".to_owned()),
            BuiltinPort::Node("b".to_owned()),
            BuiltinPort::Unassigned,
        ]
    );
    assert!(
        ports[6..]
            .iter()
            .all(|port| *port == BuiltinPort::Unassigned)
    );
    assert_eq!(first.parameter_text, "TTOL={2 * scale} ROUT=10 ROUT=20");
    assert_eq!(first.layout, second.layout);
    assert_eq!(first.parameter_text, second.parameter_text);
    let error = prepare_library(&root)
        .err()
        .context("unqualified device accepted")?;
    let diagnostic = error
        .downcast_ref::<Unsupported>()
        .context("missing source diagnostic")?;
    assert_eq!(diagnostic.feature, Feature::SpecialDevice);
    assert_eq!(diagnostic.path, child.canonicalize()?);
    assert_eq!(diagnostic.line, 5);
    assert!(diagnostic.detail.contains("qualified native"));
    Ok(())
}

#[test]
fn documented_fixed_layouts_and_opaque_selectors() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let path = dir.path().join("deck.lib");
    let cases = [
        ("Ã", BuiltinClass::Amplifier, 16, "rRoPaMp"),
        ("ã", BuiltinClass::Amplifier, 16, "multGmAmp"),
        ("¥", BuiltinClass::Function, 16, "LocalAlias"),
        ("€", BuiltinClass::Dac, 32, "DAC"),
        ("£", BuiltinClass::DualGateDriver, 64, "Driver"),
    ];
    let mut source = String::from("\u{feff}");
    for (designator, _, count, selector) in cases {
        writeln!(
            source,
            "{designator}dev 0{} {selector} Gain={{x}}",
            " ¥".repeat(count - 1)
        )?;
    }
    fs::write(&path, source)?;
    let linked = linker().link(&path)?;
    let devices = builtin_devices(&linked, RootKind::Include, &WorkBudget::default())?;
    assert_eq!(devices.len(), cases.len());
    for (device, (_, class, count, selector)) in devices.iter().zip(cases) {
        let BuiltinLayout::Fixed {
            class: actual,
            ports,
            selector: model,
        } = &device.layout
        else {
            bail!("expected fixed layout");
        };
        assert_eq!(*actual, class);
        assert_eq!(actual.port_count(), count);
        assert_eq!(ports.len(), count);
        assert_eq!(model, selector);
        assert_eq!(ports.first(), Some(&BuiltinPort::Node("0".to_owned())));
        assert!(
            ports[1..]
                .iter()
                .all(|port| *port == BuiltinPort::Unassigned)
        );
    }
    Ok(())
}

#[test]
fn malformed_declarations_keep_physical_diagnostics() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let path = dir.path().join("deck.lib");
    let slots = " ¥".repeat(16);
    for declaration in [
        "Ãdev in out RRopAmp".to_owned(),
        format!("¥{slots} AND"),
        format!("¥dev{slots}"),
        format!("¥dev{slots} ¥"),
        format!("¥dev{slots} ROUT=10"),
        format!("Ãdev ={} RRopAmp", " ¥".repeat(15)),
    ] {
        fs::write(&path, format!("\u{feff}* source\n{declaration}\n"))?;
        let error = prepare_library(&path)
            .err()
            .context("malformed declaration accepted")?;
        let diagnostic = error
            .downcast_ref::<Unsupported>()
            .with_context(|| format!("missing diagnostic for {declaration}: {error:#}"))?;
        assert_eq!(diagnostic.feature, Feature::SpecialDevice);
        assert_eq!(diagnostic.line, 2);
        assert!(diagnostic.detail.contains("invalid built-in declaration"));
    }
    Ok(())
}

#[test]
fn unknown_designators_remain_unqualified() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let path = dir.path().join("deck.lib");
    for declaration in ["Öother a b c model", "Îother a b c model"] {
        fs::write(&path, format!("\u{feff}* source\n{declaration}\n"))?;
        let error = prepare_library(&path)
            .err()
            .context("unqualified declaration accepted")?;
        let diagnostic = error
            .downcast_ref::<Unsupported>()
            .context("missing diagnostic")?;
        assert_eq!(diagnostic.feature, Feature::SpecialDevice);
        assert_eq!(diagnostic.line, 2);
    }
    Ok(())
}

#[test]
fn transformer_winding_pairs_preserve_order_and_composite_parameters() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let path = dir.path().join("transformer.lib");
    fs::write(
        &path,
        b"* source\n\xd7T1 \xaba b c 0 e f\xbb Turns=1 {n * scale} -2 L={lm} L={lm2}\n",
    )?;
    let linked = linker().link(&path)?;
    let devices = builtin_devices(&linked, RootKind::Include, &WorkBudget::default())?;
    let [device] = devices.as_slice() else {
        bail!("expected one transformer");
    };
    assert_eq!(device.instance, "×T1");
    assert_eq!(device.origin.line, 2);
    assert_eq!(device.origin.path, path.canonicalize()?);
    let BuiltinLayout::Transformer { windings } = &device.layout else {
        bail!("expected transformer");
    };
    assert_eq!(
        windings,
        &[("a", "b"), ("c", "0"), ("e", "f")].map(|(positive, negative)| TransformerWinding {
            positive: positive.to_owned(),
            negative: negative.to_owned()
        })
    );
    assert_eq!(
        device.parameter_text,
        "Turns=1 {n * scale} -2 L={lm} L={lm2}"
    );
    let error = prepare_library(&path)
        .err()
        .context("unqualified transformer accepted")?;
    let diagnostic = error
        .downcast_ref::<Unsupported>()
        .context("missing transformer diagnostic")?;
    assert_eq!(diagnostic.feature, Feature::SpecialDevice);
    assert!(
        diagnostic
            .detail
            .contains("×T1 requires a qualified native")
    );
    Ok(())
}

#[test]
fn malformed_transformer_groups_are_diagnosed() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let path = dir.path().join("bad.lib");
    for statement in [
        "×T «a b» Turns=1",
        "×T «a b c d e» Turns=1 2",
        "×T «a b c d Turns=1 2",
        "×T «a b «c d» Turns=1 2",
        "×T «a b c d» «e f» Turns=1 2",
        "×T «a = c d» Turns=1 2",
        "× «a b c d» Turns=1 2",
    ] {
        fs::write(&path, format!("\u{feff}* source\n{statement}\n"))?;
        let error = prepare_library(&path)
            .err()
            .context("malformed transformer accepted")?;
        let diagnostic = error
            .downcast_ref::<Unsupported>()
            .context("missing transformer diagnostic")?;
        assert_eq!(diagnostic.feature, Feature::SpecialDevice);
        assert_eq!(diagnostic.line, 2);
        assert!(diagnostic.detail.contains("invalid built-in declaration"));
    }
    Ok(())
}

#[test]
fn builtin_inspection_preserves_mixed_dialect_origin_and_budget() -> Result<()> {
    use model_normalize_ngspice::linked_source::LinkLimits;
    use model_preprocess_command::{SourceSession, WorkLimits};
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("root.cir");
    let child = dir.path().join("child.lib");
    fs::write(&root, "×title is not a device\n.include child.lib\n.end\n")?;
    fs::write(
        &child,
        b"*#QSPICE\n\xa0\xd7T1\xa0\xaba b c d\xbb\xa0Turns=1 2\n",
    )?;
    let mut session = SourceSession::default();
    let admitted = session.load(&root)?;
    let linked = SourceLinker::default().link_admitted(
        &admitted,
        RootKind::Deck,
        LinkLimits::default(),
        &mut session,
    )?;
    let devices = builtin_devices(&linked, RootKind::Deck, session.budget())?;
    let [device] = devices.as_slice() else {
        bail!("expected one device in QSPICE child");
    };
    assert_eq!(device.instance, "×T1");
    assert_eq!(device.origin.line, 2);
    assert_eq!(device.origin.path, child.canonicalize()?);
    let budget = WorkBudget::new(
        WorkLimits {
            generated_nodes: 4,
            ..WorkLimits::default()
        },
        Cancellation::default(),
    );
    assert!(builtin_devices(&linked, RootKind::Deck, &budget).is_err());
    Ok(())
}

#[test]
fn gate_settled_terminal_states_and_defaults_match_reference() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("gate.lib");
    for line in include_str!("fixtures/qspice_logic/gate_dc.psv")
        .lines()
        .skip(1)
    {
        let fields: Vec<_> = line.split('|').collect();
        let [
            selector,
            positive,
            negative,
            inputs,
            attributes,
            gmin,
            q_voltage,
            bar_voltage,
            idd,
            iss,
            iq,
            ibar,
        ] = fields.as_slice()
        else {
            bail!("invalid gate reference row");
        };
        let (positive, negative, gmin, q_voltage, bar_voltage) = (
            positive.parse::<f64>()?,
            negative.parse::<f64>()?,
            gmin.parse::<f64>()?,
            q_voltage.parse::<f64>()?,
            bar_voltage.parse::<f64>()?,
        );
        let mut source = String::from("\u{feff}* source\n¥G dd ss q bar");
        let mut samples = [f64::NAN; 5];
        for (index, input) in inputs.split(',').enumerate() {
            if input == "_" {
                source.push_str(" ¥");
            } else {
                write!(source, " b{index}")?;
                samples[index] = input.parse()?;
            }
        }
        source.push_str(" ¥ ¥ ¥ ¥ ¥ ¥ ¥ ");
        writeln!(source, "{selector} {attributes}")?;
        fs::write(&root, source)?;
        let linked = linker().link(&root)?;
        let budget = WorkBudget::default();
        let devices = builtin_devices(&linked, RootKind::Include, &budget)?;
        let [device] = devices.as_slice() else {
            bail!("expected one gate");
        };
        let recipe = device.gate_recipe(&budget)?;
        let bound = recipe.resolve(
            &mut |name: &str| bail!("unexpected parameter {name}"),
            &budget,
        )?;
        let state = bound.settled_state(positive, negative, samples, true)?;
        let mut top = 0.;
        let mut bottom = 0.;
        let mut outputs = [0.; 2];
        for ((state, voltage), output) in [(state, q_voltage), (state.complement(), bar_voltage)]
            .into_iter()
            .zip(&mut outputs)
        {
            let conductance = bound.output.settled(state, gmin)?;
            let source =
                (positive - voltage) * (bound.output.cap_positive.mul_add(gmin, conductance.upper));
            let sink =
                (voltage - negative) * (bound.output.cap_negative.mul_add(gmin, conductance.lower));
            top -= source;
            bottom += sink;
            *output = source - sink;
        }
        for (actual, expected) in [top, bottom, outputs[0], outputs[1]]
            .into_iter()
            .zip([idd, iss, iq, ibar])
        {
            let expected = expected.parse::<f64>()?;
            assert!(
                (actual - expected).abs() <= 2e-15,
                "{line}: {actual:.17e} != {expected:.17e}"
            );
        }
    }
    Ok(())
}

const OCCURRENCE_GATE_DECK: &str = "\u{feff}.subckt gate dd ss q bar a p=1k delay=1n\n¥G dd ss q bar a ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ AND RSRC=10 ROUT={p} RSINK=0 TD1={delay} TD2=-1n TRISE=2n TFALL=0 CAPVDD=-1n ZMULT=0 M=3 TEMP=85\n.ends gate\n";

#[test]
fn gate_attributes_bind_per_occurrence_and_preserve_alias_precedence() -> Result<()> {
    use model_normalize_ngspice::qspice::builtin_device::{GateParameter, GateState};
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("gate.lib");
    fs::write(&root, OCCURRENCE_GATE_DECK)?;
    let linked = linker().link(&root)?;
    let budget = WorkBudget::default();
    let devices = builtin_devices(&linked, RootKind::Include, &budget)?;
    let [device] = devices.as_slice() else {
        bail!("expected one gate");
    };
    let recipe = device.gate_recipe(&budget)?;
    for (p, delay) in [(10., 1e-9), (1000., 5e-6), (-25., 0.)] {
        let bound = recipe.resolve(
            &mut |name: &str| match name {
                "p" => Ok(p),
                "delay" => Ok(delay),
                _ => bail!("unexpected parameter {name}"),
            },
            &budget,
        )?;
        assert_eq!(bound.output.source_resistance, p);
        assert_eq!(bound.output.sink_resistance, p);
        assert_eq!(bound.output.impedance_multiplier, 1.);
        assert_eq!(bound.output.cap_positive, 0.);
        near(bound.timing.rise_delay, delay);
        assert_eq!(bound.timing.fall_delay, 0.);
        near(bound.timing.rise_time, 2e-9);
        near(bound.timing.fall_time, 2e-9);
        assert_eq!(bound.parameters[&GateParameter::Multiplicity], 3.);
        assert_eq!(bound.parameters[&GateParameter::Temperature], 85.);
        assert_eq!(
            bound.settled_state(7., -2., [2.5, 0., 0., 0., 0.], false)?,
            GateState::Low
        );
        assert_eq!(
            bound.settled_state(7., -2., [2.500_001, 0., 0., 0., 0.], false)?,
            GateState::High
        );
    }
    assert!(prepare_library(&root).is_err());
    Ok(())
}

fn near(actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() <= 2e-15 * expected.abs(),
        "{actual:.17e} != {expected:.17e}"
    );
}

#[path = "qspice_builtin/gate_material.rs"]
mod gate_material;
