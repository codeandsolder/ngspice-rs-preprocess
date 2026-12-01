//! Source-only specialized built-in grammar, not electrical qualification.
use anyhow::{Context, Result, bail};
use model_normalize_ngspice::{
    linked_source::{RootKind, SourceDialect, SourceLinker},
    qspice::{
        Feature, Unsupported,
        builtin_device::{
            BuiltinClass, BuiltinLayout, BuiltinPort, TransformerParameter, TransformerWinding,
            builtin_devices,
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
fn transformer_turns_bind_at_each_occurrence() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let path = dir.path().join("transformer.lib");
    // The source declaration keeps its three ordered pairs. The shared
    // numeric pass must interpret the embedded decimal 2k5 as 2.5k.
    fs::write(
        &path,
        "\u{feff}.subckt tr a b c d e f n=2\n×T «a b c d e f» TuRnS=2k5 {n * 1k} -1250\n.ends tr\n",
    )?;
    let linked = linker().link(&path)?;
    let budget = WorkBudget::default();
    let declarations = builtin_devices(&linked, RootKind::Include, &budget)?;
    let [declaration] = declarations.as_slice() else {
        bail!("expected one transformer");
    };
    let recipe = declaration.transformer_recipe(&budget)?;
    assert_eq!(recipe.declaration().instance, "×T");
    for (n, expected) in [(2., [2500., 2000., -1250.]), (4., [2500., 4000., -1250.])] {
        let turns = recipe.resolve(
            &mut |name: &str| {
                assert_eq!(name, "n");
                Ok(n)
            },
            &budget,
        )?;
        assert_eq!(turns.windings.len(), expected.len());
        assert!(turns.parameters.is_empty());
        for (index, (winding, expected)) in turns.windings.iter().zip(expected).enumerate() {
            assert_eq!(winding.turns, expected);
            assert_eq!(winding.terminals.positive, ["a", "c", "e"][index]);
            assert_eq!(winding.terminals.negative, ["b", "d", "f"][index]);
        }
    }
    let invalid = recipe
        .resolve(&mut |_: &str| Ok(0.), &budget)
        .err()
        .context("zero occurrence turns accepted")?;
    let diagnostic = invalid
        .downcast_ref::<Unsupported>()
        .context("missing occurrence diagnostic")?;
    assert_eq!(diagnostic.line, 2);
    assert_eq!(diagnostic.feature, Feature::ModelLaw);
    Ok(())
}

#[test]
fn transformer_binding_rejects_invalid_or_unqualified_attributes() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let path = dir.path().join("transformer.lib");
    for attributes in [
        "Turns=1 0",
        "Turns=1 {1/0}",
        "Turns=1 {1^^0}",
        "Turns=1 2 BOGUS=1",
        "Turns=1 2 L=",
        "Turns=1 2 L={1/0}",
        "Turns 1 2",
    ] {
        fs::write(
            &path,
            format!("\u{feff}* source\n×T «a b c d» {attributes}\n"),
        )?;
        let linked = linker().link(&path)?;
        let budget = WorkBudget::default();
        let declarations = builtin_devices(&linked, RootKind::Include, &budget)?;
        let [declaration] = declarations.as_slice() else {
            bail!("expected one transformer");
        };
        let error = declaration
            .transformer_recipe(&budget)
            .err()
            .with_context(|| format!("invalid binding accepted: {attributes}"))?;
        let diagnostic = error
            .downcast_ref::<Unsupported>()
            .context("missing source diagnostic")?;
        assert_eq!(diagnostic.feature, Feature::ModelLaw);
        assert_eq!(diagnostic.line, 2);
    }
    Ok(())
}

#[test]
fn transformer_turn_list_defaults_and_assignment_precedence() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let path = dir.path().join("transformer.lib");
    // These source cases were checked independently against the vendor
    // simulator with loaded secondary terminals, including unused values.
    for (attributes, expected) in [
        ("", [1., 1., 1.]),
        ("Turns=", [1., 1., 1.]),
        ("Turns=2", [2., 1., 1.]),
        ("Turns=2 3", [2., 3., 1.]),
        ("Turns=2 3 4 0 {undefined}", [2., 3., 4.]),
        ("Turns=2,3,4", [2., 3., 4.]),
        ("Turns=0 3 4 Turns=5", [5., 1., 1.]),
        ("Turns=2 3 4 Turns=5 6", [5., 6., 1.]),
        ("Turns=2 3 4 Turns=", [1., 1., 1.]),
    ] {
        fs::write(
            &path,
            format!("\u{feff}* source\n×T «a b c d e f» {attributes}\n"),
        )?;
        let linked = linker().link(&path)?;
        let budget = WorkBudget::default();
        let declarations = builtin_devices(&linked, RootKind::Include, &budget)?;
        let [declaration] = declarations.as_slice() else {
            bail!("expected one transformer");
        };
        let bound = declaration.transformer_recipe(&budget)?.resolve(
            &mut |name: &str| bail!("unexpected parameter {name}"),
            &budget,
        )?;
        assert_eq!(
            bound.windings.iter().map(|w| w.turns).collect::<Vec<_>>(),
            expected,
            "{attributes}"
        );
        assert!(bound.parameters.is_empty());
    }
    Ok(())
}

#[test]
fn transformer_scalar_attributes_remain_typed_until_physical_preparation() -> Result<()> {
    use TransformerParameter as P;
    let dir = tempfile::tempdir()?;
    let path = dir.path().join("transformer.lib");
    fs::write(
        &path,
        "\u{feff}* source\n×T «a b c d» Turns=1,2 C=1u CPAR={c} L=1m 9m L={l} LEAK=1u LLEAK=2u ISAT=3 K=.98 LSAT=4m RHIPOT=1Meg RPAR=1k RPARLEAK=2k RSER=.2 SATFRAC=.7\n",
    )?;
    let linked = linker().link(&path)?;
    let budget = WorkBudget::default();
    let declarations = builtin_devices(&linked, RootKind::Include, &budget)?;
    let [declaration] = declarations.as_slice() else {
        bail!("expected one transformer");
    };
    let recipe = declaration.transformer_recipe(&budget)?;
    for (c, l) in [(2e-6, 1e-3), (4e-6, 2e-3)] {
        let bound = recipe.resolve(
            &mut |name: &str| match name {
                "c" => Ok(c),
                "l" => Ok(l),
                _ => bail!("unexpected parameter {name}"),
            },
            &budget,
        )?;
        let expected = [
            (P::Capacitance, c),
            (P::Inductance, l),
            (P::Leakage, 2e-6),
            (P::SaturationCurrent, 3.),
            (P::Coupling, 0.98),
            (P::SaturatedInductance, 0.004),
            (P::HipotResistance, 1e6),
            (P::ParallelResistance, 1000.),
            (P::LeakageParallelResistance, 2000.),
            (P::SeriesResistance, 0.2),
            (P::SaturationFraction, 0.7),
        ];
        assert_eq!(bound.parameters.len(), expected.len());
        for (key, value) in expected {
            assert_eq!(bound.parameters.get(&key), Some(&value), "{key:?}");
        }
    }
    Ok(())
}
