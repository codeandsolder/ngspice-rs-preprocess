//! Source-only specialized built-in grammar, not electrical qualification.
use anyhow::{Context, Result, bail, ensure};
use model_normalize_ngspice::{
    linked_source::{RootKind, SourceDialect, SourceLinker},
    qspice::{
        Feature, Unsupported,
        builtin_device::{
            AmplifierCurrentLimit, AmplifierDriveLaw, BuiltinClass, BuiltinLayout, BuiltinPort,
            TransformerParameter, TransformerWinding, builtin_devices,
        },
    },
};
use model_preprocess_command::WorkBudget;
use ngspice_rs_preprocess::{Cancellation, InputFormat, Options, Request, SourceInput, prepare};
use std::{fmt::Write as _, fs, path::Path};

fn complementary(law: AmplifierDriveLaw) -> Result<([Option<AmplifierCurrentLimit>; 2], f64)> {
    match law {
        AmplifierDriveLaw::Complementary { limits, crossover } => Ok((limits, crossover)),
        AmplifierDriveLaw::PoleLimited { .. } => bail!("expected ordinary complementary law"),
    }
}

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

fn near(actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() <= 2e-15 * expected.abs(),
        "{actual:.17e} != {expected:.17e}"
    );
}

#[test]
fn transformer_physical_recipe_qualifies_combined_passive_topology() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let path = dir.path().join("transformer.lib");
    fs::write(
        &path,
        "\u{feff}* source\n×T «a b c d e f» Turns=10000 20000 -30000 L=2m K=-.8 RSER=3 CPAR=2u RPAR=50 RPARLEAK=5 RHIPOT=10 ISAT=.25 LSAT=.2m SATFRAC=.7\n",
    )?;
    let linked = linker().link(&path)?;
    let budget = WorkBudget::default();
    let declarations = builtin_devices(&linked, RootKind::Include, &budget)?;
    let [declaration] = declarations.as_slice() else {
        bail!("expected one transformer");
    };
    let recipe = declaration.transformer_recipe(&budget)?;
    let bound = recipe.resolve_physical(
        &mut |name: &str| bail!("unexpected parameter {name}"),
        &budget,
    )?;
    assert_eq!(
        bound.windings.iter().map(|w| w.turns).collect::<Vec<_>>(),
        [-10000., 20000., -30000.]
    );
    for (winding, (p, n)) in bound
        .windings
        .iter()
        .zip([("a", "b"), ("c", "d"), ("e", "f")])
    {
        assert_eq!(winding.terminals.positive, p);
        assert_eq!(winding.terminals.negative, n);
    }
    near(bound.edge_resistance, 5e-10);
    near(bound.winding_shunt_conductance, 1e-9);
    near(bound.capacitance, 2e-6);
    near(bound.insulation_conductance, 0.1);
    let series = bound.series.context("missing series winding")?;
    near(series.inductance, 0.00072);
    near(series.resistance, 3.);
    near(series.parallel_conductance, 0.2);
    let mag = bound.magnetization.context("missing magnetization")?;
    near(mag.inductance, 0.002);
    near(mag.parallel_conductance, 0.02);
    let saturation = mag.saturation.context("missing saturation")?;
    near(saturation.inductance, 0.0002);
    near(saturation.knee_current, 0.25 * 2_f64.sqrt());
    let differential = |i: f64| {
        saturation.inductance
            + (mag.inductance - saturation.inductance)
                / (1. + (i / saturation.knee_current).powi(2))
    };
    near(differential(0.), 0.002);
    near(differential(0.25), 0.0014);
    near(differential(-0.25), 0.0014);
    Ok(())
}

#[test]
fn transformer_physical_topology_rebinds_lexical_occurrences() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let path = dir.path().join("transformer.lib");
    fs::write(
        &path,
        "\u{feff}.subckt tr a b c d l=1m k=1 isat=1\n×T «a b c d» Turns=1 2 L={l} K={k} ISAT={isat} RSER=3 RPAR=-2 C=1u\n.ends tr\n",
    )?;
    let linked = linker().link(&path)?;
    let budget = WorkBudget::default();
    let declarations = builtin_devices(&linked, RootKind::Include, &budget)?;
    let [declaration] = declarations.as_slice() else {
        bail!("expected one transformer");
    };
    let recipe = declaration.transformer_recipe(&budget)?;
    for (l, k, isat) in [
        (0., -1., 1.),
        (0.001, 0.5, 0.),
        (0.002, -0.8, 2.),
        (0., 2., -1.),
    ] {
        let bound = recipe.resolve_physical(
            &mut |name: &str| match name {
                "l" => Ok(l),
                "k" => Ok(k),
                "isat" => Ok(isat),
                _ => bail!("unexpected parameter {name}"),
            },
            &budget,
        )?;
        near(bound.edge_resistance, 1e-9);
        near(bound.capacitance, 1e-6);
        assert_eq!(bound.windings[0].turns, if k < 0. { -1. } else { 1. });
        assert_eq!(bound.windings[1].turns, 2.);
        if l > 0. {
            let mag = bound.magnetization.context("missing magnetizing branch")?;
            near(mag.inductance, l);
            near(mag.parallel_conductance, -0.5);
            let series = bound.series.context("missing series branch")?;
            let leak = l * (1. - k * k);
            near(series.inductance, leak);
            near(series.resistance, 3.);
            near(
                series.parallel_conductance,
                1e-12 / (std::f64::consts::TAU * leak),
            );
            if isat > 0. {
                let sat = mag.saturation.context("missing saturation")?;
                near(sat.inductance, 0.1 * l);
                near(sat.knee_current, isat * 2_f64.sqrt());
            } else {
                assert!(mag.saturation.is_none());
            }
        } else {
            assert!(bound.magnetization.is_none() && bound.series.is_none());
        }
    }
    Ok(())
}

#[test]
fn transformer_physical_defaults_and_explicit_rejections() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let path = dir.path().join("transformer.lib");
    for (attributes, valid) in [
        ("", true),
        ("L=-1 K=-2 RSER=3 RPAR=-1 ISAT=1 C=-1u RHIPOT=-1", true),
        ("K=-1 LEAK=1m RPARLEAK=0", true),
        ("L=1 K=0 LEAK=1m RPARLEAK=-1", true),
        ("L=1 K=.8 LEAK=-1", true),
        ("L=1 RSER=3 RPARLEAK=1", true),
        ("L=1 ISAT=1 LSAT=-1 SATFRAC=-1", true),
        ("L=1 ISAT=0 LSAT=2 SATFRAC=.2", true),
        ("L=1 ISAT=-1 LSAT=2 SATFRAC=.2", true),
        ("L=1 K=.8 LEAK=1m", false),
        ("K=.8", false),
        ("L=0 K=-.5", false),
        ("L=1 ISAT=1 LSAT=.2 SATFRAC=.2", false),
        ("L=1 ISAT=1 LSAT=.9 SATFRAC=.7", false),
        ("L=1 ISAT=1 SATFRAC=1", false),
        ("L=1 ISAT=1 SATFRAC=1.1", false),
    ] {
        fs::write(
            &path,
            format!("\u{feff}* source\n×T «a b c d» Turns=1 2 {attributes}\n"),
        )?;
        let linked = linker().link(&path)?;
        let budget = WorkBudget::default();
        let declarations = builtin_devices(&linked, RootKind::Include, &budget)?;
        let [declaration] = declarations.as_slice() else {
            bail!("expected one transformer");
        };
        let result = declaration.transformer_recipe(&budget)?.resolve_physical(
            &mut |name: &str| bail!("unexpected parameter {name}"),
            &budget,
        );
        assert_eq!(result.is_ok(), valid, "{attributes}: {result:?}");
        if let Err(error) = result {
            let diagnostic = error
                .downcast_ref::<Unsupported>()
                .context("missing physical diagnostic")?;
            assert_eq!(diagnostic.feature, Feature::ModelLaw);
            assert_eq!(diagnostic.line, 2);
        }
    }
    Ok(())
}

#[test]
fn prepared_transformer_projection_preserves_lexical_inputs_and_identity() -> Result<()> {
    use ngspice_rs_preprocess::{ModelTarget, Provenance};
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("transformers.lib");
    fs::write(
        &root,
        "\u{feff}.param a__qspice_transformer=1 __qspice_transformer_model=2\n.subckt FIRST p n s t params: scale=2\n×T «p n s t» TURNS=1 {scale}\n+ L={scale*1m} CPAR=1n\n.ends FIRST\n.subckt SECOND p n s t\n×T «p n s t» TURNS=3 4\n.ends SECOND\n",
    )?;
    let prepared = prepare(
        &Request {
            format: InputFormat::QspiceLibrary,
            input: SourceInput::File(root.clone()),
            libraries: Vec::new(),
            search_paths: Vec::new(),
        },
        &Options {
            model_target: ModelTarget::PreparedSolverV1,
            ..Options::default()
        },
        &Cancellation::default(),
    )?;
    let [first, second] = prepared.device_identities.as_slice() else {
        bail!("expected two transformer identities");
    };
    assert_eq!(first.scope, ["first"]);
    assert_eq!(second.scope, ["second"]);
    assert_eq!(first.declared, "×T");
    assert_eq!(second.declared, "×T");
    assert_ne!(first.linked, second.linked);
    assert_ne!(first.linked.to_ascii_lowercase(), "a__qspice_transformer");
    let text = std::str::from_utf8(&prepared.primary.bytes)?;
    let Provenance::Native { lines, .. } = &prepared.primary.provenance else {
        bail!("missing native line map");
    };
    assert_eq!(text.lines().count(), lines.len());
    let mut models = 0;
    for (line, origin) in text.lines().zip(lines) {
        if line.starts_with(&first.linked) || line.starts_with(&second.linked) {
            assert_eq!(origin.source, root.canonicalize()?);
            assert!(line.contains("%gd[(p n) (s t)]"));
        }
        if line.contains("prepared_qspice_transformer(") {
            models += 1;
            assert_eq!(origin.source, root.canonicalize()?);
            if origin.line == 3 {
                assert!(line.contains("turns=[{1} {scale}]"), "{line}");
                assert!(line.contains("l={scale*1m}"), "{line}");
                assert!(line.contains("c={1n}"), "{line}");
            } else {
                assert_eq!(origin.line, 7);
                assert!(line.contains("turns=[{3} {4}]"), "{line}");
            }
        }
    }
    assert_eq!(models, 2);
    assert!(prepare_library(&root).is_err());
    Ok(())
}

#[test]
fn dac_terminal_network_matches_independent_code_sweep() -> Result<()> {
    use model_normalize_ngspice::qspice::builtin_device::R2rLadder;
    for line in include_str!("fixtures/qspice_dac/driven.tsv")
        .lines()
        .skip(1)
    {
        let fields: Vec<_> = line.split_whitespace().collect();
        let [
            resistance,
            termination,
            twos,
            code,
            reference,
            ret,
            output,
            iref,
            iret,
            iout,
        ] = fields.as_slice()
        else {
            bail!("invalid DAC fixture row");
        };
        let code = code.parse::<u64>()? ^ if *twos == "1" { 2048 } else { 0 };
        let ladder = R2rLadder::reduce(code, 12, *termination == "1", resistance.parse()?)?;
        let reference = reference.parse::<f64>()?;
        let ret = ret.parse::<f64>()?;
        let output = output.parse::<f64>()?;
        let actual = [
            ladder.reference_output * (reference - output)
                + ladder.reference_return * (reference - ret),
            ladder.return_output * (ret - output) + ladder.reference_return * (ret - reference),
            ladder.reference_output * (output - reference) + ladder.return_output * (output - ret),
        ];
        for (value, expected) in actual.into_iter().zip([iref, iret, iout]) {
            let expected = expected.parse::<f64>()?;
            assert!(
                (value - expected).abs() <= 4e-17,
                "DAC code {code}, {value:.17e} != {expected:.17e}"
            );
        }
    }
    Ok(())
}

#[test]
fn dac_disconnected_network_matches_power_down_measurements() -> Result<()> {
    use model_normalize_ngspice::qspice::builtin_device::R2rLadder;
    for line in include_str!("fixtures/qspice_dac/off.tsv").lines().skip(1) {
        let values = line
            .split_whitespace()
            .map(str::parse::<f64>)
            .collect::<std::result::Result<Vec<_>, _>>()?;
        let [
            resistance,
            gmin,
            termination,
            reference,
            ret,
            output,
            iref,
            iout,
        ] = values.as_slice()
        else {
            bail!("invalid DAC power-down fixture row");
        };
        let ladder =
            R2rLadder::disconnected(12, *termination != 0., *resistance, *gmin, 0.1 * gmin)?;
        let actual_ref = ladder.reference_output * (reference - output)
            + ladder.reference_return * (reference - ret);
        let actual_out =
            ladder.reference_output * (output - reference) + ladder.return_output * (output - ret);
        for (actual, expected) in [(actual_ref, *iref), (actual_out, *iout)] {
            let tolerance = 5e-14 * expected.abs().max(gmin.abs());
            assert!(
                (actual - expected).abs() <= tolerance,
                "{line}: {actual:.17e} != {expected:.17e}"
            );
        }
    }
    let disconnected = R2rLadder::disconnected(12, true, 1e3, 0., 0.)?;
    assert_eq!(
        [
            disconnected.reference_output,
            disconnected.return_output,
            disconnected.reference_return
        ],
        [0.; 3]
    );
    Ok(())
}

#[test]
fn dac_measured_roles_and_lexical_occurrences() -> Result<()> {
    use model_normalize_ngspice::qspice::builtin_device::DacParameter;
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("dac.lib");
    let mut line = String::from(
        "\u{feff}.subckt dac p n out reference r=1k threshold=0 twos=0\n€D p n out reference ¥",
    );
    for bit in 1..12 {
        write!(line, " b{bit}")?;
    }
    for _ in 0..16 {
        line.push_str(" ¥");
    }
    line.push_str(" DAC RDAC=123 RDAC={r} REF={threshold} TWOS={twos} LSB=1 BUFFER=10 CAPVDD=2n CAPVSS=3n M=2 IC=1 TTOL=1n\n.ends dac\n");
    fs::write(&root, line)?;
    let linked = linker().link(&root)?;
    let budget = WorkBudget::default();
    let devices = builtin_devices(&linked, RootKind::Include, &budget)?;
    let [device] = devices.as_slice() else {
        bail!("expected a DAC");
    };
    let recipe = device.dac_recipe(&budget)?;
    for (r, threshold, twos, expected) in [
        (1000., 0., 0., 1_u16),
        (2000., 2., 0., 0),
        (1000., 0., 1., 2049),
    ] {
        let bound = recipe.resolve(
            &mut |name: &str| match name {
                "r" => Ok(r),
                "threshold" => Ok(threshold),
                "twos" => Ok(twos),
                _ => bail!("unexpected parameter {name}"),
            },
            &budget,
        )?;
        assert_eq!(
            bound.layout.reference,
            &BuiltinPort::Node("reference".into())
        );
        assert_eq!(bound.layout.bits[0], BuiltinPort::Unassigned);
        assert!(
            bound
                .layout
                .reserved
                .iter()
                .all(|port| matches!(port, BuiltinPort::Unassigned))
        );
        assert_eq!(bound.parameters[&DacParameter::Resistance], r);
        assert_eq!(bound.parameters[&DacParameter::Multiplicity], 2.);
        assert_eq!(bound.parameters[&DacParameter::Buffer], 10.);
        let word = bound.decode(7., -2., [-2.; 12])?;
        assert_eq!(word, expected);
        let ladder = bound.ladder(word)?;
        near(
            ladder.reference_output,
            (f64::from(word) + 1.) / (4096. * r),
        );
        near(ladder.reference_output + ladder.return_output, 1. / r);
    }
    // Metadata alone is not electrical admission.
    assert!(prepare_library(&root).is_err());
    Ok(())
}

#[test]
fn gate_settled_terminal_states_and_defaults_match_reference() -> Result<()> {
    use model_normalize_ngspice::qspice::builtin_device::{GateOutput, GateState};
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
            let [source, sink] = match state {
                GateState::High => [bound.output.source_resistance.recip(), 0.],
                GateState::Low => [0., bound.output.sink_resistance.recip()],
                GateState::Disconnected => GateOutput::disconnected(gmin)?,
            };
            let source = (positive - voltage) * (source + bound.output.cap_positive * gmin);
            let sink = (voltage - negative) * (sink + bound.output.cap_negative * gmin);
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

#[test]
fn gate_attributes_bind_per_occurrence_and_preserve_alias_precedence() -> Result<()> {
    use model_normalize_ngspice::qspice::builtin_device::{GateParameter, GateState};
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("gate.lib");
    fs::write(
        &root,
        "\u{feff}.subckt gate dd ss q bar a p=1k delay=1n\n¥G dd ss q bar a ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ AND RSRC=10 ROUT={p} RSINK=0 TD1={delay} TD2=-1n TRISE=2n TFALL=0 CAPVDD=-1n ZMULT=0 M=3 TEMP=85\n.ends gate\n",
    )?;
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
            bound.settled_state(7., -2., [2.500001, 0., 0., 0., 0.], false)?,
            GateState::High
        );
    }
    assert!(prepare_library(&root).is_err());
    Ok(())
}

#[test]
fn amplifier_material_binds_independent_occurrences_and_aliases() -> Result<()> {
    use model_normalize_ngspice::qspice::builtin_device::{AmplifierKind, AmplifierParameter as P};
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("amp.lib");
    fs::write(
        &root,
        "\u{feff}.subckt amp dd ss out inn inp mp mm inn2 inp2 en g=.01 limit=.005\nÃG dd ss out inn inp mp mm inn2 inp2 en ¥ ¥ ¥ ¥ ¥ ¥ MULTGMAMP GM={g} IOUT=2m ISRC={limit} ISRCKNEE=.1 VCROSS=.1 VDSAT=.7 VDSAT1=.2 VOS1=.01 VOS2=-.02 VINLOW=0 VINLOWKNEE=-.2 VOUTMIN=0 ROUT=-100 IC=.25 FT=10k CAPINCM=2p CAPINNM=3p EN=1n IN=5p M=3 TEMP=85\n.ends amp\n",
    )?;
    let linked = linker().link(&root)?;
    let budget = WorkBudget::default();
    let devices = builtin_devices(&linked, RootKind::Include, &budget)?;
    let [device] = devices.as_slice() else {
        bail!("expected one amplifier");
    };
    let recipe = device.amplifier_recipe(&budget)?;
    for (gm, limit, cross, knee) in [
        (0.01, 0.005, 0.00001, 0.001),
        (-0.02, 0.0001, 0.000001, 0.0001),
        (0.005, -0.003, 0.000005, 0.0005),
    ] {
        let bound = recipe.resolve(
            &mut |name: &str| match name {
                "g" => Ok(gm),
                "limit" => Ok(limit),
                _ => bail!("unexpected parameter {name}"),
            },
            &budget,
        )?;
        assert_eq!(
            bound.layout.kind,
            AmplifierKind::MultiplyingTransconductance
        );
        assert_eq!(bound.layout.inverting, &BuiltinPort::Node("inn".into()));
        assert_eq!(bound.layout.noninverting, &BuiltinPort::Node("inp".into()));
        assert_eq!(
            bound.layout.multiply_positive,
            &BuiltinPort::Node("mp".into())
        );
        assert_eq!(
            bound.layout.multiply_negative,
            &BuiltinPort::Node("mm".into())
        );
        assert_eq!(
            bound.layout.inverting_secondary,
            &BuiltinPort::Node("inn2".into())
        );
        assert_eq!(
            bound.layout.noninverting_secondary,
            &BuiltinPort::Node("inp2".into())
        );
        assert_eq!(bound.layout.enable, &BuiltinPort::Node("en".into()));
        assert!(
            bound
                .layout
                .reserved
                .iter()
                .all(|port| *port == BuiltinPort::Unassigned)
        );
        let settings = bound.multgm_settings()?;
        near(settings.drive.transconductance * settings.polarity, gm);
        let (limits, crossover) = complementary(settings.drive.law)?;
        near(crossover, cross);
        near(settings.drive.compliance[0], 0.2);
        near(settings.drive.compliance[1], 0.2);
        for branch in limits {
            let branch = branch.context("missing measured current limit")?;
            near(branch.maximum, limit.abs());
            near(branch.knee, knee);
        }
        let low = settings
            .control
            .input_low
            .context("missing explicit zero input limit")?;
        assert_eq!(low.offset, 0.);
        near(low.knee, 0.2);
        assert!(settings.control.input_high.is_none());
        assert_eq!(settings.control.output_low, Some(0.));
        assert_eq!(settings.control.initial, Some(0.25));
        assert_eq!(settings.control.threshold, None);
        near(settings.control.input_offset, 0.01);
        near(settings.control.multiply_offset, -0.02);
        near(settings.drive.leakage(1e-8)?, -0.005 + 1e-11);
        assert!(settings.drive.leakage(-1.).is_err());
        near(bound.parameters[&P::Bandwidth], 10_000.);
        near(bound.parameters[&P::CapInputCommon], 2e-12);
        near(bound.parameters[&P::CapInputDifferential], 3e-12);
        near(bound.parameters[&P::VoltageNoise], 1e-9);
        near(bound.parameters[&P::CurrentNoise], 5e-12);
        assert_eq!(bound.parameters[&P::Multiplicity], 3.);
        assert_eq!(bound.parameters[&P::Temperature], 85.);
    }
    assert!(prepare_library(&root).is_err());
    Ok(())
}

#[test]
fn amplifier_measured_defaults_keep_absent_and_explicit_zero_distinct() -> Result<()> {
    use model_normalize_ngspice::qspice::builtin_device::{AmplifierKind, AmplifierParameter as P};
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("amp.lib");
    let cases = [
        ("GM=.01", [0.5, 0.5], 0.00001, false),
        ("GM=.01 VDSAT=-.2 VCROSS=0", [0.2, 0.2], 0.00001, false),
        (
            "GM=.01 VDSAT1=.2 VDSAT=.4 VCROSS=.1",
            [0.4, 0.4],
            0.0005,
            false,
        ),
        (
            "GM=.01 VDSAT1=.2 VDSAT2=.1 VCROSS=-.1",
            [0.2, 0.1],
            0.0005,
            false,
        ),
        ("GM=.01 ISNK=.005 ISNKKNEE=0", [0.5, 0.5], 0., true),
    ];
    for (attributes, compliance, cross, sink_limited) in cases {
        fs::write(
            &root,
            format!("\u{feff}ÃG dd 0 out inn inp ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ MULTGMAMP {attributes}\n"),
        )?;
        let linked = linker().link(&root)?;
        let budget = WorkBudget::default();
        let devices = builtin_devices(&linked, RootKind::Include, &budget)?;
        let [device] = devices.as_slice() else {
            bail!("expected one amplifier");
        };
        let bound = device.amplifier_recipe(&budget)?;
        let bound = bound.resolve(
            &mut |name: &str| bail!("unexpected parameter {name}"),
            &budget,
        )?;
        let settings = bound.multgm_settings()?;
        assert_eq!(settings.drive.compliance, compliance);
        let (limits, crossover) = complementary(settings.drive.law)?;
        near(crossover, cross);
        assert!(limits[0].is_none());
        assert_eq!(limits[1].is_some(), sink_limited);
        assert_eq!(bound.layout.multiply_positive, &BuiltinPort::Unassigned);
        assert_eq!(bound.layout.multiply_negative, &BuiltinPort::Unassigned);
        assert!(settings.control.input_low.is_none());
        assert!(settings.control.input_high.is_none());
    }
    fs::write(
        &root,
        "\u{feff}ÃG dd 0 out inn inp ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ RROPAMP AVOL=1000 GBW=100k RLOAD=1k PHI=60 CMILLER=10p SLEW=1Meg ZX=20\n",
    )?;
    let linked = linker().link(&root)?;
    let budget = WorkBudget::default();
    let devices = builtin_devices(&linked, RootKind::Include, &budget)?;
    let [device] = devices.as_slice() else {
        bail!("expected one amplifier");
    };
    let recipe = device.amplifier_recipe(&budget)?;
    let bound = recipe.resolve(
        &mut |name: &str| bail!("unexpected parameter {name}"),
        &budget,
    )?;
    assert_eq!(bound.layout.kind, AmplifierKind::RailToRailOpAmp);
    assert_eq!(bound.parameters[&P::OpenLoopGain], 1000.);
    assert_eq!(bound.parameters[&P::GainBandwidth], 100_000.);
    assert_eq!(bound.parameters[&P::PhaseMargin], 60.);
    near(bound.parameters[&P::CapMiller], 10e-12);
    assert!(bound.multgm_settings().is_err());
    assert!(prepare_library(&root).is_err());
    Ok(())
}

#[test]
fn amplifier_invalid_material_and_grammar_keep_source_diagnostics() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("amp.lib");
    for (ports, selector, attributes) in [
        ("dd ss out inn inp", "MULTGMAMP", "GM=0"),
        ("dd ss out inn inp", "MULTGMAMP", ""),
        ("dd ss out inn inp", "MULTGMAMP", "GM=missing"),
        ("dd ss out inn inp", "MULTGMAMP", "GM=1 GAIN=3"),
        ("dd ss out inn inp", "MULTGMAMP", "GM=1 AVOL=2"),
        ("dd ss out inn inp", "RROPAMP", "GBW=1 2"),
        ("dd ss out ¥ inp", "MULTGMAMP", "GM=1"),
    ] {
        fs::write(
            &root,
            format!("\u{feff}ÃG {ports} ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ {selector} {attributes}\n"),
        )?;
        let linked = linker().link(&root)?;
        let budget = WorkBudget::default();
        let devices = builtin_devices(&linked, RootKind::Include, &budget)?;
        let [device] = devices.as_slice() else {
            bail!("expected one amplifier");
        };
        let error = device
            .amplifier_recipe(&budget)
            .and_then(|recipe| {
                recipe
                    .resolve(&mut |name: &str| bail!("unknown parameter {name}"), &budget)
                    .map(|_| ())
            })
            .err()
            .context("invalid amplifier accepted")?;
        let diagnostic = error
            .downcast_ref::<Unsupported>()
            .context("missing physical source diagnostic")?;
        assert_eq!(diagnostic.path, root.canonicalize()?);
        assert_eq!(diagnostic.line, 1);
        assert_eq!(diagnostic.feature, Feature::ModelLaw);
    }
    Ok(())
}

#[test]
fn amplifier_explicit_zero_limits_distinguish_disabled_and_unlimited_branches() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("amp.lib");
    let cases = [
        ("ISRC=0", [None, None]),
        ("ISRC=0 ISNK=0", [None, None]),
        ("ISRC=.005", [Some(0.005), Some(0.005)]),
        ("ISRC=.005 ISNK=0", [Some(0.005), Some(0.)]),
        ("ISRC=0 ISNK=.005", [Some(0.), Some(0.005)]),
        ("ISNK=.005", [None, Some(0.005)]),
    ];
    for (attributes, expected) in cases {
        fs::write(
            &root,
            format!(
                "\u{feff}ÃG dd ss out inn inp ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ MULTGMAMP GM=.01 {attributes}\n"
            ),
        )?;
        let linked = linker().link(&root)?;
        let budget = WorkBudget::default();
        let devices = builtin_devices(&linked, RootKind::Include, &budget)?;
        let [device] = devices.as_slice() else {
            bail!("expected amplifier");
        };
        let recipe = device.amplifier_recipe(&budget)?;
        let bound = recipe.resolve(
            &mut |name: &str| bail!("unexpected parameter {name}"),
            &budget,
        )?;
        let settings = bound.multgm_settings()?;
        let (limits, crossover) = complementary(settings.drive.law)?;
        assert_eq!(
            limits.map(|limit| limit.map(|limit| limit.maximum)),
            expected
        );
        if expected.contains(&Some(0.)) {
            assert_eq!(crossover, 0.);
        }
    }
    Ok(())
}

#[test]
fn amplifier_input_network_distinguishes_direct_and_buffered_capacitances() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("amp.lib");
    for (attributes, buffered, rail, differential, output) in [
        ("", false, 0., 0., [0., 0.]),
        (
            "CAPINCM=2n CAPINNM=3n FT=0",
            false,
            0.5e-9,
            2.5e-9,
            [0., 0.],
        ),
        (
            "CAPINCM=2n CAPINNM=3n FT=-100k",
            false,
            0.5e-9,
            2.5e-9,
            [0., 0.],
        ),
        ("CAPINCM=2n CAPINNM=.5n FT=100k", true, 0.5e-9, 0., [0., 0.]),
        (
            "CAPINCM=2u CAPINNM=3u FT=100k CAPVDD=4n CAPVSS=5n",
            true,
            0.5e-6,
            2.5e-6,
            [4e-9, 5e-9],
        ),
        (
            "CAPINNM=3n FT=100k CAPVDD=-4n CAPVSS=-5n",
            true,
            0.,
            3e-9,
            [0., 0.],
        ),
    ] {
        fs::write(
            &root,
            format!(
                "\u{feff}ÃG dd ss out inn inp ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ MULTGMAMP GM=.01 {attributes}\n"
            ),
        )?;
        let linked = linker().link(&root)?;
        let budget = WorkBudget::default();
        let devices = builtin_devices(&linked, RootKind::Include, &budget)?;
        let [device] = devices.as_slice() else {
            bail!("expected amplifier");
        };
        let recipe = device.amplifier_recipe(&budget)?;
        let bound = recipe.resolve(
            &mut |name: &str| bail!("unexpected parameter {name}"),
            &budget,
        )?;
        let settings = bound.multgm_settings()?;
        near(settings.input_network.rail, rail);
        near(settings.input_network.differential, differential);
        assert_eq!(settings.input_network.ft_pole.is_some(), buffered);
        if let Some(cap) = settings.input_network.ft_pole {
            near(cap, 1. / (std::f64::consts::TAU * 100_000.));
        }
        for (actual, expected) in settings.output_capacitance.into_iter().zip(output) {
            near(actual, expected);
        }
    }
    for attributes in [
        "CAPINCM=2n",
        "CAPINCM=2n CAPINNM=.49n",
        "CAPINCM=-2n CAPINNM=3n",
        "CAPINNM=-3n",
    ] {
        fs::write(
            &root,
            format!(
                "\u{feff}ÃG dd ss out inn inp ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ MULTGMAMP GM=.01 {attributes}\n"
            ),
        )?;
        let linked = linker().link(&root)?;
        let budget = WorkBudget::default();
        let devices = builtin_devices(&linked, RootKind::Include, &budget)?;
        let [device] = devices.as_slice() else {
            bail!("expected amplifier");
        };
        let recipe = device.amplifier_recipe(&budget)?;
        let error = recipe
            .resolve(
                &mut |name: &str| bail!("unexpected parameter {name}"),
                &budget,
            )
            .err()
            .context("invalid input capacitance accepted")?;
        assert_eq!(
            error
                .downcast_ref::<Unsupported>()
                .context("missing physical diagnostic")?
                .feature,
            Feature::ModelLaw
        );
    }
    Ok(())
}

#[test]
fn rropamp_stage_material_and_phase_compensation_match_reference() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("amp.lib");
    let cases = [
        ("", 1e6, 5e6, 2000., 10_000., 100., 1e-12, None),
        (
            "AVOL=-1 GBW=0 RLOAD=-1 ROUT=0 ZX=-1 CMILLER=0",
            1e6,
            5e6,
            2000.,
            10_000.,
            100.,
            1e-12,
            None,
        ),
        (
            "AVOL=1000 GBW=100k RLOAD=1k PHI=90",
            1000.,
            1e5,
            1000.,
            10_000.,
            100.,
            1e-12,
            Some(0.0001858802989),
        ),
        (
            "AVOL=1000 GBW=100k RLOAD=1k PHI=60",
            1000.,
            1e5,
            1000.,
            10_000.,
            100.,
            1e-12,
            Some(0.1039957538),
        ),
        (
            "AVOL=1000 GBW=100k RLOAD=1k PHI=45",
            1000.,
            1e5,
            1000.,
            10_000.,
            100.,
            1e-12,
            Some(0.1529059112),
        ),
        (
            "AVOL=1000 GBW=100k RLOAD=1k PHI=-80",
            1000.,
            1e5,
            1000.,
            10_000.,
            100.,
            1e-12,
            Some(0.3979082263),
        ),
        (
            "AVOL=1000 GBW=100k RLOAD=1k PHI=120",
            1000.,
            1e5,
            1000.,
            10_000.,
            100.,
            1e-12,
            None,
        ),
        (
            "AVOL=20 GBW=1k RLOAD=10k ROUT=500 ZX=10 CMILLER=1n PHI=60",
            20.,
            1e3,
            10_000.,
            500.,
            10.,
            1e-9,
            Some(0.113414681),
        ),
        (
            "AVOL=2000 GBW=100k RLOAD=10k ROUT=10k ZX=1k CMILLER=10n PHI=0",
            2000.,
            1e5,
            10_000.,
            10_000.,
            1000.,
            1e-8,
            Some(0.02541971378),
        ),
    ];
    for (attributes, avol, bandwidth, load, rout, zx, miller, reference_phase) in cases {
        fs::write(
            &root,
            format!("\u{feff}ÃG dd ss out inn inp ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ RROPAMP {attributes}\n"),
        )?;
        let linked = linker().link(&root)?;
        let budget = WorkBudget::default();
        let devices = builtin_devices(&linked, RootKind::Include, &budget)?;
        let [device] = devices.as_slice() else {
            bail!("expected amplifier");
        };
        let recipe = device.amplifier_recipe(&budget)?;
        let bound = recipe.resolve(
            &mut |name: &str| bail!("unexpected parameter {name}"),
            &budget,
        )?;
        let settings = bound.rropamp_settings()?;
        near(settings.miller_capacitance, miller);
        near(settings.output_stage.passive_shunt, 0.5 / rout);
        let gl = 1. / load + 1. / rout;
        let gm2 = 1. / zx - gl;
        near(settings.output_stage.transconductance, gm2);
        near(
            settings.input_stage.transconductance,
            std::f64::consts::TAU * bandwidth * miller / (zx * gm2),
        );
        near(
            settings.input_stage.passive_shunt * 2.,
            settings.input_stage.transconductance * gm2 / (avol * gl),
        );
        near(settings.output_capacitance[0], 0.);
        near(settings.output_capacitance[1], 0.01 * miller);
        match (settings.phase_time, reference_phase) {
            (Some(time), Some(reference)) => {
                let normalized = time * std::f64::consts::TAU * bandwidth;
                // The independent source computes the phase scale to
                // finite precision; the reconstructed transfer differs
                // by less than 8e-8 over the measured frequency range.
                assert!((normalized - reference).abs() <= 1e-7 * reference);
            }
            (None, None) => {}
            _ => bail!("unexpected phase topology for {attributes}"),
        }
    }
    fs::write(
        &root,
        "\u{feff}ÃG dd ss out inn inp ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ RROPAMP FT=100k GM=.01 CAPINCM=2n CAPINNM=3n CAPVDD=4p CAPVSS=0\n",
    )?;
    let linked = linker().link(&root)?;
    let budget = WorkBudget::default();
    let devices = builtin_devices(&linked, RootKind::Include, &budget)?;
    let [device] = devices.as_slice() else {
        bail!("expected amplifier");
    };
    let recipe = device.amplifier_recipe(&budget)?;
    let bound = recipe.resolve(
        &mut |name: &str| bail!("unexpected parameter {name}"),
        &budget,
    )?;
    let settings = bound.rropamp_settings()?;
    near(settings.input_network.rail, 0.5e-9);
    near(settings.input_network.differential, 2.5e-9);
    near(
        settings
            .input_network
            .ft_pole
            .context("missing input pole")?,
        1. / (std::f64::consts::TAU * 1e5),
    );
    near(settings.output_capacitance[0], 4e-12);
    assert_eq!(settings.output_capacitance[1], 0.);
    Ok(())
}

#[test]
fn amplifier_noise_amplitudes_and_signed_corners_bind_per_occurrence() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("amp.lib");
    for (selector, required) in [("MULTGMAMP", "GM=.01"), ("RROPAMP", "AVOL=1000")] {
        fs::write(
            &root,
            format!(
                "\u{feff}.subckt amp dd ss out inn inp e=1n i=1p c=1k\nÃG dd ss out inn inp ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ {selector} {required} EN={{e}} ENK={{c}} IN={{i}} INK=-1k INF=2p M=3 TEMP=85\n.ends amp\n"
            ),
        )?;
        let linked = linker().link(&root)?;
        let budget = WorkBudget::default();
        let devices = builtin_devices(&linked, RootKind::Include, &budget)?;
        let [device] = devices.as_slice() else {
            bail!("expected amplifier");
        };
        let recipe = device.amplifier_recipe(&budget)?;
        for (en, inoise, corner) in [(1e-9, 1e-12, 1000.), (-1e-9, -1e-12, -1000.), (0., 0., 0.)] {
            let bound = recipe.resolve(
                &mut |name: &str| match name {
                    "e" => Ok(en),
                    "i" => Ok(inoise),
                    "c" => Ok(corner),
                    _ => bail!("unexpected parameter {name}"),
                },
                &budget,
            )?;
            let noise = bound.noise();
            near(noise.voltage, en.max(0.));
            near(noise.current, inoise.max(0.));
            assert_eq!(noise.voltage_corner, corner);
            assert_eq!(noise.current_corner, -1000.);
            near(noise.common_current, 2e-12);
        }
    }
    Ok(())
}

#[test]
fn rropamp_slew_and_output_limits_share_the_complementary_driver_material() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("amp.lib");
    fs::write(
        &root,
        "\u{feff}.subckt amp dd ss out inn inp sr=10k\nÃG dd ss out inn inp ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ RROPAMP AVOL=1000 GBW=100k RLOAD=1k ROUT=10k SLEW={sr} VDSAT1=.2 VDSAT2=.8 VCROSS=.1 ISRC=.001 ISNK=.0005 ISRCKNEE=.02 ISNKKNEE=.03 VOS1=.001 VOS2=.1 IC=.25 UVLO=6 REF=1.5 VOUTMAX=4 VOUTMIN=1\n.ends amp\n",
    )?;
    let linked = linker().link(&root)?;
    let budget = WorkBudget::default();
    let devices = builtin_devices(&linked, RootKind::Include, &budget)?;
    let [device] = devices.as_slice() else {
        bail!("expected amplifier");
    };
    let recipe = device.amplifier_recipe(&budget)?;
    for slew in [1000., 10_000., 100_000., 0., -1000.] {
        let bound = recipe.resolve(
            &mut |name: &str| {
                ensure!(name == "sr", "unexpected parameter {name}");
                Ok(slew)
            },
            &budget,
        )?;
        let settings = bound.rropamp_settings()?;
        let first = settings.input_stage;
        let second = settings.output_stage;
        near(first.compliance[0], 0.05);
        near(first.compliance[1], 0.2);
        near(second.compliance[0], 0.2);
        near(second.compliance[1], 0.8);
        let gm1 = std::f64::consts::TAU * 1e-7 / (100. * 0.0089);
        near(first.transconductance, gm1);
        near(second.transconductance, 0.0089);
        near(
            first.leakage(1e-8)?,
            gm1 * 0.0089 / (1000. * 0.0011) * 0.5 + 1e-11,
        );
        near(second.leakage(1e-8)?, 0.00005 + 1e-11);
        let effective_slew = if slew > 0. { slew } else { 5e6 };
        let maximum = 1e-12 * effective_slew / (100. * 0.0089);
        let knee = maximum.min(gm1 * 0.1);
        let (limits, crossover) = complementary(first.law)?;
        for limit in limits {
            let limit = limit.context("missing slew current limit")?;
            near(limit.maximum, maximum);
            near(limit.knee, knee);
        }
        near(crossover, (gm1 * 0.001).min(0.01 * knee));
        let (limits, crossover) = complementary(second.law)?;
        let source = limits[0].context("missing output source limit")?;
        let sink = limits[1].context("missing output sink limit")?;
        near(source.maximum, 0.001);
        near(sink.maximum, 0.0005);
        near(source.knee, 0.0089 * 0.02);
        near(sink.knee, 0.0089 * 0.03);
        near(crossover, 0.01 * source.knee);
        let control = settings.control;
        near(control.input_offset, -0.001);
        near(control.multiply_offset, 0.1);
        assert_eq!(control.initial, Some(0.25));
        assert_eq!(control.threshold, Some(1.5));
        assert_eq!(control.minimum_supply, 6.);
        assert_eq!(control.output_low, Some(1.));
        assert_eq!(control.output_high, Some(4.));
    }
    Ok(())
}

#[test]
fn rropamp_negative_derived_gain_preserves_pole_limited_stage_and_phase() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("amp.lib");
    let budget = WorkBudget::default();
    for (zx, phase, normalized_time) in [
        (501., None, None),
        (501., Some(90.), Some(0.0314085457833)),
        (550., Some(45.), Some(0.153535591968)),
        (1000., Some(60.), Some(0.104130888494)),
        (2000., Some(-55.), Some(0.397908226285)),
        (2000., Some(120.), None),
    ] {
        for slew in ["", "SLEW=0", "SLEW=-10k", "SLEW=5Meg", "SLEW=10k"] {
            let phase = phase.map_or_else(String::new, |value| format!("PHI={value}"));
            fs::write(
                &root,
                format!(
                    "\u{feff}ÃG dd ss out inn inp ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ RROPAMP AVOL=1000 GBW=100k RLOAD=1k ROUT=1k ZX={zx} {phase} {slew}\n"
                ),
            )?;
            let linked = linker().link(&root)?;
            let devices = builtin_devices(&linked, RootKind::Include, &budget)?;
            let [device] = devices.as_slice() else {
                bail!("expected amplifier");
            };
            let recipe = device.amplifier_recipe(&budget)?;
            let bound = recipe.resolve(
                &mut |name: &str| bail!("unexpected parameter {name}"),
                &budget,
            )?;
            let settings = bound.rropamp_settings()?;
            assert_eq!(settings.polarity, -1.);
            let magnitude = 0.002 - 1. / zx;
            let gm1 = std::f64::consts::TAU * 1e-7 / (zx * magnitude);
            near(settings.input_stage.transconductance, gm1);
            near(settings.output_stage.transconductance, magnitude);
            near(
                settings.input_stage.passive_shunt * 2.,
                gm1 * magnitude / 2.,
            );
            let AmplifierDriveLaw::PoleLimited {
                pole,
                negative_cutoff,
            } = settings.input_stage.law
            else {
                bail!("expected signed pole limiter");
            };
            let effective_slew = if slew == "SLEW=10k" { 10_000. } else { 5e6 };
            near(pole, 1e-12 * effective_slew / (zx * magnitude));
            near(negative_cutoff, 0.01 * pole);
            let (limits, crossover) = complementary(settings.output_stage.law)?;
            assert_eq!(limits, [None, None]);
            near(crossover, magnitude * 0.001);
            match (settings.phase_time, normalized_time) {
                (Some(time), Some(reference)) => {
                    let normalized = time * std::f64::consts::TAU * 100_000.;
                    assert!((normalized - reference).abs() <= 1e-7 * reference);
                }
                (None, None) => {}
                _ => bail!("unexpected negative-gain phase topology"),
            }
        }
    }
    fs::write(
        &root,
        "\u{feff}ÃG dd ss out inn inp ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ ¥ RROPAMP RLOAD=1k ROUT=1k ZX=500\n",
    )?;
    let linked = linker().link(&root)?;
    let devices = builtin_devices(&linked, RootKind::Include, &budget)?;
    let [device] = devices.as_slice() else {
        bail!("expected amplifier");
    };
    let recipe = device.amplifier_recipe(&budget)?;
    let bound = recipe.resolve(
        &mut |name: &str| bail!("unexpected parameter {name}"),
        &budget,
    )?;
    assert!(bound.rropamp_settings().is_err());
    Ok(())
}


#[test]
fn amplifier_event_tolerance_is_optional_and_bound_per_occurrence() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("amp.lib");
    let budget = WorkBudget::default();
    for (selector, required) in [("MULTGMAMP", "GM=.01"), ("RROPAMP", "AVOL=1000")] {
        fs::write(&root, format!("\u{{feff}}.subckt amp dd ss out inn inp en t=1n\nÃG dd ss out inn inp ¥ ¥ ¥ ¥ en ¥ ¥ ¥ ¥ ¥ ¥ {selector} {required} TTOL={{t}} REF=2.5 UVLO=2.5\n.ends amp\n"))?;
        let linked = linker().link(&root)?;
        let devices = builtin_devices(&linked, RootKind::Include, &budget)?;
        let [device] = devices.as_slice() else { bail!("expected amplifier"); };
        let recipe = device.amplifier_recipe(&budget)?;
        for (t, expected) in [(1e-9, Some(1e-9)), (100e-9, Some(100e-9)), (0., None), (-1e-6, None)] {
            let bound = recipe.resolve(
                &mut |name: &str| {
                    ensure!(name == "t", "unexpected parameter {name}");
                    Ok(t)
                },
                &budget,
            )?;
            let control = if selector == "MULTGMAMP" {
                bound.multgm_settings()?.control
            } else {
                bound.rropamp_settings()?.control
            };
            assert_eq!(control.time_tolerance, expected);
            assert_eq!(control.threshold, Some(2.5));
            assert_eq!(control.minimum_supply, 2.5);
        }
    }
    Ok(())
}


#[test]
fn amplifier_secondary_selection_and_upper_limit_are_family_specific() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("amp.lib");
    let budget = WorkBudget::default();
    for (selector, required, crossed) in [
        ("MULTGMAMP", "GM=.01", false),
        ("RROPAMP", "AVOL=1000", true),
    ] {
        fs::write(&root, format!("\u{{feff}}ÃG dd ss out inn inp ¥ ¥ inn2 inp2 ¥ ¥ ¥ ¥ ¥ ¥ ¥ {selector} {required} VINLOW=0 VINHIGH=.1 VINHIGHKNEE=.02\n"))?;
        let linked = linker().link(&root)?;
        let devices = builtin_devices(&linked, RootKind::Include, &budget)?;
        let [device] = devices.as_slice() else { bail!("expected amplifier"); };
        let bound = device.amplifier_recipe(&budget)?.resolve(
            &mut |name: &str| bail!("unexpected parameter {name}"),
            &budget,
        )?;
        let [[positive, secondary_positive], [negative, secondary_negative]] =
            bound.layout.differential_candidates();
        assert_eq!(positive, &BuiltinPort::Node("inp".into()));
        assert_eq!(negative, &BuiltinPort::Node("inn".into()));
        assert_eq!(secondary_positive, &BuiltinPort::Node(if crossed { "inn2" } else { "inp2" }.into()));
        assert_eq!(secondary_negative, &BuiltinPort::Node(if crossed { "inp2" } else { "inn2" }.into()));
        let control = if crossed {
            bound.rropamp_settings()?.control
        } else {
            bound.multgm_settings()?.control
        };
        assert_eq!(control.input_low.context("missing lower limit")?.offset, 0.);
        if crossed {
            assert!(control.input_high.is_none());
        } else {
            let high = control.input_high.context("missing upper limit")?;
            near(high.offset, 0.1);
            near(high.knee, 0.02);
        }
    }
    Ok(())
}
