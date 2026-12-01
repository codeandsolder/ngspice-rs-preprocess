//! Native `LTspice` qualification of hygienic source-macro dispatch.

use super::{
    InputFormat, Result, bind_trigger_scalar, data, fs, native, prepared, trigger_reference_sample,
};
use anyhow::{Context, ensure};
use model_normalize_ngspice::{linked_source::RootKind, parameter_scope::ModelLibrary};
use ngspice_rs_preprocess::{
    Cancellation, ModelTarget, Options, Request, SourceInput, prepare, waveform::Forcing,
};
use std::collections::BTreeMap;
use std::path::Path;

fn scope_id(library: &ModelLibrary, path: &[String]) -> Result<usize> {
    let mut parent = 0;
    for name in path {
        let index = library
            .scopes
            .iter()
            .position(|scope| {
                scope.parent == Some(parent) && scope.name.as_deref() == Some(name.as_str())
            })
            .with_context(|| format!("missing definition scope {path:?}"))?;
        parent = index;
    }
    Ok(parent)
}

fn qualified_source(
    root: &Path,
    target: ModelTarget,
) -> Result<ngspice_rs_preprocess::PreparedBundle> {
    prepare(
        &Request {
            format: InputFormat::LtspiceDeck,
            input: SourceInput::File(root.to_owned()),
            libraries: Vec::new(),
            search_paths: Vec::new(),
        },
        &Options {
            model_target: target,
            ..Options::default()
        },
        &Cancellation::default(),
    )
}

fn sample(root: &Path, scope: &str, target: ModelTarget) -> Result<f64> {
    let bundle = qualified_source(root, target)?;
    let path: Vec<String> = if scope == "root" {
        Vec::new()
    } else {
        scope.split('/').map(str::to_owned).collect()
    };
    let library = ModelLibrary::parse_source(&bundle.primary.bytes, RootKind::Deck)?;
    let declaration = bundle
        .independent_sources
        .iter()
        .find(|source| source.scope == path && source.source.eq_ignore_ascii_case("V1"))
        .context("missing qualified source")?;
    let scope = scope_id(&library, &declaration.scope)?;
    let resolve = |expression: &str| library.evaluate_scalar(scope, expression, &[]);
    let waveform = declaration.resolve_waveform(resolve)?;
    if let Forcing::Triggered { control, .. } = &waveform.forcing {
        let active = bind_trigger_scalar(control, resolve)?;
        trigger_reference_sample(&waveform, active)
    } else {
        waveform.startup()
    }
}

fn native_sample(root: &Path) -> Result<f64> {
    let bundle = prepared(root, InputFormat::LtspiceDeck)?;
    let source = std::str::from_utf8(&bundle.primary.bytes)?;
    let mut deck = Vec::new();
    for line in source.lines() {
        let first = line.split_ascii_whitespace().next().unwrap_or_default();
        if ![".tran", ".meas", ".options", ".end"]
            .iter()
            .any(|keyword| first.eq_ignore_ascii_case(keyword))
        {
            deck.extend_from_slice(line.as_bytes());
            deck.push(b'\n');
        }
    }
    deck.extend_from_slice(b".control\nset numdgt=17\nset wr_singlescale\nop\nwrdata shadow.dat v(a)\nquit\n.endc\n.end\n");
    let directory = root.parent().context("missing witness directory")?;
    native(directory, &deck)?;
    let rows = data(&directory.join("shadow.dat"))?;
    let [row] = rows.as_slice() else {
        anyhow::bail!("unexpected native observation {rows:?}");
    };
    let [_, value] = row.as_slice() else {
        anyhow::bail!("unexpected native observation {row:?}");
    };
    Ok(*value)
}

#[test]
fn shadowed_macros_match_native_reference_across_scopes_and_phases() -> Result<()> {
    let directory = tempfile::tempdir()?;
    let root = directory.path().join("shadow.cir");
    let decks = include_str!("../fixtures/ltspice/function-shadow.cir")
        .split("* witness: ")
        .filter(|text| !text.trim().is_empty())
        .map(|witness| witness.split_once('\n').context("missing witness title"))
        .collect::<Result<BTreeMap<_, _>>>()?;
    let mut count = 0;
    for row in include_str!("../fixtures/ltspice/function-shadow.tsv")
        .lines()
        .filter(|row| !row.starts_with('#'))
    {
        let fields = row.split('\t').collect::<Vec<_>>();
        let [name, scope, observer, expected] = fields.as_slice() else {
            anyhow::bail!("invalid function-shadow reference row {row}");
        };
        fs::write(&root, decks.get(name).context("missing exact native deck")?)?;
        if *observer == "native" {
            let actual = native_sample(&root).with_context(|| format!("native observer {name}"))?;
            let expected = expected.parse::<f64>()?;
            ensure!(
                (actual - expected).abs() <= 2e-7,
                "{name}: {actual} != {expected}"
            );
        } else {
            for target in [ModelTarget::NativeNgspice, ModelTarget::PreparedSolverV1] {
                let actual = sample(&root, scope, target);
                if *expected == "reject" {
                    ensure!(
                        actual.is_err(),
                        "{name}: admitted invalid control: {actual:?}"
                    );
                    continue;
                }
                let actual = actual.with_context(|| format!("{name}, {target:?}"))?;
                let expected = expected.parse::<f64>()?;
                ensure!(
                    (actual - expected).abs() <= 2e-7,
                    "{name}, {target:?}: {actual} != {expected}"
                );
            }
        }
        count += 1;
    }
    assert_eq!(count, decks.len());
    Ok(())
}

#[test]
fn mixed_occurrences_keep_trigger_intrinsics_and_definition_local_macros() -> Result<()> {
    use ngspice_rs_preprocess::waveform::PreparedSourceKind;
    let directory = tempfile::tempdir()?;
    let root = directory.path().join("root.sp");
    fs::write(
        directory.path().join("lt.lib"),
        r#"*#LTSPICE
.func abs(x) {1}
.func global(x) {abs(x)}
.func sin(x) {1}
.subckt parent p q n
.func abs(x) {0}
Vparent p n PWL(0 2 1 4) TRIGGER {global(-1)}
Xleaf q n leaf
.ends parent
.subckt leaf p n
Vleaf p n PWL(0 2 1 4) TRIGGER {global(-1)}
.ends leaf
.subckt arity p n
.func abs(x,y) {0}
Varity p n PWL(0 2 1 4) TRIGGER {abs(-1)}
.ends arity
Vstatic static 0 PWL(0 2 1 4) TRIGGER {sin(0)}
Vruntime runtime 0 PWL(0 2 1 4) TRIGGER sin(0)
Vconstant constant 0 2 TRIGGER {sin(0)} TRIGGER sin(0)
"#,
    )?;
    fs::write(
        &root,
        "Mixed trigger namespaces\n.option parhier=global\n.inc lt.lib\nXparent a b 0 parent\nXarity c 0 arity\n.end\n",
    )?;
    let bundle = prepared(&root, InputFormat::HspiceDeck)?;
    let library = ModelLibrary::parse_source(&bundle.primary.bytes, RootKind::Deck)?;
    let mut actual = BTreeMap::new();
    for declaration in &bundle.independent_sources {
        let resolve = |expression: &str| library.evaluate_scalar(0, expression, &[]);
        let value = match &declaration.kind {
            PreparedSourceKind::Waveform(_) => {
                let waveform = declaration.resolve_waveform(resolve)?;
                let Forcing::Triggered { control, .. } = &waveform.forcing else {
                    anyhow::bail!("missing clocked waveform");
                };
                trigger_reference_sample(&waveform, bind_trigger_scalar(control, resolve)?)?
            }
            PreparedSourceKind::ValidateVoltageControls(control) => {
                bind_trigger_scalar(control, resolve)?
            }
        };
        assert!(
            actual
                .insert(declaration.source.to_ascii_lowercase(), value)
                .is_none(),
            "duplicate source identity"
        );
    }
    assert_eq!(
        actual,
        BTreeMap::from([
            ("varity".to_owned(), 3.),
            ("vconstant".to_owned(), 0.),
            ("vleaf".to_owned(), 3.),
            ("vparent".to_owned(), 2.),
            ("vruntime".to_owned(), 2.),
            ("vstatic".to_owned(), 3.),
        ])
    );
    Ok(())
}
