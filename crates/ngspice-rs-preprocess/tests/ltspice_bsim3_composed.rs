//! Source-qualified BSIM3 and independent-source occurrence composition.
use anyhow::{Context, Result};
use model_normalize_ngspice::{linked_source::RootKind, parameter_scope::ModelLibrary};
use model_prepare_mos::HspiceMosCandidateContext;
use ngspice_rs_preprocess::{
    Cancellation, InputFormat, ModelTarget, Options, Request, SourceInput, WorkBudget,
    bundle::{read_bundle, write_manifest},
    prepare,
    waveform::{PreparedSourceKind, WaveformSpec},
};
use std::fs;

#[test]
fn scoped_bsim3_and_ordered_voltage_controls_share_occurrence_bindings() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("source.cir");
    let child = dir.path().join("cell.lib");
    fs::write(&child, b".subckt cell d s params: gate=1 width=3u\n.model n nmos level=7 tox=10n vth0=.5 u0=400 nch=1e17\nVg g s DC 1.2 TRIGGER 0 TRIGGER {gate}\nVt t s PWL(0 0 1u 1) TRIGGER 0 TRIGGER {gate}\nM1 d g s s n L=1u W={width}\n.ends cell\n")?;
    fs::write(&root, b"LTspice composed source qualification\n.include cell.lib\nVd d 0 1\nX1 d 0 cell gate=0 width=3u\nX2 d 0 cell gate=1 width=6u\n.tran 0 2u 0 10n\n.end\n")?;
    let request = Request {
        format: InputFormat::LtspiceDeck,
        input: SourceInput::File(root.clone()),
        libraries: Vec::new(),
        search_paths: Vec::new(),
    };
    let bundle = prepare(
        &request,
        &Options {
            model_target: ModelTarget::PreparedSolverV1,
            ..Options::default()
        },
        &Cancellation::default(),
    )?;
    assert_eq!(bundle.bsim3.occurrences.len(), 2);
    assert_eq!(bundle.independent_sources.len(), 4);
    let output = dir.path().join("bundle");
    fs::create_dir(&output)?;
    for artifact in bundle.artifacts() {
        fs::write(output.join(&artifact.filename), &artifact.bytes)?;
    }
    write_manifest(&bundle, fs::File::create(output.join("manifest.json"))?)?;
    fs::remove_file(root)?;
    fs::remove_file(child)?;
    let bundle = read_bundle(&output, &WorkBudget::default())?;
    let library = ModelLibrary::parse_source(&bundle.primary.bytes, RootKind::Deck)?;
    let mut constants = Vec::new();
    let mut clocks = Vec::new();
    for declaration in &bundle.independent_sources {
        let [name] = declaration.scope.as_slice() else {
            anyhow::bail!("missing specialized scope: {:?}", declaration.scope);
        };
        let scope = library
            .scopes
            .iter()
            .position(|scope| {
                scope
                    .name
                    .as_deref()
                    .is_some_and(|s| s.eq_ignore_ascii_case(name))
            })
            .context("missing specialized native scope")?;
        let resolve = |raw: &str| library.evaluate_scalar(scope, raw, &[]);
        let control = match &declaration.kind {
            PreparedSourceKind::ValidateVoltageControls(control) => {
                assert!(declaration.waveform().is_err());
                control
            }
            PreparedSourceKind::Waveform(waveform) => {
                let WaveformSpec::LtspiceTriggered { control, .. } = &waveform.spec else {
                    anyhow::bail!("missing clocked source");
                };
                assert_eq!(declaration.resolve_waveform(resolve)?.dc, 0.);
                control
            }
        };
        assert_eq!(control.expressions().count(), 2);
        let value = control.bind(&WorkBudget::default(), |raw| Ok(resolve(raw).ok()), resolve)?;
        match &declaration.kind {
            PreparedSourceKind::ValidateVoltageControls(_) => constants.push((name.clone(), value)),
            PreparedSourceKind::Waveform(_) => clocks.push((name.clone(), value)),
        }
    }
    constants.sort_by(|a, b| a.0.cmp(&b.0));
    clocks.sort_by(|a, b| a.0.cmp(&b.0));
    assert_eq!(constants, clocks);
    let mut gates = constants
        .into_iter()
        .map(|(_, value)| value)
        .collect::<Vec<_>>();
    gates.sort_by(f64::total_cmp);
    assert_eq!(gates, [0., 1.]);
    let candidates = bundle.bsim3.compile_bsim3_candidate(
        HspiceMosCandidateContext {
            temperature_k: 300.15,
            nominal_temperature_k: 300.15,
            gmin: 1e-12,
            fingerprint: [1; 16],
        },
        |raw| library.evaluate_scalar(0, raw, &[]),
    )?;
    let mut widths = candidates
        .into_values()
        .map(|(_, candidate)| candidate.drawn_geometry_m[1])
        .collect::<Vec<_>>();
    widths.sort_by(f64::total_cmp);
    for (actual, expected) in widths.into_iter().zip([3e-6, 6e-6]) {
        assert!((actual - expected).abs() < 1e-18);
    }
    Ok(())
}
