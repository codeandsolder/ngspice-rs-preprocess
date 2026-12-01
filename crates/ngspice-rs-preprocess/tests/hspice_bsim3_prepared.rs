use anyhow::{Context, Result};
use model_normalize_ngspice::{linked_source::RootKind, parameter_scope::ModelLibrary};
use model_prepare_mos::{HspiceMosCandidateContext, HspiceMosDeck};
use ngspice_rs_preprocess::{
    Cancellation, InputFormat, ModelTarget, Options, PreparedBundle, Request, SourceInput, prepare,
};
use std::{fs, path::Path};

fn compile(path: &Path, target: ModelTarget) -> Result<PreparedBundle> {
    prepare(
        &Request {
            format: InputFormat::HspiceDeck,
            input: SourceInput::File(path.to_path_buf()),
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

const fn context() -> HspiceMosCandidateContext {
    HspiceMosCandidateContext {
        temperature_k: 325.15,
        nominal_temperature_k: 300.15,
        gmin: 1e-12,
        fingerprint: [2; 16],
    }
}

#[test]
fn prepared_model_contract_reselects_bins_on_candidate_change() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("bins.cir");
    fs::write(&root, b"* BSIM3 source bins\n.param width=3u\n.model n.1 nmos level=53 version=3.3 lmin=1u lmax=2u wmin=1u wmax=5u vth0=.5 wmlt=2\n.model n.2 nmos level=53 version=3.3 lmin=1u lmax=2u wmin=5u wmax=10u vth0=.8 wmlt=.5\nM1 d g 0 0 n L=1u W={width} AD=0 NRD=0\nVd d 0 1\nVg g 0 1\n.op\n.end\n")?;
    assert!(compile(&root, ModelTarget::NativeNgspice).is_err());
    let bundle = compile(&root, ModelTarget::PreparedSolverV1)?;
    assert_eq!(bundle.model_target, ModelTarget::PreparedSolverV1);
    assert_eq!(bundle.bsim3.occurrences.len(), 1);
    assert_eq!(bundle.bsim3.models.len(), 2);
    let text = std::str::from_utf8(&bundle.primary.bytes)?;
    let (anchor, recipe) = bundle
        .bsim3
        .occurrences
        .first_key_value()
        .context("missing occurrence")?;
    assert_eq!(recipe.instance_name, "M1");
    assert!(
        text.contains(&format!(".model {anchor} prepared_bsim3_v1")),
        "{text}"
    );
    assert!(text.contains(&format!("M1 d g 0 0 {anchor}")), "{text}");
    assert!(!text.to_ascii_lowercase().contains("level=53"));
    let roundtrip: HspiceMosDeck = serde_json::from_slice(&serde_json::to_vec(&bundle.bsim3)?)?;
    assert_eq!(roundtrip, bundle.bsim3);
    let library = ModelLibrary::parse_source(&bundle.primary.bytes, RootKind::Deck)?;
    for (width, index, physical) in [(3e-6, 0, 6e-6), (5e-6, 1, 2.5e-6), (9e-6, 1, 4.5e-6)] {
        let mut candidate = roundtrip.compile_bsim3_candidate(context(), |raw| {
            library.evaluate_scalar(0, raw, &[(0, "width", width)])
        })?;
        let (selected, artifact) = candidate
            .remove(anchor)
            .context("missing compiled occurrence")?;
        assert_eq!(selected, recipe.candidates[index].model);
        assert!((artifact.drawn_geometry_m[1] - width).abs() < 1e-18);
        let descriptor = artifact.artifact.descriptor();
        let w = descriptor
            .parameters
            .iter()
            .find(|field| field.name == "w")
            .context("missing physical width")?;
        assert!(
            (w.default - physical).abs() < 1e-18,
            "{} != {physical}",
            w.default
        );
    }
    assert!(
        roundtrip
            .compile_bsim3_candidate(context(), |raw| library.evaluate_scalar(
                0,
                raw,
                &[(0, "width", 10e-6)]
            ))
            .is_err()
    );
    Ok(())
}

#[test]
fn prepared_model_contract_preserves_local_models_and_omissions() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("scope.cir");
    fs::write(&root, b"* BSIM3 source hierarchy\n.option parhier=local defad=9p defnrd=2\n.subckt cell d g s params: width=3u vt=.5\n.model local nmos level=53 version=3.3 acm=10 vth0={vt} rsh=100\nM1 d g s s local L=1u W={width} NRD=1 NRS=2 DTEMP=15\n.ends cell\nX1 a g 0 cell width=3u vt=.5 m=2\nX2 b g 0 cell width=6u vt=.8 m=3\n.end\n")?;
    let bundle = compile(&root, ModelTarget::PreparedSolverV1)?;
    assert_eq!(bundle.bsim3.occurrences.len(), 2);
    assert_eq!(bundle.bsim3.models.len(), 2);
    let library = ModelLibrary::parse_source(&bundle.primary.bytes, RootKind::Deck)?;
    let mut widths = Vec::new();
    let mut candidate = bundle
        .bsim3
        .compile_bsim3_candidate(context(), |raw| library.evaluate_scalar(0, raw, &[]))?;
    for (anchor, recipe) in &bundle.bsim3.occurrences {
        assert_eq!(recipe.instance_name, "M1");
        assert_eq!(recipe.candidates.len(), 1);
        assert!(recipe.candidates[0].exact);
        assert!(
            !recipe
                .fields
                .iter()
                .any(|field| field.name.eq_ignore_ascii_case("AD"))
        );
        let (_, artifact) = candidate
            .remove(anchor)
            .context("missing compiled occurrence")?;
        widths.push(artifact.drawn_geometry_m[1]);
        assert_eq!(artifact.artifact.descriptor().equations.len(), 6);
    }
    widths.sort_by(f64::total_cmp);
    assert!((widths[0] - 3e-6).abs() < 1e-18);
    assert!((widths[1] - 6e-6).abs() < 1e-18);
    Ok(())
}

#[test]
fn shared_model_coefficients_are_resolved_once_per_candidate() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("shared.cir");
    fs::write(&root, b"* shared model\n.param threshold=.6\n.model n nmos level=53 version=3.3 vth0={threshold}\nM2 a g 0 0 n L=1u W=2u\nM1 b g 0 0 n L=1u W=3u\n.end\n")?;
    let bundle = compile(&root, ModelTarget::PreparedSolverV1)?;
    assert_eq!(bundle.bsim3.models.len(), 1);
    let ordered = &bundle.bsim3.occurrence_order;
    assert_eq!(ordered.len(), 2);
    assert_eq!(bundle.bsim3.occurrences[&ordered[0]].instance_name, "M2");
    assert_eq!(bundle.bsim3.occurrences[&ordered[1]].instance_name, "M1");
    let library = ModelLibrary::parse_source(&bundle.primary.bytes, RootKind::Deck)?;
    let expression = bundle
        .bsim3
        .models
        .values()
        .next()
        .context("missing shared model")?
        .parameters
        .iter()
        .find(|field| field.name.eq_ignore_ascii_case("vth0"))
        .and_then(|field| field.expression.as_deref())
        .context("missing threshold expression")?;
    let mut threshold_reads = 0;
    let candidate = bundle.bsim3.compile_bsim3_candidate(context(), |raw| {
        if raw == expression {
            threshold_reads += 1;
        }
        library.evaluate_scalar(0, raw, &[])
    })?;
    assert_eq!(threshold_reads, 1);
    assert_ne!(
        candidate[&ordered[0]].1.artifact.descriptor().fingerprint,
        candidate[&ordered[1]].1.artifact.descriptor().fingerprint
    );
    Ok(())
}

#[test]
fn mixed_prepared_and_native_mos_keep_their_source_declaration_identity() -> Result<()> {
    use model_normalize_ngspice::linked_source::SourceDialect;
    use model_preprocess_simplis::source_dialect::model_mapping::Device;
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("root.cir");
    fs::write(dir.path().join("hs.lib"), b"* HSPICE resource\n.subckt hcell d g s params: width=3u vt=.5\n.model same nmos level=53 version=3.3 vth0={vt}\nM1 d g s s same L=1u W={width}\n.ends\n")?;
    fs::write(dir.path().join("ps.lib"), b"*#PSPICE\n.subckt pcell d g s params: width=2u\n.model same NMOS(LEVEL=1 VTO=.6 KP=50u)\nM1 d g s s same L=1u W={width}\n.ends\n")?;
    fs::write(&root, b"* Mixed source MOS\n.option parhier=local\n.inc hs.lib\n.inc ps.lib\nX1 a g 0 hcell width=3u vt=.5\nX2 b g 0 hcell width=6u vt=.8\nX3 c g 0 pcell width=2u\n.end\n")?;
    let bundle = compile(&root, ModelTarget::PreparedSolverV1)?;
    assert_eq!(bundle.bsim3.occurrences.len(), 2);
    assert_eq!(bundle.bsim3.models.len(), 2);
    assert_eq!(bundle.model_bindings.len(), 3);
    for (binding, instance) in bundle.model_bindings.iter().zip(["X1", "X2", "X3"]) {
        use ngspice_rs_preprocess::ModelBindingKind;
        assert_eq!(binding.instance_path, [instance]);
        let selection = &bundle.model_selections[binding.selection];
        if instance == "X3" {
            assert_eq!(binding.kind, ModelBindingKind::Native);
            assert_eq!(selection.context.language, SourceDialect::Pspice);
            assert!(!bundle.bsim3.models.contains_key(&binding.alias));
        } else {
            assert_eq!(binding.kind, ModelBindingKind::PreparedBsim3);
            assert_eq!(selection.context.language, SourceDialect::Hspice);
            assert_eq!(
                selection.mapping.device,
                Device::Bsim3HspiceBerkeleyJunction
            );
            assert_eq!(selection.scope, ["hcell"]);
            assert!(selection.linked.is_some());
            assert!(selection.source.ends_with("hs.lib"));
            assert!(selection.original.contains("level=53"));
            let recipe = &bundle.bsim3.models[&binding.alias];
            assert_eq!(recipe.kind, selection.hspice_mos_model()?.kind);
            assert_eq!(recipe.polarity, selection.hspice_mos_model()?.polarity);
        }
    }
    assert!(
        bundle
            .model_selections
            .iter()
            .any(
                |selection| selection.context.language == SourceDialect::Pspice
                    && selection.mapping.device == Device::Mos1
            )
    );
    let library = ModelLibrary::parse_source(&bundle.primary.bytes, RootKind::Deck)?;
    let compiled = bundle
        .bsim3
        .compile_bsim3_candidate(context(), |raw| library.evaluate_scalar(0, raw, &[]))?;
    let mut widths = compiled
        .values()
        .map(|(_, artifact)| artifact.drawn_geometry_m[1])
        .collect::<Vec<_>>();
    widths.sort_by(f64::total_cmp);
    assert_eq!(widths.len(), 2);
    assert!((widths[0] - 3e-6).abs() < 1e-18);
    assert!((widths[1] - 6e-6).abs() < 1e-18);
    Ok(())
}

#[test]
fn prepared_bsim4_source_reselects_exact_releases_without_native_substitution() -> Result<()> {
    use model_prepare_mos::{Bsim4Release, HspiceMosKind};
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("bsim4.cir");
    fs::write(&root, b"* exact BSIM4 source bins\n.param width=3u\n.option defas=9p\n.model n.1 nmos level=54 version=4.5 acm=10 lmin=1u lmax=2u wmin=1u wmax=5u wmlt=2 rsh=100\n.model n.2 nmos level=54 version=4.7 acm=12 calcacm=0 lmin=1u lmax=2u wmin=5u wmax=10u wmlt=.5 rsh=200\nM1 d g 0 0 n L=1u W={width} AD=0 NRD=0 RDC=4\nVd d 0 1\nVg g 0 1\n.op\n.end\n")?;
    assert!(compile(&root, ModelTarget::NativeNgspice).is_err());
    let bundle = compile(&root, ModelTarget::PreparedSolverV1)?;
    assert!(bundle.bsim3.occurrences.is_empty());
    assert_eq!(bundle.bsim4.occurrences.len(), 1);
    assert_eq!(bundle.bsim4.models.len(), 2);
    let (anchor, recipe) = bundle
        .bsim4
        .occurrences
        .first_key_value()
        .context("missing occurrence")?;
    let text = std::str::from_utf8(&bundle.primary.bytes)?;
    assert!(
        text.contains(&format!(".model {anchor} prepared_bsim4_v1")),
        "{text}"
    );
    assert!(text.contains(&format!("M1 d g 0 0 {anchor}")), "{text}");
    assert!(!text.to_ascii_lowercase().contains("level=14"));
    let library = ModelLibrary::parse_source(&bundle.primary.bytes, RootKind::Deck)?;
    for (width, index, release, physical) in [
        (3e-6, 0, Bsim4Release::V450, 6e-6),
        (5e-6, 1, Bsim4Release::V470, 2.5e-6),
        (3e-6, 0, Bsim4Release::V450, 6e-6),
    ] {
        let candidate = bundle.bsim4.bind_bsim4_candidate(context(), |raw| {
            library.evaluate_scalar(0, raw, &[(0, "width", width)])
        })?;
        let (selected, occurrence) = candidate.get(anchor).context("missing candidate")?;
        assert_eq!(selected, &recipe.candidates[index].model);
        assert_eq!(occurrence.model.kind, HspiceMosKind::Bsim4 { release });
        assert!((occurrence.channel_geometry_m[1] - physical).abs() < 1e-18);
        assert_eq!(occurrence.diffusion()[0].area_m2, Some(0.));
        assert_eq!(occurrence.diffusion()[0].squares, Some(0.));
        if index == 0 {
            assert_eq!(occurrence.diffusion()[1].area_m2, Some(9e-12));
        } else {
            assert_eq!(occurrence.diffusion()[1].area_m2, None);
        }
    }
    Ok(())
}

#[test]
fn prepared_bsim4_nested_scope_keeps_source_dimensions_and_temperature() -> Result<()> {
    use model_prepare_mos::{Bsim4Release, HspiceMosKind};
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("nested.cir");
    fs::write(&root, b"* nested BSIM4 source scope\n.option parhier=local scale=1u scalm=1u\n.subckt cell d g s params: width=3 vt=.5\n.model n nmos level=54 version=4.6.4 acm=12 vth0={vt} lmlt=-2 wmlt=2\nM1 d g s s n L=1 W={width} NF=2 DTEMP=15\n.ends cell\nX1 a g 0 cell width=3 vt=.5 m=2\nX2 b g 0 cell width=6 vt=.8 m=3\n.end\n")?;
    let bundle = compile(&root, ModelTarget::PreparedSolverV1)?;
    assert_eq!(bundle.bsim4.occurrences.len(), 2);
    assert_eq!(bundle.bsim4.models.len(), 2);
    let library = ModelLibrary::parse_source(&bundle.primary.bytes, RootKind::Deck)?;
    let bound = bundle
        .bsim4
        .bind_bsim4_candidate(context(), |raw| library.evaluate_scalar(0, raw, &[]))?;
    for (anchor, (width, threshold, multiplier)) in bundle
        .bsim4
        .occurrence_order
        .iter()
        .zip([(3e-6, 0.5, 2.), (6e-6, 0.8, 3.)])
    {
        let (_, occurrence) = &bound[anchor];
        assert_eq!(
            occurrence.model.kind,
            HspiceMosKind::Bsim4 {
                release: Bsim4Release::V464
            }
        );
        assert!((occurrence.drawn_geometry_m[1] - width).abs() < 1e-18);
        assert!(
            2.0_f64
                .mul_add(-width, occurrence.channel_geometry_m[1])
                .abs()
                < 1e-18
        );
        assert!((occurrence.channel_geometry_m[0] - 1e-6).abs() < 1e-18);
        assert!((occurrence.operating_temperature_k - 340.15).abs() < 1e-10);
        assert!((occurrence.multiplier - multiplier).abs() < 1e-12);
        let raw = occurrence
            .model
            .parameters
            .iter()
            .find(|field| field.name == "vth0")
            .and_then(|field| field.expression.as_deref())
            .context("missing bound threshold")?;
        assert!((raw.parse::<f64>()? - threshold).abs() < 1e-12);
    }
    Ok(())
}

#[test]
fn mixed_bsim3_revision_bins_rebind_schema_after_geometry_selection() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let root = dir.path().join("revision-bins.cir");
    fs::write(&root, b"* BSIM3 release bins\n.param width=3u\n.model n.1 nmos level=49 version=3.2.4 lmin=1u lmax=2u wmin=1u wmax=5u lmlt=.8 wmlt=2 nqsmod=1\n.model n.2 nmos level=53 version=3.3 lmin=1u lmax=2u wmin=5u wmax=10u lmlt=1.2 wmlt=.5 capmod=1\nM1 d g 0 0 n L=1u W={width} IC=(0.2,0.9,-0.1) NRD=0 NRS=0\nVd d 0 1\nVg g 0 1\n.op\n.end\n")?;
    assert!(compile(&root, ModelTarget::NativeNgspice).is_err());
    let bundle = compile(&root, ModelTarget::PreparedSolverV1)?;
    let roundtrip: HspiceMosDeck = serde_json::from_slice(&serde_json::to_vec(&bundle.bsim3)?)?;
    assert_eq!(roundtrip, bundle.bsim3);
    let library = ModelLibrary::parse_source(&bundle.primary.bytes, RootKind::Deck)?;
    let (anchor, recipe) = roundtrip
        .occurrences
        .first_key_value()
        .context("missing occurrence")?;
    let width_expression = recipe
        .fields
        .iter()
        .find(|f| f.name.eq_ignore_ascii_case("w"))
        .and_then(|f| f.expression.as_deref())
        .context("missing width expression")?;
    let mut before = None;
    for (width, idx, family, length, physical_width, deficit) in [
        (3e-6, 0, "bsim3v324", 0.8e-6, 6e-6, Some(4)),
        (5e-6, 1, "bsim3v33", 1.2e-6, 2.5e-6, None),
        (3e-6, 0, "bsim3v324", 0.8e-6, 6e-6, Some(4)),
    ] {
        let mut width_reads = 0;
        let result = roundtrip.compile_bsim3_candidate(context(), |raw| {
            if raw == width_expression {
                width_reads += 1;
            }
            library.evaluate_scalar(0, raw, &[(0, "width", width)])
        })?;
        assert_eq!(width_reads, 1);
        let (name, artifact) = &result[anchor];
        assert_eq!(*name, recipe.candidates[idx].model);
        assert_eq!(artifact.artifact.descriptor().family, family);
        assert_eq!(
            artifact.artifact.metadata(&artifact.prepared)?.deficit_row,
            deficit
        );
        let geometry = |name| {
            artifact
                .artifact
                .descriptor()
                .parameters
                .iter()
                .find(|slot| slot.name == name)
                .map(|p| p.default)
        };
        assert!((geometry("l").context("length")? - length).abs() < 1e-18);
        assert!((geometry("w").context("width")? - physical_width).abs() < 1e-18);
        if idx == 0 {
            if let Some(old) = before.as_ref() {
                assert_eq!(artifact.artifact.descriptor(), old);
            } else {
                before = Some(artifact.artifact.descriptor().clone());
            }
        }
    }
    assert!(
        roundtrip
            .compile_bsim3_candidate(context(), |raw| library.evaluate_scalar(
                0,
                raw,
                &[(0, "width", 10e-6)]
            ))
            .is_err()
    );
    Ok(())
}
