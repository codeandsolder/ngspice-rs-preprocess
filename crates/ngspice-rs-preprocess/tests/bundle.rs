use anyhow::{Context, Result};
use model_preprocess_simplis::source_dialect::SubcircuitPins;
use ngspice_rs_preprocess::{
    Cancellation, CodeModelRuntime, InputFormat, NativeTerminal, Options, PortCurrent,
    PreparedBundle, Request, SourceInput, TerminalCurrents, WorkBudget, WorkLimits,
    bundle::{MANIFEST_VERSION, read_bundle, validate, write_manifest},
    prepare,
};
use serde_json::{Value, json};
use std::{fs, path::Path, process::Command};

fn manifest_path(directory: &Path) -> std::path::PathBuf {
    directory.join("manifest.json")
}

fn run(format: &str, source: &Path, output: &Path, options: &[&str]) -> Result<()> {
    let execution = Command::new(env!("CARGO_BIN_EXE_ngspice-rs-preprocess"))
        .arg(format)
        .arg(source)
        .arg(output)
        .args(options)
        .output()?;
    anyhow::ensure!(execution.status.success(), "{execution:?}");
    Ok(())
}

fn read(directory: &Path) -> Result<PreparedBundle> {
    read_bundle(directory, &WorkBudget::default())
}

fn roundtrip(directory: &Path) -> Result<PreparedBundle> {
    let bundle = read(directory)?;
    let mut actual = Vec::new();
    write_manifest(&bundle, &mut actual)?;
    actual.push(b'\n');
    assert_eq!(actual, fs::read(manifest_path(directory))?);
    for artifact in bundle.artifacts() {
        assert_eq!(
            artifact.bytes,
            fs::read(directory.join(&artifact.filename))?
        );
    }
    validate(&bundle)?;
    Ok(bundle)
}

#[test]
fn cli_roundtrips_native_ltspice_and_hspice_without_original_sources() -> Result<()> {
    let dir = tempfile::tempdir()?;
    for (format, deck) in [
        (
            "native-deck",
            "Native divider\nV1 a 0 2\nR1 a b 1k\nR2 b 0 1k\n.op\n.end\n",
        ),
        (
            "ltspice-deck",
            "Prepared waveform\nV1 a 0 TRIGGER 0 PWL REPEAT FOR 2 (0 .3 .1 .7) ENDREPEAT TRIGGER 1\nR1 a 0 1k\n.tran 0 .2 0 .001\n.end\n",
        ),
        (
            "hspice-deck",
            "* HSPICE model recipes\n.model n nmos level=53 version=3.3\nM1 d g 0 0 n L=1u W=5u\n.model n4 nmos level=54 version=4.5 acm=10\nM2 d g 0 0 n4 L=1u W=5u AD=0 RDC=4\n.op\n.end\n",
        ),
    ] {
        let source = dir.path().join(format!("{format}.cir"));
        let output = dir.path().join(format);
        fs::write(&source, deck)?;
        run(
            format,
            &source,
            &output,
            &["--model-target", "prepared-solver-v1"],
        )?;
        fs::remove_file(source)?;
        let bundle = roundtrip(&output)?;
        assert_eq!(bundle.format, InputFormat::parse(format)?);
        if format == "ltspice-deck" {
            let [waveform] = bundle.waveforms.as_slice() else {
                anyhow::bail!("missing clocked waveform");
            };
            let ngspice_rs_preprocess::waveform::WaveformSpec::LtspiceTriggered { control, .. } =
                &waveform.spec
            else {
                anyhow::bail!("missing ordered trigger metadata");
            };
            assert_eq!(control.expressions().count(), 2);
            assert!(bundle.analysis_plan.is_some());
        }
        if format == "hspice-deck" {
            assert_eq!(bundle.bsim3.occurrence_order.len(), 1);
            assert_eq!(bundle.bsim4.occurrence_order.len(), 1);
            assert_eq!(bundle.model_bindings.len(), 2);
            assert!(bundle.analysis_plan.is_some());
        }
    }
    Ok(())
}

fn native_bundle(directory: &Path) -> Result<PreparedBundle> {
    let source = directory.join("source.cir");
    fs::write(
        &source,
        "Native divider\nV1 a 0 2\nR1 a b 1k\nR2 b 0 1k\n.op\n.end\n",
    )?;
    prepare(
        &Request {
            format: InputFormat::NativeDeck,
            input: SourceInput::File(source),
            libraries: Vec::new(),
            search_paths: Vec::new(),
        },
        &Options::default(),
        &Cancellation::default(),
    )
}

fn write_bundle(bundle: &PreparedBundle, directory: &Path) -> Result<()> {
    fs::create_dir(directory)?;
    for artifact in bundle.artifacts() {
        fs::write(directory.join(&artifact.filename), &artifact.bytes)?;
    }
    write_manifest(bundle, fs::File::create(manifest_path(directory))?)
}

fn value(directory: &Path) -> Result<Value> {
    Ok(serde_json::from_slice(&fs::read(manifest_path(
        directory,
    ))?)?)
}

fn reject(directory: &Path, manifest: &Value, message: &str) -> Result<()> {
    fs::write(manifest_path(directory), serde_json::to_vec(manifest)?)?;
    let Err(error) = read(directory) else {
        anyhow::bail!("malformed prepared bundle was admitted");
    };
    assert!(format!("{error:#}").contains(message), "{error:#}");
    Ok(())
}

#[test]
fn mandatory_manifest_fields_and_exact_version_are_checked() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let bundle = native_bundle(dir.path())?;
    let output = dir.path().join("bundle");
    write_bundle(&bundle, &output)?;
    let original = value(&output)?;
    assert_eq!(original["version"], MANIFEST_VERSION);
    for field in original
        .as_object()
        .context("missing manifest object")?
        .keys()
    {
        let mut malformed = original.clone();
        malformed
            .as_object_mut()
            .context("missing manifest object")?
            .remove(field);
        reject(&output, &malformed, "missing field")?;
    }
    for field in original["artifacts"][0]
        .as_object()
        .context("missing artifact object")?
        .keys()
    {
        let mut malformed = original.clone();
        malformed["artifacts"][0]
            .as_object_mut()
            .context("missing artifact object")?
            .remove(field);
        reject(&output, &malformed, "missing field")?;
    }
    let mut invalid = original.clone();
    for version in [MANIFEST_VERSION - 1, MANIFEST_VERSION + 1] {
        invalid["version"] = json!(version);
        reject(&output, &invalid, "unsupported prepared bundle version")?;
    }
    let mut invalid = original.clone();
    invalid["unexpected_execution_metadata"] = json!({});
    reject(&output, &invalid, "unknown field")?;
    let mut invalid = original.clone();
    invalid["artifacts"][0]["unexpected_execution_metadata"] = json!({});
    reject(&output, &invalid, "unknown field")?;
    let raw = serde_json::to_string(&original)?;
    fs::write(
        manifest_path(&output),
        format!("{{\"version\":{MANIFEST_VERSION},{}", &raw[1..]),
    )?;
    let error = read(&output).expect_err("duplicate field admitted");
    assert!(format!("{error:#}").contains("duplicate field"));
    Ok(())
}

#[test]
fn malformed_artifact_paths_lengths_and_provenance_are_rejected() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let bundle = native_bundle(dir.path())?;
    let output = dir.path().join("bundle");
    write_bundle(&bundle, &output)?;
    let original = value(&output)?;
    for filename in [
        "../outside",
        "/etc/passwd",
        "C:\\outside",
        "manifest.json",
        "MANIFEST.JSON",
        "..",
        "aux.cir",
        "name.",
        "name ",
        "file/child",
        "name:stream",
        "a?b",
    ] {
        let mut invalid = original.clone();
        invalid["primary"] = json!(filename);
        invalid["artifacts"][0]["filename"] = json!(filename);
        reject(&output, &invalid, "invalid or duplicate artifact filename")?;
    }
    let mut invalid = original.clone();
    invalid["primary"] = json!("absent.cir");
    reject(&output, &invalid, "missing primary artifact")?;
    let mut invalid = original.clone();
    invalid["artifacts"][0]["bytes"] = json!(1);
    reject(&output, &invalid, "length mismatch")?;
    let mut invalid = original.clone();
    invalid["artifacts"][0]["provenance"]["lines"] = json!([]);
    reject(&output, &invalid, "inconsistent native artifact line map")?;
    let mut invalid = original.clone();
    invalid["artifacts"][0]["provenance"]["lines"][0]["linked"]["visit"] = json!(1234);
    reject(&output, &invalid, "invalid linked artifact origin")?;
    fs::write(manifest_path(&output), serde_json::to_vec(&original)?)?;
    fs::remove_file(output.join("deck.cir"))?;
    assert!(read(&output).is_err());
    Ok(())
}

#[test]
fn generated_companion_graph_and_runtime_contract_are_checked() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let source = dir.path().join("source.net");
    let library = dir.path().join("parts.lb");
    let output = dir.path().join("bundle");
    fs::write(
        &source,
        ".include parts.lb\nV1 a 0 5\nV2 b 0 5\nX1 a b q 0 GATE\nR1 q 0 100\n.end\n",
    )?;
    fs::write(
        &library,
        ".subckt GATE a b q rtn\n!D1 q rtn a b M IC=0\n.MODEL M AND2 RIN=10Meg ROUT=10 VOL=0.5 VOH=4.5 HYSTWD=1 TH=2.5 DELAY=500n LOGIC=POS\n.ends GATE\n",
    )?;
    run(
        "simplis-deck",
        &source,
        &output,
        &[
            "--library",
            library.to_str().context("non-UTF-8 library path")?,
        ],
    )?;
    fs::remove_file(source)?;
    fs::remove_file(library)?;
    let bundle = roundtrip(&output)?;
    assert_eq!(bundle.companions.len(), 1);
    assert_eq!(bundle.required_code_models(), [CodeModelRuntime::Logic]);
    let original = value(&output)?;
    let mut invalid = original.clone();
    invalid["required_code_models"] = json!([]);
    reject(&output, &invalid, "inconsistent required code models")?;
    let mut invalid = original.clone();
    invalid["artifacts"][0]["dependencies"] = json!(["absent"]);
    reject(&output, &invalid, "unresolved artifact dependency")?;
    let mut invalid = original.clone();
    invalid["artifacts"][0]["dependencies"] = json!([]);
    reject(&output, &invalid, "cyclic or disconnected")?;
    let mut invalid = original.clone();
    invalid["artifacts"][1]["dependencies"] = original["artifacts"][0]["dependencies"].clone();
    reject(&output, &invalid, "cyclic or disconnected")?;
    let mut invalid = original.clone();
    invalid["artifacts"][1]["filename"] = json!("DECK.CIR");
    reject(&output, &invalid, "invalid or duplicate artifact filename")?;
    let mut invalid = original.clone();
    invalid["artifacts"][0]["dependencies"] = json!([
        original["artifacts"][0]["dependencies"][0],
        original["artifacts"][0]["dependencies"][0]
    ]);
    reject(&output, &invalid, "duplicate artifact dependency")?;
    Ok(())
}

#[test]
fn exact_float_roundtrip_and_bounded_reads() -> Result<()> {
    use model_normalize_ngspice::conditioning::CurrentScaling;
    let dir = tempfile::tempdir()?;
    let mut bundle = native_bundle(dir.path())?;
    let factor = f64::from_bits(0x3fd3_3333_3333_3334);
    bundle.primary.current_scalings.push(CurrentScaling {
        scope: Vec::new(),
        capacitor: "C1".into(),
        voltage_branches: vec!["V1".into()],
        factor,
    });
    let output = dir.path().join("bundle");
    write_bundle(&bundle, &output)?;
    let restored = read(&output)?;
    assert_eq!(
        restored.primary.current_scalings[0].factor.to_bits(),
        factor.to_bits()
    );
    let manifest_length = usize::try_from(fs::metadata(manifest_path(&output))?.len())?;
    let budget = |input_bytes, sources| {
        WorkBudget::new(
            WorkLimits {
                input_bytes,
                sources,
                ..WorkLimits::default()
            },
            Cancellation::default(),
        )
    };
    assert!(read_bundle(&output, &budget(manifest_length - 1, 2)).is_err());
    assert!(read_bundle(&output, &budget(manifest_length, 2)).is_err());
    assert!(
        read_bundle(
            &output,
            &budget(manifest_length + bundle.primary.bytes.len(), 1)
        )
        .is_err()
    );
    read_bundle(
        &output,
        &budget(manifest_length + bundle.primary.bytes.len(), 2),
    )?;
    Ok(())
}

#[cfg(unix)]
#[test]
fn reader_rejects_symlinked_manifest_and_artifacts() -> Result<()> {
    use std::os::unix::fs::symlink;
    let dir = tempfile::tempdir()?;
    let bundle = native_bundle(dir.path())?;
    let output = dir.path().join("bundle");
    write_bundle(&bundle, &output)?;
    let link = dir.path().join("linked");
    symlink(&output, &link)?;
    assert!(read(&link).is_err());
    let artifact = output.join("deck.cir");
    let moved = dir.path().join("outside.cir");
    fs::rename(&artifact, &moved)?;
    symlink(&moved, &artifact)?;
    assert!(read(&output).is_err());
    fs::remove_file(&artifact)?;
    fs::create_dir(&artifact)?;
    assert!(read(&output).is_err());
    fs::remove_dir(&artifact)?;
    fs::rename(&moved, &artifact)?;
    let manifest = manifest_path(&output);
    let moved = dir.path().join("outside.json");
    fs::rename(&manifest, &moved)?;
    symlink(&moved, &manifest)?;
    assert!(read(&output).is_err());
    Ok(())
}

#[test]
fn shared_dependency_diamond_and_arbitrary_manifest_order_are_supported() -> Result<()> {
    use ngspice_rs_preprocess::{Artifact, Provenance};
    let dir = tempfile::tempdir()?;
    let mut bundle = native_bundle(dir.path())?;
    bundle.primary.dependencies = vec!["left".into(), "right".into()];
    for (name, dependencies) in [
        ("left", vec!["shared".into()]),
        ("right", vec!["shared".into()]),
        ("shared", Vec::new()),
    ] {
        bundle.companions.push(Artifact {
            filename: format!("{name}.lib"),
            bytes: b"* companion\n".to_vec(),
            provenance: Provenance::Generated {
                sources: vec!["original.lib".into()],
                source_id: Some(name.into()),
            },
            dependencies,
            required_code_models: Vec::new(),
            current_scalings: Vec::new(),
        });
    }
    let output = dir.path().join("bundle");
    validate(&bundle)?;
    write_bundle(&bundle, &output)?;
    let mut manifest = value(&output)?;
    manifest["artifacts"]
        .as_array_mut()
        .context("missing artifacts")?
        .rotate_left(2);
    fs::write(manifest_path(&output), serde_json::to_vec(&manifest)?)?;
    let restored = read(&output)?;
    assert_eq!(restored.primary.filename, bundle.primary.filename);
    assert_eq!(restored.companions.len(), 3);
    assert_eq!(restored.primary.dependencies, bundle.primary.dependencies);
    Ok(())
}

#[test]
fn electrical_metadata_must_bind_to_declared_artifact_and_scope() -> Result<()> {
    let dir = tempfile::tempdir()?;
    for (format, source, field, key) in [
        (
            "ltspice-deck",
            "Waveform\nV1 a 0 TRIGGER 0 PWL REPEAT FOR 2 (0 .3 .1 .7) ENDREPEAT TRIGGER 1\nR1 a 0 1k\n.tran 0 .2 0 .001\n.end\n",
            "waveforms",
            "source",
        ),
        (
            "expanded-deck",
            "V1 a 0 0\n!R1 a 0 NSEG=2 X0=0 Y0=0 X1=1 Y1=1m X2=2 Y2=3m IC=1\n.end\n",
            "pwl_resistors",
            "positive",
        ),
    ] {
        let input = dir.path().join(format!("{format}.cir"));
        let output = dir.path().join(format);
        fs::write(&input, source)?;
        run(format, &input, &output, &[])?;
        let original = value(&output)?;
        let mut invalid = original.clone();
        invalid[field][0]["artifact"] = json!("absent.cir");
        reject(&output, &invalid, "artifact")?;
        let mut invalid = original;
        invalid[field][0][key] = json!("absent");
        fs::write(manifest_path(&output), serde_json::to_vec(&invalid)?)?;
        assert!(read(&output).is_err());
    }
    Ok(())
}

#[test]
fn initialization_and_mos_metadata_cannot_reference_absent_targets() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let input = dir.path().join("initial.cir");
    let output = dir.path().join("initial");
    fs::write(
        &input,
        "* initial\nV1 a 0 2\nR1 a p 1k\nC1 p 0 1u IC=1\n.INIT V(C1)=2\n.end\n",
    )?;
    run("simetrix-deck", &input, &output, &[])?;
    let original = value(&output)?;
    let mut invalid = original.clone();
    invalid["initial_conditions"]["devices"][0]["artifact"] = json!("absent.cir");
    reject(&output, &invalid, "missing initialization artifact")?;
    let mut invalid = original;
    invalid["initial_conditions"]["devices"][0]["device"] = json!("absent");
    reject(&output, &invalid, "missing emitted initialization target")?;

    let input = dir.path().join("model.cir");
    let output = dir.path().join("model");
    fs::write(
        &input,
        "* model\n.model n nmos level=53 version=3.3\nM1 d g 0 0 n L=1u W=5u\n.op\n.end\n",
    )?;
    run(
        "hspice-deck",
        &input,
        &output,
        &["--model-target", "prepared-solver-v1"],
    )?;
    let mut invalid = value(&output)?;
    invalid["model_bindings"][0]["alias"] = json!("absent");
    reject(&output, &invalid, "missing prepared model binding")?;
    Ok(())
}

#[test]
fn simetrix_retention_preserves_source_pin_names_and_scope_kinds() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let source = dir.path().join("retention.net");
    let output = dir.path().join("prepared");
    fs::write(
        &source,
        b"* Retention metadata\n*#SIMETRIX sep=:\nV1 supply 0 1\nX:stage supply out stage pinnames: Input Output\nR1 out 0 1k\n.subckt stage a b\n*#hierarchy\nX:internal a b cell pinnames: Left Right\n.ends stage\n.subckt cell p n\nR:part p n 1k\n.ends cell\n.keep stage#Input stage.internal#Left out\n.op\n.end\n",
    )?;
    run("simetrix-deck", &source, &output, &[])?;
    let bundle = roundtrip(&output)?;
    for (name, scope, pins) in [
        ("stage", Vec::new(), Some(vec!["Input", "Output"])),
        ("internal", vec![true], Some(vec!["Left", "Right"])),
        ("part", vec![false], None),
    ] {
        let identity = bundle
            .device_identities
            .iter()
            .find(|id| id.displayed == name)
            .context("missing device identity")?;
        let metadata = identity
            .simetrix
            .as_ref()
            .context("missing retention metadata")?;
        assert_eq!(metadata.separator, Some(':'));
        assert_eq!(metadata.schematic_scopes, scope);
        assert_eq!(
            metadata.subcircuit_pins,
            pins.map(|names| SubcircuitPins::Named {
                names: names.into_iter().map(str::to_owned).collect(),
            })
        );
    }
    assert_eq!(bundle.scope_bindings.len(), 2);
    assert_eq!(bundle.device_bindings.len(), 5);
    for name in ["stage", "internal", "part"] {
        let declaration = bundle
            .device_identities
            .iter()
            .position(|id| id.displayed == name)
            .context("missing source identity")?;
        let binding = bundle
            .device_bindings
            .iter()
            .find(|binding| binding.declaration == declaration)
            .context("missing electrical binding")?;
        assert_eq!(
            binding.cards,
            [bundle.device_identities[declaration].linked.as_str()]
        );
    }
    let mut invalid_card = bundle.clone();
    invalid_card.device_bindings[0].cards[0] = "absent_electrical_card".into();
    assert!(validate(&invalid_card).is_err());
    let program = bundle
        .root_program_id
        .as_deref()
        .context("missing root program")?;
    for name in ["internal", "part"] {
        let identity = bundle
            .device_identities
            .iter()
            .find(|id| id.displayed == name)
            .context("missing scoped device")?;
        let metadata = identity.simetrix.as_ref().context("missing metadata")?;
        assert_eq!(metadata.program_id.as_deref(), Some(program));
        let binding = bundle
            .scope_bindings
            .iter()
            .find(|binding| {
                binding.program_id == program
                    && Some(binding.definition_id.as_str()) == metadata.definition_id.as_deref()
                    && binding.owner_id == metadata.owner_id
            })
            .context("missing exact definition binding")?;
        assert!(bundle.companions.iter().any(|artifact| {
            String::from_utf8_lossy(&artifact.bytes)
                .contains(&format!(".subckt {}", binding.emitted))
        }));
    }
    let mut forged = bundle.clone();
    forged.scope_bindings[0].emitted = "missing_definition".into();
    let forged_dir = dir.path().join("forged");
    write_bundle(&forged, &forged_dir)?;
    assert!(read(&forged_dir).is_err());
    let mut invalid = bundle;
    let identity = invalid
        .device_identities
        .iter_mut()
        .find(|id| id.displayed == "stage")
        .context("missing stage")?;
    identity
        .simetrix
        .as_mut()
        .context("missing metadata")?
        .subcircuit_pins = Some(SubcircuitPins::Named {
        names: vec!["Input".into(), "INPUT".into()],
    });
    assert!(validate(&invalid).is_err());
    Ok(())
}

#[test]
fn source_device_binding_preserves_generated_current_sense_group() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let source = dir.path().join("sense.net");
    let output = dir.path().join("prepared");
    fs::write(
        &source,
        b"* Source current observation\nV1 in 0 2\nR1 in out 1k\nR2 out 0 1k\nF1 sink 0 R1 2\nR3 sink 0 1k\n.keep R1#p F1#p\n.op\n.end\n",
    )?;
    run("simetrix-deck", &source, &output, &[])?;
    let bundle = roundtrip(&output)?;
    let binding = |name| -> Result<_> {
        let declaration = bundle
            .device_identities
            .iter()
            .position(|identity| identity.declared == name)
            .context("missing source declaration")?;
        bundle
            .device_bindings
            .iter()
            .find(|binding| binding.declaration == declaration)
            .context("missing emitted group")
    };
    assert_eq!(binding("R1")?.cards, ["V__R1_CONTROL_SENSE", "R1"]);
    assert_eq!(binding("F1")?.cards, ["B__F1"]);
    assert_eq!(binding("R2")?.cards, ["R2"]);
    assert_eq!(
        binding("R1")?.terminal_currents,
        TerminalCurrents::Direct {
            card: "R1".into(),
            first_sensor: Some("V__R1_CONTROL_SENSE".into()),
        }
    );
    assert_eq!(
        binding("F1")?.terminal_currents,
        TerminalCurrents::Explicit {
            ports: vec![port("B__F1", 0), port("B__F1", 1)],
        }
    );
    assert_eq!(
        binding("R2")?.terminal_currents,
        TerminalCurrents::Direct {
            card: "R2".into(),
            first_sensor: None,
        }
    );
    assert_eq!(binding("R1")?.scope, None);
    assert_eq!(binding("R1")?.artifact, bundle.primary.filename);
    let mut forged = bundle.clone();
    let source = binding("R1")?;
    let target = binding("R2")?;
    let index = forged
        .device_bindings
        .iter()
        .position(|binding| binding == target)
        .context("missing copied binding")?;
    let mut invalid_anchor = bundle.clone();
    invalid_anchor.device_bindings[index].terminal_currents = TerminalCurrents::Explicit {
        ports: vec![port(&source.cards[0], 0)],
    };
    assert!(validate(&invalid_anchor).is_err());
    forged.device_bindings[index]
        .cards
        .push(source.cards[0].clone());
    assert!(validate(&forged).is_err());
    Ok(())
}

#[test]
fn source_device_binding_distinguishes_nested_specializations() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let source = dir.path().join("nested.net");
    let output = dir.path().join("prepared");
    fs::write(
        &source,
        b"* Repeated nested specialization\nV1 a 0 10\nX1 a x outer vars: r=2000\nX2 a y outer vars: r=3000\nR1 x 0 1k\nR2 y 0 1k\n.subckt outer p n vars: r=1000\n*#hierarchy\n.subckt inner p n vars: r=1000\nR1 p n {r}\n.ends\nX1 p n inner vars: r={r}\n.ends\n.op\n.end\n",
    )?;
    run("simetrix-deck", &source, &output, &[])?;
    let bundle = roundtrip(&output)?;
    let declaration = bundle
        .device_identities
        .iter()
        .position(|identity| identity.declared == "R1" && identity.scope == ["outer", "inner"])
        .context("missing nested declaration")?;
    let metadata = bundle.device_identities[declaration]
        .simetrix
        .as_ref()
        .context("missing nested metadata")?;
    assert!(metadata.owner_id.is_some());
    let scopes = bundle
        .device_bindings
        .iter()
        .filter(|binding| binding.declaration == declaration)
        .map(|binding| binding.scope.as_deref().context("missing specialization"))
        .collect::<Result<std::collections::BTreeSet<_>>>()?;
    assert_eq!(scopes.len(), 2);
    for scope in scopes {
        let specialization = bundle
            .scope_bindings
            .iter()
            .find(|binding| binding.emitted == scope)
            .context("missing specialization identity")?;
        assert_eq!(
            Some(specialization.definition_id.as_str()),
            metadata.definition_id.as_deref()
        );
        assert_eq!(specialization.owner_id, metadata.owner_id);
    }
    Ok(())
}

fn assert_measured_retention(bundle: &PreparedBundle, oracle: &str) -> Result<()> {
    use ngspice_rs_preprocess::analysis_plan::{Directive, retention::RetentionSelector};

    let header = oracle.lines().next().context("missing measured header")?;
    let mut columns = header.split('\t');
    assert_eq!(columns.next(), Some("time"));
    let expected: Vec<_> = columns
        .map(|name| RetentionSelector::Signal { name: name.into() })
        .collect();
    let plan = bundle
        .analysis_plan
        .as_ref()
        .context("missing analysis plan")?;
    plan.validate_supported()?;
    let actual = plan
        .entries
        .iter()
        .filter_map(|entry| match &entry.directive {
            Directive::Retention { intent } => Some(intent.selectors.iter()),
            _ => None,
        })
        .flatten();
    assert!(actual.eq(expected.iter()));
    Ok(())
}

#[test]
fn source_pin_positions_survive_aliased_external_nodes() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let source = dir.path().join("aliased-pins.net");
    let output = dir.path().join("prepared");
    fs::write(
        &source,
        include_bytes!("fixtures/retention/aliased-pins.net"),
    )?;
    run("simetrix-deck", &source, &output, &[])?;
    fs::remove_file(source)?;
    let bundle = roundtrip(&output)?;
    assert_measured_retention(
        &bundle,
        include_str!("fixtures/retention/aliased-pins.expected.tsv"),
    )?;

    for (name, expected) in [
        (
            "named",
            SubcircuitPins::Named {
                names: vec!["InputA".into(), "InputB".into(), "Return".into()],
            },
        ),
        ("ordinal", SubcircuitPins::Ordinal { count: 3 }),
    ] {
        let declaration = bundle
            .device_identities
            .iter()
            .position(|identity| identity.displayed == name)
            .context("missing source device")?;
        let metadata = bundle.device_identities[declaration]
            .simetrix
            .as_ref()
            .context("missing source pin metadata")?;
        assert_eq!(metadata.subcircuit_pins.as_ref(), Some(&expected));
        let binding = bundle
            .device_bindings
            .iter()
            .find(|binding| binding.declaration == declaration)
            .context("missing source binding")?;
        assert_eq!(binding.cards, [format!("X${name}")]);
        assert_eq!(
            binding.terminal_currents,
            TerminalCurrents::Direct {
                card: format!("X${name}"),
                first_sensor: None,
            }
        );
        assert!(binding.scope.is_none());
        let mut invalid = bundle.clone();
        invalid.device_identities[declaration]
            .simetrix
            .as_mut()
            .context("missing pin metadata")?
            .subcircuit_pins = Some(SubcircuitPins::Ordinal { count: 2 });
        assert!(validate(&invalid).is_err());
    }
    Ok(())
}

fn port(card: &str, ordinal: usize) -> PortCurrent {
    PortCurrent::Electrical {
        terms: vec![NativeTerminal::new(card, ordinal)],
    }
}

#[test]
fn expanded_source_port_contracts_keep_orientation_and_aliased_pins() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let source = dir.path().join("ports.net");
    let output = dir.path().join("prepared");
    fs::write(
        &source,
        br"* Source port projection witness
V1 p 0 2
!T1 N_WIND=3 p 0 N1=2 s 0 N2=3 0 t N3=4
R1 s 0 1k
R2 t 0 2k
X$U1 out 0 p p IC=0 RIN=1k ROUT=10 HYSTWD=100m VOL=0 VOH=10 DELAY=0 pinnames: OUT RTN INP INN
R3 out 0 1k
.op
.end
",
    )?;
    run("simetrix-deck", &source, &output, &[])?;
    let bundle = roundtrip(&output)?;
    let binding = |name| -> Result<_> {
        let declaration = bundle
            .device_identities
            .iter()
            .position(|identity| identity.declared == name)
            .context("missing source identity")?;
        bundle
            .device_bindings
            .iter()
            .find(|binding| binding.declaration == declaration)
            .context("missing emitted binding")
    };
    let sum = |terms: &[(&str, usize)]| PortCurrent::Electrical {
        terms: terms
            .iter()
            .map(|(card, ordinal)| NativeTerminal::new(*card, *ordinal))
            .collect(),
    };
    assert_eq!(
        binding("!T1")?.terminal_currents,
        TerminalCurrents::Explicit {
            ports: vec![
                sum(&[("F__T1_W2_PRI", 1), ("F__T1_W3_PRI", 1)]),
                sum(&[("F__T1_W2_PRI", 0), ("F__T1_W3_PRI", 0)]),
                port("V__T1_W2_SENSE", 0),
                port("E__T1_W2", 1),
                port("V__T1_W3_SENSE", 0),
                port("E__T1_W3", 1),
            ],
        }
    );
    assert_eq!(
        binding("X$U1")?.terminal_currents,
        TerminalCurrents::Explicit {
            ports: vec![
                port("R__X_U1_OUT", 1),
                sum(&[("R__X_U1_OUT", 0), ("R__X_U1_RINP", 1), ("R__X_U1_RINN", 1)]),
                port("R__X_U1_RINP", 0),
                port("R__X_U1_RINN", 0),
            ],
        }
    );
    Ok(())
}

#[test]
fn mos_source_ports_retain_series_and_charge_current_cuts() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let source = dir.path().join("mos-aliased-ports.net");
    let output = dir.path().join("prepared");
    fs::write(
        &source,
        include_bytes!("fixtures/retention/mos-aliased-ports.net"),
    )?;
    run("simetrix-deck", &source, &output, &[])?;
    fs::remove_file(source)?;
    let bundle = roundtrip(&output)?;
    assert_measured_retention(
        &bundle,
        include_str!("fixtures/retention/mos-aliased-ports.expected.tsv"),
    )?;

    for (name, series) in [("series", true), ("bare", false)] {
        let declaration = bundle
            .device_identities
            .iter()
            .position(|id| id.displayed == name)
            .context("missing MOS source identity")?;
        let binding = bundle
            .device_bindings
            .iter()
            .find(|binding| binding.declaration == declaration)
            .context("missing MOS binding")?;
        let native = &bundle.device_identities[declaration].linked;
        let generated = |suffix: &str| {
            binding
                .cards
                .iter()
                .find(|card| card.ends_with(suffix))
                .context("missing generated electrical element")
        };
        let (drain, gate) = if series {
            (port(generated("_RD")?, 0), port(generated("_RG")?, 0))
        } else {
            let charge = generated("_CGD")?;
            (
                PortCurrent::Electrical {
                    terms: vec![
                        NativeTerminal::new(native, 0),
                        NativeTerminal::new(charge, 1),
                    ],
                },
                PortCurrent::Electrical {
                    terms: vec![
                        NativeTerminal::new(native, 1),
                        NativeTerminal::new(charge, 0),
                    ],
                },
            )
        };
        assert_eq!(
            binding.terminal_currents,
            TerminalCurrents::Explicit {
                ports: vec![drain, gate, port(native, 2), port(native, 3)],
            }
        );
    }
    Ok(())
}

#[test]
fn executed_name_templates_bind_each_actual_specialization() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let source = dir.path().join("expanded-names.net");
    let output = dir.path().join("prepared");
    fs::write(
        &source,
        include_bytes!("fixtures/retention/expanded-names.net"),
    )?;
    run("simetrix-deck", &source, &output, &[])?;
    let bundle = roundtrip(&output)?;
    for (name, template) in [
        ("probe1", "V:probe{I}"),
        ("probe2", "V:probe{I}"),
        ("load1", "R:load{I}"),
        ("load2", "R:load{I}"),
        ("out1", "B:out{I}"),
        ("out2", "B:out{I}"),
        ("branch1", "X:branch{I}"),
        ("branch2", "X:branch{I}"),
    ] {
        let declaration = bundle
            .device_identities
            .iter()
            .position(|id| id.displayed == name)
            .context("missing expanded source identity")?;
        let identity = &bundle.device_identities[declaration];
        let metadata = identity
            .simetrix
            .as_ref()
            .context("missing source provenance")?;
        assert_eq!(metadata.source_template.as_deref(), Some(template));
        assert!(identity.linked.contains("__src_"));
        assert!(!identity.declared.contains('{'));
        let binding = bundle
            .device_bindings
            .iter()
            .find(|binding| binding.declaration == declaration)
            .context("missing expanded device binding")?;
        assert!(binding.scope.is_none());
        if let Some(suffix) = name.strip_prefix("branch") {
            assert_eq!(
                metadata.subcircuit_pins,
                Some(SubcircuitPins::Named {
                    names: vec![format!("Input{suffix}"), "Return".into()],
                })
            );
        }
    }
    let parts = bundle
        .device_identities
        .iter()
        .enumerate()
        .filter(|(_, id)| id.displayed == "part1")
        .collect::<Vec<_>>();
    assert_eq!(parts.len(), 2);
    let mut scopes = std::collections::BTreeSet::new();
    let mut templates = std::collections::BTreeSet::new();
    for (declaration, identity) in parts {
        let metadata = identity
            .simetrix
            .as_ref()
            .context("missing specialized provenance")?;
        templates.insert(
            metadata
                .source_template
                .as_deref()
                .context("missing source template")?,
        );
        let binding = bundle
            .device_bindings
            .iter()
            .find(|binding| binding.declaration == declaration)
            .context("missing specialized source binding")?;
        scopes.insert(
            binding
                .scope
                .as_deref()
                .context("missing specialized scope")?,
        );
        assert_eq!(binding.cards, [identity.linked.as_str()]);
    }
    assert_eq!(scopes.len(), 2);
    assert_eq!(
        templates,
        std::collections::BTreeSet::from(["R:part{N}", "R:part{N-1}"])
    );
    assert_eq!(bundle.device_identities.len(), 11);
    assert_eq!(bundle.device_bindings.len(), 11);
    let native = std::str::from_utf8(&bundle.primary.bytes)?;
    for suffix in ["1", "2"] {
        let probe = bundle
            .device_identities
            .iter()
            .find(|id| id.displayed == format!("probe{suffix}"))
            .context("missing current control")?;
        assert!(
            native.contains(&format!("I({})", probe.linked))
                || native.contains(&format!("i({})", probe.linked))
        );
    }
    Ok(())
}

#[test]
fn expanded_source_name_collisions_fail_before_translation() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let source = dir.path().join("collision.net");
    for body in [
        "R1 a 0 1k\n.var N=1\nR{N} a 0 2k",
        ".var N=1\nR{N} a 0 1k\nR{N+0} a 0 2k",
        ".var N=1\n.while {N<3} 2\nR{1} a 0 1k\n.var N={N+1}\n.endwhile",
    ] {
        fs::write(
            &source,
            format!("* generated collision\n{body}\n.op\n.end\n"),
        )?;
        let result = prepare(
            &Request {
                format: InputFormat::SimetrixDeck,
                input: SourceInput::File(source.clone()),
                libraries: Vec::new(),
                search_paths: Vec::new(),
            },
            &Options::default(),
            &Cancellation::default(),
        );
        let error = result
            .err()
            .context("colliding source expansion accepted")?;
        assert!(format!("{error:#}").contains("duplicate"), "{error:#}");
    }
    Ok(())
}

#[test]
fn conditional_declarations_keep_distinct_source_ordinals() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let source = dir.path().join("conditional-declarations.net");
    let output = dir.path().join("prepared");
    fs::write(
        &source,
        include_bytes!("fixtures/retention/conditional-declarations.net"),
    )?;
    run("simetrix-deck", &source, &output, &[])?;
    let bundle = roundtrip(&output)?;
    let mut ordinals = std::collections::BTreeSet::new();
    let mut scopes = std::collections::BTreeSet::new();
    for (declaration, identity) in bundle.device_identities.iter().enumerate() {
        if identity.displayed != "part" {
            continue;
        }
        let metadata = identity
            .simetrix
            .as_ref()
            .context("missing source provenance")?;
        assert_eq!(identity.declared, "R:part");
        assert!(metadata.source_template.is_none());
        assert!(ordinals.insert(metadata.declaration_ordinal));
        let binding = bundle
            .device_bindings
            .iter()
            .find(|binding| binding.declaration == declaration)
            .context("missing executed source binding")?;
        assert!(scopes.insert(binding.scope.as_deref().context("missing specialization")?));
    }
    assert_eq!(ordinals, std::collections::BTreeSet::from([0, 1]));
    assert_eq!(scopes.len(), 2);
    assert_eq!(bundle.device_identities.len(), 7);
    assert_eq!(bundle.device_bindings.len(), 7);
    Ok(())
}
