//! Command-line adapter for the same public preparation API used by callers.
use anyhow::{Context, Result, bail, ensure};
use ngspice_rs_preprocess::{
    Cancellation, CommandConfig, ConditioningPolicy, InputFormat, LibraryInput, ModelTarget,
    Options, PowerTarget, PreparedBundle, Request, SourceInput, prepare,
};
use serde::Serialize;
use std::{
    ffi::{OsStr, OsString},
    fs,
    io::Write,
    path::{Path, PathBuf},
    time::Duration,
};

const USAGE: &str = "\
Usage: ngspice-rs-preprocess FORMAT INPUT OUTPUT_DIRECTORY [OPTIONS]
Formats: native-deck, native-library, ltspice-deck, ltspice-library, ltspice-schematic,
         pspice-deck, pspice-library, qspice-deck, qspice-library,
         tina-deck, tina-library, hspice-deck, hspice-library,
         simplis-deck, simetrix-deck,
         expanded-deck, expanded-library, simplis-library, simetrix-library
Options:
  --statistical-sample SEED:INDEX  Prepare one explicit SIMetrix realization\n  --device-config PATH        Request-local SIMetrix device configuration
  --library PATH              Raw catalog library (repeatable)
  --parsed-library PATH       Compiled catalog library (repeatable)
  --search PATH               Native include search directory (repeatable)
  --command ABSOLUTE_PATH     Optional source transformation
  --command-arg ARG           Literal command argument (repeatable)
  --command-cwd ABSOLUTE_PATH Override source-parent working directory
  --max-input-bytes N         Per-source input ceiling
  --max-command-output-bytes N
  --max-diagnostic-bytes N
  --timeout-ms N              Per-command deadline in milliseconds
  --max-output-bytes N        Combined artifact bytes ceiling
  --max-work-input-bytes N    Cumulative original input
  --max-work-admitted-bytes N Cumulative admitted snapshots
  --max-work-sources N        Distinct admitted source identities
  --max-work-source-visits N  Includes and library visits (including cached)
  --max-work-scanned-bytes N  Cumulative scanned bytes
  --max-work-statements N     Cumulative statement visits
  --max-work-evaluation-steps N
  --max-work-generated-nodes N
  --max-work-emitted-bytes N  Intermediate and final emission
  --max-work-depth N          Recursive depth (maximum 64)
  --model-target MODE         native-ngspice (default) or prepared-solver-v1
  --power-target MODE         native-ngspice (default) or prepared-solver-v1
  --conditioning MODE         private-differentiators (default) or disabled
The output directory must not already exist.
";

struct Invocation {
    request: Request,
    options: Options,
    output: PathBuf,
}

fn numeric(value: &OsStr) -> Result<usize> {
    Ok(value
        .to_str()
        .context("numeric option is not UTF-8")?
        .parse()?)
}

fn work_option(
    name: &str,
    value: &OsStr,
    work: &mut ngspice_rs_preprocess::WorkLimits,
) -> Result<()> {
    let slot = match name {
        "--max-work-input-bytes" => &mut work.input_bytes,
        "--max-work-admitted-bytes" => &mut work.admitted_bytes,
        "--max-work-sources" => &mut work.sources,
        "--max-work-source-visits" => &mut work.source_visits,
        "--max-work-scanned-bytes" => &mut work.scanned_bytes,
        "--max-work-statements" => &mut work.statements,
        "--max-work-evaluation-steps" => &mut work.evaluation_steps,
        "--max-work-generated-nodes" => &mut work.generated_nodes,
        "--max-work-emitted-bytes" => &mut work.emitted_bytes,
        "--max-work-depth" => &mut work.depth,
        _ => bail!("unknown work option {name}"),
    };
    *slot = numeric(value)?;
    Ok(())
}

fn statistical_sample(value: &OsStr) -> Result<ngspice_rs_preprocess::StatisticalSample> {
    let (seed, sample) = value
        .to_str()
        .context("statistical sample must be UTF-8")?
        .split_once(':')
        .context("statistical sample requires SEED:INDEX")?;
    Ok(ngspice_rs_preprocess::StatisticalSample {
        seed: seed.parse()?,
        sample: sample.parse()?,
    })
}

fn command_config(
    command: Option<PathBuf>,
    command_args: Vec<OsString>,
    cwd: Option<PathBuf>,
) -> Result<Option<CommandConfig>> {
    if let Some(executable) = command {
        ensure!(
            executable.is_absolute(),
            "--command requires an absolute executable pathname"
        );
        ensure!(
            cwd.as_ref().is_none_or(|path| path.is_absolute()),
            "--command-cwd requires an absolute pathname"
        );
        Ok(Some(CommandConfig {
            executable,
            arguments: command_args,
            working_directory: cwd,
        }))
    } else {
        ensure!(
            command_args.is_empty() && cwd.is_none(),
            "command arguments and cwd require --command"
        );
        Ok(None)
    }
}

fn parse(mut args: impl Iterator<Item = OsString>) -> Result<Option<Invocation>> {
    let first = args.next().context(USAGE)?;
    if first == "--help" || first == "-h" {
        ensure!(args.next().is_none(), USAGE);
        return Ok(None);
    }
    let format = InputFormat::parse(first.to_str().context("input format is not UTF-8")?)?;
    let input = SourceInput::File(args.next().context(USAGE)?.into());
    let output = PathBuf::from(args.next().context(USAGE)?);
    let mut request = Request {
        format,
        input,
        libraries: Vec::new(),
        search_paths: Vec::new(),
    };
    let mut options = Options::default();
    let mut command = None;
    let mut command_args = Vec::new();
    let mut cwd = None;
    let mut seen = std::collections::BTreeSet::new();
    while let Some(flag) = args.next() {
        let name = flag.to_str().context("option is not UTF-8")?;
        let repeatable = matches!(
            name,
            "--library" | "--parsed-library" | "--search" | "--command-arg"
        );
        ensure!(
            repeatable || seen.insert(flag.clone()),
            "duplicate option {name}"
        );
        let value = args
            .next()
            .with_context(|| format!("missing value for {name}"))?;
        if name.starts_with("--max-work-") {
            work_option(name, &value, &mut options.work)?;
            continue;
        }
        match name {
            "--library" => request
                .libraries
                .push(LibraryInput::Source(SourceInput::File(value.into()))),
            "--parsed-library" => request
                .libraries
                .push(LibraryInput::ParsedFile(value.into())),
            "--search" => request.search_paths.push(value.into()),
            "--device-config" => options.device_config = Some(value.into()),
            "--statistical-sample" => {
                options.statistical_sample = Some(statistical_sample(&value)?);
            }
            "--command" => command = Some(PathBuf::from(value)),
            "--command-arg" => command_args.push(value),
            "--command-cwd" => cwd = Some(PathBuf::from(value)),
            "--max-input-bytes" => options.admission.input_bytes = numeric(&value)?,
            "--max-command-output-bytes" => {
                options.admission.process.output_bytes = numeric(&value)?;
            }
            "--max-diagnostic-bytes" => {
                options.admission.process.diagnostic_bytes = numeric(&value)?;
            }
            "--timeout-ms" => {
                options.admission.process.timeout =
                    Duration::from_millis(u64::try_from(numeric(&value)?)?);
            }
            "--max-output-bytes" => options.output_bytes = numeric(&value)?,
            "--model-target" => {
                options.model_target = match value.to_str() {
                    Some("native-ngspice") => ModelTarget::NativeNgspice,
                    Some("prepared-solver-v1") => ModelTarget::PreparedSolverV1,
                    _ => bail!("unknown model target {}", value.display()),
                };
            }
            "--power-target" => {
                options.power_target = match value.to_str() {
                    Some("native-ngspice") => PowerTarget::NativeNgspice,
                    Some("prepared-solver-v1") => PowerTarget::PreparedSolverV1,
                    _ => bail!("unknown power target {}", value.display()),
                };
            }
            "--conditioning" => {
                options.conditioning = match value.to_str() {
                    Some("private-differentiators") => ConditioningPolicy::PrivateDifferentiators,
                    Some("disabled") => ConditioningPolicy::Disabled,
                    _ => bail!("unknown conditioning policy {}", value.display()),
                };
            }
            _ => bail!("unknown option {name:?}\n{USAGE}"),
        }
    }
    options.admission.command = command_config(command, command_args, cwd)?;
    Ok(Some(Invocation {
        request,
        options,
        output,
    }))
}

#[derive(Serialize)]
struct Manifest<'a> {
    version: u32,
    input_format: InputFormat,
    power_target: PowerTarget,
    model_target: ModelTarget,
    origin: String,
    primary: &'a str,
    artifacts: Vec<ManifestArtifact<'a>>,
    normalization: &'a [model_normalize_ngspice::NormalizationPass],
    required_code_models: Vec<ngspice_rs_preprocess::CodeModelRuntime>,
    device_identities: &'a [model_preprocess_simplis::source_dialect::DeviceIdentity],
    model_selections:
        &'a [model_preprocess_simplis::source_dialect::model_mapping::ModelSelection],
    model_bindings: &'a [ngspice_rs_preprocess::ModelBinding],
    model_sweep_recipe: &'a Option<Box<ngspice_rs_preprocess::ModelSweepRecipe>>,
    initial_conditions: &'a Option<ngspice_rs_preprocess::passive_ic::InitialConditions>,
    analysis_plan: &'a Option<ngspice_rs_preprocess::analysis_plan::AnalysisPlan>,
    waveforms: &'a [ngspice_rs_preprocess::waveform::PreparedWaveform],
    pwl_resistors: &'a [ngspice_rs_preprocess::pwl_resistor::PreparedPwlResistor],
    bsim3: &'a model_prepare_mos::HspiceMosDeck,
    bsim4: &'a model_prepare_mos::HspiceMosDeck,
}

#[derive(Serialize)]
struct ManifestArtifact<'a> {
    filename: &'a str,
    bytes: usize,
    provenance: &'a ngspice_rs_preprocess::Provenance,
    dependencies: &'a [String],
    required_code_models: &'a [ngspice_rs_preprocess::CodeModelRuntime],
    current_scalings: &'a [model_normalize_ngspice::conditioning::CurrentScaling],
}

fn manifest(bundle: &PreparedBundle) -> Manifest<'_> {
    Manifest {
        version: 20,
        input_format: bundle.format,
        power_target: bundle.power_target,
        model_target: bundle.model_target,
        origin: bundle.origin.to_string_lossy().into_owned(),
        primary: &bundle.primary.filename,
        artifacts: bundle
            .artifacts()
            .map(|artifact| ManifestArtifact {
                filename: &artifact.filename,
                bytes: artifact.bytes.len(),
                provenance: &artifact.provenance,
                dependencies: &artifact.dependencies,
                required_code_models: &artifact.required_code_models,
                current_scalings: &artifact.current_scalings,
            })
            .collect(),
        normalization: &bundle.normalization,
        required_code_models: bundle.required_code_models(),
        device_identities: &bundle.device_identities,
        model_selections: &bundle.model_selections,
        model_bindings: &bundle.model_bindings,
        model_sweep_recipe: &bundle.model_sweep_recipe,
        initial_conditions: &bundle.initial_conditions,
        analysis_plan: &bundle.analysis_plan,
        waveforms: &bundle.waveforms,
        pwl_resistors: &bundle.pwl_resistors,
        bsim3: &bundle.bsim3,
        bsim4: &bundle.bsim4,
    }
}

fn output_path(path: &Path) -> Result<PathBuf> {
    let name = path
        .file_name()
        .context("output must name a new directory")?;
    let parent = path
        .parent()
        .filter(|parent| !parent.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."));
    let destination = parent.canonicalize()?.join(name);
    match fs::symlink_metadata(&destination) {
        Ok(_) => bail!("output already exists: {}", destination.display()),
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => Ok(destination),
        Err(error) => Err(error.into()),
    }
}

fn publish(bundle: &PreparedBundle, destination: &Path) -> Result<()> {
    let parent = destination
        .parent()
        .context("output directory has no parent")?;
    let staging = tempfile::tempdir_in(parent)?;
    let mut names = std::collections::BTreeSet::new();
    for artifact in bundle.artifacts() {
        let name = &artifact.filename;
        ensure!(
            !name.is_empty()
                && name != "."
                && name != ".."
                && name != "manifest.json"
                && !name.contains(['/', '\\', ':', '\0'])
                && names.insert(name),
            "invalid or duplicate artifact filename {name:?}"
        );
        let mut file = fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(staging.path().join(name))?;
        file.write_all(&artifact.bytes)?;
        file.sync_all()?;
    }
    let mut file = fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(staging.path().join("manifest.json"))?;
    serde_json::to_writer_pretty(&mut file, &manifest(bundle))?;
    file.write_all(b"\n")?;
    file.sync_all()?;
    drop(file);
    #[cfg(target_os = "linux")]
    rustix::fs::renameat_with(
        rustix::fs::CWD,
        staging.path(),
        rustix::fs::CWD,
        destination,
        rustix::fs::RenameFlags::NOREPLACE,
    )?;
    #[cfg(not(target_os = "linux"))]
    {
        // A normal rename rejects an occupied nonempty directory. Concurrent
        // replacement of an empty destination is outside the CLI contract.
        output_path(destination)?;
        fs::rename(staging.path(), destination)?;
    }
    // The staging path no longer exists; TempDir cleanup is harmless.
    Ok(())
}

fn main() -> Result<()> {
    let Some(invocation) = parse(std::env::args_os().skip(1))? else {
        print!("{USAGE}");
        return Ok(());
    };
    let destination = output_path(&invocation.output)?;
    let bundle = prepare(
        &invocation.request,
        &invocation.options,
        &Cancellation::default(),
    )?;
    publish(&bundle, &destination)
        .with_context(|| format!("publishing {}", destination.display()))?;
    Ok(())
}
