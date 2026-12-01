//! Single versioned on-disk contract for prepared electrical artifacts.
//!
//! The reader never executes or opens source provenance. It returns the same
//! typed bundle as in-memory preparation; execution belongs to the consumer.

use crate::{
    Artifact, CodeModelRuntime, InputFormat, ModelBinding, ModelBindingKind, ModelSweepRecipe,
    ModelTarget, PowerTarget, PreparedBundle, Provenance, Resource, WorkBudget,
    analysis_plan::AnalysisPlan, passive_ic::InitialConditions, pwl_resistor::PreparedPwlResistor,
    waveform::PreparedWaveform,
};
use anyhow::{Context, Result, ensure};
use model_normalize_ngspice::{NormalizationPass, conditioning::CurrentScaling};
use model_prepare_mos::HspiceMosDeck;
use model_preprocess_simplis::source_dialect::{DeviceIdentity, model_mapping::ModelSelection};
use serde::{Deserialize, Deserializer, Serialize};
use std::{
    borrow::Cow,
    collections::{BTreeMap, BTreeSet, VecDeque},
    fs::{self, File},
    io::{Read, Write},
    path::{Path, PathBuf},
};

/// The only supported prepared bundle wire version.
pub const MANIFEST_VERSION: u32 = 22;
const MANIFEST: &str = "manifest.json";

// A nullable field is mandatory on the wire, even when its value is null.
fn required<'de, D: Deserializer<'de>, T: Deserialize<'de>>(input: D) -> Result<T, D::Error> {
    T::deserialize(input)
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Manifest<'a> {
    version: u32,
    input_format: InputFormat,
    power_target: PowerTarget,
    model_target: ModelTarget,
    origin: String,
    primary: Cow<'a, str>,
    artifacts: Vec<ManifestArtifact<'a>>,
    normalization: Cow<'a, [NormalizationPass]>,
    required_code_models: Vec<CodeModelRuntime>,
    device_identities: Cow<'a, [DeviceIdentity]>,
    #[serde(deserialize_with = "required")]
    root_program_id: Cow<'a, Option<String>>,
    scope_bindings: Cow<'a, [model_preprocess_simplis::LinkedScopeBinding]>,
    device_bindings: Cow<'a, [crate::SourceDeviceBinding]>,
    model_selections: Cow<'a, [ModelSelection]>,
    model_bindings: Cow<'a, [ModelBinding]>,
    #[serde(deserialize_with = "required")]
    model_sweep_recipe: Cow<'a, Option<Box<ModelSweepRecipe>>>,
    #[serde(deserialize_with = "required")]
    initial_conditions: Cow<'a, Option<InitialConditions>>,
    #[serde(deserialize_with = "required")]
    analysis_plan: Cow<'a, Option<AnalysisPlan>>,
    waveforms: Cow<'a, [PreparedWaveform]>,
    pwl_resistors: Cow<'a, [PreparedPwlResistor]>,
    bsim3: Cow<'a, HspiceMosDeck>,
    bsim4: Cow<'a, HspiceMosDeck>,
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct ManifestArtifact<'a> {
    filename: Cow<'a, str>,
    bytes: usize,
    provenance: Cow<'a, Provenance>,
    dependencies: Cow<'a, [String]>,
    required_code_models: Cow<'a, [CodeModelRuntime]>,
    current_scalings: Cow<'a, [CurrentScaling]>,
}

impl<'a> Manifest<'a> {
    fn from_bundle(bundle: &'a PreparedBundle) -> Self {
        Self {
            version: MANIFEST_VERSION,
            input_format: bundle.format,
            power_target: bundle.power_target,
            model_target: bundle.model_target,
            origin: bundle.origin.to_string_lossy().into_owned(),
            primary: Cow::Borrowed(&bundle.primary.filename),
            artifacts: bundle
                .artifacts()
                .map(ManifestArtifact::from_artifact)
                .collect(),
            normalization: Cow::Borrowed(&bundle.normalization),
            required_code_models: bundle.required_code_models(),
            device_identities: Cow::Borrowed(&bundle.device_identities),
            root_program_id: Cow::Borrowed(&bundle.root_program_id),
            scope_bindings: Cow::Borrowed(&bundle.scope_bindings),
            device_bindings: Cow::Borrowed(&bundle.device_bindings),
            model_selections: Cow::Borrowed(&bundle.model_selections),
            model_bindings: Cow::Borrowed(&bundle.model_bindings),
            model_sweep_recipe: Cow::Borrowed(&bundle.model_sweep_recipe),
            initial_conditions: Cow::Borrowed(&bundle.initial_conditions),
            analysis_plan: Cow::Borrowed(&bundle.analysis_plan),
            waveforms: Cow::Borrowed(&bundle.waveforms),
            pwl_resistors: Cow::Borrowed(&bundle.pwl_resistors),
            bsim3: Cow::Borrowed(&bundle.bsim3),
            bsim4: Cow::Borrowed(&bundle.bsim4),
        }
    }

    fn load(self, directory: &Directory, budget: &WorkBudget) -> Result<PreparedBundle> {
        let root = self.validate()?;
        let mut artifacts = self.artifacts;
        let primary = artifacts.remove(root).load(directory, budget)?;
        let companions = artifacts
            .into_iter()
            .map(|artifact| artifact.load(directory, budget))
            .collect::<Result<Vec<_>>>()?;
        let bundle = PreparedBundle {
            format: self.input_format,
            power_target: self.power_target,
            model_target: self.model_target,
            origin: PathBuf::from(self.origin),
            primary,
            companions,
            normalization: self.normalization.into_owned(),
            device_identities: self.device_identities.into_owned(),
            root_program_id: self.root_program_id.into_owned(),
            scope_bindings: self.scope_bindings.into_owned(),
            device_bindings: self.device_bindings.into_owned(),
            model_selections: self.model_selections.into_owned(),
            model_bindings: self.model_bindings.into_owned(),
            model_sweep_recipe: self.model_sweep_recipe.into_owned(),
            initial_conditions: self.initial_conditions.into_owned(),
            analysis_plan: self.analysis_plan.into_owned(),
            waveforms: self.waveforms.into_owned(),
            pwl_resistors: self.pwl_resistors.into_owned(),
            bsim3: self.bsim3.into_owned(),
            bsim4: self.bsim4.into_owned(),
        };
        for artifact in bundle.artifacts() {
            validate_provenance(artifact)?;
        }
        crate::validate_electrical_declarations(&bundle, budget)?;
        Ok(bundle)
    }

    fn validate(&self) -> Result<usize> {
        ensure!(
            self.version == MANIFEST_VERSION,
            "unsupported prepared bundle version {}",
            self.version
        );
        ensure!(!self.origin.is_empty(), "missing bundle source origin");
        if let Some(plan) = self.analysis_plan.as_ref() {
            model_analysis_plan::graph::validate(plan)?;
            model_analysis_plan::retention::validate(plan)?;
        }
        for identity in self.device_identities.iter() {
            identity.validate()?;
        }
        ensure!(
            self.root_program_id.is_some() == (self.input_format == InputFormat::SimetrixDeck),
            "missing or unexpected root source program"
        );
        let programs = self
            .artifacts
            .iter()
            .filter_map(|artifact| match artifact.provenance.as_ref() {
                Provenance::Generated { source_id, .. } => source_id.as_deref(),
                Provenance::Native { .. } => None,
            })
            .collect::<BTreeSet<_>>();
        let mut names = BTreeSet::new();
        for binding in self.scope_bindings.iter() {
            ensure!(
                self.root_program_id.is_some()
                    && !binding.program_id.is_empty()
                    && !binding.definition_id.is_empty()
                    && !binding.emitted.is_empty()
                    && names.insert(binding.emitted.to_ascii_uppercase()),
                "invalid or duplicate emitted source scope {}",
                binding.emitted
            );
            ensure!(
                programs.contains(binding.program_id.as_str()),
                "missing generated source scope program {}",
                binding.program_id
            );
        }
        let primary = self
            .artifacts
            .iter()
            .position(|artifact| artifact.filename == self.primary)
            .context("missing primary artifact")?;
        validate_graph(&self.artifacts, primary)?;
        let runtimes = self
            .artifacts
            .iter()
            .flat_map(|artifact| artifact.required_code_models.iter().copied())
            .collect::<BTreeSet<_>>();
        ensure!(
            self.required_code_models.iter().copied().eq(runtimes),
            "inconsistent required code models"
        );
        for binding in self.model_bindings.iter() {
            ensure!(
                binding.selection < self.model_selections.len() && !binding.alias.is_empty(),
                "invalid model binding identity"
            );
            ensure!(
                match binding.kind {
                    ModelBindingKind::PreparedBsim3 =>
                        self.bsim3.models.contains_key(&binding.alias),
                    ModelBindingKind::PreparedBsim4 =>
                        self.bsim4.models.contains_key(&binding.alias),
                    ModelBindingKind::Native | ModelBindingKind::ProjectedMos => true,
                },
                "missing prepared model binding {}",
                binding.alias
            );
        }
        if let Some(recipe) = self.model_sweep_recipe.as_ref() {
            ensure!(
                recipe
                    .bindings()
                    .iter()
                    .all(|binding| binding.selection < self.model_selections.len()),
                "invalid model sweep binding identity"
            );
        }
        Ok(primary)
    }
}

impl<'a> ManifestArtifact<'a> {
    fn from_artifact(artifact: &'a Artifact) -> Self {
        Self {
            filename: Cow::Borrowed(&artifact.filename),
            bytes: artifact.bytes.len(),
            provenance: Cow::Borrowed(&artifact.provenance),
            dependencies: Cow::Borrowed(&artifact.dependencies),
            required_code_models: Cow::Borrowed(&artifact.required_code_models),
            current_scalings: Cow::Borrowed(&artifact.current_scalings),
        }
    }

    fn source_id(&self) -> Option<&str> {
        match self.provenance.as_ref() {
            Provenance::Generated { source_id, .. } => source_id.as_deref(),
            Provenance::Native { .. } => None,
        }
    }

    fn load(self, directory: &Directory, budget: &WorkBudget) -> Result<Artifact> {
        let bytes = read_file(directory, &self.filename, Some(self.bytes), budget)?;
        Ok(Artifact {
            filename: self.filename.into_owned(),
            bytes,
            provenance: self.provenance.into_owned(),
            dependencies: self.dependencies.into_owned(),
            required_code_models: self.required_code_models.into_owned(),
            current_scalings: self.current_scalings.into_owned(),
        })
    }
}

fn portable_name(name: &str) -> bool {
    !name.is_empty()
        && !name.eq_ignore_ascii_case(MANIFEST)
        && !name.ends_with('.')
        && name
            .bytes()
            .all(|byte| byte.is_ascii_alphanumeric() || matches!(byte, b'.' | b'-' | b'_'))
        && !windows_device(name)
}

fn windows_device(name: &str) -> bool {
    let stem = name
        .split('.')
        .next()
        .unwrap_or_default()
        .trim_end()
        .to_ascii_uppercase();
    matches!(stem.as_str(), "CON" | "PRN" | "AUX" | "NUL")
        || ["COM", "LPT"].iter().any(|prefix| {
            stem.strip_prefix(prefix).is_some_and(|suffix| {
                matches!(suffix, "1" | "2" | "3" | "4" | "5" | "6" | "7" | "8" | "9")
            })
        })
}

fn validate_graph(artifacts: &[ManifestArtifact<'_>], primary: usize) -> Result<()> {
    let mut names = BTreeSet::new();
    let mut identities = BTreeMap::new();
    for (index, artifact) in artifacts.iter().enumerate() {
        ensure!(
            portable_name(&artifact.filename)
                && names.insert(artifact.filename.to_ascii_lowercase()),
            "invalid or duplicate artifact filename {:?}",
            artifact.filename
        );
        if let Some(id) = artifact.source_id() {
            ensure!(
                !id.is_empty() && identities.insert(id, index).is_none(),
                "invalid or duplicate artifact source identity"
            );
        }
        ensure!(
            artifact
                .required_code_models
                .iter()
                .copied()
                .collect::<BTreeSet<_>>()
                .len()
                == artifact.required_code_models.len(),
            "duplicate artifact runtime"
        );
        for scaling in artifact.current_scalings.iter() {
            ensure!(
                scaling.factor.is_finite()
                    && scaling.factor > 0.
                    && !scaling.capacitor.is_empty()
                    && !scaling.voltage_branches.is_empty(),
                "invalid current-coordinate scaling"
            );
        }
    }
    let edges = artifacts
        .iter()
        .map(|artifact| {
            let mut unique = BTreeSet::new();
            artifact
                .dependencies
                .iter()
                .map(|id| {
                    ensure!(unique.insert(id), "duplicate artifact dependency {id:?}");
                    identities
                        .get(id.as_str())
                        .copied()
                        .with_context(|| format!("unresolved artifact dependency {id:?}"))
                })
                .collect::<Result<Vec<_>>>()
        })
        .collect::<Result<Vec<_>>>()?;
    let mut incoming = vec![0_usize; artifacts.len()];
    for target in edges.iter().flatten() {
        incoming[*target] = incoming[*target]
            .checked_add(1)
            .context("artifact dependency count overflow")?;
    }
    // Every companion must be reachable from the primary. With a single
    // initial root, Kahn traversal detects both cycles and detached graphs.
    let mut ready = VecDeque::from([primary]);
    ensure!(
        incoming[primary] == 0,
        "primary artifact has incoming dependency"
    );
    let mut visited = 0;
    while let Some(index) = ready.pop_front() {
        visited += 1;
        for &target in &edges[index] {
            incoming[target] -= 1;
            if incoming[target] == 0 {
                ready.push_back(target);
            }
        }
    }
    ensure!(
        visited == artifacts.len(),
        "cyclic or disconnected artifact dependency graph"
    );
    Ok(())
}

fn validate_provenance(artifact: &Artifact) -> Result<()> {
    match &artifact.provenance {
        Provenance::Native {
            lines,
            source_graph,
        } => {
            ensure!(
                lines.len()
                    == artifact
                        .bytes
                        .split_inclusive(|byte| *byte == b'\n')
                        .count(),
                "inconsistent native artifact line map"
            );
            if let Some(graph) = source_graph {
                graph.validate()?;
            }
            for line in lines {
                ensure!(
                    !line.source.as_os_str().is_empty()
                        && line.last_line >= line.line
                        && (line.line != 0 || line.last_line == 0),
                    "invalid artifact source span"
                );
                if let Some(linked) = line.linked {
                    let graph = source_graph
                        .as_ref()
                        .context("linked origin without source graph")?;
                    ensure!(
                        linked.visit < graph.visits.len() && linked.scope < graph.scopes.len(),
                        "invalid linked artifact origin"
                    );
                }
            }
        }
        Provenance::Generated { sources, .. } => {
            ensure!(
                sources.iter().all(|source| !source.is_empty()),
                "invalid generated artifact source origin"
            );
        }
    }
    Ok(())
}

/// Check the prepared artifact graph and origin metadata before publication.
///
/// # Errors
/// Invalid artifact identity, dependency, runtime or provenance.
pub fn validate(bundle: &PreparedBundle) -> Result<()> {
    Manifest::from_bundle(bundle).validate()?;
    for artifact in bundle.artifacts() {
        validate_provenance(artifact)?;
    }
    crate::retention_binding::validate(bundle, &WorkBudget::default())
}

/// Write the current typed manifest without cloning large preparation recipes.
///
/// # Errors
/// Serialization or output failure.
pub fn write_manifest(bundle: &PreparedBundle, writer: impl Write) -> Result<()> {
    Ok(serde_json::to_writer_pretty(
        writer,
        &Manifest::from_bundle(bundle),
    )?)
}

struct Directory {
    #[cfg(unix)]
    handle: File,
    #[cfg(not(unix))]
    path: PathBuf,
}

impl Directory {
    fn open(path: &Path) -> Result<Self> {
        ensure!(
            fs::symlink_metadata(path)?.is_dir(),
            "bundle root is not a regular directory"
        );
        #[cfg(unix)]
        {
            use rustix::fs::{Mode, OFlags, open};
            let handle = open(
                path,
                OFlags::RDONLY | OFlags::DIRECTORY | OFlags::NOFOLLOW | OFlags::CLOEXEC,
                Mode::empty(),
            )?;
            Ok(Self {
                handle: File::from(handle),
            })
        }
        #[cfg(not(unix))]
        {
            Ok(Self {
                path: path.to_path_buf(),
            })
        }
    }

    fn regular(&self, name: &str) -> Result<File> {
        #[cfg(unix)]
        let file = {
            use rustix::fs::{Mode, OFlags, openat};
            File::from(openat(
                &self.handle,
                name,
                OFlags::RDONLY | OFlags::NOFOLLOW | OFlags::NONBLOCK | OFlags::CLOEXEC,
                Mode::empty(),
            )?)
        };
        #[cfg(not(unix))]
        let file = {
            let path = self.path.join(name);
            ensure!(
                fs::symlink_metadata(&path)?.is_file(),
                "not a regular bundle file {name:?}"
            );
            File::open(path)?
        };
        ensure!(
            file.metadata()?.is_file(),
            "not a regular bundle file {name:?}"
        );
        Ok(file)
    }
}

fn read_file(
    directory: &Directory,
    name: &str,
    expected: Option<usize>,
    budget: &WorkBudget,
) -> Result<Vec<u8>> {
    budget.charge(Resource::Sources, 1)?;
    let file = directory
        .regular(name)
        .with_context(|| format!("open bundle file {name:?}"))?;
    let length = usize::try_from(file.metadata()?.len())?;
    ensure!(
        expected.is_none_or(|value| value == length),
        "bundle file length mismatch {name:?}"
    );
    budget.charge(Resource::InputBytes, length)?;
    budget.charge(Resource::AdmittedBytes, length)?;
    budget.charge(Resource::ScannedBytes, length)?;
    let limit = u64::try_from(length)?
        .checked_add(1)
        .context("bundle file size overflow")?;
    let mut bytes = Vec::new();
    file.take(limit).read_to_end(&mut bytes)?;
    ensure!(
        bytes.len() == length,
        "bundle file changed length while reading {name:?}"
    );
    budget.check()?;
    Ok(bytes)
}

/// Load the current version of a prepared bundle under caller-supplied
/// cumulative input, retained-byte and resource limits.
///
/// # Errors
/// Invalid schema, artifact graph, metadata, length, filesystem entry or
/// exhausted resource budget.
pub fn read_bundle(path: &Path, budget: &WorkBudget) -> Result<PreparedBundle> {
    let directory = Directory::open(path)?;
    let bytes = read_file(&directory, MANIFEST, None, budget)?;
    let manifest: Manifest<'_> =
        serde_json::from_slice(&bytes).context("invalid prepared bundle manifest")?;
    budget.charge(Resource::GeneratedNodes, manifest.artifacts.len())?;
    manifest.load(&directory, budget)
}
