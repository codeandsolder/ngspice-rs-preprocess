//! Candidate preparation for source model-parameter axes. Electrical model
//! aliases are outputs, never the input language of a sweep.
use super::{LinkedExpansion, captured_sweep_targets, prepare_expansion};
use crate::{
    Cancellation, InputFormat, ModelTarget, Options, PreparedBundle, Resource, WorkBudget,
    analysis_plan::{AnalysisPlan, sweep::SweepTarget},
};
use anyhow::{Context, Result, ensure};
use model_normalize_ngspice::model_card::{parse_model_card, set_numeric_model_parameter};
use serde::{Deserialize, Serialize};
use std::{
    collections::{BTreeMap, BTreeSet},
    io::{self, Write},
    path::{Path, PathBuf},
};

/// Model-parameter axis bound to an original source declaration.
#[derive(Clone, Debug, Eq, PartialEq, Serialize, Deserialize)]
pub struct ModelSweepBinding {
    /// Source analysis target, before model lowering.
    pub target: SweepTarget,
    /// Index into the nominal bundle's model selection table.
    pub selection: usize,
    /// Index into the retained admitted logical source snapshot.
    row: usize,
    /// Source positional-value fields, if present.
    positional: Vec<String>,
}

/// One candidate coordinate using an index in the recipe's binding table.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct ModelSweepCoordinate {
    /// Index into `ModelSweepRecipe::bindings()`.
    pub binding: usize,
    /// Source parameter value, not an emitted native coefficient.
    pub value: f64,
}

/// Immutable admitted-source snapshot for mixed-deck model sweeps.
///
/// The snapshot does not contain an admission command or reread source files.
/// A candidate runs the same model selection, lowering and occurrence binder
/// as the nominal deck. The consumer schedules analyses using the original
/// plan and uses the returned bundle only as that candidate's electrical
/// preparation. It must not mutate generated aliases in place.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ModelSweepRecipe {
    origin: PathBuf,
    format: InputFormat,
    model_target: ModelTarget,
    expansion: LinkedExpansion,
    plan: AnalysisPlan,
    bindings: Vec<ModelSweepBinding>,
}

fn copy_expansion(input: &LinkedExpansion, budget: &WorkBudget) -> Result<LinkedExpansion> {
    // All dynamic snapshot fields are charged before copying.
    budget.charge(
        Resource::GeneratedNodes,
        input.statements.len().saturating_add(input.origins.len()),
    )?;
    for statement in &input.statements {
        budget.charge(
            Resource::EmittedBytes,
            statement.text.len().saturating_add(statement.source.len()),
        )?;
    }
    for origin in &input.origins {
        budget.charge(Resource::EmittedBytes, origin.source.as_os_str().len())?;
    }
    budget.charge(
        Resource::GeneratedNodes,
        input
            .graph
            .visits
            .len()
            .saturating_add(input.graph.scopes.len()),
    )?;
    for visit in &input.graph.visits {
        budget.charge(
            Resource::EmittedBytes,
            visit
                .path
                .as_os_str()
                .len()
                .saturating_add(visit.section.as_ref().map_or(0, String::len)),
        )?;
    }
    for scope in &input.graph.scopes {
        budget.charge(
            Resource::EmittedBytes,
            scope.name.as_ref().map_or(0, String::len).saturating_add(
                scope
                    .declaration
                    .as_ref()
                    .map_or(0, |origin| origin.path.as_os_str().len()),
            ),
        )?;
    }
    budget.charge(Resource::GeneratedNodes, input.graph.data_sources.len())?;
    for data in &input.graph.data_sources {
        budget.charge(
            Resource::EmittedBytes,
            data.path
                .as_os_str()
                .len()
                .saturating_add(data.reference.path.as_os_str().len()),
        )?;
    }
    for source in &input.sources {
        budget.charge(Resource::EmittedBytes, source.len())?;
    }
    Ok(input.clone())
}

fn model_name(target: &SweepTarget) -> Result<(&str, &str, &str)> {
    let SweepTarget::ModelParameter {
        family: Some(family),
        model,
        parameter,
    } = target
    else {
        anyhow::bail!("mixed model sweep requires an explicit source model family")
    };
    Ok((family, model, parameter))
}

type TargetKey = [String; 3];

fn target_key(target: &SweepTarget) -> Result<TargetKey> {
    Ok(<[&str; 3]>::from(model_name(target)?).map(str::to_ascii_uppercase))
}

fn targets(plan: Option<&AnalysisPlan>, budget: &WorkBudget) -> Result<Vec<SweepTarget>> {
    let mut keys = BTreeSet::new();
    let mut targets = Vec::new();
    for target in captured_sweep_targets(plan) {
        if matches!(target, SweepTarget::ModelParameter { .. }) {
            budget.charge(Resource::EvaluationSteps, 1)?;
            let key = target_key(target)?;
            budget.charge(Resource::EmittedBytes, key.iter().map(String::len).sum())?;
            if keys.insert(key) {
                budget.charge(Resource::GeneratedNodes, 1)?;
                targets.push(target.clone());
            }
        }
    }
    Ok(targets)
}

// Measure the existing bounded analysis plan without allocating a second
// serialized copy of it for each candidate.
#[derive(Default)]
struct ByteCount(usize);

impl Write for ByteCount {
    fn write(&mut self, data: &[u8]) -> io::Result<usize> {
        self.0 = self
            .0
            .checked_add(data.len())
            .ok_or_else(|| io::Error::other("analysis plan size overflow"))?;
        Ok(data.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

fn copy_plan(plan: &AnalysisPlan, budget: &WorkBudget) -> Result<AnalysisPlan> {
    budget.charge(Resource::GeneratedNodes, plan.entries.len())?;
    let mut count = ByteCount::default();
    serde_json::to_writer(&mut count, plan)?;
    budget.charge(Resource::EmittedBytes, count.0)?;
    Ok(plan.clone())
}

/// The row index is derived from original declaration location, never
/// from the generated native model alias.
type LocationKey = (usize, usize, usize, usize);

fn location_key(origin: &crate::OriginLine) -> Result<LocationKey> {
    let location = origin
        .linked
        .context("missing admitted source row location")?;
    Ok((
        location.visit,
        location.scope,
        origin.line,
        origin.last_line,
    ))
}

fn root_model_rows(
    expansion: &LinkedExpansion,
    budget: &WorkBudget,
) -> Result<BTreeMap<LocationKey, usize>> {
    let mut rows = BTreeMap::new();
    let mut depth = 0usize;
    for (row, (statement, origin)) in expansion
        .statements
        .iter()
        .zip(&expansion.origins)
        .enumerate()
        .skip(1)
    {
        budget.charge(Resource::Statements, 1)?;
        budget.charge(Resource::ScannedBytes, statement.text.len())?;
        match super::analysis_plan::command(&statement.text).as_str() {
            ".SUBCKT" => {
                depth += 1;
                budget.check_depth(depth)?;
            }
            ".ENDS" => {
                depth = depth
                    .checked_sub(1)
                    .context("unmatched source subcircuit")?;
            }
            ".MODEL" if depth == 0 => {
                let key = location_key(origin)?;
                ensure!(
                    key.1 == 0,
                    "root model declaration has non-root source identity"
                );
                budget.charge(Resource::GeneratedNodes, 1)?;
                ensure!(
                    rows.insert(key, row).is_none(),
                    "ambiguous root model source row"
                );
            }
            _ => {}
        }
    }
    ensure!(depth == 0, "unclosed source subcircuit");
    Ok(rows)
}

pub(super) struct RecipeInput {
    origin: PathBuf,
    format: InputFormat,
    model_target: ModelTarget,
    expansion: LinkedExpansion,
    plan: AnalysisPlan,
    targets: Vec<SweepTarget>,
}

impl RecipeInput {
    pub(super) fn capture(
        origin: &Path,
        format: InputFormat,
        expansion: &LinkedExpansion,
        plan: Option<&AnalysisPlan>,
        model_target: ModelTarget,
        budget: &WorkBudget,
    ) -> Result<Option<Self>> {
        let targets = targets(plan, budget)?;
        if targets.is_empty() {
            return Ok(None);
        }
        let plan = plan.context("missing captured source plan")?;
        Ok(Some(Self {
            origin: origin.to_owned(),
            format,
            model_target,
            expansion: copy_expansion(expansion, budget)?,
            plan: copy_plan(plan, budget)?,
            targets,
        }))
    }

    pub(super) fn bind(
        self,
        nominal: &PreparedBundle,
        budget: &WorkBudget,
    ) -> Result<ModelSweepRecipe> {
        let mut selected = BTreeMap::new();
        for (index, declaration) in nominal.model_selections.iter().enumerate() {
            if declaration.scope.is_empty() {
                let key = [
                    declaration.card.family.to_ascii_uppercase(),
                    declaration.card.name.to_ascii_uppercase(),
                ];
                budget.charge(Resource::EmittedBytes, key.iter().map(String::len).sum())?;
                budget.charge(Resource::GeneratedNodes, 1)?;
                ensure!(
                    selected.insert(key, (index, declaration)).is_none(),
                    "ambiguous root source model declaration"
                );
            }
        }
        let rows = root_model_rows(&self.expansion, budget)?;
        budget.charge(Resource::GeneratedNodes, nominal.model_bindings.len())?;
        let bound = nominal
            .model_bindings
            .iter()
            .map(|binding| binding.selection)
            .collect::<BTreeSet<_>>();
        let mut bindings = Vec::new();
        for target in self.targets {
            let (family, model, parameter) = model_name(&target)?;
            ensure!(
                parameter
                    .bytes()
                    .all(|byte| byte.is_ascii_alphanumeric() || byte == b'_')
                    && !parameter.is_empty(),
                "invalid model sweep parameter {parameter:?}"
            );
            let [family_key, model_key, _] = target_key(&target)?;
            let &(selection, declaration) = selected
                .get(&[family_key, model_key])
                .with_context(|| format!("unknown root source model {family} {model} in sweep"))?;
            let location = declaration
                .linked
                .context("swept model lacks admitted declaration identity")?;
            let row = *rows
                .get(&(
                    location.visit,
                    location.scope,
                    declaration.card.source_line,
                    declaration.last_line,
                ))
                .context("missing swept source model row")?;
            let statement = &self.expansion.statements[row].text;
            let positional = declaration
                .card
                .parameters
                .iter()
                .filter(|field| !field.span.explicit_equals && field.expression.is_some())
                .map(|field| field.name.clone())
                .collect::<Vec<_>>();
            let names = positional.iter().map(String::as_str).collect::<Vec<_>>();
            let card = parse_model_card(statement, declaration.card.source_line, &names)?;
            ensure!(
                card.name.eq_ignore_ascii_case(model) && card.family.eq_ignore_ascii_case(family),
                "swept source model identity changed during projection"
            );
            // Qualify the setter syntax without changing nominal coefficients.
            if let Some(field) = card
                .parameters
                .iter()
                .rev()
                .find(|field| field.name.eq_ignore_ascii_case(parameter))
            {
                ensure!(
                    field.expression.is_some(),
                    "cannot sweep a bare model flag {parameter}"
                );
            }
            ensure!(
                bound.contains(&selection),
                "swept source model {model} has no bound declaration"
            );
            budget.charge(Resource::GeneratedNodes, 1)?;
            bindings.push(ModelSweepBinding {
                target,
                selection,
                row,
                positional,
            });
        }
        Ok(ModelSweepRecipe {
            origin: self.origin,
            format: self.format,
            model_target: self.model_target,
            expansion: self.expansion,
            plan: self.plan,
            bindings,
        })
    }
}

impl ModelSweepRecipe {
    /// Bound source targets in analysis declaration order.
    #[must_use = "the ordered bindings identify candidate coordinates"]
    pub fn bindings(&self) -> &[ModelSweepBinding] {
        &self.bindings
    }

    /// Find a source model target, ignoring the source language's identifier
    /// case. Multiple analysis declarations can share the same binding.
    #[must_use = "the binding index identifies the source coordinate"]
    pub fn binding_index(&self, target: &SweepTarget) -> Option<usize> {
        let (family, model, parameter) = model_name(target).ok()?;
        self.bindings.iter().position(|binding| {
            model_name(&binding.target).is_ok_and(|(f, m, p)| {
                f.eq_ignore_ascii_case(family)
                    && m.eq_ignore_ascii_case(model)
                    && p.eq_ignore_ascii_case(parameter)
            })
        })
    }

    fn validate_snapshot(&self, budget: &WorkBudget) -> Result<BTreeSet<usize>> {
        ensure!(
            matches!(
                self.format,
                InputFormat::PspiceDeck | InputFormat::LtspiceDeck | InputFormat::LtspiceSchematic
            ),
            "invalid mixed model sweep source format"
        );
        let language = self.expansion.context.language;
        let dialect = match language {
            model_normalize_ngspice::linked_source::SourceDialect::Pspice => {
                crate::analysis_plan::AnalysisDialect::Pspice
            }
            model_normalize_ngspice::linked_source::SourceDialect::Ltspice => {
                crate::analysis_plan::AnalysisDialect::Ltspice
            }
            _ => anyhow::bail!("invalid mixed model sweep source dialect"),
        };
        ensure!(
            self.plan.dialect == dialect && self.plan.kind == crate::analysis_plan::PlanKind::Deck,
            "model sweep source plan identity mismatch"
        );
        self.expansion.graph.validate()?;
        ensure!(
            !self.expansion.statements.is_empty()
                && self.expansion.statements.len() == self.expansion.origins.len(),
            "invalid model sweep source snapshot"
        );
        ensure!(
            self.expansion.statements[0].context == self.expansion.context,
            "model sweep title context mismatch"
        );
        for (statement, origin) in self
            .expansion
            .statements
            .iter()
            .zip(&self.expansion.origins)
        {
            budget.charge(Resource::EvaluationSteps, 1)?;
            let location = origin.linked.context("missing source row location")?;
            let visit = self
                .expansion
                .graph
                .visits
                .get(location.visit)
                .context("invalid source row visit")?;
            ensure!(
                location.scope < self.expansion.graph.scopes.len()
                    && statement.context.language == visit.dialect
                    && statement.context.separator == visit.separator
                    && statement.source == crate::display_path(&origin.source)
                    && statement.first_line == origin.line
                    && statement.last_line == origin.last_line
                    && origin.last_line >= origin.line,
                "model sweep source row provenance mismatch"
            );
        }
        let expected = targets(Some(&self.plan), budget)?
            .iter()
            .map(target_key)
            .collect::<Result<BTreeSet<_>>>()?;
        let actual = self
            .bindings
            .iter()
            .map(|binding| target_key(&binding.target))
            .collect::<Result<BTreeSet<_>>>()?;
        ensure!(
            !expected.is_empty() && expected == actual && actual.len() == self.bindings.len(),
            "model sweep binding table does not match the source plan"
        );
        Ok(root_model_rows(&self.expansion, budget)?
            .into_values()
            .collect())
    }

    /// Prepare a model candidate from the admitted snapshot.
    ///
    /// Coordinates may select a subset of the recipe's axes (separate analyses
    /// may have different axes). The same declaration/field cannot be assigned
    /// twice in a candidate. The original source plan is retained; the caller
    /// owns sweep scheduling and must solve only the selected candidate.
    ///
    /// # Errors
    /// Invalid coordinate, incompatible preparation capability, unsupported
    /// candidate physical model, cancelled or exhausted work budget.
    pub fn prepare_candidate(
        &self,
        coordinates: &[ModelSweepCoordinate],
        options: &Options,
        cancellation: &Cancellation,
    ) -> Result<PreparedBundle> {
        ensure!(
            options.model_target == self.model_target,
            "model sweep candidate changes consumer model capability"
        );
        ensure!(
            options.power_target == crate::PowerTarget::NativeNgspice,
            "mixed model sweep requires native power contract"
        );
        ensure!(
            options.device_config.is_none() && options.statistical_sample.is_none(),
            "SIMetrix-only configuration is not valid for this source sweep"
        );
        ensure!(
            !coordinates.is_empty(),
            "missing model sweep candidate coordinate"
        );
        let budget = WorkBudget::new(options.work, cancellation.clone());
        // Snapshot metadata was serialized alongside the electrical artifact.
        // Validate it before interpreting any candidate binding.
        let mut expansion = copy_expansion(&self.expansion, &budget)?;
        let root_rows = self.validate_snapshot(&budget)?;
        let mut assigned = BTreeSet::new();
        for coordinate in coordinates {
            budget.charge(Resource::GeneratedNodes, 1)?;
            let binding = self
                .bindings
                .get(coordinate.binding)
                .context("invalid model sweep binding index")?;
            let (family, model, parameter) = model_name(&binding.target)?;
            ensure!(
                root_rows.contains(&binding.row),
                "model sweep target is not a root model declaration"
            );
            ensure!(
                assigned.insert((binding.row, parameter.to_ascii_lowercase())),
                "duplicate model sweep setter"
            );
            let statement = expansion
                .statements
                .get_mut(binding.row)
                .context("invalid model sweep source row")?;
            let names = binding
                .positional
                .iter()
                .map(String::as_str)
                .collect::<Vec<_>>();
            budget.charge(Resource::ScannedBytes, statement.text.len())?;
            let card = parse_model_card(&statement.text, statement.first_line, &names)?;
            ensure!(
                card.name.eq_ignore_ascii_case(model) && card.family.eq_ignore_ascii_case(family),
                "model sweep declaration identity mismatch"
            );
            let updated =
                set_numeric_model_parameter(&statement.text, parameter, coordinate.value, &names)?;
            budget.charge(Resource::EmittedBytes, updated.len())?;
            statement.text = updated;
        }
        let mut bundle = prepare_expansion(
            &self.origin,
            self.format,
            expansion,
            options,
            Some(copy_plan(&self.plan, &budget)?),
            &budget,
        )?;
        bundle.model_target = options.model_target;
        crate::validate_bundle(&bundle, options, cancellation, &budget)?;
        Ok(bundle)
    }
}
