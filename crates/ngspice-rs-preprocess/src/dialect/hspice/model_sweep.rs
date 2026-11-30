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
    collections::BTreeSet,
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
        let mut targets = Vec::new();
        for target in captured_sweep_targets(plan) {
            if matches!(target, SweepTarget::ModelParameter { .. }) && !targets.contains(target) {
                budget.charge(Resource::GeneratedNodes, 1)?;
                targets.push(target.clone());
            }
        }
        if targets.is_empty() {
            return Ok(None);
        }
        let plan = plan.context("missing captured source plan")?;
        // Bound plan copying by its serialized size, which is already bounded
        // by the admitted source and the analysis capture work budget.
        budget.charge(Resource::EmittedBytes, serde_json::to_vec(plan)?.len())?;
        Ok(Some(Self {
            origin: origin.to_owned(),
            format,
            model_target,
            expansion: copy_expansion(expansion, budget)?,
            plan: plan.clone(),
            targets,
        }))
    }

    pub(super) fn bind(
        self,
        nominal: &PreparedBundle,
        budget: &WorkBudget,
    ) -> Result<ModelSweepRecipe> {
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
            let mut selected =
                nominal
                    .model_selections
                    .iter()
                    .enumerate()
                    .filter(|(_, selection)| {
                        selection.scope.is_empty()
                            && selection.card.family.eq_ignore_ascii_case(family)
                            && selection.card.name.eq_ignore_ascii_case(model)
                    });
            let (selection, declaration) = selected
                .next()
                .with_context(|| format!("unknown root source model {family} {model} in sweep"))?;
            ensure!(
                selected.next().is_none(),
                "ambiguous root source model {family} {model} in sweep"
            );
            let location = declaration
                .linked
                .context("swept model lacks admitted declaration identity")?;
            let mut rows = self
                .expansion
                .origins
                .iter()
                .enumerate()
                .filter(|(_, origin)| {
                    origin.linked == Some(location)
                        && origin.line == declaration.card.source_line
                        && origin.last_line == declaration.last_line
                });
            let (row, _) = rows.next().context("missing swept source model row")?;
            ensure!(rows.next().is_none(), "ambiguous swept source model row");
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
                nominal
                    .model_bindings
                    .iter()
                    .any(|binding| binding.selection == selection),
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
    pub fn bindings(&self) -> &[ModelSweepBinding] {
        &self.bindings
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
            !coordinates.is_empty(),
            "missing model sweep candidate coordinate"
        );
        let budget = WorkBudget::new(options.work, cancellation.clone());
        self.expansion.graph.validate()?;
        ensure!(
            self.expansion.statements.len() == self.expansion.origins.len(),
            "invalid model sweep source snapshot"
        );
        let mut expansion = copy_expansion(&self.expansion, &budget)?;
        let mut assigned = BTreeSet::new();
        for coordinate in coordinates {
            budget.charge(Resource::GeneratedNodes, 1)?;
            let binding = self
                .bindings
                .get(coordinate.binding)
                .context("invalid model sweep binding index")?;
            let (family, model, parameter) = model_name(&binding.target)?;
            ensure!(
                assigned.insert((binding.row, parameter.to_ascii_lowercase())),
                "duplicate model sweep setter"
            );
            let statement = expansion
                .statements
                .get_mut(binding.row)
                .context("invalid model sweep source row")?;
            let origin = expansion
                .origins
                .get(binding.row)
                .context("invalid model sweep origin")?;
            let location = origin
                .linked
                .context("missing model sweep declaration location")?;
            ensure!(
                location.scope == 0 && location.visit < expansion.graph.visits.len(),
                "model sweep target is not a root declaration"
            );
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
        budget.charge(
            Resource::EmittedBytes,
            serde_json::to_vec(&self.plan)?.len(),
        )?;
        let mut bundle = prepare_expansion(
            &self.origin,
            self.format,
            expansion,
            options,
            Some(self.plan.clone()),
            &budget,
        )?;
        bundle.model_target = options.model_target;
        crate::validate_bundle(&bundle, options, cancellation, &budget)?;
        Ok(bundle)
    }
}
