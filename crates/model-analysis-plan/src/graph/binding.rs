//! Deck-level graph applicability and explicit consumer binding.
use super::{GraphAnalysis, GraphIntent, PostProcessIntent};
use crate::{
    AnalysisDialect, AnalysisKind, AnalysisPlan, Directive, DirectiveOrigin, Disposition,
    PlanEntry, PlanKind,
};
use anyhow::{Context, Result, ensure};
use model_preprocess_command::{Resource, WorkBudget};
use std::collections::BTreeMap;

fn root(plan: &AnalysisPlan, entry: &PlanEntry) -> bool {
    plan.kind == PlanKind::Deck
        && entry.scope.is_empty()
        && !matches!(&entry.origin, DirectiveOrigin::Generated { artifact, .. } if artifact != "deck.cir")
}

const fn graph_dialect(entry: &PlanEntry) -> bool {
    matches!(
        entry.dialect,
        AnalysisDialect::Simetrix | AnalysisDialect::Simplis
    )
}

const fn request_kind(entry: &PlanEntry) -> Option<AnalysisKind> {
    match &entry.directive {
        Directive::Analysis { analysis, .. } => Some(*analysis),
        Directive::DcSweep { .. } => Some(AnalysisKind::DcSweep),
        Directive::Transient { .. } | Directive::ScheduledTransient { .. } => {
            Some(AnalysisKind::Transient)
        }
        _ => None,
    }
}

fn requested(plan: &AnalysisPlan) -> u8 {
    plan.entries
        .iter()
        .filter(|entry| root(plan, entry))
        .filter_map(request_kind)
        .fold(0, |mask, kind| mask | GraphAnalysis::for_request(kind))
}

#[derive(Default)]
struct Link {
    coverage: u8,
    ambiguous: bool,
}

fn links(plan: &AnalysisPlan) -> BTreeMap<(AnalysisDialect, &str), Link> {
    let mut links = BTreeMap::<_, Link>::new();
    for entry in plan
        .entries
        .iter()
        .filter(|entry| root(plan, entry) && graph_dialect(entry))
    {
        if let Directive::Graph { intent } = &entry.directive
            && let Some(id) = intent.user_id()
        {
            let link = links.entry((entry.dialect, id)).or_default();
            let mask = intent.mask();
            link.ambiguous |= link.coverage & mask != 0;
            link.coverage |= mask;
        }
    }
    links
}

fn graph_disposition(intent: &GraphIntent, root: bool, requested: u8) -> Disposition {
    if !root {
        return if intent.measures() {
            Disposition::Unsupported
        } else {
            Disposition::Metadata
        };
    }
    if intent.mask() & requested == 0 {
        Disposition::Inactive
    } else if intent.measures() {
        Disposition::RequiresBinding
    } else {
        Disposition::Metadata
    }
}

fn post_disposition(
    intent: &PostProcessIntent,
    root: bool,
    requested: u8,
    dialect: AnalysisDialect,
    links: &BTreeMap<(AnalysisDialect, &str), Link>,
) -> Disposition {
    if root
        && let PostProcessIntent::ProbeMeasure { user_id, .. } = intent
        && let Some(link) = links
            .get(&(dialect, user_id.as_str()))
            .filter(|link| !link.ambiguous)
    {
        return if link.coverage & requested == 0 {
            Disposition::Inactive
        } else {
            Disposition::RequiresBinding
        };
    }
    Disposition::Unsupported
}

fn dispositions(plan: &AnalysisPlan) -> impl Iterator<Item = (usize, Disposition)> + '_ {
    let requested = requested(plan);
    let links = links(plan);
    plan.entries
        .iter()
        .enumerate()
        .filter_map(move |(index, entry)| {
            let root = root(plan, entry) && graph_dialect(entry);
            match &entry.directive {
                Directive::Graph { intent } => {
                    Some((index, graph_disposition(intent, root, requested)))
                }
                Directive::PostProcess { intent } => Some((
                    index,
                    post_disposition(intent, root, requested, entry.dialect, &links),
                )),
                _ => None,
            }
        })
}

/// Resolve graph activity after all linked analysis declarations have been captured.
/// # Errors
/// Exhausted preparation budget.
pub fn resolve(plan: &mut AnalysisPlan, budget: &WorkBudget) -> Result<()> {
    budget.charge(Resource::EvaluationSteps, plan.entries.len())?;
    let dispositions = dispositions(plan).collect::<Vec<_>>();
    budget.charge(Resource::GeneratedNodes, dispositions.len())?;
    for (index, disposition) in dispositions {
        plan.entries[index].disposition = disposition;
    }
    Ok(())
}

fn validate_entry(entry: &PlanEntry) -> Result<()> {
    match &entry.directive {
        Directive::Graph { intent } => ensure!(
            graph_dialect(entry)
                && entry.command == ".GRAPH"
                && *intent == GraphIntent::parse(&entry.statement)?,
            "invalid typed graph at {:?}",
            entry.origin
        ),
        Directive::PostProcess { intent } => ensure!(
            graph_dialect(entry)
                && entry.command == ".POST_PROCESS"
                && *intent == PostProcessIntent::parse(&entry.statement)?,
            "invalid typed post-process at {:?}",
            entry.origin
        ),
        _ => ensure!(
            !graph_dialect(entry)
                || (!matches!(entry.command.as_str(), ".GRAPH" | ".POST_PROCESS")
                    && !entry
                        .statement
                        .split_ascii_whitespace()
                        .next()
                        .is_some_and(|command| command.eq_ignore_ascii_case(".GRAPH")
                            || command.eq_ignore_ascii_case(".POST_PROCESS"))),
            "missing typed graph operation at {:?}",
            entry.origin
        ),
    }
    ensure!(
        entry.disposition != Disposition::Inactive
            || matches!(
                entry.directive,
                Directive::Graph { .. } | Directive::PostProcess { .. }
            ),
        "unqualified inactive directive at {:?}",
        entry.origin
    );
    Ok(())
}

/// Check the graph wire contract independently of execution support.
/// Unsupported scripts remain transportable, but inconsistent source intent
/// or an unjustified inactive disposition is not a valid plan.
/// # Errors
/// Malformed graph declaration or inconsistent typed source/activity metadata.
pub fn validate(plan: &AnalysisPlan) -> Result<()> {
    for entry in &plan.entries {
        validate_entry(entry)?;
    }
    for (index, expected) in dispositions(plan) {
        let entry = &plan.entries[index];
        ensure!(
            entry.disposition == expected,
            "graph activity disagrees with analysis plan at {:?}",
            entry.origin
        );
    }
    Ok(())
}

/// One source-ordered measurement bound to the curve of a particular run.
#[derive(Debug)]
pub struct BoundProbeMeasurement<'a> {
    /// Original graph declaration and source identity.
    pub graph: &'a PlanEntry,
    /// Original post-process command, including encoded measurement arguments.
    pub measurement: &'a PlanEntry,
}

/// Bind all fixed-probe commands to the unique applicable curves for one actual
/// analysis entry.
///
/// Graph IDs may be reused across disjoint analysis families.
/// Missing, disabled or inapplicable curves do not generate measurements.
/// Preserve post-process declaration order, not graph declaration order.
/// # Errors
/// Invalid or unsupported plan, non-analysis entry or exhausted work budget.
pub fn bind_probe_measurements<'a>(
    plan: &'a AnalysisPlan,
    analysis_entry: usize,
    budget: &WorkBudget,
) -> Result<Vec<BoundProbeMeasurement<'a>>> {
    budget.charge(Resource::EvaluationSteps, plan.entries.len())?;
    plan.validate_supported()?;
    let analysis = plan
        .entries
        .get(analysis_entry)
        .filter(|entry| root(plan, entry))
        .and_then(request_kind)
        .context("graph binding requires a root analysis entry")?;
    let mut graphs = BTreeMap::new();
    for entry in plan
        .entries
        .iter()
        .filter(|entry| root(plan, entry) && graph_dialect(entry))
    {
        if let Directive::Graph { intent } = &entry.directive
            && intent.applies_to(analysis)
            && let Some(id) = intent.user_id()
        {
            // Duplicate IDs on unreferenced UI graphs do not affect a numerical
            // plan. The plan validator rejects ambiguous referenced IDs.
            budget.charge(Resource::GeneratedNodes, 1)?;
            graphs.insert((entry.dialect, id), entry);
        }
    }
    let mut measurements = Vec::new();
    for entry in &plan.entries {
        if let Directive::PostProcess {
            intent: PostProcessIntent::ProbeMeasure { user_id, .. },
        } = &entry.directive
            && let Some(graph) = graphs.get(&(entry.dialect, user_id.as_str()))
        {
            budget.charge(Resource::GeneratedNodes, 1)?;
            measurements.push(BoundProbeMeasurement {
                graph,
                measurement: entry,
            });
        }
    }
    Ok(measurements)
}
