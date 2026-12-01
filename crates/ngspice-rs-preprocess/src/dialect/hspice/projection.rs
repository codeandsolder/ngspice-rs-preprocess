//! Shared row remapping for context-qualified physical frontends. Declarations
//! carry typed identity across inserted helpers and later occurrence binding.
use super::{DialectContext, LoweredExpansion, OriginLine, SelectedModels, analysis_plan, models};
use anyhow::{Context, Result, ensure};
use model_normalize_ngspice::{
    MappedNormalization,
    linked_source::SourceDialect,
    model_card::{parse_assignments, parse_model_card},
};
use model_preprocess_command::{Resource, WorkBudget};
use std::collections::{BTreeMap, BTreeSet};

pub(super) fn nominal_temperature(
    text: &str,
    language: SourceDialect,
    budget: &WorkBudget,
) -> Result<String> {
    let mut card = parse_model_card(text, 0, &[])?;
    if card.parameters.iter().any(|field| {
        field.name.eq_ignore_ascii_case("TNOM")
            || language == SourceDialect::Hspice && field.name.eq_ignore_ascii_case("TREF")
    }) {
        return Ok(text.to_owned());
    }
    // Preserve the model dialect's implicit nominal temperature when it
    // differs from the receiving root's implicit nominal temperature.
    let assignment = if language == SourceDialect::Hspice {
        "TNOM=25"
    } else {
        "TNOM=27"
    };
    card.parameters.extend(parse_assignments(assignment)?);
    models::render(&card, &card.name, budget, |value| Ok(value.to_owned()))
}

fn projection_origin<'a>(
    line: usize,
    origins: &'a [OriginLine],
    contexts: &[DialectContext],
) -> Result<(usize, &'a OriginLine, DialectContext)> {
    let index = line
        .checked_sub(1)
        .context("invalid physical projection origin")?;
    let origin = origins
        .get(index)
        .context("missing physical projection origin")?;
    let context = *contexts
        .get(index)
        .context("missing physical projection context")?;
    Ok((index, origin, context))
}

impl LoweredExpansion {
    pub(super) fn dialects(&self, budget: &WorkBudget) -> Result<Vec<SourceDialect>> {
        budget.charge(Resource::GeneratedNodes, self.contexts.len())?;
        Ok(self
            .contexts
            .iter()
            .map(|context| context.language)
            .collect())
    }

    fn remap_model(
        &mut self,
        text: &str,
        source: (usize, &OriginLine, DialectContext),
        selections: &mut SelectedModels,
        nominal_default: bool,
        pending_models: Option<SourceDialect>,
        budget: &WorkBudget,
    ) -> Result<String> {
        let (index, origin, context) = source;
        let mut text = text.to_owned();
        if let Some(selection) = selections.remove(&index) {
            if !self.state.nominal_temperature
                && self.state.root_language == SourceDialect::Hspice
                && nominal_default
            {
                text = nominal_temperature(&text, context.language, budget)?;
            }
            self.selections.insert(self.origins.len(), selection);
        } else {
            ensure!(
                pending_models == Some(context.language),
                "{}:{}: {:?} model has no qualified occurrence-model selection",
                origin.source.display(),
                origin.line,
                context.language,
            );
        }
        Ok(text)
    }

    fn append_projected_row(
        &mut self,
        text: &str,
        origin: &OriginLine,
        context: DialectContext,
        limit: usize,
        budget: &WorkBudget,
    ) -> Result<()> {
        budget.charge(Resource::EmittedBytes, origin.source.as_os_str().len())?;
        super::append_lowered_line(
            &mut self.bytes,
            &mut self.origins,
            text,
            origin.clone(),
            limit,
            budget,
        )?;
        self.contexts.push(context);
        Ok(())
    }

    pub(super) fn remap(
        self,
        mapped: MappedNormalization,
        nominal_defaults: &BTreeSet<usize>,
        pending_models: Option<SourceDialect>,
        limit: usize,
        budget: &WorkBudget,
    ) -> Result<Self> {
        let Self {
            origins,
            contexts,
            mut selections,
            mut transfers,
            mut optional_ports,
            mut digital,
            mut waveforms,
            mut native_functions,
            device_identities,
            mut passes,
            state,
            ..
        } = self;
        passes.extend(mapped.model.passes);
        native_functions.extend(mapped.native_functions);
        let mut output = Self {
            bytes: Vec::new(),
            origins: Vec::new(),
            contexts: Vec::new(),
            selections: SelectedModels::new(),
            transfers: BTreeMap::new(),
            optional_ports: BTreeMap::new(),
            digital: BTreeMap::new(),
            waveforms: BTreeMap::new(),
            native_functions,
            device_identities,
            passes,
            state,
        };
        let text = std::str::from_utf8(&mapped.model.bytes)?;
        ensure!(
            text.lines().count() == mapped.input_lines.len(),
            "physical projection origin map mismatch"
        );
        for (text, line) in text.lines().zip(mapped.input_lines) {
            let (index, origin, context) = projection_origin(line, &origins, &contexts)?;
            let row = output.origins.len();
            let command = analysis_plan::command(text);
            let text = if command == ".MODEL" && index != 0 {
                output.remap_model(
                    text,
                    (index, origin, context),
                    &mut selections,
                    nominal_defaults.contains(&index),
                    pending_models,
                    budget,
                )?
            } else {
                text.to_owned()
            };
            if command == ".SUBCKT"
                && let Some(signature) = optional_ports.remove(&index)
            {
                output.optional_ports.insert(row, signature);
            }
            if text.starts_with("* deferred PSpice digital device ")
                && let Some(declaration) = digital.remove(&index)
            {
                output.digital.insert(row, declaration);
            }
            if transfers
                .get(&index)
                .is_some_and(|transfer| command.eq_ignore_ascii_case(&transfer.name))
            {
                output.transfers.insert(
                    row,
                    transfers
                        .remove(&index)
                        .context("missing projected transfer")?,
                );
            }
            if waveforms
                .get(&index)
                .is_some_and(|waveform| command.eq_ignore_ascii_case(&waveform.source))
            {
                output.waveforms.insert(
                    row,
                    waveforms
                        .remove(&index)
                        .context("missing projected waveform")?,
                );
            }
            output.append_projected_row(&text, origin, context, limit, budget)?;
        }
        ensure!(
            selections.is_empty()
                && transfers.is_empty()
                && optional_ports.is_empty()
                && digital.is_empty()
                && waveforms.is_empty(),
            "unconsumed physical projection metadata"
        );
        Ok(output)
    }
}
