//! Compose the existing `LTspice` lowerer before occurrence specialization.
use super::LoweredExpansion;
use anyhow::{Context, Result, ensure};
use model_normalize_ngspice::{linked_source::SourceDialect, ltspice};
use model_preprocess_command::WorkBudget;
use model_preprocess_simplis::source_dialect::model_mapping::Device;
use std::collections::BTreeSet;

pub(super) fn project(
    mut input: LoweredExpansion,
    target: crate::ModelTarget,
    limit: usize,
    budget: &WorkBudget,
) -> Result<LoweredExpansion> {
    let dialects = input.dialects(budget)?;
    if !dialects.contains(&SourceDialect::Ltspice) {
        return Ok(input);
    }
    let projected = ltspice::project_rows(
        &input.bytes,
        &dialects,
        crate::numeric_target(target),
        budget,
    )?;
    for (line, waveform) in projected.independent_sources {
        let row = line
            .checked_sub(1)
            .context("invalid LTspice waveform origin")?;
        ensure!(
            input.independent_sources.insert(row, waveform).is_none(),
            "duplicate projected waveform"
        );
    }
    let nominal_defaults = input
        .selections
        .iter()
        .filter_map(|(&row, selection)| {
            (selection.context.language == SourceDialect::Ltspice
                && matches!(
                    selection.mapping.device,
                    Device::LtspiceDiode
                        | Device::Resistor
                        | Device::NativeCapacitor
                        | Device::NativeInductor
                ))
            .then_some(row)
        })
        .collect::<BTreeSet<_>>();
    input.remap(
        projected.mapped,
        &nominal_defaults,
        Some(SourceDialect::Pspice),
        limit,
        budget,
    )
}
