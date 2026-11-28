//! Compose the existing `SIMetrix` runtime lowering for admitted resource rows.
use super::LoweredExpansion;
use anyhow::Result;
use model_normalize_ngspice::linked_source::SourceDialect;
use model_preprocess_command::WorkBudget;
use model_translate_simplis::project_simetrix_occurrence_rows;
use std::collections::BTreeSet;

pub(super) fn project(
    input: LoweredExpansion,
    limit: usize,
    budget: &WorkBudget,
) -> Result<LoweredExpansion> {
    let dialects = input.dialects(budget)?;
    if !dialects.contains(&SourceDialect::Simetrix) {
        return Ok(input);
    }
    let mapped = project_simetrix_occurrence_rows(&input.bytes, &dialects, 25.0, budget)?;
    input.remap(
        mapped,
        &BTreeSet::new(),
        Some(SourceDialect::Pspice),
        limit,
        budget,
    )
}
