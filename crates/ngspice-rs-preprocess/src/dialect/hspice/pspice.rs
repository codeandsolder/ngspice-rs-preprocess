//! Compose the standalone `PSpice` physical frontend with occurrence binding.
//! Every generated row retains its original admission context and location.
use super::LoweredExpansion;
use anyhow::{Context, Result, ensure};
use model_normalize_ngspice::{
    linked_source::{RootKind, SourceDialect},
    pspice,
};
use model_preprocess_command::{Resource, WorkBudget};
use model_preprocess_simplis::source_dialect::{
    DeviceIdentity, ScopedStatement, model_mapping::ModelSelection,
};
use std::collections::BTreeSet;

fn project_identities(
    devices: Vec<model_normalize_ngspice::RenamedDevice>,
    origins: &[crate::OriginLine],
    device_identities: &mut Vec<DeviceIdentity>,
    budget: &WorkBudget,
) -> Result<()> {
    for device in devices {
        let index = device
            .input_line
            .checked_sub(1)
            .context("invalid PSpice device origin")?;
        let origin = origins.get(index).context("missing PSpice device origin")?;
        let identity = DeviceIdentity {
            source: origin.source.to_string_lossy().into_owned(),
            scope: device.scope,
            displayed: device.declared.clone(),
            declared: device.declared,
            linked: device.linked,
        };
        device_identities.push(identity.clone_with_budget(budget)?);
    }
    Ok(())
}

pub(super) fn project(
    mut input: LoweredExpansion,
    limit: usize,
    budget: &WorkBudget,
) -> Result<LoweredExpansion> {
    let dialects = input.dialects(budget)?;
    if !dialects.contains(&SourceDialect::Pspice) {
        return Ok(input);
    }
    let projected = pspice::project_rows(&input.bytes, RootKind::Deck, &dialects, budget)?;
    ensure!(
        input.state.model_target == crate::ModelTarget::PreparedSolverV1
            || projected
                .pspice_models
                .values()
                .all(|model| !model.kind.requires_prepared_solver()),
        "PSpice short-transition switches require the prepared solver target"
    );
    project_identities(
        projected.renamed,
        &input.origins,
        &mut input.device_identities,
        budget,
    )?;
    budget.charge(Resource::GeneratedNodes, input.origins.len())?;
    let source_rows = std::str::from_utf8(&input.bytes)?
        .lines()
        .collect::<Vec<_>>();
    let mut nominal_defaults = BTreeSet::new();
    for (line, physical) in projected.pspice_models {
        let index = line.checked_sub(1).context("invalid PSpice model origin")?;
        let origin = input
            .origins
            .get(index)
            .context("missing PSpice model origin")?;
        let context = *input
            .contexts
            .get(index)
            .context("missing PSpice model context")?;
        let statement = ScopedStatement {
            source: origin.source.to_string_lossy().into_owned(),
            context,
            first_line: origin.line,
            last_line: origin.last_line,
            text: source_rows
                .get(index)
                .context("missing PSpice source declaration")?
                .to_string(),
        };
        if physical.kind.has_nominal_temperature() {
            nominal_defaults.insert(index);
        }
        let mut selection = ModelSelection::from_pspice(&statement, physical, budget)?;
        selection.linked = origin.linked;
        ensure!(
            input.selections.insert(index, selection).is_none(),
            "duplicate physical selection"
        );
    }
    for (line, transfer) in projected.pspice_transfers {
        let index = line
            .checked_sub(1)
            .context("invalid PSpice transfer origin")?;
        ensure!(
            input.transfers.insert(index, transfer).is_none(),
            "duplicate projected transfer"
        );
    }
    for (line, signature) in projected.pspice_optional_ports {
        let index = line
            .checked_sub(1)
            .context("invalid PSpice optional port origin")?;
        ensure!(
            input.optional_ports.insert(index, signature).is_none(),
            "duplicate optional electrical signature"
        );
    }
    for (line, declaration) in projected.pspice_digital {
        let index = line
            .checked_sub(1)
            .context("invalid PSpice digital origin")?;
        ensure!(
            input.digital.insert(index, declaration).is_none(),
            "duplicate digital declaration"
        );
    }
    input.remap(projected.mapped, &nominal_defaults, None, limit, budget)
}
