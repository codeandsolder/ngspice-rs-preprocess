//! Compose the existing `SIMetrix` runtime lowering for admitted resource rows.
use super::{LoweredExpansion, models};
use anyhow::{Context, Result, ensure};
use model_normalize_ngspice::{
    linked_source::SourceDialect,
    model_card::{ModelCard, parse_model_card, parse_spice_constant},
};
use model_preprocess_command::{Resource, WorkBudget};
use model_preprocess_simplis::{
    lower_spice_expression,
    source_dialect::{
        ScopedStatement,
        model_mapping::{Device, MappingTable, ModelSelection},
    },
};
use model_translate_simplis::{
    PspiceMosSeriesResistance, project_simetrix_mos_card, project_simetrix_occurrence_rows,
};
use std::collections::BTreeSet;

const fn instance_temperature_family(device: Device) -> bool {
    matches!(
        device,
        Device::Diode3
            | Device::Resistor
            | Device::GummelPoonLegacy
            | Device::GummelPoonNative
            | Device::Vbic
    )
}

const fn ordinary_mos(device: Device) -> bool {
    matches!(device, Device::Mos1 | Device::Mos2 | Device::Mos3)
}

pub(super) fn mos_series(selection: &ModelSelection) -> Result<Option<PspiceMosSeriesResistance>> {
    if selection.context.language == SourceDialect::Simetrix
        && ordinary_mos(selection.mapping.device)
    {
        PspiceMosSeriesResistance::from_card(&selection.card)
    } else {
        Ok(None)
    }
}

pub(super) fn project(
    input: LoweredExpansion,
    limit: usize,
    budget: &WorkBudget,
) -> Result<LoweredExpansion> {
    let dialects = input.dialects(budget)?;
    if !dialects.contains(&SourceDialect::Simetrix) {
        return Ok(input);
    }
    let nominal_defaults = input
        .selections
        .iter()
        .filter_map(|(&row, selection)| {
            (selection.context.language == SourceDialect::Simetrix
                && (instance_temperature_family(selection.mapping.device)
                    || selection.mapping.device == Device::Jfet1
                    || ordinary_mos(selection.mapping.device)
                    || selection.mapping.device == Device::Mos17))
                .then_some(row)
        })
        .collect::<BTreeSet<_>>();
    let default_temperature =
        (!input.state.temperature_sweep).then(|| input.state.default_temperature());
    let mapped =
        project_simetrix_occurrence_rows(&input.bytes, &dialects, default_temperature, budget)?;
    input.remap(
        mapped,
        &nominal_defaults,
        Some(SourceDialect::Pspice),
        limit,
        budget,
    )
}

/// Direct native and prepared-kernel model families whose instances use the
/// shared occurrence topology. Families requiring auxiliary topology must
/// be admitted through their existing physical frontend, not this path.
pub(super) fn lower_model(
    statement: &ScopedStatement,
    scope: &[String],
    limit: usize,
    budget: &WorkBudget,
) -> Result<(String, ModelSelection)> {
    let selection = MappingTable::default()
        .select_card(statement, scope, budget)?
        .context("SIMetrix model has no qualified occurrence-model selection")?;
    ensure!(
        matches!(
            selection.mapping.device,
            Device::Diode1
                | Device::Jfet1
                | Device::Diode3
                | Device::Resistor
                | Device::GummelPoonLegacy
                | Device::GummelPoonNative
                | Device::Vbic
                | Device::Mos17
        ) || ordinary_mos(selection.mapping.device),
        "SIMetrix {:?} requires qualified occurrence topology lowering",
        selection.mapping.device
    );
    if selection.mapping.device == Device::Jfet1 || ordinary_mos(selection.mapping.device) {
        for field in &selection.card.parameters {
            ensure!(
                !["T_ABS", "T_REL_GLOBAL", "T_REL_LOCAL", "T_MEASURED"]
                    .iter()
                    .any(|name| field.name.eq_ignore_ascii_case(name)),
                "unqualified SIMetrix model temperature policy {}",
                field.name
            );
        }
    }
    let native = selection.lower()?;
    let native = if ordinary_mos(selection.mapping.device) {
        project_simetrix_mos_card(&native)?
    } else {
        native
    };
    let card = parse_model_card(&native, statement.first_line, &[])?;
    let text = models::render(&card, &card.name, budget, |value| {
        lower_spice_expression(value, statement.context, limit, budget)
    })?;
    ensure!(
        text.len() <= limit,
        "SIMetrix model expansion byte budget exceeded"
    );
    Ok((text, selection))
}

/// Separate native instance temperature from model measurement temperature.
/// The prepared level-1 diode owns its temperature law in the kernel.
/// Native level-3 diodes, resistors and bipolar models carry the absolute override
/// to each device, preserving the model declaration's expression scope.
pub(super) fn take_instance_temperature(
    card: &mut ModelCard,
    selection: &ModelSelection,
    budget: &WorkBudget,
) -> Result<Option<String>> {
    if selection.context.language != SourceDialect::Simetrix
        || !instance_temperature_family(selection.mapping.device)
    {
        return Ok(None);
    }
    let mut absolute = None;
    for field in &card.parameters {
        budget.charge(Resource::EvaluationSteps, 1)?;
        ensure!(
            !["T_REL_GLOBAL", "T_REL_LOCAL", "T_MEASURED"]
                .iter()
                .any(|name| field.name.eq_ignore_ascii_case(name)),
            "unqualified SIMetrix native model operating-temperature policy {}",
            field.name
        );
        if field.name.eq_ignore_ascii_case("T_ABS") {
            let value = field
                .expression
                .as_ref()
                .context("missing SIMetrix model T_ABS value")?;
            if let Ok(numeric) = parse_spice_constant(value) {
                ensure!(
                    numeric.is_finite()
                        && (selection.mapping.device == Device::Resistor || numeric > -273.15),
                    "invalid SIMetrix model temperature {value}"
                );
            }
            budget.charge(Resource::EmittedBytes, value.len())?;
            ensure!(
                absolute.replace(value.clone()).is_none(),
                "duplicate SIMetrix model T_ABS"
            );
        }
    }
    card.parameters
        .retain(|field| !field.name.eq_ignore_ascii_case("T_ABS"));
    Ok(absolute)
}
