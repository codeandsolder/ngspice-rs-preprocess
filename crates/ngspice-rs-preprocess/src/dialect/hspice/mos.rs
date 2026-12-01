//! Resolve HSPICE MOS model families before native loading. Bin bounds
//! are source-only metadata; the selected card receives an exact name.
use super::{SelectedModels, bsim4_catalog};
use anyhow::{Context, Result, bail, ensure};
use model_normalize_ngspice::{
    model_card::{
        ModelCard, ModelParameter, instance_fields, instance_vector_fields, parse_assignments,
        parse_model_card, parse_parameter_fields, parse_spice_constant,
    },
    parameter_scope::ModelLibrary,
    statement_token_spans,
};
use model_prepare_mos::{
    HspiceMosBinCandidate, HspiceMosCandidateContext, HspiceMosDeck, HspiceMosJunctionMode,
    HspiceMosOccurrenceRecipe, MosBinAxis,
};
use model_preprocess_command::{Resource, WorkBudget};
use model_preprocess_simplis::{
    lower_spice_expression,
    source_dialect::{
        SourceDialect,
        model_mapping::{Device, ModelSelection, ModelTarget},
    },
};
use std::{
    collections::{BTreeMap, BTreeSet},
    fmt::Write as _,
};

#[derive(Default)]
pub struct Options {
    values: BTreeMap<String, String>,
}

impl Options {
    pub fn rewrite(
        &self,
        mut bind: impl FnMut(&str) -> Result<String>,
        budget: &WorkBudget,
    ) -> Result<Self> {
        let values = self
            .values
            .iter()
            .map(|(name, value)| {
                budget.charge(Resource::GeneratedNodes, 1)?;
                budget.charge(Resource::EmittedBytes, name.len())?;
                Ok((name.clone(), bind(value)?))
            })
            .collect::<Result<_>>()?;
        Ok(Self { values })
    }

    pub fn set(&mut self, name: &str, value: &str, budget: &WorkBudget) -> Result<()> {
        let value = lower_spice_expression(
            value,
            super::HSPICE,
            value.len().saturating_mul(8).saturating_add(128),
            budget,
        )?;
        ensure!(
            self.values.get(name).is_none_or(|old| old == &value),
            "conflicting HSPICE MOS option {name}"
        );
        self.values.insert(name.to_owned(), value);
        Ok(())
    }

    fn default_field(&self, field: &str) -> Option<&str> {
        match field {
            "L" => Some(self.values.get("DEFL").map_or("100u", String::as_str)),
            "W" => Some(self.values.get("DEFW").map_or("100u", String::as_str)),
            _ => self.values.get(&format!("DEF{field}")).map(String::as_str),
        }
    }

    fn flag(
        &self,
        key: &str,
        default: bool,
        evaluate: impl Fn(&str) -> Result<f64>,
    ) -> Result<bool> {
        self.values
            .get(key)
            .map_or(Ok(default), |raw| flag(evaluate(raw)?, key))
    }
}

fn flag(value: f64, field: &str) -> Result<bool> {
    match value {
        0. => Ok(false),
        1. => Ok(true),
        _ => bail!("invalid HSPICE {field} selector {value}"),
    }
}

fn version_mask(version: &str) -> Result<u8> {
    match version {
        "4.5" => Ok(1),
        "4.64" => Ok(2),
        "4.70" => Ok(4),
        _ => bail!("unqualified native BSIM4 version {version}"),
    }
}

fn supported(table: &[(&str, u8)], name: &str, mask: u8) -> bool {
    table
        .binary_search_by_key(&name, |(name, _)| *name)
        .is_ok_and(|index| table[index].1 & mask != 0)
}

const SOURCE_ONLY_FIELDS: &[&str] = &[
    "LMIN", "LMAX", "WMIN", "WMAX", "XLREF", "XWREF", "LMLT", "WMLT",
];

pub fn qualify_model(selection: &mut ModelSelection, target: ModelTarget) -> Result<()> {
    let mask = version_mask(
        selection
            .effective_version
            .as_deref()
            .context("missing BSIM4 version")?,
    )?;
    let junction = selection.hspice_mos_model()?.hspice_mos_junction()?;
    ensure!(
        target == ModelTarget::PreparedSolverV1
            || junction.mode == HspiceMosJunctionMode::BerkeleyIsolated,
        "HSPICE BSIM4 ACM mode requires distinct junction kernel"
    );
    let mut seen = BTreeSet::new();
    for field in &mut selection.card.parameters {
        field.name.make_ascii_uppercase();
        if field.name == "TREF" {
            "TNOM".clone_into(&mut field.name);
        }
        ensure!(
            seen.insert(field.name.clone()),
            "duplicate HSPICE BSIM4 field {}",
            field.name
        );
        ensure!(
            field.expression.is_some(),
            "BSIM4 model field requires a value"
        );
        match field.name.as_str() {
            // The junction selector was checked before visiting the other fields.
            "ACM" | "CALCACM" | "LEVEL" | "VERSION" | "XLREF" | "XWREF" | "LMLT" | "WMLT" => (),
            _ => ensure!(
                supported(bsim4_catalog::MODEL, &field.name, mask)
                    || (target == ModelTarget::PreparedSolverV1
                        && physical_source_model_field(&field.name)),
                "unqualified HSPICE BSIM4 model parameter {} for version {}",
                field.name,
                selection.effective_version.as_deref().unwrap_or_default()
            ),
        }
    }
    if target == ModelTarget::NativeNgspice {
        selection
            .card
            .parameters
            .retain(|field| !matches!(field.name.as_str(), "ACM" | "CALCACM"));
    }
    Ok(())
}

// Source-specific geometry and junction coefficients consumed by the
// physical BSIM4 preparation policy, not native Berkeley model parameters.
fn physical_source_model_field(name: &str) -> bool {
    matches!(
        name,
        "SCALM"
            | "HDIF"
            | "LDIF"
            | "LD"
            | "DLAT"
            | "LATD"
            | "RL"
            | "RD"
            | "RS"
            | "TRD"
            | "TRS"
            | "CJ"
            | "CDB"
            | "CSB"
            | "CJA"
            | "CJP"
            | "CJGATE"
            | "CBD"
            | "CBS"
            | "PHP"
            | "PHIB"
            | "PHS"
            | "PHD"
            | "PB"
            | "PHA"
            | "PHI"
            | "MJ"
            | "EXA"
            | "EXJ"
            | "EXS"
            | "EXD"
            | "EXP"
            | "DNB"
            | "NB"
            | "IS"
            | "JS"
            | "JSW"
            | "N"
            | "XTI"
            | "VNDS"
            | "NDS"
            | "TT"
            | "TLEV"
            | "TLEVC"
            | "EG"
            | "GAP1"
            | "GAP2"
            | "CTA"
            | "PTA"
            | "CTP"
            | "PTP"
    )
}

pub(super) fn source_bsim4(selection: &ModelSelection, target: ModelTarget) -> bool {
    target == ModelTarget::PreparedSolverV1
        && selection.context.language == SourceDialect::Hspice
        && selection.mapping.device == Device::Bsim4
}

#[derive(Clone)]
pub(super) struct ModelAlias<'a> {
    pub alias: String,
    pub selection: &'a ModelSelection,
    pub instance_temperature: Option<String>,
    pub declaration_order: usize,
}

pub(super) struct Candidate<'a> {
    pub model: ModelAlias<'a>,
    pub exact: bool,
}

pub(super) enum Pending<'a> {
    Hspice(BinBinding<'a>),
    Native(ModelAlias<'a>),
}

pub(super) struct BinBinding<'a> {
    pub source_name: String,
    pub candidates: Vec<Candidate<'a>>,
}

type Fields = BTreeMap<String, Option<String>>;

fn field<'a>(fields: &'a Fields, name: &str) -> Option<&'a str> {
    fields.get(name).and_then(Option::as_deref)
}

fn scalar(
    evaluate: &impl Fn(&str) -> Result<f64>,
    fields: &Fields,
    name: &str,
) -> Result<Option<f64>> {
    field(fields, name).map(evaluate).transpose()
}

fn raw_instance_parameters(
    text: &str,
    start: usize,
    context: &FinishContext<'_>,
) -> Result<Vec<ModelParameter>> {
    let tail = &text[start..];
    let spans = statement_token_spans(tail)?;
    let mut fields = Vec::new();
    // WL only changes the meaning of positional geometry. Named geometry
    // remains symbolic, even when WL itself depends on a swept coordinate.
    let positional = spans.first().is_some_and(|span| {
        !tail[span.clone()].eq_ignore_ascii_case("OFF")
            && spans.get(1).is_none_or(|next| &tail[next.clone()] != "=")
    });
    let order = if positional
        && context
            .options
            .flag("WL", false, |raw| context.evaluate_fixed(raw))?
    {
        ["W", "L"]
    } else {
        ["L", "W"]
    };
    let mut consumed = 0;
    for (index, name) in order.into_iter().enumerate() {
        let Some(span) = spans.get(index) else { break };
        let token = &tail[span.clone()];
        if spans
            .get(index + 1)
            .is_some_and(|next| &tail[next.clone()] == "=")
            || token.eq_ignore_ascii_case("OFF")
        {
            break;
        }
        // A positional geometry value must be scalar, including a symbolic
        // expression that was bound to a generated parameter.
        context.library.evaluate_scalar(0, token, &[])?;
        fields.extend(parse_assignments(&format!("{name}={token}"))?);
        consumed = span.end;
    }
    fields.extend(instance_fields(&tail[consumed..], 3)?);
    Ok(fields)
}

fn instance_parameters(text: &str, start: usize, context: &FinishContext<'_>) -> Result<Fields> {
    let mut fields = Fields::new();
    for parameter in raw_instance_parameters(text, start, context)? {
        let mut name = parameter.name.to_ascii_uppercase();
        if name == "DELVT0" {
            "DELVTO".clone_into(&mut name);
        }
        ensure!(
            fields.insert(name.clone(), parameter.expression).is_none(),
            "duplicate HSPICE MOS instance parameter {name}"
        );
    }
    for name in ["L", "W", "AD", "AS", "PD", "PS", "NRD", "NRS"] {
        if let Some(default) = context.options.default_field(name) {
            fields
                .entry(name.to_owned())
                .or_insert_with(|| Some(default.to_owned()));
        }
    }
    Ok(fields)
}

fn model_fields(card: &ModelCard, budget: &WorkBudget) -> Result<Fields> {
    card.parameters
        .iter()
        .map(|parameter| {
            budget.charge(Resource::GeneratedNodes, 1)?;
            budget.charge(
                Resource::EmittedBytes,
                parameter
                    .name
                    .len()
                    .saturating_add(parameter.expression.as_ref().map_or(0, String::len)),
            )?;
            Ok((
                parameter.name.to_ascii_uppercase(),
                parameter.expression.clone(),
            ))
        })
        .collect()
}

fn axis_matches(
    evaluate: &impl Fn(&str) -> Result<f64>,
    fields: &Fields,
    axis: char,
    dimension: f64,
) -> Result<bool> {
    let bound = |suffix: &str| scalar(evaluate, fields, &format!("{axis}{suffix}"));
    let min = bound("MIN")?.with_context(|| format!("missing MOS bin {axis}MIN"))?;
    let max = bound("MAX")?.with_context(|| format!("missing MOS bin {axis}MAX"))?;
    let bias = scalar(evaluate, fields, &format!("X{axis}"))?.unwrap_or(0.);
    let reference = scalar(evaluate, fields, &format!("X{axis}REF"))?.unwrap_or(bias);
    MosBinAxis::new(min, max, bias, reference)?.contains(dimension)
}

fn required_scalar(
    evaluate: &impl Fn(&str) -> Result<f64>,
    fields: &Fields,
    name: &str,
) -> Result<f64> {
    scalar(evaluate, fields, name)?.with_context(|| format!("missing MOS {name}"))
}

fn geometry(
    evaluate: &impl Fn(&str) -> Result<f64>,
    fields: &Fields,
    options: &Options,
) -> Result<(f64, f64)> {
    let l = required_scalar(evaluate, fields, "L")?;
    let w = required_scalar(evaluate, fields, "W")?;
    let nf = scalar(evaluate, fields, "NF")?.unwrap_or(1.);
    ensure!(
        l > 0. && w > 0. && nf > 0.,
        "nonpositive HSPICE MOS geometry"
    );
    let per_finger = match scalar(evaluate, fields, "WNFLAG")? {
        Some(value) => flag(value, "WNFLAG")?,
        None => options.flag("WNFLAG", true, evaluate)?,
    };
    Ok((l, if per_finger { w / nf } else { w }))
}

fn select<'a, 's>(
    pending: &BinBinding<'s>,
    models: &'a BTreeMap<String, &ModelCard>,
    fields: &Fields,
    context: &FinishContext<'_>,
) -> Result<(&'a ModelCard, &'s ModelSelection)> {
    let fixed = |raw: &str| context.evaluate_fixed(raw);
    let mut drawn_geometry = None;
    let budget = context.budget;
    for candidate in &pending.candidates {
        budget.charge(Resource::EvaluationSteps, 1)?;
        let card = models
            .get(&candidate.model.alias.to_ascii_lowercase())
            .context("missing bound MOS candidate")?;
        let selection = candidate.model.selection;
        ensure!(
            selection.mapping.device == Device::Bsim4,
            "non-MOS model referenced by HSPICE MOS occurrence"
        );
        if candidate.exact {
            // Validate nominal geometry, but do not freeze symbolic
            // dimensions when no geometry-dependent selection is required.
            geometry(
                &|raw| context.library.evaluate_scalar(0, raw, &[]),
                fields,
                context.options,
            )?;
            return Ok((card, selection));
        }
        let (length, width) = if let Some(geometry) = drawn_geometry {
            geometry
        } else {
            let dimensions = geometry(&fixed, fields, context.options)?;
            drawn_geometry = Some(dimensions);
            dimensions
        };
        let fields = model_fields(card, budget)?;
        if axis_matches(&fixed, &fields, 'L', length)? && axis_matches(&fixed, &fields, 'W', width)?
        {
            return Ok((card, selection));
        }
    }
    let (length, width) = drawn_geometry.context("missing MOS bin geometry")?;
    bail!(
        "no HSPICE MOS bin of {} covers L={length:e}, W={width:e}",
        pending.source_name
    )
}

// Native ngspice parses grouped IC differently from its documented comma
// vector. Emit individual scalar expressions in VDS, VGS, VBS order.
fn initial_vector(expression: &str) -> Result<String> {
    let fields = instance_vector_fields(expression)?;
    ensure!(
        (1..=3).contains(&fields.len()),
        "HSPICE MOS IC needs one to three voltages"
    );
    let mut native = Vec::with_capacity(fields.len());
    for field in fields {
        if parse_spice_constant(field).is_ok() || field.starts_with('{') && field.ends_with('}') {
            native.push(field.to_owned());
        } else {
            native.push(format!("{{{field}}}"));
        }
    }
    Ok(native.join(","))
}

// HSPICE selects the bin using the drawn dimensions (Appendix A), then
// applies the model-specific lithography multipliers to the selected device.
// Keep parameter expressions symbolic so parameter changes do not freeze the
// transformed channel geometry at source preparation time. The documented
// nonpositive-factor reset is encoded in the native expression.
fn scale_dimension(
    fields: &mut Fields,
    model: &Fields,
    dimension: &str,
    multiplier: &str,
    budget: &WorkBudget,
) -> Result<()> {
    let Some(factor) = field(model, multiplier) else {
        return Ok(());
    };
    let drawn = field(fields, dimension).context("missing drawn MOS dimension")?;
    let drawn = super::hierarchy::inner(drawn);
    let factor = super::hierarchy::inner(factor);
    budget.charge(
        Resource::EmittedBytes,
        drawn
            .len()
            .saturating_add(factor.len().saturating_mul(2))
            .saturating_add(32),
    )?;
    let scaled = if let Ok(value) = parse_spice_constant(factor) {
        if value <= 0. || value.to_bits() == 1.0f64.to_bits() {
            return Ok(());
        }
        format!("{{({drawn})*({factor})}}")
    } else {
        format!("{{({drawn})*ternary_fcn(({factor})>0,({factor}),1)}}")
    };
    fields.insert(dimension.to_owned(), Some(scaled));
    Ok(())
}

// The source mobility modifier resets negative values to unity (zero is
// retained). Preserve symbolic occurrence expressions, rather than evaluating
// them at deck preparation and freezing parameter sweeps.
fn normalize_mobility_multiplier(fields: &mut Fields, budget: &WorkBudget) -> Result<()> {
    let Some(raw) = field(fields, "MULU0") else {
        return Ok(());
    };
    let factor = super::hierarchy::inner(raw);
    let normalized = if let Ok(value) = parse_spice_constant(factor) {
        if value >= 0. {
            return Ok(());
        }
        "1".to_owned()
    } else {
        budget.charge(
            Resource::EmittedBytes,
            factor.len().saturating_mul(2).saturating_add(32),
        )?;
        format!("{{ternary_fcn(({factor})<0,1,({factor}))}}")
    };
    fields.insert("MULU0".to_owned(), Some(normalized));
    Ok(())
}

fn bind_instance(
    text: &str,
    model_end: usize,
    pending: &BinBinding<'_>,
    models: &BTreeMap<String, &ModelCard>,
    context: &FinishContext<'_>,
) -> Result<String> {
    let budget = context.budget;
    let mut fields = instance_parameters(text, model_end, context)?;
    let (card, selection) = select(pending, models, &fields, context)?;
    let model = model_fields(card, budget)?;
    let mask = version_mask(
        selection
            .effective_version
            .as_deref()
            .context("missing bound BSIM4 version")?,
    )?;
    fields.remove("WNFLAG");
    normalize_mobility_multiplier(&mut fields, budget)?;
    scale_dimension(&mut fields, &model, "L", "LMLT", budget)?;
    scale_dimension(&mut fields, &model, "W", "WMLT", budget)?;
    let spans = statement_token_spans(text)?;
    let start = spans.get(5).context("missing MOS model token")?.start;
    let mut out = format!("{}{}", &text[..start], card.name);
    for (name, expression) in fields {
        ensure!(
            supported(bsim4_catalog::INSTANCE, &name, mask),
            "unqualified HSPICE BSIM4 instance parameter {name}"
        );
        if let Some(value) = expression {
            if name == "IC" {
                write!(out, " IC={}", initial_vector(&value)?)?;
            } else {
                write!(out, " {name}={value}")?;
            }
        } else {
            ensure!(name == "OFF", "missing HSPICE MOS instance value {name}");
            write!(out, " {name}")?;
        }
    }
    Ok(out)
}

pub(super) fn source_bsim3(selection: &ModelSelection) -> bool {
    match selection.context.language {
        SourceDialect::Hspice => matches!(
            selection.mapping.device,
            Device::Bsim3HspiceJunction | Device::Bsim3HspiceBerkeleyJunction
        ),
        SourceDialect::Ltspice => selection.mapping.device == Device::LtspiceBsim3,
        _ => false,
    }
}

fn nominal_context(
    rows: &[(String, usize)],
    library: &ModelLibrary,
    default_temperature: f64,
) -> Result<HspiceMosCandidateContext> {
    let mut context = HspiceMosCandidateContext {
        temperature_k: default_temperature + 273.15,
        nominal_temperature_k: default_temperature + 273.15,
        gmin: 1e-12,
        fingerprint: [1; 16],
    };
    for (row, _) in rows.iter().skip(1) {
        let command = super::analysis_plan::command(row);
        if command == ".TEMP" {
            let raw = row
                .split_once(char::is_whitespace)
                .context("missing .TEMP")?
                .1;
            context.temperature_k = library.evaluate_scalar(0, raw, &[])? + 273.15;
        } else if matches!(command.as_str(), ".OPTION" | ".OPTIONS" | ".OPT") {
            let raw = row
                .split_once(char::is_whitespace)
                .context("missing .OPTION fields")?
                .1;
            for field in parse_parameter_fields(raw, &[])? {
                let (destination, offset) = match field.name.to_ascii_uppercase().as_str() {
                    "TNOM" => (&mut context.nominal_temperature_k, 273.15),
                    "TEMP" => (&mut context.temperature_k, 273.15),
                    "GMIN" => (&mut context.gmin, 0.),
                    _ => continue,
                };
                *destination = library.evaluate_scalar(
                    0,
                    field
                        .expression
                        .as_deref()
                        .context("missing option value")?,
                    &[],
                )? + offset;
            }
        }
    }
    Ok(context)
}

struct MosPreparation<'a> {
    models: &'a BTreeMap<String, &'a ModelCard>,
    context: &'a FinishContext<'a>,
}

impl MosPreparation<'_> {
    fn add_occurrence(
        &self,
        deck: &mut HspiceMosDeck,
        text: &str,
        model_end: usize,
        pending: &BinBinding<'_>,
        bsim4: bool,
    ) -> Result<String> {
        let spans = statement_token_spans(text)?;
        let anchor = text[spans
            .get(5)
            .context("missing prepared MOS model anchor")?
            .clone()]
        .to_ascii_lowercase();
        let mut candidates = Vec::new();
        for candidate in &pending.candidates {
            self.context.budget.charge(Resource::EvaluationSteps, 1)?;
            self.context.budget.charge(Resource::GeneratedNodes, 1)?;
            self.context
                .budget
                .charge(Resource::EmittedBytes, candidate.model.alias.len())?;
            let alias = candidate.model.alias.to_ascii_lowercase();
            let card = self.models.get(&alias).context("missing MOS candidate")?;
            ensure!(
                if bsim4 {
                    source_bsim4(candidate.model.selection, self.context.target)
                } else {
                    source_bsim3(candidate.model.selection)
                },
                "mixed prepared MOS model-bin candidates"
            );
            if !deck.models.contains_key(&alias) {
                // Preserve the typed source selector and lexical origin. Only
                // the card's scalar fields and bound name change on elaboration.
                let mut selection = candidate.model.selection.clone();
                self.context.budget.charge(
                    Resource::EmittedBytes,
                    selection
                        .original
                        .len()
                        .saturating_add(selection.source.len()),
                )?;
                self.context
                    .budget
                    .charge(Resource::GeneratedNodes, card.parameters.len())?;
                let source_line = selection.card.source_line;
                selection.card = (**card).clone();
                selection.card.source_line = source_line;
                deck.models
                    .insert(alias.clone(), selection.hspice_mos_model()?);
            }
            candidates.push(HspiceMosBinCandidate {
                model: alias,
                exact: candidate.exact,
            });
        }
        let fields = raw_instance_parameters(text, model_end, self.context)?;
        if bsim4 {
            for candidate in &pending.candidates {
                let mask = version_mask(
                    candidate
                        .model
                        .selection
                        .effective_version
                        .as_deref()
                        .context("missing BSIM4 release")?,
                )?;
                for field in &fields {
                    let name = field.name.to_ascii_uppercase();
                    ensure!(
                        supported(bsim4_catalog::INSTANCE, &name, mask)
                            || matches!(
                                name.as_str(),
                                "DELVT0" | "DELK1" | "DELNFCT" | "RDC" | "RSC" | "GEO" | "WNFLAG"
                            ),
                        "unqualified HSPICE BSIM4 instance parameter {name}"
                    );
                }
            }
        }
        self.context
            .budget
            .charge(Resource::GeneratedNodes, fields.len())?;
        self.context
            .budget
            .charge(Resource::EmittedBytes, text.len())?;
        let recipe = HspiceMosOccurrenceRecipe {
            anchor: anchor.clone(),
            instance_name: text[spans[0].clone()].to_owned(),
            candidates,
            fields: fields.into_iter().map(Into::into).collect(),
        };
        ensure!(
            deck.occurrences.insert(anchor.clone(), recipe).is_none(),
            "duplicate prepared MOS anchor {anchor}"
        );
        deck.occurrence_order.push(anchor.clone());
        Ok(anchor)
    }
}

fn bound_selections<'a>(
    rows: &'a [(String, usize)],
    selections: &'a SelectedModels,
) -> impl Iterator<Item = &'a ModelSelection> {
    rows.iter().filter_map(|(row, declaration)| {
        (super::analysis_plan::command(row) == ".MODEL")
            .then(|| selections.get(declaration))
            .flatten()
    })
}

fn validate_global_model_options(
    rows: &[(String, usize)],
    options: &Options,
    selections: &SelectedModels,
    has_prepared_mos: bool,
    target: ModelTarget,
) -> Result<()> {
    let model_options = options
        .values
        .keys()
        .any(|key| matches!(key.as_str(), "SCALE" | "SCALM" | "ASPEC" | "UPDATE"));
    if model_options {
        ensure!(
            has_prepared_mos
                && !bound_selections(rows, selections)
                    .any(|selection| !source_bsim3(selection) && !source_bsim4(selection, target)),
            "global HSPICE MOS model options require exclusively qualified prepared MOS model declarations"
        );
        // SCALE also applies to geometry-valued non-MOS device fields; the
        // existing scalar passive path has no source geometry projection.
        if options.values.contains_key("SCALE") {
            for (row, _) in rows.iter().skip(1) {
                let command = super::analysis_plan::command(row);
                if command.starts_with(['R', 'C', 'L']) {
                    let tokens = statement_token_spans(row)?;
                    ensure!(
                        !tokens.iter().skip(3).any(|token| matches!(
                            row[token.clone()].to_ascii_uppercase().as_str(),
                            "L" | "W" | "AREA" | "PJ"
                        )),
                        "HSPICE SCALE with geometric passives is not qualified"
                    );
                }
            }
        }
    }
    Ok(())
}

pub(super) struct FinishContext<'a> {
    pub target: ModelTarget,
    pub library: &'a ModelLibrary,
    pub options: &'a Options,
    pub default_temperature: f64,
    pub swept_root_parameters: &'a BTreeSet<String>,
    pub budget: &'a WorkBudget,
}

impl FinishContext<'_> {
    fn evaluate_fixed(&self, raw: &str) -> Result<f64> {
        self.library
            .evaluate_fixed_scalar(0, raw, self.swept_root_parameters)
    }
}

enum NativeMosModel {
    Discrete(model_translate_simplis::Level17Mos),
    Ordinary {
        declaration: String,
        series: Option<model_translate_simplis::PspiceMosSeriesResistance>,
    },
}

pub(super) fn simetrix_mos(selection: &ModelSelection) -> bool {
    selection.context.language == SourceDialect::Simetrix
        && (selection.mapping.device == Device::Mos17
            || super::simetrix::ordinary_mos(selection.mapping.device))
}

struct NativeProjection<'a> {
    models: BTreeMap<String, NativeMosModel>,
    library: &'a ModelLibrary,
    swept_root_parameters: &'a BTreeSet<String>,
    budget: &'a WorkBudget,
}

impl<'a> NativeProjection<'a> {
    fn new(
        rows: &[(String, usize)],
        selections: &SelectedModels,
        context: &FinishContext<'a>,
    ) -> Result<Self> {
        let mut projection = Self {
            models: BTreeMap::new(),
            library: context.library,
            swept_root_parameters: context.swept_root_parameters,
            budget: context.budget,
        };
        for (row, declaration) in rows.iter().skip(1) {
            if super::analysis_plan::command(row) != ".MODEL" {
                continue;
            }
            let Some(selection) = selections
                .get(declaration)
                .filter(|selection| simetrix_mos(selection))
            else {
                continue;
            };
            context.budget.charge(Resource::ScannedBytes, row.len())?;
            let card = parse_model_card(row, 0, &[])?;
            let alias = card.name.clone();
            let model = if selection.mapping.device == Device::Mos17 {
                NativeMosModel::Discrete(model_translate_simplis::Level17Mos::from_selected_card(
                    card,
                    &alias,
                    |raw| projection.evaluate(raw),
                )?)
            } else {
                let (declaration, series) =
                    model_translate_simplis::project_simetrix_mos_card(row, &card, |raw| {
                        projection.evaluate(raw)
                    })?;
                context
                    .budget
                    .charge(Resource::EmittedBytes, declaration.len())?;
                NativeMosModel::Ordinary {
                    declaration,
                    series,
                }
            };
            ensure!(
                projection.models.insert(alias, model).is_none(),
                "duplicate native MOS projection alias"
            );
        }
        Ok(projection)
    }

    fn evaluate(&self, raw: &str) -> Result<f64> {
        self.library
            .evaluate_fixed_scalar(0, raw, self.swept_root_parameters)
    }

    fn lower_instance(
        &self,
        row: &mut String,
        range: std::ops::Range<usize>,
        model: &ModelAlias<'_>,
    ) -> Result<()> {
        self.budget
            .charge(Resource::EmittedBytes, model.alias.len())?;
        let stem = row[range.clone()].to_owned();
        row.replace_range(range, &model.alias);
        let mut expanded = match self.models.get(&model.alias) {
            Some(NativeMosModel::Discrete(discrete)) => String::from_utf8(
                discrete
                    .lower_occurrence(row, &stem, |raw| self.evaluate(raw))?
                    .bytes,
            )?,
            Some(NativeMosModel::Ordinary {
                series: Some(series),
                ..
            }) => series.lower_occurrence(row, &stem)?,
            _ => return Ok(()),
        };
        self.budget.charge(Resource::EmittedBytes, expanded.len())?;
        expanded.truncate(expanded.trim_end_matches('\n').len());
        *row = expanded;
        Ok(())
    }

    fn lower_declaration(&self, row: &mut String, selection: &ModelSelection) -> Result<()> {
        let card = parse_model_card(row, 0, &[])?;
        match self
            .models
            .get(&card.name)
            .context("missing SIMetrix MOS projection")?
        {
            NativeMosModel::Discrete(discrete) => {
                let mut output = discrete.declarations(&selection.card.name)?;
                self.budget.charge(Resource::EmittedBytes, output.len())?;
                output.truncate(output.trim_end_matches('\n').len());
                *row = output;
            }
            NativeMosModel::Ordinary { declaration, .. } => {
                self.budget
                    .charge(Resource::EmittedBytes, declaration.len())?;
                row.clone_from(declaration);
            }
        }
        Ok(())
    }
}

fn project_model_declaration(
    row: &mut String,
    selection: &ModelSelection,
    context: &FinishContext<'_>,
    native: &NativeProjection<'_>,
) -> Result<()> {
    let budget = context.budget;
    if source_bsim3(selection) || source_bsim4(selection, context.target) {
        let card = parse_model_card(row, 0, &[])?;
        let family = if source_bsim3(selection) {
            "BSIM3"
        } else {
            "BSIM4"
        };
        *row = format!("* prepared {family} source declaration {}", card.name);
    } else if simetrix_mos(selection) {
        native.lower_declaration(row, selection)?;
    } else if selection.context.language == SourceDialect::Hspice
        && selection.mapping.device == Device::Bsim4
    {
        let mut card = parse_model_card(row, 0, &[])?;
        card.parameters.retain(|field: &ModelParameter| {
            !SOURCE_ONLY_FIELDS
                .iter()
                .any(|name| field.name.eq_ignore_ascii_case(name))
        });
        *row = super::models::render(&card, &card.name, budget, |value| Ok(value.to_owned()))?;
    }
    Ok(())
}

/// Resolve the generated model alias at either supported MOS terminal arity.
fn occurrence_binding<'a, 'b>(
    row: &str,
    requests: &'a BTreeMap<String, Pending<'b>>,
) -> Result<(std::ops::Range<usize>, &'a Pending<'b>)> {
    statement_token_spans(row)?
        .into_iter()
        .skip(4)
        .take(2)
        .find_map(|range| {
            requests
                .get(&row[range.clone()])
                .map(|pending| (range, pending))
        })
        .context("unbound MOS occurrence")
}

pub(super) fn finish(
    rows: &mut Vec<(String, usize)>,
    requests: &BTreeMap<String, Pending<'_>>,
    selections: &SelectedModels,
    context: &FinishContext<'_>,
) -> Result<(HspiceMosDeck, HspiceMosDeck)> {
    let native = NativeProjection::new(rows, selections, context)?;
    let FinishContext {
        library,
        options,
        default_temperature,
        budget,
        ..
    } = *context;
    budget.charge(Resource::Statements, rows.len())?;
    let models = library
        .models
        .iter()
        .map(|model| (model.card.name.to_ascii_lowercase(), &model.card))
        .collect::<BTreeMap<_, _>>();
    let mut deck = HspiceMosDeck::default();
    let mut bsim4 = HspiceMosDeck::default();
    let has_bsim3 = bound_selections(rows, selections).any(source_bsim3);
    let has_bsim4 =
        bound_selections(rows, selections).any(|selection| source_bsim4(selection, context.target));
    validate_global_model_options(
        rows,
        options,
        selections,
        has_bsim3 || has_bsim4,
        context.target,
    )?;
    if has_bsim4 {
        bsim4.options = options.values.clone();
    }
    if has_bsim3 {
        deck.options = options.values.clone();
    }
    let candidate_context = if has_bsim3 || has_bsim4 {
        Some(nominal_context(rows, library, default_temperature)?)
    } else {
        None
    };
    let preparation = MosPreparation {
        models: &models,
        context,
    };
    let mut markers = Vec::new();
    for (row, declaration) in rows.iter_mut().skip(1) {
        budget.charge(Resource::Statements, 1)?;
        budget.charge(Resource::ScannedBytes, row.len())?;
        let command = super::analysis_plan::command(row);
        if command.starts_with('M') {
            let (range, pending) = occurrence_binding(row, requests)?;
            match pending {
                Pending::Hspice(binding) => {
                    if binding
                        .candidates
                        .iter()
                        .any(|candidate| source_bsim3(candidate.model.selection))
                    {
                        let anchor = preparation
                            .add_occurrence(&mut deck, row, range.end, binding, false)?;
                        markers.push((format!(".model {anchor} prepared_bsim3_v1"), *declaration));
                        row.truncate(range.start);
                        row.push_str(&anchor);
                    } else if binding
                        .candidates
                        .iter()
                        .any(|candidate| source_bsim4(candidate.model.selection, context.target))
                    {
                        let anchor = preparation
                            .add_occurrence(&mut bsim4, row, range.end, binding, true)?;
                        markers.push((format!(".model {anchor} prepared_bsim4_v1"), *declaration));
                        row.truncate(range.start);
                        row.push_str(&anchor);
                    } else {
                        *row = bind_instance(row, range.end, binding, &models, context)?;
                    }
                }
                Pending::Native(model) => native.lower_instance(row, range.clone(), model)?,
            }
        } else if command == ".MODEL"
            && let Some(selection) = selections.get(declaration)
        {
            project_model_declaration(row, selection, context, &native)?;
        }
    }
    if let Some(context) = candidate_context {
        if has_bsim3 {
            deck.compile_bsim3_candidate(context, |raw| library.evaluate_scalar(0, raw, &[]))?;
        }
        if has_bsim4 {
            bsim4.bind_bsim4_candidate(context, |raw| library.evaluate_scalar(0, raw, &[]))?;
        }
    }
    rows.splice(1..1, markers);
    Ok((deck, bsim4))
}
