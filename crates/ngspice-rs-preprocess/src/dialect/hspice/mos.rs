//! Resolve HSPICE MOS model families before native loading. Bin bounds
//! are source-only metadata; the selected card receives an exact name.
use super::bsim4_catalog;
use crate::OriginLine;
use anyhow::{Context, Result, bail, ensure};
use model_normalize_ngspice::{
    linked_source::RootKind,
    model_card::{
        ModelCard, ModelParameter, instance_fields, instance_vector_fields, parse_assignments,
        parse_model_card, parse_parameter_fields, parse_spice_constant,
    },
    parameter_scope::ModelLibrary,
    statement_token_spans,
};
use model_prepare_mos::{
    HspiceBsim3BinCandidate, HspiceBsim3CandidateContext, HspiceBsim3Deck,
    HspiceBsim3OccurrenceRecipe, HspiceMosJunctionMode, MosBinAxis,
};
use model_preprocess_command::{Resource, WorkBudget};
use model_preprocess_simplis::{
    lower_spice_expression,
    source_dialect::{
        ScopedStatement,
        model_mapping::{MappingTable, ModelSelection, ModelTarget},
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

    fn flag(&self, key: &str, default: bool, library: &ModelLibrary) -> Result<bool> {
        self.values.get(key).map_or(Ok(default), |raw| {
            flag(library.evaluate_scalar(0, raw, &[])?, key)
        })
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

pub fn qualify_model(selection: &mut ModelSelection) -> Result<()> {
    let mask = version_mask(
        selection
            .effective_version
            .as_deref()
            .context("missing BSIM4 version")?,
    )?;
    let junction = selection
        .mos_recipe()
        .context("missing physical MOS recipe")?
        .hspice_mos_junction()?;
    ensure!(
        junction.mode == HspiceMosJunctionMode::BerkeleyIsolated,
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
                supported(bsim4_catalog::MODEL, &field.name, mask),
                "unqualified HSPICE BSIM4 model parameter {} for version {}",
                field.name,
                selection.effective_version.as_deref().unwrap_or_default()
            ),
        }
    }
    selection
        .card
        .parameters
        .retain(|field| !matches!(field.name.as_str(), "ACM" | "CALCACM"));
    Ok(())
}

pub struct Candidate {
    pub alias: String,
    pub exact: bool,
}

pub struct Pending {
    pub source_name: String,
    pub candidates: Vec<Candidate>,
}

type Fields = BTreeMap<String, Option<String>>;

fn field<'a>(fields: &'a Fields, name: &str) -> Option<&'a str> {
    fields.get(name).and_then(Option::as_deref)
}

fn scalar(library: &ModelLibrary, fields: &Fields, name: &str) -> Result<Option<f64>> {
    field(fields, name)
        .map(|raw| library.evaluate_scalar(0, raw, &[]))
        .transpose()
}

fn raw_instance_parameters(
    text: &str,
    start: usize,
    options: &Options,
    library: &ModelLibrary,
) -> Result<Vec<ModelParameter>> {
    let tail = &text[start..];
    let spans = statement_token_spans(tail)?;
    let mut fields = Vec::new();
    let order = if options.flag("WL", false, library)? {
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
        library.evaluate_scalar(0, token, &[])?;
        fields.extend(parse_assignments(&format!("{name}={token}"))?);
        consumed = span.end;
    }
    fields.extend(instance_fields(&tail[consumed..], 3)?);
    Ok(fields)
}

fn instance_parameters(
    text: &str,
    start: usize,
    options: &Options,
    library: &ModelLibrary,
) -> Result<Fields> {
    let mut fields = Fields::new();
    for parameter in raw_instance_parameters(text, start, options, library)? {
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
        if let Some(default) = options.default_field(name) {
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
    library: &ModelLibrary,
    fields: &Fields,
    axis: char,
    dimension: f64,
) -> Result<bool> {
    let bound = |suffix: &str| scalar(library, fields, &format!("{axis}{suffix}"));
    let min = bound("MIN")?.with_context(|| format!("missing MOS bin {axis}MIN"))?;
    let max = bound("MAX")?.with_context(|| format!("missing MOS bin {axis}MAX"))?;
    let bias = scalar(library, fields, &format!("X{axis}"))?.unwrap_or(0.);
    let reference = scalar(library, fields, &format!("X{axis}REF"))?.unwrap_or(bias);
    MosBinAxis::new(min, max, bias, reference)?.contains(dimension)
}

fn required_scalar(library: &ModelLibrary, fields: &Fields, name: &str) -> Result<f64> {
    scalar(library, fields, name)?.with_context(|| format!("missing MOS {name}"))
}

fn geometry(library: &ModelLibrary, fields: &Fields, options: &Options) -> Result<(f64, f64)> {
    let l = required_scalar(library, fields, "L")?;
    let w = required_scalar(library, fields, "W")?;
    let nf = scalar(library, fields, "NF")?.unwrap_or(1.);
    ensure!(
        l > 0. && w > 0. && nf > 0.,
        "nonpositive HSPICE MOS geometry"
    );
    let per_finger = match scalar(library, fields, "WNFLAG")? {
        Some(value) => flag(value, "WNFLAG")?,
        None => options.flag("WNFLAG", true, library)?,
    };
    Ok((l, if per_finger { w / nf } else { w }))
}

fn select<'a>(
    pending: &Pending,
    models: &'a BTreeMap<String, &ModelCard>,
    library: &ModelLibrary,
    fields: &Fields,
    options: &Options,
    budget: &WorkBudget,
) -> Result<&'a ModelCard> {
    let (length, width) = geometry(library, fields, options)?;
    for candidate in &pending.candidates {
        budget.charge(Resource::EvaluationSteps, 1)?;
        let card = models
            .get(&candidate.alias.to_ascii_lowercase())
            .context("missing bound MOS candidate")?;
        ensure!(
            matches!(card.family.to_ascii_uppercase().as_str(), "NMOS" | "PMOS"),
            "non-MOS model referenced by HSPICE MOS occurrence"
        );
        if candidate.exact {
            return Ok(card);
        }
        let fields = model_fields(card, budget)?;
        if axis_matches(library, &fields, 'L', length)?
            && axis_matches(library, &fields, 'W', width)?
        {
            return Ok(card);
        }
    }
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
    pending: &Pending,
    models: &BTreeMap<String, &ModelCard>,
    library: &ModelLibrary,
    options: &Options,
    budget: &WorkBudget,
) -> Result<String> {
    let mut fields = instance_parameters(text, model_end, options, library)?;
    let card = select(pending, models, library, &fields, options, budget)?;
    let model = model_fields(card, budget)?;
    let mask = version_mask(field(&model, "VERSION").context("missing bound BSIM4 version")?)?;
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

fn source_bsim3(card: &ModelCard) -> bool {
    card.parameters.iter().any(|field| {
        (field.name.eq_ignore_ascii_case("LEVEL") || field.name.eq_ignore_ascii_case("VLEVEL"))
            && field
                .expression
                .as_deref()
                .and_then(|value| parse_spice_constant(value).ok())
                .is_some_and(|level| matches!(level, 49. | 53.))
    }) && matches!(card.family.to_ascii_uppercase().as_str(), "NMOS" | "PMOS")
}

fn nominal_context(
    rows: &[(String, usize)],
    library: &ModelLibrary,
) -> Result<HspiceBsim3CandidateContext> {
    let mut context = HspiceBsim3CandidateContext {
        temperature_k: 298.15,
        nominal_temperature_k: 298.15,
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

struct Bsim3Preparation<'a> {
    models: &'a BTreeMap<String, &'a ModelCard>,
    model_origins: &'a BTreeMap<String, &'a OriginLine>,
    library: &'a ModelLibrary,
    options: &'a Options,
    budget: &'a WorkBudget,
}

impl Bsim3Preparation<'_> {
    fn add_occurrence(
        &self,
        deck: &mut HspiceBsim3Deck,
        text: &str,
        model_end: usize,
        pending: &Pending,
    ) -> Result<String> {
        let spans = statement_token_spans(text)?;
        let anchor = text[spans
            .get(5)
            .context("missing prepared MOS model anchor")?
            .clone()]
        .to_ascii_lowercase();
        let mut candidates = Vec::new();
        for candidate in &pending.candidates {
            self.budget.charge(Resource::EvaluationSteps, 1)?;
            self.budget.charge(Resource::GeneratedNodes, 1)?;
            self.budget
                .charge(Resource::EmittedBytes, candidate.alias.len())?;
            let alias = candidate.alias.to_ascii_lowercase();
            let card = self.models.get(&alias).context("missing BSIM3 candidate")?;
            ensure!(
                source_bsim3(card),
                "mixed BSIM3/native MOS model-bin candidates"
            );
            if !deck.models.contains_key(&alias) {
                let origin = self
                    .model_origins
                    .get(&alias)
                    .context("missing source BSIM3 model origin")?;
                let statement = ScopedStatement {
                    source: origin.source.to_string_lossy().into_owned(),
                    context: super::HSPICE,
                    first_line: origin.line,
                    last_line: origin.last_line,
                    text: super::models::render(card, &card.name, self.budget, |raw| {
                        Ok(raw.to_owned())
                    })?,
                };
                let selection = MappingTable::select_standalone_hspice(
                    &statement,
                    &[],
                    ModelTarget::PreparedSolverV1,
                    self.budget,
                )?;
                deck.models.insert(
                    alias.clone(),
                    selection
                        .mos_recipe()
                        .context("missing physical MOS recipe")?,
                );
            }
            candidates.push(HspiceBsim3BinCandidate {
                model: alias,
                exact: candidate.exact,
            });
        }
        let fields = raw_instance_parameters(text, model_end, self.options, self.library)?;
        self.budget.charge(Resource::GeneratedNodes, fields.len())?;
        self.budget.charge(Resource::EmittedBytes, text.len())?;
        let recipe = HspiceBsim3OccurrenceRecipe {
            anchor: anchor.clone(),
            instance_name: text[spans[0].clone()].to_owned(),
            candidates,
            fields,
        };
        ensure!(
            deck.occurrences.insert(anchor.clone(), recipe).is_none(),
            "duplicate prepared BSIM3 anchor {anchor}"
        );
        deck.occurrence_order.push(anchor.clone());
        Ok(anchor)
    }
}

fn validate_global_model_options(
    rows: &[(String, usize)],
    options: &Options,
    models: &BTreeMap<String, &ModelCard>,
    has_bsim3: bool,
) -> Result<()> {
    let model_options = options
        .values
        .keys()
        .any(|key| matches!(key.as_str(), "SCALE" | "SCALM" | "ASPEC" | "UPDATE"));
    if model_options {
        ensure!(
            has_bsim3 && !models.values().any(|card| !source_bsim3(card)),
            "global HSPICE BSIM3 model options require exclusively qualified BSIM3 model declarations"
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

fn collect_model_origins<'a>(
    models: &BTreeMap<String, &ModelCard>,
    rows: &[(String, usize)],
    origins: &'a [OriginLine],
) -> Result<BTreeMap<String, &'a OriginLine>> {
    models
        .iter()
        .filter(|(_, card)| source_bsim3(card))
        .map(|(alias, card)| {
            let (_, origin_index) = rows
                .get(
                    card.source_line
                        .checked_sub(1)
                        .context("invalid bound model line")?,
                )
                .context("missing bound model line")?;
            Ok((
                alias.clone(),
                origins
                    .get(*origin_index)
                    .context("invalid bound model origin")?,
            ))
        })
        .collect()
}

pub fn finish(
    rows: &mut Vec<(String, usize)>,
    requests: &BTreeMap<String, Pending>,
    options: &Options,
    origins: &[OriginLine],
    budget: &WorkBudget,
) -> Result<HspiceBsim3Deck> {
    budget.charge(Resource::Statements, rows.len())?;
    if requests.is_empty()
        && !rows.iter().skip(1).any(|(row, _)| {
            super::analysis_plan::command(row) == ".MODEL"
                && row.split_whitespace().nth(2).is_some_and(|family| {
                    family.eq_ignore_ascii_case("NMOS") || family.eq_ignore_ascii_case("PMOS")
                })
        })
    {
        ensure!(
            !options
                .values
                .keys()
                .any(|key| matches!(key.as_str(), "SCALE" | "SCALM" | "ASPEC" | "UPDATE")),
            "source BSIM3 model options require BSIM3 devices"
        );
        return Ok(HspiceBsim3Deck::default());
    }
    let mut linked = String::new();
    for (row, _) in rows.iter() {
        budget.charge(Resource::ScannedBytes, row.len())?;
        budget.charge(Resource::EmittedBytes, row.len().saturating_add(1))?;
        writeln!(linked, "{row}")?;
    }
    let library =
        ModelLibrary::parse_source_with_budget(linked.as_bytes(), RootKind::Deck, budget.clone())?;
    let models = library
        .models
        .iter()
        .map(|model| (model.card.name.to_ascii_lowercase(), &model.card))
        .collect::<BTreeMap<_, _>>();
    let mut deck = HspiceBsim3Deck::default();
    let has_bsim3 = models.values().any(|card| source_bsim3(card));
    validate_global_model_options(rows, options, &models, has_bsim3)?;
    if has_bsim3 {
        deck.options = options.values.clone();
    }
    let model_origins = collect_model_origins(&models, rows, origins)?;
    let context = if has_bsim3 {
        nominal_context(rows, &library)?
    } else {
        HspiceBsim3CandidateContext {
            temperature_k: 298.15,
            nominal_temperature_k: 298.15,
            gmin: 1e-12,
            fingerprint: [1; 16],
        }
    };
    let preparation = Bsim3Preparation {
        models: &models,
        model_origins: &model_origins,
        library: &library,
        options,
        budget,
    };
    let mut markers = Vec::new();
    for (row, origin) in rows.iter_mut().skip(1) {
        budget.charge(Resource::Statements, 1)?;
        budget.charge(Resource::ScannedBytes, row.len())?;
        let command = super::analysis_plan::command(row);
        if command.starts_with('M') {
            let ranges = statement_token_spans(row)?;
            let range = ranges.get(5).context("missing HSPICE MOS model")?;
            let pending = requests
                .get(&row[range.clone()])
                .context("unbound HSPICE MOS occurrence")?;
            let mut prepared = false;
            for candidate in &pending.candidates {
                let card = models
                    .get(&candidate.alias.to_ascii_lowercase())
                    .context("missing bound MOS candidate")?;
                prepared |= source_bsim3(card);
            }
            if prepared {
                let anchor = preparation.add_occurrence(&mut deck, row, range.end, pending)?;
                // Non-native family is intentional: a bare native simulator
                // must fail rather than simulate a different junction law.
                markers.push((format!(".model {anchor} prepared_bsim3_v1"), *origin));
                row.truncate(range.start);
                row.push_str(&anchor);
            } else {
                *row = bind_instance(row, range.end, pending, &models, &library, options, budget)?;
            }
        } else if command == ".MODEL" {
            let mut card = parse_model_card(row, 0, &[])?;
            if source_bsim3(&card) {
                *row = format!("* prepared BSIM3 source declaration {}", card.name);
            } else if matches!(card.family.to_ascii_uppercase().as_str(), "NMOS" | "PMOS") {
                card.parameters.retain(|field: &ModelParameter| {
                    !SOURCE_ONLY_FIELDS
                        .iter()
                        .any(|name| field.name.eq_ignore_ascii_case(name))
                });
                *row =
                    super::models::render(&card, &card.name, budget, |value| Ok(value.to_owned()))?;
            }
        }
    }
    // Validate the nominal candidate in occurrence order, retaining the
    // symbolic recipes for subsequent solver candidates.
    deck.compile_candidate(context, |raw| library.evaluate_scalar(0, raw, &[]))?;
    rows.splice(1..1, markers);
    Ok(deck)
}
