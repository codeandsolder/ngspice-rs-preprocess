//! Explicit linear physical networks; source-selected topology, not a simulator mode.
use super::{Feature, bindings, literal, reject};
use crate::{
    lexical::{self, Edit, Statement},
    linked_source::SourceOrigin,
    param_expression::SpiceExpression,
    parameter_scope::declarations::Declarations,
};
use anyhow::{Context, Result};
use model_preprocess_command::{Resource, WorkBudget};
use std::{collections::BTreeSet, ops::Range};

fn scalar(raw: &[u8], origin: &SourceOrigin, budget: &WorkBudget) -> Result<String> {
    let raw = std::str::from_utf8(raw)?;
    if literal(raw.as_bytes()).is_some() {
        return Ok(raw.to_owned());
    }
    SpiceExpression::parse_with_budget(raw, budget).map_err(|error| {
        reject(
            origin,
            Feature::PassiveParasitics,
            &format!("invalid physical scalar: {error:#}"),
        )
    })?;
    if raw.starts_with(['{', '\'']) {
        Ok(raw.to_owned())
    } else {
        budget.charge(Resource::EmittedBytes, raw.len().saturating_add(2))?;
        Ok(format!("{{{raw}}}"))
    }
}

fn inner_scalar(raw: &str) -> &str {
    raw.strip_prefix('{')
        .and_then(|tail| tail.strip_suffix('}'))
        .or_else(|| {
            raw.strip_prefix('\'')
                .and_then(|tail| tail.strip_suffix('\''))
        })
        .unwrap_or(raw)
}

#[path = "passive/loss.rs"]
mod loss;
use loss::{QualityMode, WindingLoss};

struct Card<'a> {
    statement: &'a Statement,
    origin: &'a SourceOrigin,
    fields: &'a [Range<usize>],
    budget: &'a WorkBudget,
    inductor: bool,
    primary_index: usize,
    seen: BTreeSet<Vec<u8>>,
    replacements: Vec<Edit>,
    additions: Vec<String>,
    physical: bool,
    thermal: [Option<String>; 2],
    vector: Option<Vec<String>>,
    loss: WindingLoss,
    capacitor_series: Option<String>,
}

impl Card<'_> {
    fn error(&self, detail: &str) -> anyhow::Error {
        reject(self.origin, Feature::PassiveParasitics, detail)
    }

    fn assignment(&self, index: usize) -> bool {
        self.fields
            .get(index + 1)
            .is_some_and(|span| self.statement.text[span.clone()] == *b"=")
    }

    fn value(&self, index: usize) -> Result<Range<usize>> {
        self.fields
            .get(index + 2)
            .filter(|_| self.assignment(index) && !self.assignment(index + 2))
            .filter(|span| self.statement.text[(*span).clone()] != *b"=")
            .cloned()
            .ok_or_else(|| self.error("physical setter requires an explicit scalar value"))
    }

    fn replace(&mut self, range: Range<usize>, text: String) {
        self.replacements.push((range, text.into_bytes()));
    }

    fn remove(&mut self, range: Range<usize>) {
        let start = self.statement.text[..range.start].trim_ascii_end().len();
        self.replacements.push((start..range.end, Vec::new()));
    }

    fn scalar_field(&mut self, index: usize, target: &str, omit_zero: bool) -> Result<()> {
        let value = self.value(index)?;
        let raw = &self.statement.text[value.clone()];
        if omit_zero && literal(raw) == Some(0.) {
            self.remove(self.fields[index].start..value.end);
            return Ok(());
        }
        let projected = scalar(raw, self.origin, self.budget)?;
        if self.statement.text[self.fields[index].clone()] != *target.as_bytes() {
            self.replace(self.fields[index].clone(), target.to_owned());
        }
        if raw != projected.as_bytes() {
            self.replace(value, projected);
        }
        Ok(())
    }

    fn coefficients(&mut self, index: usize) -> Result<usize> {
        if !self.assignment(index) {
            return Err(self.error("TC requires an explicit coefficient list"));
        }
        let end_index = (index + 2..self.fields.len())
            .find(|&at| {
                let field = &self.statement.text[self.fields[at].clone()];
                self.assignment(at)
                    || [b"noiseless".as_slice(), b"noisy", b"verbose", b"satasym"]
                        .iter()
                        .any(|key| field.eq_ignore_ascii_case(key))
            })
            .unwrap_or(self.fields.len());
        let end = self.fields[end_index - 1].end;
        let raw = self.statement.text[self.fields[index + 1].end..end].trim_ascii();
        let raw = raw
            .strip_prefix(b"(")
            .and_then(|inner| inner.strip_suffix(b")"))
            .unwrap_or(raw);
        let entries = lexical::waveform_tokens(raw)?;
        if entries.is_empty() {
            return Err(self.error("empty QSPICE temperature coefficient list"));
        }
        self.budget
            .charge(Resource::GeneratedNodes, entries.len())?;
        let values = entries
            .into_iter()
            .map(|span| scalar(&raw[span], self.origin, self.budget))
            .collect::<Result<Vec<_>>>()?;
        self.vector = Some(values);
        self.remove(self.fields[index].start..end);
        self.physical = true;
        Ok(end_index)
    }

    fn add_field(&mut self, index: usize, key: &[u8]) -> Result<usize> {
        let canonical = if key == b"tref" {
            b"tnom".to_vec()
        } else {
            key.to_vec()
        };
        if !self.seen.insert(canonical) {
            return Err(self.error("duplicate physical passive setter"));
        }
        match key {
            b"rpar" | b"rser" if self.inductor => {
                let value = self.take_scalar(index)?;
                self.physical |= literal(value.as_bytes()) != Some(0.);
                if key == b"rpar" {
                    self.loss.parallel = Some(value);
                } else {
                    self.loss.series = Some(value);
                }
            }
            b"q" | b"qser" | b"frequency" if self.inductor => {
                let value = self.take_scalar(index)?;
                match key {
                    b"q" => {
                        self.loss.quality = Some(value);
                        self.loss.mode = Some(QualityMode::Parallel);
                    }
                    b"qser" => {
                        self.loss.quality_series = Some(value);
                        self.loss.mode = Some(QualityMode::Series);
                    }
                    _ => self.loss.frequency = Some(value),
                }
                self.physical = true;
            }
            b"rpar" | b"rser" | b"cpar" => {
                let target = match key {
                    b"rpar" if !self.inductor => "pn_rstorage_shunt",
                    b"rpar" => "pn_rparallel",
                    b"rser" => "pn_rseries",
                    _ if self.inductor => "pn_cparallel",
                    _ => {
                        return Err(self
                            .error("external capacitor parasitic requires a qualified topology"));
                    }
                };
                let value = self.value(index)?;
                self.physical |= literal(&self.statement.text[value.clone()]) != Some(0.);
                if key == b"rser" {
                    self.capacitor_series = Some(scalar(
                        &self.statement.text[value],
                        self.origin,
                        self.budget,
                    )?);
                }
                self.scalar_field(index, target, true)?;
            }
            b"m" => self.multiplicity(index)?,
            b"temp" => self.scalar_field(index, "temp", false)?,
            b"tnom" | b"tref" => {
                self.physical = true;
                self.scalar_field(index, "pn_storage_tnom", false)?;
            }
            b"tc" => return self.coefficients(index),
            b"tc1" | b"tc2" => self.thermal_coefficient(index, usize::from(key == b"tc2"))?,
            b"noiseless" => return self.noiseless(index),
            b"verbose" if self.inductor => return self.ignored_setter(index, key),
            // QSPICE warns about NOISY and ignores it. It is not the
            // inverse of NOISELESS, regardless of value or setter order.
            b"noisy" => return self.ignored_setter(index, key),
            b"capacitance" | b"inductance" => {
                return Err(self.error("duplicate or misplaced primary storage assignment"));
            }
            b"ic" => {
                self.physical = true;
                self.scalar_field(index, "ic", false)?;
            }
            b"lser" | b"q" | b"qser" | b"frequency" => {
                return Err(self.error(
                    "source-specific loss or noise policy requires a qualified physical law",
                ));
            }
            b"isat" | b"lsat" | b"satfrac" | b"vsat" | b"csat" | b"vsatoffset" | b"satasym" => {
                return Err(reject(
                    self.origin,
                    Feature::ModelLaw,
                    "nonlinear storage requires a qualified constitutive law",
                ));
            }
            _ => return Ok(index + if self.assignment(index) { 3 } else { 1 }),
        }
        Ok(index + 3)
    }

    fn thermal_coefficient(&mut self, index: usize, coefficient: usize) -> Result<()> {
        let value = self.value(index)?;
        let projected = scalar(
            &self.statement.text[value.clone()],
            self.origin,
            self.budget,
        )?;
        if let Some(vector) = &mut self.vector {
            if vector.len() <= coefficient {
                vector.resize(coefficient + 1, "0".to_owned());
            }
            vector[coefficient] = projected;
        } else {
            self.thermal[coefficient] = Some(projected);
        }
        self.remove(self.fields[index].start..value.end);
        self.physical = true;
        Ok(())
    }

    fn multiplicity(&mut self, index: usize) -> Result<()> {
        let span = self.value(index)?;
        let raw = &self.statement.text[span.clone()];
        let value = literal(raw);
        self.physical |= value.is_none_or(|value| value <= 0.);
        if self.inductor && value.is_some_and(|value| value < 0.) {
            return Err(self.error("negative winding multiplicity"));
        }
        let projected = if let Some(value) = value {
            if value <= 0. {
                "0".to_owned()
            } else {
                std::str::from_utf8(raw)?.to_owned()
            }
        } else {
            let expression = scalar(raw, self.origin, self.budget)?;
            let expression = inner_scalar(&expression);
            if self.inductor {
                // Reject negative candidates during occurrence scalar binding.
                format!("{{({expression})/(({expression})>=0)}}")
            } else {
                format!("{{max(0,({expression}))}}")
            }
        };
        self.replace(self.fields[index].clone(), "m".to_owned());
        self.replace(span, projected);
        Ok(())
    }

    fn ignored_setter(&mut self, index: usize, key: &[u8]) -> Result<usize> {
        let (span, count) = if self.assignment(index) {
            let value = self.value(index)?;
            (self.fields[index].start..value.end, 3)
        } else {
            (self.fields[index].clone(), 1)
        };
        self.seen.remove(key);
        self.remove(span);
        Ok(index + count)
    }

    fn take_scalar(&mut self, index: usize) -> Result<String> {
        let value = self.value(index)?;
        let projected = scalar(
            &self.statement.text[value.clone()],
            self.origin,
            self.budget,
        )?;
        self.remove(self.fields[index].start..value.end);
        Ok(projected)
    }

    fn noiseless(&mut self, index: usize) -> Result<usize> {
        let count = if self.assignment(index) {
            let value = self.value(index)?;
            let raw = &self.statement.text[value.clone()];
            let expression = scalar(raw, self.origin, self.budget)?;
            self.remove(self.fields[index].start..value.end);
            self.additions.push(format!(
                "pn_noiseless={{({})>0.5}}",
                inner_scalar(&expression)
            ));
            3
        } else {
            self.remove(self.fields[index].clone());
            self.additions.push("pn_noiseless=1".to_owned());
            1
        };
        self.physical = true;
        Ok(index + count)
    }

    fn inductor_damping(&mut self, lft: Option<f64>, main: &Range<usize>) -> Result<()> {
        if !self.inductor {
            return Ok(());
        }
        let raw = std::str::from_utf8(&self.statement.text[main.clone()])?;
        let mut fields = self.loss.resolve(
            inner_scalar(raw),
            lft,
            self.seen.contains(b"ic".as_slice()),
            self.origin,
            self.budget,
        )?;
        self.physical |= !fields.is_empty();
        self.additions.append(&mut fields);
        Ok(())
    }

    fn thermal_noise_policy(&mut self) {
        // Electrical loss may be signed; Johnson PSD is a magnitude law.
        self.additions.push("pn_rseries_noise_abs=1".to_owned());
        if self.inductor {
            self.additions.push("pn_rparallel_noise_abs=1".to_owned());
            if self
                .additions
                .iter()
                .any(|field| field == "pn_gterminal_noise=1")
            {
                self.additions.push("pn_gterminal_noise_abs=1".to_owned());
            }
        } else {
            self.additions
                .push("pn_rstorage_shunt_noise_abs=1".to_owned());
        }
    }

    fn initial_bias(&mut self) {
        self.additions
            .push("pn_storage_bias_aggregate=1".to_owned());
        let conductance = if self.inductor { "1e-7" } else { "1000" };
        for phase in ["op", "dc", "ac", "noise", "tran"] {
            self.additions
                .push(format!("pn_bias_{phase}={conductance}"));
        }
        if self.inductor {
            self.additions.push("pn_report_dc=1".to_owned());
        } else {
            self.additions.extend([
                "pn_storage_bias_exclude_shunt=1".to_owned(),
                "pn_report_dc=2".to_owned(),
                "pn_report_dc_rstorage_factor=1".to_owned(),
            ]);
            let series = self.capacitor_series.as_deref().map_or("0", inner_scalar);
            self.additions
                .push(format!("pn_report_init={{1+(({series})==0)}}"));
            self.additions
                .push(format!("pn_report_init_rstorage_factor={{({series})==0}}"));
        }
    }

    fn finish(
        mut self,
        declarations: &Declarations,
        lft: Option<f64>,
        input: &[u8],
        edits: &mut Vec<Edit>,
    ) -> Result<()> {
        let main = self
            .fields
            .get(self.primary_index)
            .cloned()
            .context("missing primary storage value")?;
        self.inductor_damping(lft, &main)?;
        if self.physical {
            if self.primary_index == 3
                && bindings::passive_model(
                    self.statement,
                    self.origin,
                    declarations,
                    &self.statement.text[main.clone()],
                )?
            {
                return Err(
                    self.error("model-backed parasitic storage requires physical model binding")
                );
            }
            // A physical network accepts only resolved physical setters;
            // reject unknown source geometry or flags before native parsing.
            if self.seen.iter().any(|key| {
                !matches!(
                    key.as_slice(),
                    b"rpar"
                        | b"rser"
                        | b"cpar"
                        | b"m"
                        | b"temp"
                        | b"tnom"
                        | b"tc"
                        | b"tc1"
                        | b"tc2"
                        | b"noiseless"
                        | b"q"
                        | b"qser"
                        | b"frequency"
                        | b"ic"
                )
            }) {
                return Err(self.error("unqualified setter on a physical storage network"));
            }
            let coefficients = self.vector.take().or_else(|| {
                self.thermal.iter().any(Option::is_some).then(|| {
                    std::mem::take(&mut self.thermal)
                        .map(|value| value.unwrap_or_else(|| "0".to_owned()))
                        .into()
                })
            });
            if let Some(coefficients) = coefficients {
                self.additions
                    .push(format!("pn_storage_tc=({})", coefficients.join(" ")));
            }
            // An explicit zero series marker is sufficient to activate the
            // physical network even when only M or thermal setters are present.
            if !self
                .replacements
                .iter()
                .any(|(_, value)| value == b"pn_rseries")
                && !self
                    .additions
                    .iter()
                    .any(|field| field.starts_with("pn_rseries="))
            {
                self.additions.push("pn_rseries=0".to_owned());
            }
            self.thermal_noise_policy();
            // The original output current includes the physical shunts.
            // Electrical winding controls instead use the intrinsic branch.
            if self.seen.contains(b"ic".as_slice()) {
                self.initial_bias();
            } else {
                self.additions.push("pn_report_dc=1".to_owned());
            }
            if self.inductor {
                self.additions.push("pn_control=0".to_owned());
            }
        }
        if !self.additions.is_empty() {
            let suffix = format!(" {}", self.additions.join(" "));
            self.budget.charge(Resource::EmittedBytes, suffix.len())?;
            if self.primary_index == 5 {
                // The named primary is replaced in the first physical range.
                // Attach generated fields there too: the value's continuation
                // may otherwise be commented out as wholly consumed.
                let span = self.fields[3].start..main.end;
                let (_, replacement) = self
                    .replacements
                    .iter_mut()
                    .find(|(range, _)| *range == span)
                    .context("missing named storage replacement")?;
                replacement.extend_from_slice(suffix.as_bytes());
            } else {
                let end = self
                    .statement
                    .source_ranges(main.end - 1..main.end)
                    .pop()
                    .context("missing storage source anchor")?
                    .end;
                edits.push((end..end, suffix.into_bytes()));
            }
        }
        lexical::replace_spans(self.statement, input, &self.replacements, edits);
        Ok(())
    }
}

pub(super) fn rewrite(
    statement: &Statement,
    origin: &SourceOrigin,
    fields: &[Range<usize>],
    declarations: &Declarations,
    lft: Option<f64>,
    input: &[u8],
    edits: &mut Vec<Edit>,
) -> Result<()> {
    let text = &statement.text;
    let designator = text[0].to_ascii_lowercase();
    if fields.get(3..5).is_some_and(|pair| {
        text[pair[1].clone()] == *b"="
            && [b"r".as_slice(), b"c", b"l", b"q", b"flux"]
                .iter()
                .any(|key| text[pair[0].clone()].eq_ignore_ascii_case(key))
    }) {
        return Err(reject(
            origin,
            Feature::ModelLaw,
            "behavioral resistance/reactance requires a qualified Norton, Thevenin, charge or flux law",
        ));
    }
    if designator == b'r' || fields.len() < 4 {
        return Ok(());
    }
    let named_primary = fields
        .get(4)
        .is_some_and(|span| text[span.clone()] == *b"=");
    let mut card = Card {
        statement,
        origin,
        fields,
        budget: declarations.budget(),
        inductor: designator == b'l',
        primary_index: if named_primary { 5 } else { 3 },
        seen: BTreeSet::new(),
        replacements: Vec::new(),
        additions: Vec::new(),
        physical: false,
        thermal: [None, None],
        vector: None,
        loss: WindingLoss::default(),
        capacitor_series: None,
    };
    if named_primary {
        let expected = if card.inductor {
            b"inductance".as_slice()
        } else {
            b"capacitance".as_slice()
        };
        if !text[fields[3].clone()].eq_ignore_ascii_case(expected) {
            return Err(card.error("unqualified primary storage assignment"));
        }
        let value = card.value(3)?;
        let projected = scalar(&text[value.clone()], origin, declarations.budget())?;
        card.replace(fields[3].start..value.end, projected);
    }
    let mut index = card.primary_index + 1;
    while index < fields.len() {
        let key = text[fields[index].clone()].to_ascii_lowercase();
        index = card.add_field(index, &key)?;
    }
    card.finish(declarations, lft, input, edits)
}
