//! `LTspice` 24.0.12 source selectors for the fixed BSIM3 v3.3.0 implementation.
//!
//! LEVEL/VLEVEL and VERSION are ordered setters. The former selects a model
//! implementation; the latter does not select a historical Berkeley kernel.
use super::parse_parameter_literal;
use crate::model_card::ModelCard;
use anyhow::{Context, Result, ensure};

/// The selected level and the source version diagnostic, independent of the
/// physical model's fixed revision.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct Bsim3Selection {
    pub level: i32,
    pub version: Option<String>,
    pub unrecognized_version: bool,
}

/// Resolve the last LEVEL or VLEVEL setter using `LTspice`'s nearest integer
/// conversion. An omitted level selects the classic level-one model.
///
/// # Errors
/// Invalid, missing, unresolved or out-of-range selector value.
pub fn mos_level(card: &ModelCard, mut evaluate: impl FnMut(&str) -> Result<f64>) -> Result<i32> {
    level_fields(
        card.parameters
            .iter()
            .map(|p| (p.name.as_str(), p.expression.as_deref())),
        &mut evaluate,
    )
}

fn level_fields<'a>(
    fields: impl DoubleEndedIterator<Item = (&'a str, Option<&'a str>)>,
    mut evaluate: impl FnMut(&str) -> Result<f64>,
) -> Result<i32> {
    let Some((name, expression)) = fields.rev().find(|(name, _)| {
        name.eq_ignore_ascii_case("level") || name.eq_ignore_ascii_case("vlevel")
    }) else {
        return Ok(1);
    };
    let raw = required_value(name, expression)?;
    let value = parse_parameter_literal(raw)
        .or_else(|_| evaluate(raw))?
        .round();
    ensure!(
        value.is_finite() && value >= f64::from(i32::MIN) && value <= f64::from(i32::MAX),
        "invalid LTspice MOS level {raw}"
    );
    #[expect(
        clippy::cast_possible_truncation,
        reason = "rounded value checked against i32 bounds"
    )]
    let level = value as i32;
    Ok(level)
}

fn required_value<'a>(name: &str, expression: Option<&'a str>) -> Result<&'a str> {
    expression
        .filter(|value| !value.trim().is_empty())
        .with_context(|| format!("LTspice {name} requires a value"))
}

fn integer_prefix(component: &str) -> Result<i32> {
    let component = component.trim_start();
    let sign = usize::from(component.starts_with(['+', '-']));
    let end = sign
        + component.as_bytes()[sign..]
            .iter()
            .take_while(|byte| byte.is_ascii_digit())
            .count();
    ensure!(
        end > sign,
        "invalid LTspice BSIM3 VERSION component {component}"
    );
    Ok(component[..end].parse()?)
}

fn version_is_recognized(raw: &str) -> Result<bool> {
    // The source compares integer components, not decimal or floating-point
    // version numbers. Trailing zero components do not change the version.
    let mut parts = raw
        .split(['.', ' ', '\t'])
        .filter(|part| !part.is_empty())
        .map(integer_prefix);
    let major = parts.next().context("missing LTspice BSIM3 VERSION")??;
    let mut ordering = std::cmp::Ordering::Equal;
    for (index, part) in parts.enumerate() {
        let expected = if index == 0 { 3 } else { 0 };
        let part = part?;
        if ordering.is_eq() {
            ordering = part.cmp(&expected);
        }
    }
    Ok(major == 3 && !ordering.is_gt())
}

fn version_value(raw: &str, evaluate: &mut impl FnMut(&str) -> Result<f64>) -> Result<String> {
    let raw = raw.trim();
    if let Some(quoted) = raw
        .strip_prefix('"')
        .and_then(|tail| tail.strip_suffix('"'))
    {
        return Ok(quoted.to_owned());
    }
    if raw.starts_with(['+', '-']) || raw.as_bytes().first().is_some_and(u8::is_ascii_digit) {
        return Ok(raw.to_owned());
    }
    let value = evaluate(raw)?;
    ensure!(value.is_finite(), "nonfinite LTspice BSIM3 VERSION");
    Ok(value.to_string())
}

/// Resolve the ordered source selection of an `LTspice` BSIM3 declaration.
///
/// Other MOS levels and non-MOS families do not select this physical model.
/// The caller supplies the lexical scalar evaluator for symbolic selectors.
///
/// # Errors
/// Invalid level or version syntax, or unresolved selector expression.
pub fn select_bsim3(
    card: &ModelCard,
    mut evaluate: impl FnMut(&str) -> Result<f64>,
) -> Result<Option<Bsim3Selection>> {
    if !card.family.eq_ignore_ascii_case("nmos") && !card.family.eq_ignore_ascii_case("pmos") {
        return Ok(None);
    }
    select_bsim3_fields(
        card.parameters
            .iter()
            .map(|p| (p.name.as_str(), p.expression.as_deref())),
        &mut evaluate,
    )
}

/// Resolve source selectors on an already typed MOS recipe, without rebuilding text.
///
/// # Errors
/// Invalid or unresolved ordered selectors.
pub fn select_bsim3_fields<'a>(
    fields: impl DoubleEndedIterator<Item = (&'a str, Option<&'a str>)> + Clone,
    mut evaluate: impl FnMut(&str) -> Result<f64>,
) -> Result<Option<Bsim3Selection>> {
    let level = level_fields(fields.clone(), &mut evaluate)?;
    if !matches!(level, 7 | 8 | 49) {
        return Ok(None);
    }
    let version = fields
        .rev()
        .find(|(name, _)| name.eq_ignore_ascii_case("version"))
        .map(|(name, expression)| version_value(required_value(name, expression)?, &mut evaluate))
        .transpose()?;
    let unrecognized_version = version
        .as_deref()
        .map(version_is_recognized)
        .transpose()?
        .is_some_and(|recognized| !recognized);
    Ok(Some(Bsim3Selection {
        level,
        version,
        unrecognized_version,
    }))
}
