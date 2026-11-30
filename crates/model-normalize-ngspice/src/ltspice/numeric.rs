//! Decimal conversion observed in `LTspice` numeric expressions.
//!
//! The significand is accumulated in binary64, not rounded from an exact
//! decimal. The fractional digit loop stops at a magnitude of `1e21`, and
//! engineering suffixes participate in the decimal exponent before scaling.

use anyhow::{Result, ensure};

#[derive(Debug)]
pub struct NumericRangeError {
    raw: String,
    reason: &'static str,
}

impl std::fmt::Display for NumericRangeError {
    fn fmt(&self, out: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(out, "{} numeric literal {}", self.reason, self.raw)
    }
}

impl std::error::Error for NumericRangeError {}

fn finite(value: f64, raw: &str) -> Result<f64> {
    ensure!(
        value.is_finite(),
        NumericRangeError {
            raw: raw.to_owned(),
            reason: "nonfinite"
        }
    );
    Ok(value)
}

const SMALL_POWERS: [f64; 129] = [
    1e-64, 1e-63, 1e-62, 1e-61, 1e-60, 1e-59, 1e-58, 1e-57, 1e-56, 1e-55, 1e-54, 1e-53, 1e-52,
    1e-51, 1e-50, 1e-49, 1e-48, 1e-47, 1e-46, 1e-45, 1e-44, 1e-43, 1e-42, 1e-41, 1e-40, 1e-39,
    1e-38, 1e-37, 1e-36, 1e-35, 1e-34, 1e-33, 1e-32, 1e-31, 1e-30, 1e-29, 1e-28, 1e-27, 1e-26,
    1e-25, 1e-24, 1e-23, 1e-22, 1e-21, 1e-20, 1e-19, 1e-18, 1e-17, 1e-16, 1e-15, 1e-14, 1e-13,
    1e-12, 1e-11, 1e-10, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1, 1e0, 1e1, 1e2, 1e3,
    1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10, 1e11, 1e12, 1e13, 1e14, 1e15, 1e16, 1e17, 1e18, 1e19, 1e20,
    1e21, 1e22, 1e23, 1e24, 1e25, 1e26, 1e27, 1e28, 1e29, 1e30, 1e31, 1e32, 1e33, 1e34, 1e35, 1e36,
    1e37, 1e38, 1e39, 1e40, 1e41, 1e42, 1e43, 1e44, 1e45, 1e46, 1e47, 1e48, 1e49, 1e50, 1e51, 1e52,
    1e53, 1e54, 1e55, 1e56, 1e57, 1e58, 1e59, 1e60, 1e61, 1e62, 1e63, 1e64,
];

fn scale_decimal(mut value: f64, exponent: i64) -> f64 {
    if value == 0.0 {
        return value;
    }
    if let Some(power) = exponent
        .checked_add(64)
        .and_then(|index| usize::try_from(index).ok())
        .and_then(|index| SMALL_POWERS.get(index))
    {
        return value * power;
    }

    // Beyond the table, accumulate a quarter exponent, square twice, then
    // multiply the significand before applying the remainder. In particular,
    // combining the scale factors first changes results near underflow.
    let factor = if exponent < 0 { 0.1 } else { 10.0 };
    let magnitude = exponent.unsigned_abs().min(400);
    let mut quarter = 1.0;
    for _ in 0..magnitude / 4 {
        quarter *= factor;
    }
    let half = quarter * quarter;
    value *= half * half;
    for _ in 0..magnitude % 4 {
        value *= factor;
    }
    value
}

fn digits(text: &mut &[u8], mut consume: impl FnMut(u8)) -> bool {
    let mut seen = false;
    while let Some((&digit, rest)) = text.split_first() {
        if !digit.is_ascii_digit() {
            break;
        }
        consume(digit - b'0');
        *text = rest;
        seen = true;
    }
    seen
}

const fn sign(text: &mut &[u8]) -> bool {
    match text.split_first() {
        Some((b'-', rest)) => {
            *text = rest;
            true
        }
        Some((b'+', rest)) => {
            *text = rest;
            false
        }
        _ => false,
    }
}

fn significand(text: &mut &[u8]) -> Result<(f64, i64)> {
    let mut value = 0.0;
    let mut fraction = 0_i64;
    let integer_seen = digits(text, |digit| {
        value *= 10.0;
        value += f64::from(digit);
    });
    let fraction_seen = text.strip_prefix(b".").is_some_and(|rest| {
        *text = rest;
        digits(text, |digit| {
            if value < 1e21 {
                value *= 10.0;
                value += f64::from(digit);
                fraction = fraction.saturating_add(1);
            }
        })
    });
    ensure!(
        integer_seen || fraction_seen,
        "expected numeric significand"
    );
    Ok((value, -fraction))
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Grammar {
    Field,
    Behavioral,
    Parameter,
}

fn explicit_exponent(text: &mut &[u8], grammar: Grammar) -> Result<i64> {
    let Some((&marker, rest)) = text.split_first() else {
        return Ok(0);
    };
    let scientific = matches!(marker, b'e' | b'E')
        && rest
            .first()
            .is_some_and(|byte| matches!(byte, b'+' | b'-' | b'0'..=b'9'));
    // Physical numeric fields additionally accept an unsigned D exponent.
    // In expressions D is a unit suffix, so D-2 means subtraction.
    let unsigned_d = grammar == Grammar::Field
        && matches!(marker, b'd' | b'D')
        && rest.first().is_some_and(u8::is_ascii_digit);
    if !scientific && !unsigned_d {
        ensure!(
            grammar != Grammar::Parameter || !matches!(marker, b'e' | b'E'),
            "expected parameter exponent digits"
        );
        return Ok(0);
    }
    *text = rest;
    let negative = sign(text);
    let mut exponent = 0_i64;
    ensure!(
        digits(text, |digit| {
            exponent = exponent.saturating_mul(10).saturating_add(i64::from(digit));
        }) || grammar != Grammar::Parameter,
        "expected exponent digits"
    );
    Ok(if negative { -exponent } else { exponent })
}

fn suffix(text: &[u8]) -> Result<(i64, bool)> {
    ensure!(
        text.iter().all(u8::is_ascii_alphabetic),
        "invalid numeric suffix"
    );
    let prefix = text.get(..3);
    if prefix.is_some_and(|word| word.eq_ignore_ascii_case(b"meg")) {
        return Ok((6, false));
    }
    if prefix.is_some_and(|word| word.eq_ignore_ascii_case(b"mil")) {
        return Ok((-6, true));
    }
    Ok((
        match text.first().map(u8::to_ascii_lowercase) {
            Some(b't') => 12,
            Some(b'g') => 9,
            Some(b'k') => 3,
            Some(b'm') => -3,
            Some(b'u') => -6,
            Some(b'n') => -9,
            Some(b'p') => -12,
            Some(b'f') => -15,
            _ => 0,
        },
        false,
    ))
}

/// Decode one ordinary numeric literal using the `LTspice` expression grammar.
///
/// This is the direct conversion, before any parameter-substitution formatting.
/// Percent syntax belongs to the surrounding expression grammar.
///
/// # Errors
/// Returns an error for malformed or nonfinite numeric literals.
pub fn parse_numeric_literal(raw: &str) -> Result<f64> {
    decode(raw, 0, Grammar::Behavioral)
}

/// Decode an ordinary physical numeric field, including unsigned D exponents.
///
/// # Errors
/// Malformed or nonfinite numeric literals.
pub fn parse_field_literal(raw: &str) -> Result<f64> {
    decode(raw, 0, Grammar::Field)
}

fn decode(raw: &str, extra_exponent: i64, grammar: Grammar) -> Result<f64> {
    let mut text = raw.trim().as_bytes();
    let negative = sign(&mut text);
    let (mut value, fraction) = significand(&mut text)?;
    let exponent = explicit_exponent(&mut text, grammar)?;
    let (engineering, mil) = suffix(text)?;
    if mil {
        value *= 25.4;
    }
    let value = scale_decimal(
        value,
        exponent
            .saturating_add(fraction)
            .saturating_add(engineering)
            .saturating_add(extra_exponent),
    );
    finite(if negative { -value } else { value }, raw)
}

/// Decode a percent literal in the runtime grammar. An embedded percent
/// separator (`3%25`) first converts the fractional mantissa, then scales it;
/// a trailing percent suffix instead adds -2 to the engineering exponent.
pub fn percent_value(whole: &str, fraction: &str, physical_field: bool) -> Result<f64> {
    if fraction.is_empty() {
        return decode(
            whole,
            -2,
            if physical_field {
                Grammar::Field
            } else {
                Grammar::Behavioral
            },
        );
    }
    ensure!(
        whole.bytes().all(|byte| byte.is_ascii_digit()),
        "fractional percent suffix requires an integer prefix"
    );
    Ok(parse_numeric_literal(&format!("{whole}.{fraction}"))? * 0.01)
}

/// Convert a literal used in the static parameter expression grammar.
/// Unlike the behavioral decoder, static arithmetic uses a correctly
/// rounded decimal conversion followed by engineering scaling.
///
/// # Errors
/// Malformed or nonfinite numeric literals.
pub fn parse_parameter_literal(raw: &str) -> Result<f64> {
    let raw = raw.trim();
    let mut tail = raw.as_bytes();
    sign(&mut tail);
    significand(&mut tail)?;
    let nonzero_significand = raw[..raw.len() - tail.len()]
        .bytes()
        .any(|byte| matches!(byte, b'1'..=b'9'));
    explicit_exponent(&mut tail, Grammar::Parameter)?;
    let (exponent, mil) = suffix(tail)?;
    let mantissa = finite(raw[..raw.len() - tail.len()].parse::<f64>()?, raw)?;
    ensure!(
        mantissa != 0.0 || !nonzero_significand,
        NumericRangeError {
            raw: raw.to_owned(),
            reason: "underflowed static"
        }
    );
    let scale = if mil {
        25.4e-6
    } else {
        scale_decimal(1.0, exponent)
    };
    let value = mantissa * scale;
    finite(value, raw)
}

/// Convert the static value consumed by a runtime parameter substitution.
///
/// The simulator emits 15 significant decimal digits (general format) before
/// the direct runtime parser consumes the generated literal.
///
/// # Errors
/// A nonfinite value, or a substituted value outside the finite range.
pub fn substitute_parameter(value: f64) -> Result<f64> {
    use anyhow::Context as _;
    use std::fmt::Write as _;
    ensure!(value.is_finite(), "nonfinite parameter substitution");
    if value == 0.0 {
        return Ok(value);
    }
    let scientific = format!("{:.14e}", value.abs());
    let (mantissa, exponent) = scientific
        .split_once('e')
        .context("missing decimal exponent")?;
    let exponent = exponent.parse::<i32>()?;
    let digits = mantissa.replace('.', "");
    let digits = digits.trim_end_matches('0');
    let mut raw = String::new();
    if value.is_sign_negative() {
        raw.push('-');
    }
    if (-4..15).contains(&exponent) {
        let point = exponent + 1;
        if point <= 0 {
            raw.push_str("0.");
            for _ in 0..-point {
                raw.push('0');
            }
            raw.push_str(digits);
        } else {
            let point = usize::try_from(point)?;
            if point >= digits.len() {
                raw.push_str(digits);
                for _ in digits.len()..point {
                    raw.push('0');
                }
            } else {
                raw.push_str(&digits[..point]);
                raw.push('.');
                raw.push_str(&digits[point..]);
            }
        }
    } else {
        raw.push_str(&digits[..1]);
        if digits.len() > 1 {
            raw.push('.');
            raw.push_str(&digits[1..]);
        }
        write!(raw, "e{exponent}")?;
    }
    parse_numeric_literal(&raw)
}

/// Lower a physical field at its occurrence boundary. A direct literal is
/// decoded once; a static braced expression is substituted only by consumers
/// that implement the exact prepared scalar contract.
pub(super) fn physical_field<'a>(
    raw: &'a str,
    target: super::NumericTarget,
    budget: &model_preprocess_command::WorkBudget,
) -> Result<Option<std::borrow::Cow<'a, str>>> {
    use crate::{
        model_card::parse_spice_constant,
        param_expression::{LtspicePhase, lower_ltspice, parse_ltspice_numeric_field},
    };
    use model_preprocess_command::Resource;
    use std::borrow::Cow;
    let raw = raw.trim();
    budget.charge(Resource::EvaluationSteps, raw.len())?;
    if target == super::NumericTarget::Prepared
        && super::functions::is_phase_selection(raw, budget)?
    {
        return Ok(Some(Cow::Borrowed(raw)));
    }
    match parse_ltspice_numeric_field(raw) {
        Ok(value) => {
            return Ok(Some(
                if parse_spice_constant(raw).is_ok_and(|native| native.to_bits() == value.to_bits())
                    && parse_parameter_literal(raw)
                        .is_ok_and(|static_value| static_value.to_bits() == value.to_bits())
                {
                    Cow::Borrowed(raw)
                } else {
                    Cow::Owned(value.to_string())
                },
            ));
        }
        Err(error) if error.downcast_ref::<NumericRangeError>().is_some() => return Err(error),
        Err(_) => {}
    }
    if let Some(inner) = raw
        .strip_prefix('{')
        .and_then(|tail| tail.strip_suffix('}'))
        .or_else(|| {
            raw.strip_prefix('\'')
                .and_then(|tail| tail.strip_suffix('\''))
        })
    {
        if target == super::NumericTarget::Prepared {
            let lowered = lower_ltspice(inner, LtspicePhase::Static, budget)?;
            return Ok(Some(Cow::Owned(format!(
                "{{ltspice_substitute({})}}",
                lowered.replace('{', "(").replace('}', ")")
            ))));
        }
        let lowered = crate::param_expression::lower_ltspice_if_needed(
            inner,
            LtspicePhase::Static,
            super::operators::needs_lowering(inner.as_bytes()),
            budget,
        )?;
        return Ok(Some(lowered.map_or(Cow::Borrowed(raw), |expression| {
            Cow::Owned(format!("{{{expression}}}"))
        })));
    }

    Ok(None)
}
