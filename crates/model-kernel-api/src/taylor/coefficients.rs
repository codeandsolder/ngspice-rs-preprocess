//! Allocation-free normalized Taylor recurrences over caller-owned storage.
//!
//! An input slice is a polynomial with its first element the exact constant
//! coefficient. Missing higher coefficients are zero. The output slice
//! explicitly selects the truncation order, independently of input lengths.
//! These functions neither allocate coefficients nor require a padded input.
//!
//! Shape and singular-domain errors are returned immediately. Arithmetic
//! overflow and other nonfinite participating terms follow IEEE arithmetic.
//! Terms beyond the requested output or outside operand support are not
//! evaluated; callers must reject nonfinite results at their evaluation boundary.
use super::MAX_ORDER;
use crate::{Error, Result};
use std::cmp::Ordering;

fn check_shapes(output: &[f64], inputs: &[&[f64]]) -> Result<()> {
    if std::iter::once(output)
        .chain(inputs.iter().copied())
        .any(|series| series.is_empty() || series.len() > MAX_ORDER + 1)
    {
        return Err(Error::Shape("normalized Taylor coefficient length"));
    }
    Ok(())
}

#[inline]
fn coefficient(series: &[f64], degree: usize) -> f64 {
    series.get(degree).copied().unwrap_or(0.)
}

/// The overlap contributing to degree n, in ascending left degree.
/// Missing terms are omitted, not materialized as zero padding.
#[inline]
fn overlap<'a>(lhs: &'a [f64], rhs: &'a [f64], n: usize) -> (usize, &'a [f64], &'a [f64]) {
    let first = n.saturating_add(1).saturating_sub(rhs.len());
    let last = (n + 1).min(lhs.len());
    if first >= last || rhs.is_empty() {
        return (0, &[], &[]);
    }
    (first, &lhs[first..last], &rhs[n + 1 - last..=n - first])
}

#[inline]
fn convolution(lhs: &[f64], rhs: &[f64], degree: usize, seed: f64) -> f64 {
    let (_, lhs, rhs) = overlap(lhs, rhs, degree);
    lhs.iter()
        .zip(rhs.iter().rev())
        .fold(seed, |sum, (&a, &b)| a.mul_add(b, sum))
}

#[inline]
fn differentiated_product(input: &[f64], slope: &[f64], degree: usize) -> f64 {
    let (first, lhs, rhs) = overlap(&input[1..], slope, degree - 1);
    (1_u32..)
        .skip(first)
        .zip(lhs)
        .zip(rhs.iter().rev())
        .fold(0., |sum, ((k, &x), &y)| (f64::from(k) * x).mul_add(y, sum))
}

/// Compare a right-hand germ to a scalar boundary. Signed zeros compare
/// equally; the first nonzero higher coefficient selects the side at equality.
/// A NaN encountered in the comparison yields no ordering.
#[must_use = "the ordering selects the constitutive branch"]
pub fn compare(input: &[f64], boundary: f64) -> Option<Ordering> {
    if input.len() > MAX_ORDER + 1 {
        return None;
    }
    let (constant, higher) = input.split_first()?;
    let ordering = constant.partial_cmp(&boundary)?;
    if ordering != Ordering::Equal {
        return Some(ordering);
    }
    higher
        .iter()
        .find(|&&value| value != 0.)
        .map_or(Some(Ordering::Equal), |value| value.partial_cmp(&0.))
}

/// Truncated product. A scalar factor uses direct multiplication; the
/// constant coefficient uses scalar multiplication even for nonconstant inputs,
/// preserving its IEEE signed-zero behavior.
/// # Errors
/// Empty or excessive input or output order.
pub fn multiply(lhs: &[f64], rhs: &[f64], output: &mut [f64]) -> Result<()> {
    check_shapes(output, &[lhs, rhs])?;
    if lhs.len() == 1 || rhs.len() == 1 {
        let (factor, series) = if lhs.len() == 1 {
            (lhs[0], rhs)
        } else {
            (rhs[0], lhs)
        };
        for (degree, dst) in output.iter_mut().enumerate() {
            *dst = factor * coefficient(series, degree);
        }
    } else {
        output[0] = lhs[0] * rhs[0];
        for (degree, dst) in output.iter_mut().enumerate().skip(1) {
            *dst = convolution(lhs, rhs, degree, 0.);
        }
    }
    Ok(())
}

/// Truncated coefficientwise fused multiply-add, including the scalar
/// constant term and zero-extended lower-degree operands.
/// # Errors
/// Empty or excessive input or output order.
pub fn mul_add(lhs: &[f64], rhs: &[f64], addend: &[f64], output: &mut [f64]) -> Result<()> {
    check_shapes(output, &[lhs, rhs, addend])?;
    if lhs.len() == 1 || rhs.len() == 1 {
        let (factor, series) = if lhs.len() == 1 {
            (lhs[0], rhs)
        } else {
            (rhs[0], lhs)
        };
        for (degree, dst) in output.iter_mut().enumerate() {
            *dst = factor.mul_add(coefficient(series, degree), coefficient(addend, degree));
        }
    } else {
        output[0] = lhs[0].mul_add(rhs[0], addend[0]);
        for (degree, dst) in output.iter_mut().enumerate().skip(1) {
            *dst = convolution(lhs, rhs, degree, coefficient(addend, degree));
        }
    }
    Ok(())
}

/// Formal quotient of two normalized germs, including a scalar denominator.
/// # Errors
/// Invalid coefficient lengths or a zero/nonfinite constant denominator.
pub fn divide(numerator: &[f64], denominator: &[f64], output: &mut [f64]) -> Result<()> {
    check_shapes(output, &[numerator, denominator])?;
    let leading = denominator[0];
    if leading == 0. || !leading.is_finite() {
        return Err(Error::Domain("singular Taylor denominator".into()));
    }
    if denominator.len() == 1 {
        for (degree, dst) in output.iter_mut().enumerate() {
            *dst = coefficient(numerator, degree) / leading;
        }
    } else {
        for degree in 0..output.len() {
            let (_, a, b) = if degree == 0 {
                (0, &[][..], &[][..])
            } else {
                overlap(&denominator[1..], &output[..degree], degree - 1)
            };
            let remainder = a
                .iter()
                .zip(b.iter().rev())
                .fold(coefficient(numerator, degree), |sum, (&x, &y)| {
                    (-x).mul_add(y, sum)
                });
            output[degree] = remainder / leading;
        }
    }
    Ok(())
}

/// Integrate the chain rule from a supplied outer value and slope germ:
/// y' = x' * slope. A short slope or input broadcasts its missing terms as zero.
/// # Errors
/// Empty or excessive input or output order.
pub fn compose_derivative(
    input: &[f64],
    value: f64,
    slope: &[f64],
    output: &mut [f64],
) -> Result<()> {
    check_shapes(output, &[input, slope])?;
    output[0] = value;
    for (degree, n) in (1..output.len()).zip(1_u32..) {
        output[degree] = differentiated_product(input, slope, degree) / f64::from(n);
    }
    Ok(())
}

/// Exponential recurrence y' = x' * y, with an explicitly evaluated constant
/// term. This also represents a scaled exponential without overflow of its
/// unscaled primal.
/// # Errors
/// Empty or excessive input or output order.
pub fn exp_with_value(input: &[f64], value: f64, output: &mut [f64]) -> Result<()> {
    check_shapes(output, &[input])?;
    output[0] = value;
    for (degree, n) in (1..output.len()).zip(1_u32..) {
        output[degree] = differentiated_product(input, &output[..degree], degree) / f64::from(n);
    }
    Ok(())
}

/// Positive square-root recurrence, or the exact constant zero germ.
///
/// A nonconstant germ at zero is not determined by the retained input
/// coefficients and is rejected rather than padded into a fictitious root.
/// # Errors
/// Invalid coefficient lengths, nonfinite/negative primal, or singular zero.
pub fn sqrt(input: &[f64], output: &mut [f64]) -> Result<()> {
    check_shapes(output, &[input])?;
    let value = input[0];
    if value == 0. && input[1..].iter().all(|&x| x == 0.) {
        for (degree, dst) in output.iter_mut().enumerate() {
            *dst = coefficient(input, degree);
        }
        return Ok(());
    }
    if value <= 0. || !value.is_finite() {
        return Err(Error::Domain("nonregular Taylor square root".into()));
    }
    let root = value.sqrt();
    output[0] = root;
    for degree in 1..output.len() {
        let inner = &output[1..degree];
        let remainder = inner
            .iter()
            .zip(inner.iter().rev())
            .fold(coefficient(input, degree), |sum, (&a, &b)| {
                (-a).mul_add(b, sum)
            });
        output[degree] = (remainder / root) * 0.5;
    }
    Ok(())
}

/// Hyperbolic tangent with a stable first slope even in saturation.
///
/// The workspace has exactly one fewer coefficient than the output. It
/// stores the local slope 1-y²; its constant is evaluated independently
/// from the rounded tangent, so derivatives do not vanish when tanh(x)
/// rounds to ±1. No coefficient storage is allocated.
/// # Errors
/// Invalid input, output or workspace shape, or nonfinite primal.
pub fn tanh(input: &[f64], output: &mut [f64], slope: &mut [f64]) -> Result<()> {
    check_shapes(output, &[input])?;
    if slope.len() != output.len() - 1 {
        return Err(Error::Shape("normalized tangent slope workspace"));
    }
    let value = input[0];
    if !value.is_finite() {
        return Err(Error::Domain("nonfinite Taylor tangent".into()));
    }
    output[0] = value.tanh();
    if slope.is_empty() {
        return Ok(());
    }
    let exponent = -2. * value.abs();
    let tail = exponent.exp();
    // In the subnormal tail, form 4*exp(exponent) before rounding
    // exp(exponent) itself to zero.
    let numerator = if tail >= f64::MIN_POSITIVE {
        4. * tail
    } else {
        2_f64.mul_add(std::f64::consts::LN_2, exponent).exp()
    };
    let denominator = 1. + tail;
    slope[0] = numerator / (denominator * denominator);
    for (degree, n) in (1..output.len()).zip(1_u32..) {
        if degree > 1 {
            slope[degree - 1] = -convolution(&output[..degree], &output[..degree], degree - 1, 0.);
        }
        output[degree] = differentiated_product(input, &slope[..degree], degree) / f64::from(n);
    }
    Ok(())
}
