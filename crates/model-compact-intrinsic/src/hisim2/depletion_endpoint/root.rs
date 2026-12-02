//! Bracketed scalar solve for the coupled endpoint equations.

use crate::ModelError;

// A periodic bisection prevents a nearly tangent Newton step from indefinitely
// retaining a wide bracket. The limit also covers a pure f64 bisection of the
// physical voltage range to rounding precision.
const ITERATIONS: usize = 256;
const BISECT_PERIOD: usize = 4;

pub(super) fn bracketed(
    mut low: f64,
    mut high: f64,
    evaluate: impl Fn(f64) -> Result<(f64, f64), ModelError>,
) -> Result<f64, ModelError> {
    let (mut fl, _) = evaluate(low)?;
    let (mut fh, _) = evaluate(high)?;
    if fl == 0. {
        return Ok(low);
    }
    if fh == 0. {
        return Ok(high);
    }
    if fl.is_nan() || fh.is_nan() || fl.is_sign_positive() == fh.is_sign_positive() {
        return Err(ModelError::InvalidPhysicalParameter(
            "depletion root bracket",
        ));
    }
    let mut x = low.midpoint(high);
    for i in 0..ITERATIONS {
        let (f, derivative) = evaluate(x)?;
        if f == 0. {
            return Ok(x);
        }
        if f.is_nan() {
            return Err(ModelError::InvalidPhysicalParameter(
                "depletion root residual",
            ));
        }
        if f.is_sign_positive() == fl.is_sign_positive() {
            low = x;
            fl = f;
        } else {
            high = x;
            fh = f;
        }
        let midpoint = low.midpoint(high);
        if midpoint <= low || midpoint >= high {
            return Ok(if fl.abs() < fh.abs() { low } else { high });
        }
        let correction = f / derivative;
        let next = x - correction;
        // A Newton update smaller than the representable voltage spacing
        // cannot improve the root. Infinite endpoint derivatives, however,
        // are not evidence of convergence.
        if next.to_bits() == x.to_bits()
            && derivative.is_finite()
            && derivative != 0.
            && correction.is_finite()
        {
            return Ok(x);
        }
        x = if i % BISECT_PERIOD != BISECT_PERIOD - 1 && next > low && next < high {
            next
        } else {
            midpoint
        };
    }
    Err(ModelError::InvalidPhysicalParameter(
        "depletion root iteration limit",
    ))
}
