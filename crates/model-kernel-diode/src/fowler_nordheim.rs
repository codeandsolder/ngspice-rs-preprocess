//! Independently measured `LTspice` `LEVEL=2` Fowler–Nordheim tunnelling law.
//!
//! The kernel operates on terminal voltage, not per-junction voltage.
//! It owns no Newton history, integration, or circuit stamping.

use crate::{ModelError, finite};

/// Historical coefficient measured in the `LTspice` oxide capacitance law.
pub const OXIDE_CAPACITANCE_COEFFICIENT: f64 = 0.345_313_3;
/// Historical electron charge used by this model, coulombs.
pub const SHOT_ELEMENTARY_CHARGE: f64 = 1.602_176_462e-19;
const CURRENT_COEFFICIENT: f64 = 1e10;

/// Resolved source model. Geometry is in the source model's own units.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Model {
    /// Oxide thickness `Tox`; negative nonzero values are signed vendor inputs.
    pub oxide_thickness: f64,
    /// Default length L.
    pub length: f64,
    /// Default width W.
    pub width: f64,
}

impl Default for Model {
    fn default() -> Self {
        Self {
            oxide_thickness: 100.,
            length: 0.,
            width: 0.,
        }
    }
}

/// Occurrence geometry and parallel/series multiplicities.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Instance {
    /// Override model length, including an explicit zero.
    pub length: Option<f64>,
    /// Override model width, including an explicit zero.
    pub width: Option<f64>,
    /// Signed parallel multiplicity M.
    pub multiplier: f64,
    /// Signed nonzero series multiplicity N.
    pub series: f64,
}

impl Default for Instance {
    fn default() -> Self {
        Self {
            length: None,
            width: None,
            multiplier: 1.,
            series: 1.,
        }
    }
}

/// Terminal current/charge and their exact first voltage derivatives.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Evaluation {
    /// Signed conduction current, A.
    pub current: f64,
    /// Differential terminal conductance, S.
    pub conductance: f64,
    /// Signed terminal charge, C, relative to zero voltage.
    pub charge: f64,
    /// Differential terminal capacitance, F.
    pub capacitance: f64,
}

/// Immutable occurrence-bound physical law.
#[derive(Clone, Copy, Debug)]
pub struct PreparedInstance {
    parallel: [f64; 3],
    thickness: f64,
    series: f64,
    capacitance: f64,
}

impl Model {
    pub(super) fn validate(self) -> Result<(), ModelError> {
        finite(
            "F-N diode model",
            &[self.oxide_thickness, self.length, self.width],
        )?;
        if self.oxide_thickness == 0. {
            return Err(ModelError::Invalid("F-N diode zero Tox"));
        }
        Ok(())
    }

    /// Resolve model and instance geometry before physical evaluation.
    ///
    /// Both resolved dimensions must be nonzero to specify an area; otherwise
    /// the area defaults to one. An instance override is independent per field.
    ///
    /// # Errors
    /// Nonfinite inputs, zero thickness/series count or nonfinite terminal
    /// capacitance are invalid.
    pub fn bind(self, instance: Instance) -> Result<PreparedInstance, ModelError> {
        self.validate()?;
        let length = instance.length.unwrap_or(self.length);
        let width = instance.width.unwrap_or(self.width);
        finite(
            "F-N diode instance",
            &[length, width, instance.multiplier, instance.series],
        )?;
        if instance.series == 0. {
            return Err(ModelError::Invalid("F-N diode zero series count"));
        }
        let dimensions = if length == 0. || width == 0. {
            [1., 1.]
        } else {
            [length, width]
        };
        let parallel = [instance.multiplier, dimensions[0], dimensions[1]];
        let capacitance = scaled_product(
            &[&parallel, &[OXIDE_CAPACITANCE_COEFFICIENT]],
            &[self.oxide_thickness, instance.series],
            0.,
        );
        finite("F-N diode capacitance", &[capacitance])?;
        Ok(PreparedInstance {
            parallel,
            thickness: self.oxide_thickness,
            series: instance.series,
            capacitance,
        })
    }
}

/// Multiply signed factors, divide by nonzero signed factors, and apply an
/// exponential. The common path keeps direct binary64 operations; if any
/// intermediate is outside the normal range, recover the whole product in
/// log magnitude rather than discard a representable scaled result.
fn scaled_product(groups: &[&[f64]], divisors: &[f64], exponent: f64) -> f64 {
    let factors = || groups.iter().flat_map(|group| group.iter().copied());
    if factors().any(|factor| factor == 0.) {
        return 0.;
    }
    let mut value = 1.;
    let mut normal = true;
    for factor in factors() {
        value *= factor;
        normal &= value.is_normal();
    }
    for divisor in divisors {
        value /= divisor;
        normal &= value.is_normal();
    }
    let exponential = exponent.exp();
    value *= exponential;
    if normal && exponential.is_normal() && value.is_normal() {
        return value;
    }
    let negative = factors()
        .chain(divisors.iter().copied())
        .fold(false, |negative, factor| {
            negative ^ factor.is_sign_negative()
        });
    let log = factors().map(|factor| factor.abs().ln()).sum::<f64>()
        - divisors.iter().map(|value| value.abs().ln()).sum::<f64>();
    signed_exp(log + exponent, negative)
}

fn signed_exp(log: f64, negative: bool) -> f64 {
    log.exp().copysign(if negative { -1. } else { 1. })
}

fn log_add(a: f64, b: f64) -> f64 {
    let hi = a.max(b);
    if hi.is_finite() {
        hi + (a.min(b) - hi).exp().ln_1p()
    } else {
        hi
    }
}

impl PreparedInstance {
    /// Terminal capacitance, constant with voltage.
    #[must_use = "the returned capacitance is needed for charge integration"]
    pub const fn capacitance(self) -> f64 {
        self.capacitance
    }

    /// Evaluate the memoryless conduction and linear oxide storage laws.
    ///
    /// At exactly zero voltage, conduction and its derivative are zero even
    /// for negative oxide thickness. Away from zero, signed negative `Tox` is
    /// evaluated without artificial floors or saturation.
    ///
    /// # Errors
    /// Nonfinite voltage, or nonrepresentable physical outputs.
    pub fn evaluate(self, voltage: f64) -> Result<Evaluation, ModelError> {
        finite("F-N diode voltage", &[voltage])?;
        let (current, conductance) = self.conduction(voltage);
        let charge = scaled_product(
            &[&self.parallel, &[OXIDE_CAPACITANCE_COEFFICIENT, voltage]],
            &[self.thickness, self.series],
            0.,
        );
        finite("F-N diode evaluation", &[current, conductance, charge])?;
        Ok(Evaluation {
            current,
            conductance,
            charge,
            capacitance: self.capacitance,
        })
    }

    // The current law is odd; use logarithmic magnitudes independently of
    // signed geometry and series count. Positive Tox is monotone in |V|.
    fn log_field_scale(self) -> f64 {
        self.thickness.abs().ln() + self.series.abs().ln()
    }

    fn log_current_magnitude(self, voltage: f64) -> f64 {
        let log_ratio = voltage.abs().ln() - self.log_field_scale();
        let log_geometry = self.parallel.iter().map(|v| v.abs().ln()).sum::<f64>();
        2_f64.mul_add(log_ratio, log_geometry + CURRENT_COEFFICIENT.ln()) - (-log_ratio).exp()
    }

    fn usable_tangent(self, voltage: f64) -> bool {
        self.evaluate(voltage)
            .is_ok_and(|value| value.conductance != 0.)
    }

    /// Select a representable numerical tangent for a cold, unconstrained
    /// operating point. At exactly zero voltage the physical Jacobian is
    /// zero; a current-driven junction needs a nonzero starting tangent.
    /// A positive-oxide seed uses exp(-1/field) = sqrt(machine epsilon),
    /// independent of the requested current and vendor witness voltages.
    /// Negative oxide uses the increasing-magnitude branch, beyond its
    /// minimum at field=1/2. Disabled or unrepresentable laws remain exact.
    pub(crate) fn initial_trial_voltage(self, proposed: f64) -> f64 {
        if self.parallel[0] == 0. || self.usable_tangent(proposed) {
            return proposed;
        }
        let inverse_field = if self.thickness > 0. {
            -0.5 * f64::EPSILON.ln()
        } else {
            1.
        };
        let scale = self.log_field_scale();
        let seed = scaled_product(
            &[&[self.thickness.abs(), self.series.abs()]],
            &[inverse_field],
            0.,
        );
        if self.usable_tangent(seed) {
            return seed.copysign(proposed);
        }
        // If a normalized seed rounds outside binary64, search the
        // representable increasing branch for a finite nonzero tangent.
        // No conductance floor or replacement physical law is introduced.
        let mut lower = f64::from_bits(1).ln();
        let mut upper = f64::MAX.ln();
        if self.thickness < 0. {
            lower = lower.max(scale - std::f64::consts::LN_2);
        }
        if lower >= upper {
            return proposed;
        }
        for _ in 0..64 {
            let mid = lower.midpoint(upper);
            let magnitude = mid.exp();
            match self.evaluate(magnitude) {
                Ok(value) if value.conductance != 0. => return magnitude.copysign(proposed),
                Ok(_) => lower = mid,
                Err(_) => upper = mid,
            }
        }
        proposed
    }

    /// Bound a steep outward trial in the monotone positive-oxide law.
    /// The local affine Newton prediction supplies a scale for the allowed
    /// magnitude of the next current. A factor of two permits ordinary
    /// curvature; larger excursions are compressed on the actual physical
    /// branch, not by inserting conductance or altering the accepted root.
    /// Inward steps and exact zero are unmodified. Negative oxide is not
    /// monotone across its turning point and is not subjected to this bound.
    pub(crate) fn limit_trial_voltage(self, proposed: f64, reference: f64) -> f64 {
        let raw = proposed.abs();
        let previous = reference.abs();
        if self.thickness < 0. || self.parallel[0] == 0. || raw <= previous || previous == 0. {
            return proposed;
        }
        let Ok(value) = self.evaluate(reference) else {
            return proposed;
        };
        if value.conductance == 0. {
            return proposed;
        }
        let delta = (proposed - reference).abs();
        let log_delta = if delta.is_finite() {
            delta.ln()
        } else {
            log_add(raw.ln(), previous.ln())
        };
        let bound = log_add(
            value.current.abs().ln(),
            value.conductance.abs().ln() + log_delta,
        ) + std::f64::consts::LN_2;
        let admissible = |magnitude: f64| {
            self.log_current_magnitude(magnitude) <= bound && self.evaluate(magnitude).is_ok()
        };
        if admissible(raw) {
            return proposed;
        }
        let mut lower = previous.ln();
        let mut upper = raw.ln();
        for _ in 0..64 {
            let mid = lower.midpoint(upper);
            if admissible(mid.exp()) {
                lower = mid;
            } else {
                upper = mid;
            }
        }
        lower.exp().clamp(previous, raw).copysign(proposed)
    }

    fn conduction(self, voltage: f64) -> (f64, f64) {
        if voltage == 0. || self.parallel[0] == 0. {
            return (0., 0.);
        }
        let local = (voltage / self.series).abs();
        let thickness = self.thickness.abs();
        let polarity = self.thickness.signum();
        let direct_ratio = local / thickness;
        // A nonrepresentable intermediate local voltage does not imply
        // that the field ratio or the terminal physical law is nonfinite.
        let ratio = if local.is_normal() && direct_ratio.is_normal() {
            direct_ratio
        } else {
            (voltage.abs().ln() - self.series.abs().ln() - thickness.ln()).exp()
        };
        let exponent = -polarity / ratio;
        let sign = voltage.signum() * self.series.signum();
        let derivative_factor = if local.is_normal() {
            let numerator = 2_f64.mul_add(local, self.thickness);
            if numerator.is_finite() {
                numerator / thickness
            } else {
                2_f64.mul_add(ratio, polarity)
            }
        } else {
            2_f64.mul_add(ratio, polarity)
        };
        if ratio.is_normal() && derivative_factor.is_finite() {
            return (
                scaled_product(
                    &[&self.parallel, &[CURRENT_COEFFICIENT, sign, ratio, ratio]],
                    &[],
                    exponent,
                ),
                scaled_product(
                    &[&self.parallel, &[CURRENT_COEFFICIENT, derivative_factor]],
                    &[self.series, thickness],
                    exponent,
                ),
            );
        }
        // For an extreme field, retain its logarithm before rounding the
        // ratio to zero or infinity. At tiny fields the tunnelling exponent
        // dominates all finite binary64 geometry and multiplicity factors.
        let log_ratio = voltage.abs().ln() - self.series.abs().ln() - thickness.ln();
        let negative_scale = self
            .parallel
            .iter()
            .filter(|v| v.is_sign_negative())
            .count()
            % 2
            != 0;
        let scale = self
            .parallel
            .iter()
            .map(|value| value.abs().ln())
            .sum::<f64>()
            + CURRENT_COEFFICIENT.ln();
        let current = signed_exp(
            2_f64.mul_add(log_ratio, scale) + exponent,
            negative_scale ^ sign.is_sign_negative(),
        );
        let conductance = if derivative_factor == 0. {
            0.
        } else {
            let derivative_log = if derivative_factor.is_finite() {
                derivative_factor.abs().ln()
            } else {
                // In this regime the bounded additive term ±1 cannot
                // affect the rounded magnitude of 2*ratio.
                std::f64::consts::LN_2 + log_ratio
            };
            signed_exp(
                scale + derivative_log - self.series.abs().ln() - thickness.ln() + exponent,
                negative_scale
                    ^ self.series.is_sign_negative()
                    ^ derivative_factor.is_sign_negative(),
            )
        };
        (current, conductance)
    }

    /// Shot noise power density in A²/Hz, from the terminal conduction current.
    ///
    /// # Errors
    /// Nonfinite current or a negative series multiplicity at nonzero current.
    /// No thermal or flicker term is part of this source law.
    pub fn shot_noise(self, current: f64) -> Result<f64, ModelError> {
        finite("F-N diode noise current", &[current])?;
        if current == 0. {
            return Ok(0.);
        }
        if self.series < 0. {
            return Err(ModelError::Invalid("F-N diode negative shot noise density"));
        }
        let density = scaled_product(
            &[&[2. * SHOT_ELEMENTARY_CHARGE, current.abs()]],
            &[self.series],
            0.,
        );
        finite("F-N diode shot noise", &[density])?;
        Ok(density)
    }
}
