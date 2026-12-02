//! Two rail conductances for a normalized output transition.
//!
//! The output fraction is supplied by the consumer's event history. This
//! module does not own propagation delays, capacitors, or electrical rows.
use super::{require, scaled};
use model_kernel_api::Result;

/// Independent conductances from the output to the upper and lower rails.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RailConductances {
    /// Upper rail to output, in siemens.
    pub upper: f64,
    /// Output to lower rail, in siemens.
    pub lower: f64,
}

impl RailConductances {
    /// Bind explicit finite branch conductances, including an off network.
    /// Signed active branches are valid for deterministic analysis.
    /// # Errors
    /// Nonfinite branch conductance.
    pub fn new(upper: f64, lower: f64) -> Result<Self> {
        require(
            upper.is_finite() && lower.is_finite(),
            "unrepresentable rail conductance",
        )?;
        Ok(Self { upper, lower })
    }

    /// Independent branch current noise coefficients per 4*k*T.
    /// The consumer supplies absolute temperature and terminal incidence.
    /// # Errors
    /// Nonfinite or negative conductance cannot represent thermal noise.
    pub fn thermal_noise(self) -> Result<[f64; 2]> {
        require(
            [self.upper, self.lower]
                .into_iter()
                .all(|value| value.is_finite() && value >= 0.),
            "thermal noise requires passive rail conductances",
        )?;
        Ok([self.upper, self.lower])
    }
}

/// Rail-divider material with independent endpoint resistances.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RailDivider {
    source: f64,
    sink: f64,
    impedance_multiplier: f64,
}

impl RailDivider {
    /// Construct a finite material with representable endpoint conductances.
    /// Signed resistances are permitted; a singular intermediate point
    /// is rejected when evaluated, rather than replaced by a clamp.
    /// # Errors
    /// Invalid resistance or nonpositive/nonfinite impedance multiplier.
    pub fn new(source: f64, sink: f64, impedance_multiplier: f64) -> Result<Self> {
        require(
            [source, sink].into_iter().all(|resistance| {
                resistance.is_finite() && resistance.recip().is_finite() && resistance.recip() != 0.
            }) && impedance_multiplier.is_finite()
                && impedance_multiplier > 0.,
            "invalid rail-divider material",
        )?;
        Ok(Self {
            source,
            sink,
            impedance_multiplier,
        })
    }

    /// Evaluate the rail conductances at the supplied unloaded fraction.
    ///
    /// The denominator is the linearly interpolated resistance multiplied
    /// by the quadratic impedance law. Use the equivalent sum of
    /// nonnegative terms for the latter, retaining a tiny positive
    /// midpoint multiplier without subtracting nearly equal numbers.
    /// # Errors
    /// Nonfinite/out-of-range fraction, singular or unrepresentable result.
    pub fn at(self, fraction: f64) -> Result<RailConductances> {
        require(
            (0. ..=1.).contains(&fraction),
            "invalid rail-divider fraction",
        )?;
        if fraction == 0. {
            return RailConductances::new(0., self.sink.recip());
        }
        let complement = 1. - fraction;
        if complement == 0. {
            return RailConductances::new(self.source.recip(), 0.);
        }
        let product = (4. * fraction) * complement;
        let difference = fraction.mul_add(2., -1.);
        let multiplier = self
            .impedance_multiplier
            .mul_add(product, difference * difference);
        // Keep the ordinary positive-resistance path small. For extreme
        // scales or signed cancellation, retain both product residuals
        // and a common binary exponent.
        let source = self.source * fraction;
        let sink = self.sink * complement;
        let sum = source + sink;
        let (resistance, power) = if source.is_normal()
            && sink.is_normal()
            && sum.is_normal()
            && source.is_sign_positive() == sink.is_sign_positive()
        {
            (sum, 0)
        } else {
            scaled::weighted_resistance(self.source, self.sink, fraction)
        };
        require(
            resistance != 0. && multiplier > 0. && multiplier.is_finite(),
            "singular rail-divider denominator",
        )?;
        let denominator = resistance * multiplier;
        let conductance = |weight| {
            if power == 0 && denominator.is_normal() {
                weight / denominator
            } else {
                scaled::ratio_with_power(&[weight], &[resistance, multiplier], -power)
            }
        };
        RailConductances::new(conductance(fraction), conductance(complement))
    }
}
