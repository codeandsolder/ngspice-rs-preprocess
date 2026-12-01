//! Quantized electrical drive strength for `PSpice` source occurrences.
//!
//! `PSpice` A/D User Guide 16.5, pp. 396–398, describes the 64 logarithmic
//! strength bins. Independent 9.1 contention measurements establish
//! nearest-rank rounding for both impedance and override ratio, including
//! the competing rank-zero cases.

use super::digital_options::DigitalOptions;
use anyhow::{Result, ensure};
use std::num::NonZeroU8;

/// Quantized output strengths for one bound UIO occurrence.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct BoundStrength {
    /// Logic low, high and unknown ranks, respectively.
    pub ranks: [u8; 3],
    /// Minimum overdrive difference in rank units.
    pub margin: NonZeroU8,
}

/// Validated circuit-wide logarithmic resistance scale.
#[derive(Clone, Copy, Debug)]
pub struct DriveScale {
    forcing: f64,
    high_impedance: f64,
    log_span: f64,
    margin: NonZeroU8,
}

// Avoid overflow for large ratios and cancellation for adjacent positive
// endpoints. Both arguments are finite and positive, with upper >= lower.
fn log_ratio(upper: f64, lower: f64) -> f64 {
    let relative = (upper - lower) / lower;
    if relative.is_finite() {
        relative.ln_1p()
    } else {
        upper.ln() - lower.ln()
    }
}

fn nearest_rank(value: f64, maximum: u8) -> u8 {
    // The rank domain is tiny and bounded; avoid an unchecked float-to-int
    // conversion and make saturation at each end explicit.
    let rounded = value.round();
    (0..maximum)
        .find(|rank| f64::from(*rank) >= rounded)
        .unwrap_or(maximum)
}

impl DriveScale {
    /// Bind the effective source strength options.
    ///
    /// # Errors
    /// Invalid or degenerate resistance scale or override ratio.
    pub fn new(options: DigitalOptions) -> Result<Self> {
        let forcing = options.drive_minimum;
        let high_impedance = options.drive_maximum;
        ensure!(
            forcing.is_finite()
                && forcing > 0.
                && high_impedance.is_finite()
                && high_impedance > forcing,
            "PSpice DIGDRVZ must exceed DIGDRVF"
        );
        ensure!(
            options.override_ratio.is_finite() && options.override_ratio >= 1.,
            "invalid PSpice DIGOVRDRV"
        );
        let log_span = log_ratio(high_impedance, forcing);
        let coordinate = (options.override_ratio.ln() / log_span) * 63.;
        let margin = NonZeroU8::new(nearest_rank(coordinate, 64).max(1)).unwrap_or(NonZeroU8::MIN);
        Ok(Self {
            forcing,
            high_impedance,
            log_span,
            margin,
        })
    }

    /// Resistance-derived output rank, with saturation at the source limits.
    ///
    /// # Errors
    /// Negative or nonfinite drive resistance.
    pub fn rank(self, resistance: f64) -> Result<u8> {
        ensure!(
            resistance.is_finite() && resistance >= 0.,
            "invalid PSpice drive resistance"
        );
        if resistance <= self.forcing {
            return Ok(63);
        }
        if resistance >= self.high_impedance {
            return Ok(0);
        }
        Ok(nearest_rank(
            (log_ratio(self.high_impedance, resistance) / self.log_span) * 63.,
            63,
        ))
    }

    /// Bind the independently specified low and high drive resistances.
    /// `PSpice` 9.1 contention measurements establish the low-drive rank
    /// for the unknown state, even for asymmetric UIO resistances.
    ///
    /// # Errors
    /// Invalid drive resistances.
    pub fn bind(self, low: f64, high: f64) -> Result<BoundStrength> {
        let low = self.rank(low)?;
        let high = self.rank(high)?;
        Ok(BoundStrength {
            ranks: [low, high, low],
            margin: self.margin,
        })
    }

    /// Minimum difference of ranks required to overdrive a competing state.
    #[must_use = "the rank margin determines contention resolution"]
    pub const fn margin(self) -> NonZeroU8 {
        self.margin
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pspice::digital_options::DigitalOption;
    use std::collections::BTreeMap;

    #[test]
    fn resistance_scale_matches_independent_pspice_calibration() -> Result<()> {
        let mut count = 0;
        for row in include_str!("../../tests/fixtures/pspice-digital/strength-calibration.csv")
            .lines()
            .skip(1)
        {
            let fields = row.split(',').collect::<Vec<_>>();
            let [forcing, z, ratio, high, low, expected] = fields.as_slice() else {
                anyhow::bail!("invalid reference row {row}");
            };
            let options = DigitalOptions::from_effective(&BTreeMap::from([
                (DigitalOption::DriveMinimum, forcing.parse()?),
                (DigitalOption::DriveMaximum, z.parse()?),
                (DigitalOption::OverrideRatio, ratio.parse()?),
            ]))?;
            let scale = DriveScale::new(options)?;
            let high = scale.rank(high.parse()?)?;
            let low = scale.rank(low.parse()?)?;
            let resolved = if high == 0 && low == 0 {
                "Z"
            } else if high.abs_diff(low) < scale.margin().get() {
                "X"
            } else if high > low {
                "1"
            } else {
                "0"
            };
            assert_eq!(
                resolved,
                *expected,
                "{row}: high rank {high}, low rank {low}, margin {}",
                scale.margin()
            );
            count += 1;
        }
        assert_eq!(count, 162);
        Ok(())
    }

    #[test]
    fn scale_saturates_and_rejects_degenerate_ranges() -> Result<()> {
        let options = DigitalOptions::from_effective(&BTreeMap::new())?;
        let scale = DriveScale::new(options)?;
        assert_eq!(scale.rank(0.)?, 63);
        assert_eq!(scale.rank(20_000.)?, 0);
        assert_eq!(scale.margin().get(), 8);
        assert!(scale.rank(-1.).is_err());
        assert!(scale.rank(f64::NAN).is_err());
        let huge = DriveScale::new(DigitalOptions {
            override_ratio: f64::MAX,
            ..options
        })?;
        assert_eq!(huge.margin().get(), 64);
        assert!(
            DriveScale::new(DigitalOptions {
                drive_maximum: options.drive_minimum,
                ..options
            })
            .is_err()
        );
        let wide = DriveScale::new(DigitalOptions {
            drive_minimum: f64::MIN_POSITIVE,
            drive_maximum: f64::MAX,
            ..options
        })?;
        assert_eq!(wide.rank(f64::MIN_POSITIVE)?, 63);
        assert_eq!(wide.rank(f64::MAX)?, 0);
        assert!(wide.rank(1.)? > 0);
        Ok(())
    }
}
