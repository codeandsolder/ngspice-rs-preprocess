//! Local command law, independent of supply compliance and leakage.
use crate::{require, scaled::Wide};
use model_kernel_api::Result;

/// Finite nonnegative current limit and rational knee, in amperes.
/// A zero maximum disables the active branch, while a zero knee is a
/// hard limit. Source-specific selection of these values is external.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CurrentLimit {
    maximum: f64,
    knee: f64,
}

impl CurrentLimit {
    /// Construct physical limit material.
    /// # Errors
    /// The maximum or knee is not finite, or the knee is outside [0, maximum].
    pub fn new(maximum: f64, knee: f64) -> Result<Self> {
        require(
            maximum.is_finite() && knee.is_finite() && knee >= 0. && maximum >= knee,
            "invalid branch current limit",
        )?;
        Ok(Self { maximum, knee })
    }

    fn evaluate(self, command: Wide) -> Amplitude {
        if self.maximum == 0. {
            return Amplitude::ZERO;
        }
        let onset = self.maximum - self.knee;
        if command.value() <= onset {
            return Amplitude::linear(command, 1.);
        }
        if self.knee == 0. {
            return Amplitude {
                current: Wide::new(self.maximum),
                ..Amplitude::ZERO
            };
        }
        let excess = command.sum(Wide::new(-onset));
        let width = Wide::new(self.knee);
        let denominator = width.sum(excess);
        let ratio = width.quotient(denominator);
        let gain = ratio.product(ratio);
        Amplitude {
            current: Wide::new(onset).sum(width.product(excess.quotient(denominator))),
            gain,
            curvature: gain.times(-2.).quotient(denominator),
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub(super) struct Amplitude {
    pub(super) current: Wide,
    pub(super) gain: Wide,
    pub(super) curvature: Wide,
}

impl Amplitude {
    pub(super) const ZERO: Self = Self {
        current: Wide::ZERO,
        gain: Wide::ZERO,
        curvature: Wide::ZERO,
    };

    const fn linear(current: Wide, gain: f64) -> Self {
        Self {
            current,
            gain: Wide::new(gain),
            curvature: Wide::ZERO,
        }
    }
}

/// Signed local command selection. Pole-limited material is distinct from
/// saturation: the response diverges approaching the pole from below.
#[derive(Clone, Copy, Debug)]
pub(super) enum CommandLaw {
    Complementary {
        crossover: f64,
        conductance: f64,
        limit: Option<CurrentLimit>,
    },
    Pole {
        pole: f64,
        cutoff: f64,
    },
}

impl CommandLaw {
    pub(super) fn evaluate(self, command: f64) -> Result<Amplitude> {
        match self {
            Self::Complementary {
                crossover,
                conductance,
                limit,
            } => Ok(complementary(command, crossover, conductance, limit)),
            Self::Pole { pole, cutoff } => pole_limited(command, pole, cutoff),
        }
    }
}

fn complementary(
    command: f64,
    crossover: f64,
    conductance: f64,
    limit: Option<CurrentLimit>,
) -> Amplitude {
    // At a hard transition choose the active-side tangent at equality.
    if command >= crossover {
        let x = Wide::new(command);
        return limit.map_or_else(
            || Amplitude::linear(x.times(conductance), conductance),
            |material| material.evaluate(x),
        );
    }
    if command <= -crossover {
        return Amplitude::ZERO;
    }
    // Preserve the one-ULP distance from the negative endpoint and avoid
    // forming 2*c in binary64, which may overflow.
    let width = Wide::new(crossover);
    let distance = Wide::new(command).sum(width);
    let slope = distance.quotient(width).times(0.5);
    let half_slope = slope.times(0.5);
    if let Some(material) = limit {
        let limited = material.evaluate(distance);
        return Amplitude {
            current: half_slope.product(limited.current),
            gain: limited
                .current
                .quotient(width)
                .times(0.25)
                .sum(half_slope.product(limited.gain)),
            curvature: limited
                .gain
                .quotient(width)
                .times(0.5)
                .sum(half_slope.product(limited.curvature)),
        };
    }
    let gain = slope.times(conductance);
    Amplitude {
        current: width.product(gain).product(slope),
        gain,
        curvature: Wide::new(conductance).quotient(width).times(0.5),
    }
}

fn pole_limited(command: f64, pole: f64, cutoff: f64) -> Result<Amplitude> {
    if command <= cutoff || command > pole {
        return Ok(Amplitude::ZERO);
    }
    require(command != pole, "singular branch command pole")?;
    let inverse = Wide::new(pole).quotient(Wide::new(pole - command));
    let gain = inverse.product(inverse);
    Ok(Amplitude {
        current: inverse.times(command),
        gain,
        curvature: gain.product(inverse).times(2.).quotient(Wide::new(pole)),
    })
}
