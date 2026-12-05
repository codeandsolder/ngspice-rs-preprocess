//! Rail-relative rational input-voltage limiting with exact terminal partials.
use super::amplitude::rational_knee;
use crate::{require, scaled::Wide};
use model_kernel_api::Result;

/// One signed voltage boundary relative to a supply rail. A zero width
/// selects a hard clamp. No source-specific default or sign convention
/// is implied: the boundary is always rail plus offset.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RailRelativeLimit {
    offset: f64,
    width: f64,
}

impl RailRelativeLimit {
    /// Construct physical limit material.
    /// # Errors
    /// Nonfinite offset or width, or negative width.
    pub fn new(offset: f64, width: f64) -> Result<Self> {
        require(
            offset.is_finite() && width.is_finite() && width >= 0.,
            "invalid input voltage limit",
        )?;
        Ok(Self { offset, width })
    }

    fn shape(self, input: Wide, rail: f64, upper: bool) -> Option<Shaped> {
        let boundary = Wide::new(rail).sum(Wide::new(self.offset));
        // Resolve the small distance to the boundary before forming the
        // knee. In particular retain an offset below the rail's ULP.
        let distance =
            if rail.abs() >= self.offset.abs() && input.value().abs() >= self.offset.abs() {
                input.sum(Wide::new(-rail)).sum(Wide::new(-self.offset))
            } else {
                input.sum(boundary.times(-1.))
            };
        let sign = if upper { 1. } else { -1. };
        let excess = distance.times(sign);
        if !excess.is_positive() {
            return None;
        }
        let knee = rational_knee(excess, self.width);
        Some(Shaped {
            voltage: boundary.sum(knee.increment.times(sign)),
            input_gain: knee.gain,
            rail_gain: knee.boundary_gain,
        })
    }
}

struct Shaped {
    voltage: Wide,
    input_gain: Wide,
    rail_gain: Wide,
}

/// Optional upper and lower input-voltage material. The upper operation
/// is evaluated first, followed by the lower operation; exact partials
/// include their composition even when the bounds overlap.
#[derive(Clone, Copy, Debug, Default)]
pub struct InputShaper {
    /// Upper clamp relative to the upper supply.
    pub upper: Option<RailRelativeLimit>,
    /// Lower clamp relative to the lower supply.
    pub lower: Option<RailRelativeLimit>,
}

/// Shaped voltage and exact partial derivatives in terminal coordinates.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct InputResponse {
    /// Shaped input voltage.
    pub voltage: f64,
    /// Partial derivative with respect to the input terminal.
    pub input_derivative: f64,
    /// Partial derivative with respect to the upper rail.
    pub upper_derivative: f64,
    /// Partial derivative with respect to the lower rail.
    pub lower_derivative: f64,
}

impl InputShaper {
    /// Evaluate the sequential voltage limiting law. At a hard boundary
    /// equality selects the unmodified-side tangent.
    /// # Errors
    /// Nonfinite input or unrepresentable result.
    pub fn evaluate(self, input: f64, upper_rail: f64, lower_rail: f64) -> Result<InputResponse> {
        require(
            [input, upper_rail, lower_rail]
                .iter()
                .all(|v| v.is_finite()),
            "invalid input shaping coordinates",
        )?;
        let mut voltage = Wide::new(input);
        let mut input_gain = Wide::new(1.);
        let mut upper_gain = Wide::ZERO;
        let mut lower_gain = Wide::ZERO;
        if let Some(shaped) = self
            .upper
            .and_then(|limit| limit.shape(voltage, upper_rail, true))
        {
            voltage = shaped.voltage;
            input_gain = shaped.input_gain;
            upper_gain = shaped.rail_gain;
        }
        if let Some(shaped) = self
            .lower
            .and_then(|limit| limit.shape(voltage, lower_rail, false))
        {
            voltage = shaped.voltage;
            input_gain = input_gain.product(shaped.input_gain);
            upper_gain = upper_gain.product(shaped.input_gain);
            lower_gain = shaped.rail_gain;
        }
        let response = InputResponse {
            voltage: voltage.value(),
            input_derivative: input_gain.value(),
            upper_derivative: upper_gain.value(),
            lower_derivative: lower_gain.value(),
        };
        require(
            response.voltage.is_finite(),
            "nonrepresentable shaped input voltage",
        )?;
        Ok(response)
    }
}
