//! Bias confinement and zero-drain-voltage symmetry preparation for `HiSIM2`.
//! Copyright (C) 2014 Hiroshima University & STARC; see package LICENSE.

use super::{HiSim2Electrostatics, instance::positive, integer, real};
use crate::{BoundParameters, ModelError};

const BODY_MIN: f64 = -10.5;
const BODY_MAX: f64 = 0.8;
const BODY_BEND: f64 = 0.4;
const SYMMETRY_FLOOR: f64 = 5e-13;

/// The source's three body-bias evaluation regions.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum HiSim2BodyBiasRegion {
    /// Evaluate at the reverse-body limit, then extrapolate physical outputs.
    ReverseExtrapolation,
    /// Evaluate directly at the supplied body bias.
    Direct,
    /// Smoothly confine the forward body bias.
    ForwardConfinement,
}

/// Confined body bias and the derivatives used by the source evaluator.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2ConfinedBodyBias {
    /// Original normalized body-to-source voltage.
    pub external_v: f64,
    /// Confined body-to-source voltage.
    pub confined_v: f64,
    /// Derivative of the actual confinement map.
    pub slope: f64,
    /// Second derivative of the actual confinement map.
    pub curvature: f64,
    /// Native evaluation slope: one in the reverse-extrapolation region.
    ///
    /// The reverse limit is an evaluation point, not a clamp of the final
    /// terminal constitutive laws. Those laws use linear extrapolation.
    pub evaluation_slope: f64,
    /// Extrapolation/confinement rule for the final physical outputs.
    pub region: HiSim2BodyBiasRegion,
}

/// Symmetry voltage addition and native partial derivatives.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2SymmetryAddition {
    /// Voltage added to the internal gate/body biases and twice to drain bias.
    pub voltage: f64,
    /// Partial derivative with respect to normalized internal VDS.
    pub drain_slope: f64,
    /// Native depletion-mode partial with respect to external VBS.
    pub body_slope: f64,
}

/// Frozen bias-confinement and symmetry coefficients.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2BiasPreparation {
    upper_v: f64,
    bend_v: f64,
    symmetry_v: f64,
    depletion: bool,
}

impl HiSim2BiasPreparation {
    /// Confine the polarity- and orientation-normalized body bias.
    ///
    /// # Errors
    /// A nonfinite input is invalid.
    pub fn confine_body(self, body_v: f64) -> Result<HiSim2ConfinedBodyBias, ModelError> {
        if !body_v.is_finite() {
            return Err(ModelError::InvalidPhysicalParameter("body bias"));
        }
        let (confined_v, slope, curvature, evaluation_slope, region) = if body_v < BODY_MIN {
            (
                BODY_MIN,
                0.,
                0.,
                1.,
                HiSim2BodyBiasRegion::ReverseExtrapolation,
            )
        } else if body_v > self.bend_v {
            let span = self.upper_v - self.bend_v;
            let x = (body_v - self.bend_v) / span;
            let (reciprocal, log_slope, second_ratio) = declining_polynomial(x);
            let slope = reciprocal * log_slope;
            let curvature = reciprocal * (-2. * log_slope).mul_add(log_slope, second_ratio) / span;
            (
                span.mul_add(-reciprocal, self.upper_v),
                slope,
                curvature,
                slope,
                HiSim2BodyBiasRegion::ForwardConfinement,
            )
        } else {
            (body_v, 1., 0., 1., HiSim2BodyBiasRegion::Direct)
        };
        Ok(HiSim2ConfinedBodyBias {
            external_v: body_v,
            confined_v,
            slope,
            curvature,
            evaluation_slope,
            region,
        })
    }

    // The external body voltage also changes the confinement slope used
    // inside the symmetry law. This partial is at fixed internal VDS.
    pub(super) fn external_symmetry_body_slope(
        self,
        body: HiSim2ConfinedBodyBias,
        drain: f64,
    ) -> f64 {
        let (value, factor) = symmetry_polynomial(drain * body.evaluation_slope, self.symmetry_v);
        if value < SYMMETRY_FLOOR {
            0.
        } else {
            factor * body.curvature * drain
        }
    }

    /// Compute the native symmetry addition before evaluating surface potentials.
    ///
    /// Supply the internal, normalized drain bias after the series-resistance
    /// correction. The source evaluates the body-confinement slope even when
    /// its reverse-limit result is later extrapolated.
    ///
    /// # Errors
    /// Negative or nonfinite normalized drain bias is invalid.
    pub fn symmetry(
        self,
        body: HiSim2ConfinedBodyBias,
        drain_v: f64,
    ) -> Result<HiSim2SymmetryAddition, ModelError> {
        if !drain_v.is_finite() || drain_v < 0. {
            return Err(ModelError::InvalidPhysicalParameter(
                "normalized drain bias",
            ));
        }
        let (voltage, factor) =
            symmetry_polynomial(drain_v * body.evaluation_slope, self.symmetry_v);
        if voltage < SYMMETRY_FLOOR {
            return Ok(HiSim2SymmetryAddition {
                voltage: SYMMETRY_FLOOR,
                drain_slope: 0.,
                body_slope: 0.,
            });
        }
        Ok(HiSim2SymmetryAddition {
            voltage,
            drain_slope: factor * body.evaluation_slope,
            body_slope: if self.depletion {
                factor * body.curvature * drain_v
            } else {
                0.
            },
        })
    }
}

/// Reciprocal of 1+x+x²+x³+x⁴, and its polynomial derivative ratios.
/// Reverse the polynomial for x>1 to retain the finite limiting behavior.
pub(super) fn declining_polynomial(x: f64) -> (f64, f64, f64) {
    if x <= 1. {
        let p = x.mul_add(x.mul_add(x.mul_add(x + 1., 1.), 1.), 1.);
        let first = x.mul_add(x.mul_add(4_f64.mul_add(x, 3.), 2.), 1.);
        let second = (12. * x).mul_add(x, 6_f64.mul_add(x, 2.));
        (p.recip(), first / p, second / p)
    } else {
        let r = x.recip();
        let p = r.mul_add(r.mul_add(r.mul_add(r + 1., 1.), 1.), 1.);
        let first = r.mul_add(r.mul_add(r + 2., 3.), 4.);
        let second = r.mul_add(2_f64.mul_add(r, 6.), 12.);
        (r.powi(4) / p, r * first / p, r * r * second / p)
    }
}

pub(super) fn prepare_bias(
    model: &BoundParameters,
    electrostatics: &HiSim2Electrostatics,
) -> Result<HiSim2BiasPreparation, ModelError> {
    let symmetry_v = positive(real(model, "vzadd0")?, "VZADD0")?;
    let upper_v = electrostatics
        .bulk_potentials_v
        .into_iter()
        .fold(BODY_MAX, |upper, potential| {
            upper.min(potential - symmetry_v)
        });
    let upper_v = positive(upper_v, "forward body-bias limit")?;
    Ok(HiSim2BiasPreparation {
        upper_v,
        bend_v: BODY_BEND.min(0.5 * upper_v),
        symmetry_v,
        depletion: integer(model, "codep")? == 1,
    })
}

/// Native sixth-order symmetry addition and derivative with respect to the gap.
pub(super) fn symmetry_polynomial(gap: f64, scale: f64) -> (f64, f64) {
    let u = gap / scale;
    let polynomial = u.mul_add(
        u.mul_add(
            u.mul_add(
                u.mul_add(u.mul_add(u / 5040. + 1. / 720., 1. / 120.), 1. / 24.),
                1. / 6.,
            ),
            0.5,
        ),
        1.,
    );
    let derivative = u.mul_add(
        u.mul_add(
            u.mul_add(u.mul_add(u / 840. + 1. / 144., 1. / 30.), 1. / 8.),
            1. / 3.,
        ),
        0.5,
    );
    (scale / polynomial, -derivative / polynomial / polynomial)
}
