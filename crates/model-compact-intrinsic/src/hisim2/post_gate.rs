//! Polysilicon-depletion and effective drain electrostatics for `HiSIM2`.
//! Copyright (C) 2014 Hiroshima University & STARC; see package LICENSE.

use super::{
    HiSim2BiasDifferential, HiSim2ChannelPreparation, HiSim2Temperature,
    electrostatic::{smooth_upper, smooth_zero},
    instance::positive,
    real,
    temperature::binned,
};
use crate::{BoundParameters, ModelError, differential::Jet};

const POLY_CEILING: f64 = 1.;
const POLY_SMOOTHING: f64 = 0.05;
const ENHANCEMENT_POLY_ZERO_SMOOTHING: f64 = 0.1;
const DRAIN_RADICAND_SMOOTHING: f64 = 0.05;
const DRAIN_SATURATION_SMOOTHING: f64 = 0.01;
const RADICAND_FLOOR: f64 = 1e-50;
const DRAIN_SATURATION_FLOOR: f64 = 10. * f64::EPSILON;

/// Prepared polysilicon-depletion voltage law.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2PolyDepletion {
    amplitude: f64,
    threshold: f64,
    zero_smoothing: f64,
    active: bool,
}

const fn jet(field: HiSim2BiasDifferential) -> Jet {
    Jet {
        value: field.value,
        gradient: field.gradient,
    }
}

fn limited_exponential(x: Jet) -> Jet {
    if x.value < -3. {
        Jet::constant(0.)
    } else if x.value < 0. {
        let factor = x / 3. + 1.;
        factor * factor * factor
    } else {
        // Original source polynomial, not a replacement exponential fit.
        x * (x * (x * (x * 0.148_148_111_111_111 + 0.040_205_293_451_395_1) + 1. / 3.) + 1.) + 1.
    }
}

impl HiSim2PolyDepletion {
    /// Evaluate the source poly-depletion voltage using the symmetry-shifted
    /// normalized gate voltage and its native internal-bias derivatives.
    ///
    /// # Errors
    /// Nonfinite input or output.
    pub fn evaluate(
        self,
        shifted_gate: HiSim2BiasDifferential,
    ) -> Result<HiSim2BiasDifferential, ModelError> {
        let gate = jet(shifted_gate);
        if !gate.finite() {
            return Err(ModelError::InvalidPhysicalParameter(
                "polysilicon gate bias",
            ));
        }
        let correction = if self.active {
            let exponential = limited_exponential(gate - self.threshold);
            smooth_upper(
                smooth_zero(exponential - 1., self.zero_smoothing) * self.amplitude,
                POLY_CEILING,
                POLY_SMOOTHING,
            )
        } else {
            Jet::constant(0.)
        };
        if correction.finite() {
            Ok(correction.into())
        } else {
            Err(ModelError::InvalidPhysicalParameter(
                "polysilicon depletion",
            ))
        }
    }
}

/// Bias fields used by the enhancement-mode effective drain equation.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2DrainInput {
    /// Normalized internal drain voltage.
    pub drain_v: f64,
    /// Effective gate voltage after SCE, poly correction and symmetry shift.
    pub shifted_effective_gate_v: HiSim2BiasDifferential,
    /// Symmetry-shifted internal body voltage.
    pub shifted_body_v: HiSim2BiasDifferential,
    /// Inverse corrected oxide capacitance per area.
    pub inverse_oxide_capacitance: HiSim2BiasDifferential,
}

/// Effective drain voltage and saturation potential.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2DrainPoint {
    /// Smoothed saturation potential used to limit drain bias.
    pub saturation_v: HiSim2BiasDifferential,
    /// Effective drain bias used in the drain-end Poisson equation.
    pub effective_v: HiSim2BiasDifferential,
}

/// Prepared enhancement-mode effective drain-voltage law.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2EffectiveDrain {
    thermal_voltage: f64,
    substrate_charge_permittivity: f64,
    exponent: f64,
}

fn limited_drain<const N: usize>(
    drain: Jet<f64, N>,
    saturation: Jet<f64, N>,
    exponent: f64,
) -> Jet<f64, N> {
    if drain.value == 0. {
        return drain;
    }
    // Veff = VDS / (1+(VDS/Vsat)^p)^(1/p). Reverse the ratio
    // above saturation and evaluate the denominator in the log domain.
    let log_ratio = drain.value.ln() - saturation.value.ln();
    let x = exponent * log_ratio;
    let (value, fraction_drain, fraction_saturation) = if x <= 0. {
        let power = x.exp();
        let denominator = 1. + power;
        (
            drain.value * (-power.ln_1p() / exponent).exp(),
            denominator.recip(),
            power / denominator,
        )
    } else {
        let power = (-x).exp();
        let denominator = 1. + power;
        (
            saturation.value * (-power.ln_1p() / exponent).exp(),
            power / denominator,
            denominator.recip(),
        )
    };
    let drain_partial = value / drain.value * fraction_drain;
    let saturation_partial = value / saturation.value * fraction_saturation;
    Jet {
        value,
        gradient: std::array::from_fn(|i| {
            drain_partial.mul_add(
                drain.gradient[i],
                saturation_partial * saturation.gradient[i],
            )
        }),
    }
}

impl HiSim2EffectiveDrain {
    /// Evaluate the native drain limiting equation at the current internal bias.
    ///
    /// # Errors
    /// Negative drain bias, nonpositive inverse capacitance or nonfinite data.
    pub fn evaluate(self, input: HiSim2DrainInput) -> Result<HiSim2DrainPoint, ModelError> {
        let [saturation, effective] = self.evaluate_jets(
            Jet::coordinate(input.drain_v, 1),
            jet(input.shifted_effective_gate_v),
            jet(input.shifted_body_v),
            jet(input.inverse_oxide_capacitance),
        )?;
        Ok(HiSim2DrainPoint {
            saturation_v: saturation.into(),
            effective_v: effective.into(),
        })
    }

    pub(super) fn evaluate_jets<const N: usize>(
        self,
        drain: Jet<f64, N>,
        gate: Jet<f64, N>,
        body: Jet<f64, N>,
        inverse: Jet<f64, N>,
    ) -> Result<[Jet<f64, N>; 2], ModelError> {
        if drain.value < 0.
            || inverse.value <= 0.
            || ![drain, gate, body, inverse].into_iter().all(Jet::finite)
        {
            return Err(ModelError::InvalidPhysicalParameter(
                "effective drain input",
            ));
        }
        let scale = inverse * inverse * self.substrate_charge_permittivity;
        let radicand = (gate - self.thermal_voltage - body) * 2. / scale + 1.;
        let root = (smooth_zero(radicand, DRAIN_RADICAND_SMOOTHING) + RADICAND_FLOOR).sqrt();
        let saturation = smooth_zero(gate + scale * (-root + 1.), DRAIN_SATURATION_SMOOTHING)
            + DRAIN_SATURATION_FLOOR;
        let effective = limited_drain(drain, saturation, self.exponent);
        if saturation.finite() && saturation.value > 0. && effective.finite() {
            Ok([saturation, effective])
        } else {
            Err(ModelError::InvalidPhysicalParameter(
                "effective drain output",
            ))
        }
    }
}

pub(super) fn prepare_post_gate(
    model: &BoundParameters,
    binned_values: &[Option<f64>],
    channel: &HiSim2ChannelPreparation,
    temperature: &HiSim2Temperature,
) -> Result<(HiSim2PolyDepletion, Option<HiSim2EffectiveDrain>), ModelError> {
    let enhancement = channel.depletion_mode.is_none();
    let poly = HiSim2PolyDepletion {
        amplitude: channel.electrostatics.poly_depletion,
        threshold: real(model, "pgd2")?,
        active: binned(binned_values, "pgd1")? != 0.,
        zero_smoothing: if enhancement {
            ENHANCEMENT_POLY_ZERO_SMOOTHING
        } else {
            POLY_SMOOTHING
        },
    };
    let drain = if enhancement {
        Some(HiSim2EffectiveDrain {
            thermal_voltage: temperature.thermal_voltage_v,
            substrate_charge_permittivity: channel.electrostatics.charge_density[1],
            exponent: positive(
                channel.transport.drain_transition,
                "drain transition exponent",
            )?,
        })
    } else {
        None
    };
    Ok((poly, drain))
}
