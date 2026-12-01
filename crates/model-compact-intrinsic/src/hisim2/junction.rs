//! `HiSIM2` substrate junction currents and depletion charge.
//! Copyright (C) 2014 Hiroshima University & STARC; see package LICENSE.

use super::{
    HiSim2Geometry, HiSim2JunctionTemperature, HiSim2Temperature,
    instance::{occurrence_real, positive},
    real,
    temperature::binned,
};
use crate::{BoundParameters, ModelError};

const EXP_THRESHOLD: f64 = 34.0;

/// One polarity-normalized junction contribution and its voltage derivative.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct HiSim2JunctionDifferential {
    /// Current in amperes or charge in coulombs, depending on the field.
    pub value: f64,
    /// Voltage derivative (siemens or farads).
    pub voltage: f64,
}

/// Body-to-terminal junction evaluation, including occurrence multiplication.
///
/// The solver converts normalized current and charge back to physical polarity.
/// A caller supplies the normalized body-minus-terminal voltage and circuit
/// minimum conductance; no channel current or charge is included here.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2JunctionPoint {
    /// Primary diode, two reverse contributions, and linear junction leakage.
    pub current: HiSim2JunctionDifferential,
    /// Area, sidewall and gate-sidewall depletion charge.
    pub charge: HiSim2JunctionDifferential,
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct Depletion {
    zero_bias: f64,
    potential: f64,
    grading: f64,
}

impl Depletion {
    fn evaluate(self, voltage: f64) -> HiSim2JunctionDifferential {
        if voltage >= 0. {
            let slope = self.zero_bias * self.grading / self.potential;
            return HiSim2JunctionDifferential {
                value: voltage * (0.5 * voltage).mul_add(slope, self.zero_bias),
                voltage: voltage.mul_add(slope, self.zero_bias),
            };
        }
        // The source omits nonpositive capacitances in reverse bias.
        if self.zero_bias <= 0. {
            return HiSim2JunctionDifferential::default();
        }
        let log_argument = (-voltage / self.potential).ln_1p();
        let exponent = 1. - self.grading;
        let integral = if exponent == 0. {
            log_argument
        } else {
            (exponent * log_argument).exp_m1() / exponent
        };
        HiSim2JunctionDifferential {
            value: -self.potential * self.zero_bias * integral,
            voltage: self.zero_bias * (-self.grading * log_argument).exp(),
        }
    }
}

fn exponential(voltage: f64, scale: f64, truncate: bool) -> HiSim2JunctionDifferential {
    let argument = voltage * scale;
    if truncate && argument < -EXP_THRESHOLD {
        HiSim2JunctionDifferential {
            value: -1.,
            voltage: 0.,
        }
    } else {
        HiSim2JunctionDifferential {
            value: argument.exp_m1(),
            voltage: scale * argument.exp(),
        }
    }
}

/// Frozen junction law for one physical drain or source terminal.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2Junction {
    thermal: HiSim2JunctionTemperature,
    inverse_voltage: f64,
    reverse_amplitudes: [f64; 2],
    reverse_scales: [f64; 2],
    linear_leakage: f64,
    truncate_reverse: bool,
    multiplier: f64,
    depletion: [Depletion; 3],
}

impl HiSim2Junction {
    /// Evaluate normalized body-to-terminal current, stored charge and slopes.
    ///
    /// The current includes the source model's junction gmin contribution.
    ///
    /// # Errors
    /// Invalid bias, negative/nonfinite gmin, or nonfinite constitutive output.
    pub fn evaluate(self, voltage: f64, gmin: f64) -> Result<HiSim2JunctionPoint, ModelError> {
        if !voltage.is_finite() || !gmin.is_finite() || gmin < 0. {
            return Err(ModelError::InvalidPhysicalParameter("junction bias"));
        }
        let thermal = self.thermal;
        let mut current = if voltage < thermal.forward_knee_v {
            let exp = exponential(voltage, self.inverse_voltage, true);
            HiSim2JunctionDifferential {
                value: thermal.saturation_a * exp.value,
                voltage: thermal.saturation_a * exp.voltage,
            }
        } else {
            let slope = thermal.saturation_a * self.inverse_voltage * thermal.forward_knee_exp;
            HiSim2JunctionDifferential {
                value: slope.mul_add(
                    voltage - thermal.forward_knee_v,
                    thermal.saturation_a * (thermal.forward_knee_exp - 1.),
                ),
                voltage: slope,
            }
        };
        for (amplitude, scale) in self.reverse_amplitudes.into_iter().zip(self.reverse_scales) {
            if amplitude != 0. {
                let exp = exponential(voltage, scale, self.truncate_reverse);
                current.value = amplitude.mul_add(exp.value, current.value);
                current.voltage = amplitude.mul_add(exp.voltage, current.voltage);
            }
        }
        let linear = self.linear_leakage + gmin;
        current.value = linear.mul_add(voltage, current.value) * self.multiplier;
        current.voltage = (current.voltage + linear) * self.multiplier;
        let mut charge = HiSim2JunctionDifferential::default();
        for element in self.depletion {
            let point = element.evaluate(voltage);
            charge.value += point.value;
            charge.voltage += point.voltage;
        }
        charge.value *= self.multiplier;
        charge.voltage *= self.multiplier;
        if [current.value, current.voltage, charge.value, charge.voltage]
            .into_iter()
            .all(f64::is_finite)
        {
            Ok(HiSim2JunctionPoint { current, charge })
        } else {
            Err(ModelError::InvalidPhysicalParameter("junction evaluation"))
        }
    }
}

fn depletion(
    model: &BoundParameters,
    capacitance: &str,
    coefficient: &str,
    potential: &str,
    grading: &str,
    geometry: f64,
    delta_kelvin: f64,
) -> Result<Depletion, ModelError> {
    let zero_bias =
        real(model, capacitance)? * geometry * real(model, coefficient)?.mul_add(delta_kelvin, 1.);
    Ok(Depletion {
        zero_bias,
        potential: positive(real(model, potential)?, "junction built-in potential")?,
        grading: real(model, grading)?,
    })
}

pub(super) fn prepare_junctions(
    model: &BoundParameters,
    occurrence: &BoundParameters,
    geometry: HiSim2Geometry,
    values: &[Option<f64>],
    temperature: HiSim2Temperature,
    circuit_temperature_kelvin: f64,
) -> Result<[HiSim2Junction; 2], ModelError> {
    // The source uses TEMP for saturation-current setup, but only circuit
    // temperature plus DTEMP for capacitance temperature coefficients.
    let delta_kelvin = circuit_temperature_kelvin + occurrence_real(occurrence, "dtemp")?
        - temperature.nominal_kelvin;
    let inverse_voltage = temperature.junction_inverse_thermal_voltage;
    let reverse_scales = [
        -real(model, "cvb")? * inverse_voltage,
        -real(model, "cvbk")? * inverse_voltage,
    ];
    let secondary_factor = real(model, "cisb")? * temperature.junction_temperature_factor;
    let secondary_reverse = binned(values, "cisbk")?;
    let linear = real(model, "divx")?;
    let multiplier = occurrence_real(occurrence, "m")?;
    let build = |index: usize,
                 area_name,
                 perimeter_name,
                 coefficients: [&str; 3]|
     -> Result<HiSim2Junction, ModelError> {
        let thermal = temperature.junctions[index];
        let area = occurrence_real(occurrence, area_name)?;
        let perimeter = occurrence_real(occurrence, perimeter_name)?;
        let gate_edge = perimeter.min(geometry.effective_width_m);
        let sidewall = (perimeter - geometry.effective_width_m).max(0.);
        let depletion = [
            depletion(model, "cj", coefficients[0], "pb", "mj", area, delta_kelvin)?,
            depletion(
                model,
                "cjsw",
                coefficients[1],
                "pbsw",
                "mjsw",
                sidewall,
                delta_kelvin,
            )?,
            depletion(
                model,
                "cjswg",
                coefficients[2],
                "pbswg",
                "mjswg",
                gate_edge,
                delta_kelvin,
            )?,
        ];
        Ok(HiSim2Junction {
            thermal,
            inverse_voltage,
            reverse_amplitudes: [
                thermal.secondary_saturation_a * secondary_factor,
                secondary_reverse,
            ],
            reverse_scales,
            linear_leakage: linear * thermal.secondary_saturation_a,
            truncate_reverse: index == 1,
            multiplier,
            depletion,
        })
    };
    Ok([
        build(0, "ad", "pd", ["tcjbd", "tcjbdsw", "tcjbdswg"])?,
        build(1, "as", "ps", ["tcjbs", "tcjbssw", "tcjbsswg"])?,
    ])
}
