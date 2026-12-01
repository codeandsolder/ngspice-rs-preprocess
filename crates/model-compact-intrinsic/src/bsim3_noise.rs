//! Shared BSIM3 spectral laws with explicit release-specific physics.
//!
//! Inputs are physical, direction-normalized operating-point intermediates,
//! not a substitute for the selected release's channel or charge evaluation.

use crate::{Bsim3Revision, ModelError, bsim3v32::Revision};

const CHARGE: f64 = 1.602_176_620_8e-19;
const MIN_LOG: f64 = 1e-38;
const DENSITY_OFFSET: f64 = 2e14;

/// Bias-independent model and effective geometry coefficients.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NoiseParameters {
    pub revision: Bsim3Revision,
    pub mode: i32,
    pub multiplier: f64,
    pub oxide_capacitance: f64,
    pub effective_length: f64,
    pub effective_width: f64,
    pub noise_length_offset: f64,
    pub trap_density: [f64; 3],
    pub flicker_coefficient: f64,
    pub current_exponent: f64,
    pub frequency_exponent: f64,
    pub field_em: f64,
    pub characteristic_length: f64,
    pub saturation_velocity: f64,
    pub temperature_k: f64,
    pub drain_conductance: f64,
    pub source_conductance: f64,
}

/// Single-device physical channel intermediates at a common bias.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NoisePoint {
    pub drain_current: f64,
    pub transconductances: [f64; 3],
    pub mobility: f64,
    pub inversion_charge: f64,
    pub channel_resistance: f64,
    pub gate_voltage: f64,
    pub threshold: f64,
    /// Drain voltage in the direction-selected channel frame (nonnegative).
    pub drain_voltage: f64,
    /// Signed physical drain bias for the v3.3 mode 5/6 thermal law.
    pub signed_drain_voltage: f64,
    pub saturation_voltage: f64,
    pub effective_overdrive: f64,
    pub effective_drain_voltage: f64,
    pub noise_bulk_factor: f64,
    pub bulk_overdrive_ratio: f64,
}

/// Source coefficients, including parallel multiplicity.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NoiseDensities {
    /// Drain-prime resistor thermal conductance.
    pub drain_conductance: f64,
    /// Source-prime resistor thermal conductance.
    pub source_conductance: f64,
    /// Channel thermal conductance; multiply by 4kT for current PSD.
    pub channel: f64,
    /// Frequency-independent numerator of the flicker current PSD.
    pub flicker_numerator: f64,
    /// Three remaining denominator factors, excluding frequency to EF.
    pub flicker_factors: [f64; 3],
    /// Frequency exponent EF.
    pub flicker_exponent: f64,
}

#[derive(Clone, Copy)]
struct Inversion {
    source_density: f64,
    drain_density: f64,
    density_drop: f64,
    length_squared: f64,
    bulk_factor: f64,
    channel_extension: f64,
}

impl NoiseParameters {
    /// Evaluate release-specific thermal and flicker sources.
    ///
    /// # Errors
    /// Undefined noise selector or nonrepresentable physical result.
    pub fn densities(self, point: NoisePoint) -> Result<NoiseDensities, ModelError> {
        let max_mode = if self.revision == Bsim3Revision::V33 {
            6
        } else {
            4
        };
        if !(1..=max_mode).contains(&self.mode) {
            return Err(ModelError::InvalidSelector {
                name: "noiMod".to_owned(),
                value: self.mode,
            });
        }
        let gm_sum = point.transconductances.into_iter().sum::<f64>().abs();
        let channel = match self.mode {
            1 | 3 => 2. * gm_sum / 3. * self.multiplier,
            5 | 6 => {
                (3. - point.signed_drain_voltage.min(point.saturation_voltage)
                    / point.saturation_voltage)
                    * gm_sum
                    / 3.
                    * self.multiplier
            }
            _ => {
                let mobility_charge = point.mobility * point.inversion_charge.abs();
                let resistance = match self.revision {
                    Bsim3Revision::V31
                    | Bsim3Revision::V32(Revision::V320 | Revision::V322 | Revision::V323) => 0.,
                    _ => point.channel_resistance,
                };
                self.multiplier * mobility_charge
                    / mobility_charge
                        .mul_add(resistance, self.effective_length * self.effective_length)
            }
        };
        let (flicker_numerator, flicker_factors) = if matches!(self.mode, 1 | 4 | 5) {
            let (current, count) = if self.revision == Bsim3Revision::V31 {
                (point.drain_current.abs() * self.multiplier, 1.)
            } else {
                (point.drain_current.abs(), self.multiplier)
            };
            (
                count
                    * self.flicker_coefficient
                    * (self.current_exponent * current.max(MIN_LOG).ln()).exp(),
                [
                    self.effective_length,
                    self.effective_length,
                    self.oxide_capacitance,
                ],
            )
        } else {
            (self.flicker(point), [1.; 3])
        };
        let result = NoiseDensities {
            drain_conductance: self.drain_conductance * self.multiplier,
            source_conductance: self.source_conductance * self.multiplier,
            channel,
            flicker_numerator,
            flicker_factors,
            flicker_exponent: self.frequency_exponent,
        };
        if [
            result.drain_conductance,
            result.source_conductance,
            result.channel,
            result.flicker_numerator,
            result.flicker_exponent,
        ]
        .into_iter()
        .chain(result.flicker_factors)
        .all(f64::is_finite)
        {
            Ok(result)
        } else {
            Err(ModelError::InvalidPhysicalParameter("BSIM3 noise source"))
        }
    }

    fn inversion(self, point: NoisePoint, gate_voltage: f64) -> Inversion {
        let old = matches!(
            self.revision,
            Bsim3Revision::V31
                | Bsim3Revision::V32(Revision::V320 | Revision::V322 | Revision::V323)
        );
        let (source_density, drain_density, density_drop, bulk_factor, effective_drain) = if old {
            let overdrive = gate_voltage - point.threshold;
            let drain = point.drain_voltage.min(point.saturation_voltage);
            let source_density = (self.oxide_capacitance * overdrive / CHARGE).max(0.);
            let drain_density = (self.oxide_capacitance * (overdrive - drain) / CHARGE).max(0.);
            (
                source_density,
                drain_density,
                source_density - drain_density,
                1.,
                point.saturation_voltage,
            )
        } else {
            let source_density = self.oxide_capacitance * point.effective_overdrive / CHARGE;
            let drop = point.bulk_overdrive_ratio * point.effective_drain_voltage;
            let drain_density =
                self.oxide_capacitance * point.effective_overdrive * (1. - drop) / CHARGE;
            (
                source_density,
                drain_density,
                source_density * drop,
                point.noise_bulk_factor,
                point.effective_drain_voltage,
            )
        };
        let no_field = self.field_em <= 0.
            && !matches!(
                self.revision,
                Bsim3Revision::V31 | Bsim3Revision::V32(Revision::V320 | Revision::V322)
            );
        let channel_extension = if no_field
            || (old && point.drain_voltage <= point.saturation_voltage)
        {
            0.
        } else {
            let saturation_field = 2. * self.saturation_velocity / point.mobility;
            let argument = ((point.drain_voltage - effective_drain) / self.characteristic_length
                + self.field_em)
                / saturation_field;
            let extension = self.characteristic_length * argument.max(MIN_LOG).ln();
            if self.revision == Bsim3Revision::V33 {
                extension.max(0.)
            } else {
                extension
            }
        };
        let length = if self.revision == Bsim3Revision::V33 {
            2_f64.mul_add(-self.noise_length_offset, self.effective_length)
        } else {
            self.effective_length
        };
        Inversion {
            source_density,
            drain_density,
            density_drop,
            length_squared: length * length,
            bulk_factor,
            channel_extension,
        }
    }

    fn strong(self, point: NoisePoint, gate_voltage: f64) -> f64 {
        let inversion = self.inversion(point, gate_voltage);
        let [trap_a, trap_b, trap_c] = self.trap_density;
        let thermal = 8.62e-5 * self.temperature_k;
        let current = point.drain_current.abs();
        let drain_offset = inversion.drain_density + DENSITY_OFFSET;
        let ratio = (inversion.source_density + DENSITY_OFFSET) / drain_offset;
        let log_ratio = if ratio > 0.5 && ratio < 2. {
            (inversion.density_drop / drain_offset).ln_1p()
        } else {
            ratio.max(MIN_LOG).ln()
        };
        let traps = (trap_c * 0.5 * inversion.density_drop).mul_add(
            inversion.source_density + inversion.drain_density,
            trap_b.mul_add(inversion.density_drop, trap_a * log_ratio),
        );
        let integrated = CHARGE * CHARGE * thermal * current * point.mobility * traps
            / (1e8 * inversion.bulk_factor * self.oxide_capacitance * inversion.length_squared);
        let drain_traps = (trap_c * inversion.drain_density).mul_add(
            inversion.drain_density,
            trap_b.mul_add(inversion.drain_density, trap_a),
        );
        let extension = thermal * current * current
            / (1e8 * inversion.length_squared * self.effective_width)
            * inversion.channel_extension
            * drain_traps
            / (drain_offset * drain_offset);
        integrated + extension
    }

    fn flicker(self, point: NoisePoint) -> f64 {
        let old = matches!(
            self.revision,
            Bsim3Revision::V31
                | Bsim3Revision::V32(Revision::V320 | Revision::V322 | Revision::V323)
        );
        let boundary = point.threshold + 0.1;
        if old && point.gate_voltage >= boundary {
            return self.multiplier * self.strong(point, point.gate_voltage);
        }
        let strong = self.strong(point, if old { boundary } else { point.gate_voltage });
        let weak = self.trap_density[0]
            * 8.62e-5
            * self.temperature_k
            * point.drain_current
            * point.drain_current
            / (self.effective_width * self.effective_length * 4e36);
        let sum = strong + weak;
        if sum > 0. {
            self.multiplier * strong * weak / sum
        } else {
            0.
        }
    }
}
