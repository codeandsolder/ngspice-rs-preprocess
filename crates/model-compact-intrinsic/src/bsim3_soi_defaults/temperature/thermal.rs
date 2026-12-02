//! Local electrothermal material coordinates and frozen predictor state.
//! Copyright 1990, 1999 Regents of the University of California; see package LICENSE.
use model_kernel_api::taylor::arithmetic::Scalar;

use super::{
    Bsim3SoiLocalTransport, Bsim3SoiPreparedOccurrence, Bsim3SoiSurfaceState, CHARGE, Context,
    KB_OVER_Q, SILICON_PERMITTIVITY,
};
use crate::{ModelError, MosPolarity};

#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct ThermalLaw {
    doping: f64,
    substrate: f64,
    depletion_scale: f64,
    active: bool,
    pd: bool,
}

impl ThermalLaw {
    pub(super) fn prepare(ctx: &Context<'_>, active: bool) -> Result<Self, ModelError> {
        let doping = ctx.s("nch")?;
        let substrate = ctx.s("nsub")?;
        let depletion_scale = (2.0 * SILICON_PERMITTIVITY / (CHARGE * doping * 1e6)).sqrt();
        super::all_finite(
            [doping, substrate, depletion_scale],
            "SOI thermal preparation",
        )?;
        Ok(Self {
            doping,
            substrate,
            depletion_scale,
            active,
            pd: ctx.pd(),
        })
    }
}

/// Local material values used by the self-heated channel equations.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Bsim3SoiThermalPoint<S = f64> {
    /// Actual device temperature, in kelvin.
    pub temperature_kelvin: S,
    /// Thermal voltage, in V.
    pub thermal_voltage: S,
    /// Local/nominal temperature ratio.
    pub temperature_ratio: S,
    /// Carrier density in cm^-3.
    pub intrinsic_density: S,
    /// Built-in voltage, in V.
    pub built_in_voltage: S,
    /// Signed backgate flat-band voltage, in V.
    pub back_flat_band: S,
    /// Zero-bias depletion depth in metres, from the frozen surface.
    pub depletion_depth: S,
    /// Local mobility, velocity and intrinsic resistance.
    pub transport: Bsim3SoiLocalTransport<S>,
}

/// Cheap local coordinates shared with junction storage without evaluating
/// expensive carrier-density terms that it does not need.
pub(super) struct TemperatureCoordinates<S> {
    pub(super) temperature: S,
    pub(super) voltage: S,
    pub(super) ratio: S,
    pub(super) active: bool,
}

fn positive_scalar<S: Scalar>(value: S, name: &'static str) -> Result<S, ModelError> {
    if value.value() > 0.0 && value.is_finite() {
        Ok(value)
    } else {
        Err(ModelError::InvalidPhysicalParameter(name))
    }
}

// Native load uses the rounded inverse reference temperature to power 3/2;
// the ambient preparation instead normalizes temperature before taking sqrt.
fn selfheated_carriers<S: Scalar>(temperature: S, vt: S) -> Result<S, ModelError> {
    let bandgap =
        S::constant(1.16) - (temperature * temperature).scale(7.02e-4) / temperature.offset(1108.0);
    let density = temperature.scale(1.45e10)
        * temperature.sqrt()
        * S::constant(1.923_058_4e-4)
        * (S::constant(21.556_598_1) - bandgap / vt.scale(2.0)).exp();
    positive_scalar(density, "SOI local intrinsic density")
}

impl Bsim3SoiPreparedOccurrence {
    pub(super) fn temperature_coordinates<S: Scalar>(
        &self,
        rise: S,
    ) -> Result<TemperatureCoordinates<S>, ModelError> {
        if self.thermal.active {
            let temperature = positive_scalar(
                rise.offset(self.material.ambient_kelvin),
                "SOI junction temperature",
            )?;
            let ratio = if self.thermal.pd {
                temperature.scale(self.material.nominal_kelvin.recip())
            } else {
                temperature / S::constant(self.material.nominal_kelvin)
            };
            Ok(TemperatureCoordinates {
                temperature,
                voltage: temperature.scale(KB_OVER_Q),
                ratio,
                active: true,
            })
        } else {
            Ok(TemperatureCoordinates {
                temperature: S::constant(self.material.ambient_kelvin),
                voltage: S::constant(self.material.thermal_voltage),
                ratio: S::constant(self.material.temperature_ratio),
                active: false,
            })
        }
    }

    /// Refresh the frozen predictor surface potential from the preceding
    /// accepted device temperature, in kelvin. The caller owns commit timing.
    ///
    /// # Errors
    /// Nonpositive or nonfinite active temperature or surface potential.
    pub fn surface_state_at_temperature(
        &self,
        accepted_kelvin: f64,
    ) -> Result<Bsim3SoiSurfaceState, ModelError> {
        if !self.thermal.active {
            return Ok(self.initial_surface_state());
        }
        let temperature = positive_scalar(accepted_kelvin, "SOI predictor temperature")?;
        let vt = KB_OVER_Q * temperature;
        let ni = selfheated_carriers(temperature, vt)?;
        let phi = 2.0 * vt * (self.thermal.doping / ni).ln();
        Ok(Bsim3SoiSurfaceState {
            phi: positive_scalar(phi, "SOI predictor surface potential")?,
        })
    }

    /// Evaluate local electrothermal electrostatics for the supplied frozen
    /// surface potential. The temperature rise is relative to ambient.
    ///
    /// The actual local carrier density, built-in voltage and back flat-band
    /// voltage follow the native load law. Depletion depth holds the supplied
    /// frozen surface fixed, just as the native predictor does during a trial.
    /// No state is mutated.
    ///
    /// # Errors
    /// Nonphysical local temperature or nonrepresentable material values.
    pub fn evaluate_local_thermal<S: Scalar>(
        &self,
        temperature_rise: S,
        surface: Bsim3SoiSurfaceState,
    ) -> Result<Bsim3SoiThermalPoint<S>, ModelError> {
        let coordinates = self.temperature_coordinates(temperature_rise)?;
        let law = self.thermal;
        let (intrinsic_density, built_in_voltage, back_flat_band, depletion_depth) = if law.active {
            let ni = selfheated_carriers(coordinates.temperature, coordinates.voltage)?;
            let vt = coordinates.voltage;
            let vbi = vt * (S::constant(1e20 * law.doping) / (ni * ni)).ln();
            let logarithm = if law.substrate > 0.0 {
                S::constant((law.doping / law.substrate).ln())
            } else {
                (S::constant(-law.doping * law.substrate) / ni / ni).ln()
            };
            let polarity = match self.polarity() {
                MosPolarity::Nmos => 1.0,
                MosPolarity::Pmos => -1.0,
            };
            let vfbb = -vt.scale(polarity) * logarithm;
            let depletion = S::constant(law.depletion_scale * surface.phi.sqrt());
            (ni, vbi, vfbb, depletion)
        } else {
            (
                S::constant(self.material.intrinsic_density),
                S::constant(self.electrostatics.built_in_voltage),
                S::constant(self.electrostatics.back_flat_band),
                S::constant(self.electrostatics.depletion_depth),
            )
        };
        let point = Bsim3SoiThermalPoint {
            temperature_kelvin: coordinates.temperature,
            thermal_voltage: coordinates.voltage,
            temperature_ratio: coordinates.ratio,
            intrinsic_density,
            built_in_voltage,
            back_flat_band,
            depletion_depth,
            transport: self.transport.local(coordinates.ratio, coordinates.active),
        };
        if ![
            point.temperature_kelvin,
            point.thermal_voltage,
            point.temperature_ratio,
            point.intrinsic_density,
            point.built_in_voltage,
            point.back_flat_band,
            point.depletion_depth,
        ]
        .into_iter()
        .all(Scalar::is_finite)
            || !point.transport.is_finite()
        {
            return Err(ModelError::InvalidPhysicalParameter(
                "SOI local thermal electrostatics",
            ));
        }
        Ok(point)
    }
}
