//! Intrinsic silicon-body junction storage, independent of the channel.
//! Copyright 1990, 1999 Regents of the University of California; see package LICENSE.
use model_kernel_api::taylor::{GuardPredicate, GuardRecorder, arithmetic::Scalar};

use super::{
    Bsim3SoiJunction, Bsim3SoiPdCoefficients, Bsim3SoiPreparedOccurrence, Context,
    exponential::pd_exp, thermal::TemperatureCoordinates,
};
use crate::{
    ModelError, ModelVariant, MosPolarity,
    bsim3_soi_defaults::Bsim3SoiChargePoint,
    mos_junction::{power_depletion, quadratic_depletion},
};

#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct BodyChargeLaw {
    depletion: Depletion,
    diffusion: Diffusion,
    diode_factor: f64,
    transit_time: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Depletion {
    Disabled,
    Dd {
        zero_bias: f64,
        potential: f64,
        grading: f64,
    },
    Pd {
        zero_bias: [f64; 2],
        potential: f64,
        grading: f64,
        capacitance_tc: f64,
        potential_tc: f64,
    },
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Diffusion {
    Disabled,
    Dd { area: f64 },
    Pd { area_ratio: f64 },
}

impl BodyChargeLaw {
    pub(super) fn prepare(
        ctx: &Context<'_>,
        pd: Option<Bsim3SoiPdCoefficients>,
    ) -> Result<Self, ModelError> {
        let geometry = ctx.geometry.geometry();
        let film = ctx.m("tsi")?;
        let variant = ctx.source.parameters().variant();
        let transit_time = ctx.m("tt")?;
        let diode_factor = ctx.s("ndiode")?;
        let capacitance_density = ctx.m("cjswg")?;
        let grading = ctx.m("mjswg")?;
        let potential = ctx.m("pbswg")?;
        let (depletion, diffusion) = match variant {
            ModelVariant::Bsim3SoiFd => (Depletion::Disabled, Diffusion::Disabled),
            ModelVariant::Bsim3SoiDd => (
                Depletion::Dd {
                    zero_bias: capacitance_density * geometry.dc.width_m * film / 1e-7,
                    potential,
                    grading,
                },
                Diffusion::Dd {
                    area: geometry.dc.width_m * film,
                },
            ),
            ModelVariant::Bsim3SoiPd => {
                let dimensions = geometry
                    .pd
                    .ok_or(ModelError::InvalidPhysicalParameter("PD junction geometry"))?;
                let coefficients = pd.ok_or(ModelError::InvalidPhysicalParameter(
                    "PD junction coefficients",
                ))?;
                (
                    Depletion::Pd {
                        zero_bias: dimensions
                            .diode_cv_width
                            .map(|width| capacitance_density * width * film / 1e-7),
                        potential,
                        grading,
                        capacitance_tc: ctx.m("tcjswg")?,
                        potential_tc: ctx.m("tpbswg")?,
                    },
                    Diffusion::Pd {
                        area_ratio: geometry.dc.width_m / ctx.i("nseg")?
                            * film
                            * coefficients.diffusion_length_ratio,
                    },
                )
            }
            _ => {
                return Err(ModelError::InvalidPhysicalParameter(
                    "BSIM3SOI junction variant",
                ));
            }
        };
        Ok(Self {
            depletion,
            diffusion,
            diode_factor,
            transit_time,
        })
    }
}

fn zero<S: Scalar>() -> Bsim3SoiChargePoint<S> {
    Bsim3SoiChargePoint {
        charge: S::constant(0.0),
        capacitance: S::constant(0.0),
    }
}

fn dd_exp<S: Scalar>(argument: S, site: u16, guards: &mut GuardRecorder<'_>) -> (S, S) {
    if guards.select(
        site,
        GuardPredicate::Less,
        argument,
        S::constant(30.0),
        true,
    ) {
        (argument.exp_m1(), argument.exp())
    } else {
        // Source uses rounded exp(30), not the mathematical value.
        let slope = 1.0686e13;
        (
            argument.scale(slope).offset(-29.0 * slope).offset(-1.0),
            S::constant(slope),
        )
    }
}

#[derive(Clone, Copy)]
enum PreparedDiffusion<S> {
    Disabled,
    Dd { saturation: S },
    Pd { saturation: S, injection: S },
}

impl Diffusion {
    fn at_temperature<S: Scalar>(
        self,
        coordinates: &TemperatureCoordinates<S>,
        junction: &Bsim3SoiJunction,
        guards: &mut GuardRecorder<'_>,
    ) -> PreparedDiffusion<S> {
        match self {
            Self::Disabled => PreparedDiffusion::Disabled,
            Self::Dd { area } => {
                let (density, _) = junction.density_law.storage(coordinates, junction, guards);
                PreparedDiffusion::Dd {
                    saturation: density.scale(area),
                }
            }
            Self::Pd { area_ratio } => {
                let (density, injection) =
                    junction.density_law.storage(coordinates, junction, guards);
                PreparedDiffusion::Pd {
                    saturation: density.scale(area_ratio),
                    injection,
                }
            }
        }
    }
}

impl<S: Scalar> PreparedDiffusion<S> {
    fn charge(
        self,
        voltage: S,
        nvt: S,
        transit_time: f64,
        site: u16,
        guards: &mut GuardRecorder<'_>,
    ) -> Bsim3SoiChargePoint<S> {
        if transit_time == 0.0 {
            return zero();
        }
        match self {
            Self::Disabled => zero(),
            Self::Dd { saturation } => {
                if saturation.is_zero() {
                    return zero();
                }
                let (current, slope) = dd_exp(voltage / nvt, site, guards);
                let factor = saturation.scale(transit_time);
                Bsim3SoiChargePoint {
                    charge: factor * current,
                    capacitance: factor * slope / nvt,
                }
            }
            Self::Pd {
                saturation,
                injection,
            } => {
                if saturation.is_zero() {
                    return zero();
                }
                let argument = voltage / nvt;
                let (current, slope) = pd_exp(argument, site, guards, true);
                let high = injection * current;
                let factor = saturation.scale(transit_time);
                let slope = slope / nvt;
                if guards.select(
                    site + 2,
                    GuardPredicate::Less,
                    high,
                    S::constant(1e-5),
                    !injection.is_zero(),
                ) {
                    Bsim3SoiChargePoint {
                        charge: factor * current,
                        capacitance: factor * slope,
                    }
                } else {
                    let inverse_root = high.offset(1.0).sqrt().recip();
                    let derivative_factor =
                        high.scale(0.5).offset(1.0) * inverse_root * inverse_root * inverse_root;
                    Bsim3SoiChargePoint {
                        charge: factor * current * inverse_root,
                        capacitance: factor * slope * derivative_factor,
                    }
                }
            }
        }
    }
}

impl Depletion {
    fn charge<S: Scalar>(
        self,
        voltage: S,
        delta_kelvin: S,
        index: usize,
        site: u16,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<Bsim3SoiChargePoint<S>, ModelError> {
        let point = match self {
            Self::Disabled => return Ok(zero()),
            Self::Dd {
                zero_bias,
                potential,
                grading,
            } => {
                if zero_bias == 0.0 {
                    return Ok(zero());
                }
                let capacitance = S::constant(zero_bias);
                let potential = S::constant(potential);
                if guards.select(
                    site,
                    GuardPredicate::Less,
                    voltage,
                    S::constant(0.0),
                    grading != 0.0,
                ) {
                    power_depletion(voltage, capacitance, potential, grading)
                } else {
                    quadratic_depletion(voltage, capacitance, potential, grading)
                }
            }
            Self::Pd {
                zero_bias,
                potential,
                grading,
                capacitance_tc,
                potential_tc,
            } => {
                if zero_bias[index] == 0.0 {
                    return Ok(zero());
                }
                let c0 = delta_kelvin
                    .scale(capacitance_tc)
                    .offset(1.0)
                    .scale(zero_bias[index]);
                let phi = delta_kelvin.scale(-potential_tc).offset(potential);
                if phi.value() <= 0.0 || !phi.is_finite() {
                    return Err(ModelError::InvalidPhysicalParameter(
                        "PD body junction potential",
                    ));
                }
                let knee = phi.scale(0.9);
                let above =
                    guards.select(site, GuardPredicate::Greater, voltage, knee, grading != 0.0);
                let mut point =
                    power_depletion(if above { knee } else { voltage }, c0, phi, grading);
                if above {
                    point.charge_c = point.capacitance_f.mul_add(voltage - knee, point.charge_c);
                }
                point
            }
        };
        Ok(Bsim3SoiChargePoint {
            charge: point.charge_c,
            capacitance: point.capacitance_f,
        })
    }
}

impl Bsim3SoiPreparedOccurrence {
    /// Evaluate intrinsic body-to-drain and body-to-source stored charge.
    ///
    /// Voltages are physical terminal differences, and temperature rise is in
    /// kelvin relative to ambient. Only an active thermal node uses the rise.
    /// Returned capacitance is the voltage derivative at fixed temperature;
    /// Taylor charge germs carry the full electrothermal dependence.
    ///
    /// # Errors
    /// Nonfinite voltage, active temperature outside its domain, or nonfinite charge.
    pub fn evaluate_body_junction_charge<S: Scalar>(
        &self,
        voltage: [S; 2],
        temperature_rise: S,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<[Bsim3SoiChargePoint<S>; 2], ModelError> {
        if !voltage.into_iter().all(Scalar::is_finite) {
            return Err(ModelError::InvalidPhysicalParameter(
                "SOI body junction voltage",
            ));
        }
        let law = self.body_charge;
        if matches!(law.depletion, Depletion::Disabled) {
            return Ok([zero(); 2]);
        }
        let coordinates = self.temperature_coordinates(temperature_rise)?;
        let temperature = coordinates.temperature;
        let vt = coordinates.voltage;
        let nvt = vt.scale(law.diode_factor);
        let diffusion = if law.transit_time == 0.0 {
            PreparedDiffusion::Disabled
        } else {
            law.diffusion
                .at_temperature(&coordinates, &self.junction, guards)
        };
        let polarity = match self.polarity() {
            MosPolarity::Nmos => 1.0,
            MosPolarity::Pmos => -1.0,
        };
        let delta_kelvin = temperature.offset(-self.material.nominal_kelvin);
        let mut result = [zero(); 2];
        // Family-local guards: 6/7 depletion; 12/13 thermal exponential;
        // 8–10 drain diffusion; 14–16 source diffusion.
        for (index, (depletion_site, diffusion_site)) in [(6, 8), (7, 14)].into_iter().enumerate() {
            let normalized = voltage[index].scale(polarity);
            let depleted =
                law.depletion
                    .charge(normalized, delta_kelvin, index, depletion_site, guards)?;
            let stored =
                diffusion.charge(normalized, nvt, law.transit_time, diffusion_site, guards);
            let charge = (depleted.charge + stored.charge).scale(polarity);
            let capacitance = depleted.capacitance + stored.capacitance;
            if !charge.is_finite() || !capacitance.is_finite() {
                return Err(ModelError::InvalidPhysicalParameter(
                    "SOI body junction charge",
                ));
            }
            result[index] = Bsim3SoiChargePoint {
                charge,
                capacitance,
            };
        }
        Ok(result)
    }
}
