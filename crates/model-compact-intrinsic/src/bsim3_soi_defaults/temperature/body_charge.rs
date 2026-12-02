//! Intrinsic silicon-body junction storage, independent of the channel.
//! Copyright 1990, 1999 Regents of the University of California; see package LICENSE.
use model_kernel_api::taylor::{GuardPredicate, GuardRecorder, arithmetic::Scalar};

use super::{
    Bsim3SoiJunction, Bsim3SoiPdCoefficients, Bsim3SoiPreparedOccurrence, Context, EXP_LIMIT,
    KB_OVER_Q, MAX_EXP, MIN_EXP,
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
    ambient_kelvin: f64,
    nominal_kelvin: f64,
    diode_factor: f64,
    transit_time: f64,
    self_heating: bool,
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
    Dd {
        area: f64,
        nominal_density: f64,
        ambient_density: f64,
        exponent: f64,
    },
    Pd {
        area_ratio: f64,
        nominal_density: f64,
        ambient_density: f64,
        nominal_injection: f64,
        ambient_injection: f64,
        exponent: f64,
    },
}

impl BodyChargeLaw {
    pub(super) fn prepare(
        ctx: &Context<'_>,
        junction: &Bsim3SoiJunction,
        pd: Option<Bsim3SoiPdCoefficients>,
        ambient_kelvin: f64,
        self_heating: bool,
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
                    nominal_density: ctx.s("isdif")?,
                    ambient_density: junction.diffusion_density,
                    exponent: ctx.source.diffusion_temperature_exponent() / diode_factor,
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
                        nominal_density: ctx.s("isbjt")?,
                        ambient_density: junction.bipolar_density,
                        nominal_injection: ctx.s("ahli")?,
                        ambient_injection: junction.high_injection.unwrap_or(0.0),
                        exponent: ctx.m("xbjt")? / diode_factor,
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
            ambient_kelvin,
            nominal_kelvin: ctx.m("tnom")?,
            diode_factor,
            transit_time,
            self_heating,
        })
    }
}

fn zero<S: Scalar>() -> Bsim3SoiChargePoint<S> {
    Bsim3SoiChargePoint {
        charge: S::constant(0.0),
        capacitance: S::constant(0.0),
    }
}

fn pd_exp<S: Scalar>(
    argument: S,
    site: u16,
    guards: &mut GuardRecorder<'_>,
    minus_one: bool,
) -> (S, S) {
    let shift = if minus_one { -1.0 } else { 0.0 };
    if guards.select(
        site,
        GuardPredicate::Greater,
        argument,
        S::constant(EXP_LIMIT),
        true,
    ) {
        (
            argument
                .offset(1.0 - EXP_LIMIT)
                .scale(MAX_EXP)
                .offset(shift),
            S::constant(MAX_EXP),
        )
    } else if guards.select(
        site + 1,
        GuardPredicate::Less,
        argument,
        S::constant(-EXP_LIMIT),
        true,
    ) {
        (S::constant(MIN_EXP + shift), S::constant(0.0))
    } else {
        let value = argument.exp();
        (if minus_one { argument.exp_m1() } else { value }, value)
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
        ratio: S,
        thermal_voltage: S,
        diode_factor: f64,
        self_heating: bool,
        guards: &mut GuardRecorder<'_>,
    ) -> PreparedDiffusion<S> {
        match self {
            Self::Disabled => PreparedDiffusion::Disabled,
            Self::Dd {
                area,
                nominal_density,
                ambient_density,
                exponent,
            } => {
                let density = if self_heating {
                    // The native load path uses Eg300=1.115, unlike ambient temp.
                    let energy = ratio.offset(-1.0).scale(1.115 / diode_factor) / thermal_voltage;
                    ratio.powf(exponent) * energy.exp().scale(nominal_density)
                } else {
                    S::constant(ambient_density)
                };
                PreparedDiffusion::Dd {
                    saturation: density.scale(area),
                }
            }
            Self::Pd {
                area_ratio,
                nominal_density,
                ambient_density,
                nominal_injection,
                ambient_injection,
                exponent,
            } => {
                let (density, injection) = if self_heating && nominal_density != 0.0 {
                    let argument = ratio.offset(-1.0).scale(1.115 * exponent) / thermal_voltage;
                    let (factor, _) = pd_exp(argument, 12, guards, false);
                    (
                        factor.scale(nominal_density),
                        factor.scale(nominal_injection),
                    )
                } else {
                    (S::constant(ambient_density), S::constant(ambient_injection))
                };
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
        let temperature = if law.self_heating {
            temperature_rise.offset(law.ambient_kelvin)
        } else {
            S::constant(law.ambient_kelvin)
        };
        if !temperature.is_finite() || temperature.value() <= 0.0 {
            return Err(ModelError::InvalidPhysicalParameter(
                "SOI junction temperature",
            ));
        }
        let ratio = temperature / S::constant(law.nominal_kelvin);
        let vt = if law.self_heating {
            temperature.scale(KB_OVER_Q)
        } else {
            S::constant(self.material.thermal_voltage)
        };
        let nvt = vt.scale(law.diode_factor);
        let diffusion = if law.transit_time == 0.0 {
            PreparedDiffusion::Disabled
        } else {
            law.diffusion
                .at_temperature(ratio, vt, law.diode_factor, law.self_heating, guards)
        };
        let polarity = match self.polarity() {
            MosPolarity::Nmos => 1.0,
            MosPolarity::Pmos => -1.0,
        };
        let delta_kelvin = temperature.offset(-law.nominal_kelvin);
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
