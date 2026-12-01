//! `HiSIM2` size-dependent transport coefficients and source SC3 limiter.
//! Copyright (C) 2014 Hiroshima University & STARC; see package LICENSE.

use super::{
    HiSim2Doping, HiSim2Electrostatics, HiSim2Temperature,
    channel::{Inputs, SILICON_PERMITTIVITY},
    integer,
    temperature::ELECTRON_CHARGE,
};
use crate::{ModelError, MosPolarity};

const OXIDE_PERMITTIVITY: f64 = 3.453_133e-11;
const DD_LT_FLOOR: f64 = 1e-50;
const SC3_FLOOR: f64 = 1e-20;
const SC3_CLAMP_RATIO: f64 = 0.999;
const SC3_GATE_VOLTAGE: f64 = 2.0;

/// Bias-independent geometry and transport modifiers.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2TransportPreparation {
    /// Length-dependent channel modulation factor.
    pub channel_modulation: f64,
    /// Effective gate length for the short-channel width effect.
    pub short_channel_length_m: f64,
    /// Short-channel width threshold correction.
    pub short_channel_threshold_v: f64,
    /// Effective STI width.
    pub sti_width_m: f64,
    /// Effective drain-voltage transition exponent.
    pub drain_transition: f64,
    /// Substrate-current coefficients, in source order: VG2, XVBS, XGATE,
    /// XSUB1, XSUB2.
    pub substrate_current: [f64; 5],
    /// Fringing capacitance before occurrence multiplication.
    pub fringing_capacitance_f: f64,
    /// Additional lateral-field charge coefficient.
    pub lateral_charge: f64,
    /// Parasitic channel current coefficients PTL0, PT40, GDL0.
    pub parasitic_channel: [f64; 3],
    /// SC3 after the source's optional body-bias limiting procedure.
    pub effective_sc3: f64,
}

impl Inputs<'_> {
    fn length_factor_cm(&self, coefficient: &str, exponent: &str) -> Result<f64, ModelError> {
        // The source converts these particular coefficients from centimeters
        // to meters before applying the length power.
        Ok(1.
            + self.model(coefficient)?
                / (100. * self.geometry.gate_length_m).powf(self.model(exponent)?))
    }

    fn substrate_current(&self) -> Result<[f64; 5], ModelError> {
        let exponent = self.model("svgswp")?;
        let width = self.geometry.effective_width_per_finger_m.powf(exponent);
        let width_coefficient = self.model("svgsw")? / 100_f64.powf(exponent);
        Ok([
            self.bin("svgs")? * self.length_factor_cm("svgsl", "svgslp")? * width
                / (width + width_coefficient),
            self.bin("svbs")? * self.length_factor_cm("svbsl", "svbslp")?,
            self.model("slg")? / 100. * self.length_factor_cm("slgl", "slglp")?,
            self.bin("sub1")? * self.length_factor_cm("sub1l", "sub1lp")?,
            self.bin("sub2")? * (1. + self.model("sub2l")? / (100. * self.geometry.gate_length_m)),
        ])
    }

    fn drain_transition(&self) -> Result<f64, ModelError> {
        let slope = self.model("ddltslp")?;
        let intercept = self.model("ddltict")?;
        let maximum = self.model("ddltmax")?;
        if integer(self.model, "coddlt")? == 0 {
            let argument = slope.mul_add(self.length_um(), intercept);
            Ok((argument / (argument + maximum)).mul_add(maximum, 1.))
        } else {
            let argument = slope * self.length_um();
            Ok((argument / (argument + maximum)).mul_add(maximum, intercept) + DD_LT_FLOOR)
        }
    }

    fn prepare_transport_geometry(&self) -> Result<HiSim2TransportPreparation, ModelError> {
        let length = self.length_um();
        let width = self.width_um();
        let area = length * width;
        let short_channel_length_m =
            self.geometry.gate_length_m + self.model("wl1")? / area.powf(self.model("wl1p")?);
        let short_channel_threshold_v = self.bin("wl2")? / area.powf(self.model("wl2p")?);
        let sti_width_m = self.bin("wsti")?
            * (1.
                + self.model("wstil")?
                    / (short_channel_length_m * 1e6).powf(self.model("wstilp")?))
            * (1. + self.model("wstiw")? / width.powf(self.model("wstiwp")?));
        let fringing_capacitance_f = 2. * OXIDE_PERMITTIVITY / std::f64::consts::PI
            * self.geometry.effective_width_m
            * (self.model("tpoly")? / self.model("tox")?).ln_1p();
        let lateral_charge = 1e6 * self.geometry.effective_width_m * self.model("xqy1")?
            / length.powf(self.model("xqy2")?);
        Ok(HiSim2TransportPreparation {
            channel_modulation: length
                .powf(self.model("clm5")?)
                .mul_add(self.model("clm6")?, 1.),
            short_channel_length_m,
            short_channel_threshold_v,
            sti_width_m,
            drain_transition: self.drain_transition()?,
            substrate_current: self.substrate_current()?,
            fringing_capacitance_f,
            lateral_charge,
            parasitic_channel: [
                self.model("ptl")? * length.powf(-self.model("ptlp")?),
                self.model("pt4")? * length.powf(-self.model("pt4p")?),
                self.model("gdl")?
                    * self
                        .model("gdld")?
                        .mul_add(1e6, length)
                        .powf(-self.model("gdlp")?),
            ],
            effective_sc3: self.bin("sc3")?,
        })
    }
}

/// The source's fixed three-update approximation to the high-inversion
/// Poisson equation, used exclusively by the optional SC3 limiter.
fn approximate_surface(gate: f64, denominator: f64, twice_vt: f64) -> f64 {
    let mut surface = twice_vt * (gate / denominator).ln();
    for _ in 0..3 {
        surface = twice_vt * ((gate - surface) / denominator).ln();
    }
    surface
}

struct Limiter<'a> {
    input: &'a Inputs<'a>,
    doping: HiSim2Doping,
    electrostatics: &'a HiSim2Electrostatics,
    thermal: &'a HiSim2Temperature,
    bias: f64,
    flatband: f64,
    oxide_inverse: f64,
    scale: f64,
    denominator: f64,
    twice_vt: f64,
}

impl Limiter<'_> {
    fn pocket_threshold(&self, surface: f64) -> Result<[f64; 2], ModelError> {
        let doping = self.doping;
        let bulk_charge = self.electrostatics.charge_density[1];
        let pocket_charge = (2. * bulk_charge).sqrt();
        let background_charge =
            (2. * ELECTRON_CHARGE * doping.channel_m3 * SILICON_PERMITTIVITY).sqrt();
        let threshold_difference = (pocket_charge - background_charge)
            .mul_add(self.oxide_inverse, self.electrostatics.pocket_overlap_v);
        let length = self.input.model("lp")?;
        let built_in = self.input.model("vbi")? - self.electrostatics.bulk_potentials_v[1];
        let prefactor = SILICON_PERMITTIVITY
            * self.oxide_inverse
            * 2.
            * built_in
            * self.electrostatics.depletion_width[1]
            / (length * length);
        let potential = surface - self.bias;
        let root = potential.sqrt();
        let threshold = prefactor * root;
        let threshold_slope = -0.5 * prefactor / root;
        let coefficient_slope = -self.input.bin("scp3")? / length;
        let coefficient = (-coefficient_slope).mul_add(potential, self.input.bin("scp1")?);
        Ok([
            threshold_difference * threshold * coefficient,
            threshold_difference
                * threshold_slope.mul_add(coefficient, threshold * coefficient_slope),
        ])
    }

    fn limit(
        &self,
        prepared: HiSim2TransportPreparation,
        polarity: MosPolarity,
    ) -> Result<f64, ModelError> {
        let normalized_minimum = match polarity {
            MosPolarity::Nmos => self.input.model("vgsmin")?,
            MosPolarity::Pmos => -self.input.model("vgsmin")?,
        };
        let surface_minimum = self.twice_vt * (-normalized_minimum / self.scale).ln();
        let initial_gate = SC3_GATE_VOLTAGE - self.flatband;
        let surface = approximate_surface(initial_gate, self.denominator, self.twice_vt);
        let [pocket_threshold, pocket_slope] = self.pocket_threshold(surface)?;
        let length = self.input.geometry.gate_length_m;
        let length_offset = length - self.input.model("parl2")?;
        let built_in = self.input.model("vbi")? - self.electrostatics.bulk_potentials_v[1];
        let short_scale =
            SILICON_PERMITTIVITY * self.electrostatics.depletion_width[0] * 2. * built_in
                / (length_offset * length_offset)
                * self.oxide_inverse;
        let short_coefficient =
            (prepared.effective_sc3 / length).mul_add(surface - self.bias, self.input.bin("sc1")?);
        let short_root = (surface - self.bias + surface_minimum).sqrt();
        let short_root_slope = -0.5 / short_root;
        let short_threshold = short_scale * short_coefficient * short_root;
        let width_inverse = (self.oxide_inverse.recip()
            + self.input.bin("wfc")? / self.input.geometry.effective_width_per_finger_m)
            .recip();
        let width_threshold = (2. * self.electrostatics.charge_density[1]).sqrt().mul_add(
            self.oxide_inverse - width_inverse,
            self.input.bin("wvth0")? / self.input.width_um(),
        );
        let gate = initial_gate
            + short_threshold
            + pocket_threshold
            + width_threshold
            + prepared.short_channel_threshold_v;
        let surface = approximate_surface(gate, self.denominator, self.twice_vt);
        let beta = self.thermal.thermal_voltage_v.recip();
        let difference = gate - surface;
        let root = beta.mul_add(surface - self.bias, -1.).sqrt();
        let combined = self.scale.mul_add(root, difference);
        let exponential = self.electrostatics.bulk_charge[1] * (beta * surface).exp();
        let limiting_slope = -beta * (0.5 * self.scale).mul_add(exponential / root, combined)
            / ((2. * difference / self.scale / self.scale).mul_add(combined, -exponential));
        let limit = length / short_scale
            * (short_scale * self.input.bin("sc1")?)
                .mul_add(-short_root_slope, limiting_slope - pocket_slope)
            / (surface - self.bias).mul_add(short_root_slope, -short_root);
        // As in the original, an undefined limiting expression does not
        // replace SC3; only a smaller, valid limiting value is applied.
        let limit = if limit.is_nan() {
            prepared.effective_sc3
        } else {
            limit.max(SC3_FLOOR)
        };
        Ok(if limit < prepared.effective_sc3 * SC3_CLAMP_RATIO {
            limit
        } else {
            prepared.effective_sc3
        })
    }
}

pub(super) fn prepare_transport(
    input: &Inputs<'_>,
    doping: HiSim2Doping,
    electrostatics: &HiSim2Electrostatics,
    polarity: MosPolarity,
) -> Result<HiSim2TransportPreparation, ModelError> {
    let mut prepared = input.prepare_transport_geometry()?;
    let bias = input.model("sc3vbs")?;
    if prepared.effective_sc3 != 0. && bias < 0. {
        let oxide_inverse = input.model("tox")? / electrostatics.oxide_permittivity;
        let scale = electrostatics.bulk_charge[0] * oxide_inverse;
        let limiter = Limiter {
            input,
            doping,
            electrostatics,
            thermal: input.temperature,
            bias,
            flatband: input.bin("vfbc")?,
            oxide_inverse,
            scale,
            denominator: scale * electrostatics.bulk_charge[1].sqrt(),
            twice_vt: 2. * input.temperature.thermal_voltage_v,
        };
        prepared.effective_sc3 = limiter.limit(prepared, polarity)?;
    }
    Ok(prepared)
}
