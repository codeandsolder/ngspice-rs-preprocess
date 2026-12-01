//! Native BSIM3 v3.1 operating-point adapter for the shared spectral laws.
use super::{Bias, Error, NoiseDensities, PreparedInstance, Result};
use crate::{
    Bsim3Revision,
    bsim3_noise::{NoiseParameters, NoisePoint},
};

impl PreparedInstance {
    /// Physical noise source coefficients, before circuit transfer functions.
    /// Inputs are normalized intrinsic terminal biases; all source strengths
    /// include occurrence multiplicity.
    /// # Errors
    /// Invalid bias, undefined noise selector, or nonrepresentable density.
    pub fn noise_densities(&self, bias: Bias) -> Result<NoiseDensities> {
        let dc = self.evaluate_dc(bias)?;
        let p = &self.size.adjusted;
        let m = &self.model;
        let v = &m.values;
        let scalar = |name| {
            v.get(name)
                .ok_or_else(|| Error::Domain(format!("missing BSIM3 v3.1 noise parameter {name}")))
        };
        let [drain_conductance, source_conductance] = self.series_conductances();
        let parameters = NoiseParameters {
            revision: Bsim3Revision::V31,
            mode: v
                .integer("noimod")
                .ok_or_else(|| Error::Domain("missing BSIM3 v3.1 NOI selector".into()))?,
            multiplier: self.size.instance.multiplier,
            oxide_capacitance: m.oxide_capacitance,
            effective_length: p.geometry.leff,
            effective_width: p.geometry.weff,
            noise_length_offset: 0.,
            trap_density: [scalar("noia")?, scalar("noib")?, scalar("noic")?],
            flicker_coefficient: scalar("kf")?,
            current_exponent: scalar("af")?,
            frequency_exponent: scalar("ef")?,
            field_em: scalar("em")?,
            characteristic_length: self.electrostatics.litl,
            saturation_velocity: p.thermal.vsattemp,
            temperature_k: self
                .temperature
                .get("temp")
                .ok_or_else(|| Error::Domain("missing BSIM3 v3.1 temperature".into()))?,
            drain_conductance,
            source_conductance,
        };
        let point = NoisePoint {
            drain_current: f64::from(dc.mode).mul_add(dc.ids, -dc.cbd),
            transconductances: [dc.gm, dc.gds, dc.gmbs],
            mobility: dc.ueff,
            inversion_charge: dc.dc_inversion_charge,
            channel_resistance: dc.rds,
            gate_voltage: if dc.mode >= 0 {
                bias.vgs
            } else {
                bias.vgs - bias.vds
            },
            threshold: dc.von,
            drain_voltage: dc.vds,
            signed_drain_voltage: bias.vds,
            saturation_voltage: dc.vdsat,
            effective_overdrive: dc.vgsteff,
            effective_drain_voltage: dc.vdseff,
            noise_bulk_factor: dc.noise_abulk,
            bulk_overdrive_ratio: dc.abulk_over_vgst2vtm,
        };
        Ok(parameters.densities(point)?)
    }
}
