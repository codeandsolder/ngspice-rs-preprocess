//! Native v3.3 operating-point adapter for the shared BSIM3 spectral laws.

use super::Result;
use super::charges::ChargeEvaluation;
use super::dc::DcEvaluation;
use super::defaults::ModelDefaults;
use super::setup::InstanceSetup;
pub use crate::bsim3_noise::NoiseDensities;
use crate::bsim3_noise::{NoiseParameters, NoisePoint, NoiseRevision};

#[derive(Debug, Clone, Copy)]
pub struct NoiseModel<'a> {
    pub model: &'a ModelDefaults,
    pub setup: &'a InstanceSetup,
}

impl NoiseModel<'_> {
    /// Evaluate the native v3.3 generators at one physical bias.
    ///
    /// # Errors
    /// Undefined noise mode or nonrepresentable physical result.
    pub fn densities(
        &self,
        dc: &DcEvaluation,
        charge: &ChargeEvaluation,
        circuit_kelvin: f64,
    ) -> Result<NoiseDensities> {
        let p = self.setup;
        let m = self.model;
        let parameters = NoiseParameters {
            revision: NoiseRevision::V33,
            mode: m.values.noimod.value,
            multiplier: p.multiplier,
            oxide_capacitance: m.oxide_capacitance,
            effective_length: p.leff,
            effective_width: p.weff,
            noise_length_offset: m.values.lintnoi.value,
            trap_density: [
                m.values.noia.value,
                m.values.noib.value,
                m.values.noic.value,
            ],
            flicker_coefficient: m.values.kf.value,
            current_exponent: m.values.af.value,
            frequency_exponent: m.values.ef.value,
            field_em: m.values.em.value,
            characteristic_length: p.derived.litl,
            saturation_velocity: p.thermal.vsattemp,
            temperature_k: circuit_kelvin,
            drain_conductance: p.drain_conductance,
            source_conductance: p.source_conductance,
        };
        let point = NoisePoint {
            drain_current: dc.ids,
            transconductances: [dc.gm, dc.gds, dc.gmbs],
            mobility: dc.ueff,
            inversion_charge: charge.qinv,
            channel_resistance: dc.rds,
            gate_voltage: dc.vgs,
            threshold: dc.von,
            drain_voltage: dc.vds,
            signed_drain_voltage: f64::from(dc.mode) * dc.vds,
            saturation_voltage: dc.vdsat,
            effective_overdrive: dc.vgsteff,
            effective_drain_voltage: dc.vdseff,
            noise_bulk_factor: dc.noise_abulk,
            bulk_overdrive_ratio: dc.abulk_over_vgst2vtm,
        };
        Ok(parameters.densities(point)?)
    }
}
