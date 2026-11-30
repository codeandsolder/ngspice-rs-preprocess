//! Native v3.0 noise generators (b3v0noi.c), before circuit transfer functions.
use super::{Bsim3V0Bias, Bsim3V0ChannelPoint, Bsim3V0InstanceSetup, Bsim3V0ModelSetup};
use crate::{ModelError, bsim3_common::noise::NoiseDensities};
use model_kernel_api::taylor::GuardRecorder;

const NOISE_CHARGE: f64 = 1.602_176_620_8e-19;
const MIN_LOG: f64 = 1e-38;
const C_TO_K: f64 = 273.15;
const TRAP_OFFSET: f64 = 2e14;

#[derive(Clone, Debug, PartialEq)]
pub(super) struct NoiseModel {
    selector: i32,
    kf: f64,
    af: f64,
    ef: f64,
    em: f64,
    trap: [f64; 3],
}

impl NoiseModel {
    pub(super) fn new(model: &Bsim3V0ModelSetup) -> Result<Self, ModelError> {
        Ok(Self {
            selector: model.integer("noimod")?,
            kf: model.real("kf")?,
            af: model.real("af")?,
            ef: model.real("ef")?,
            em: model.real("em")?,
            trap: [
                model.real("noia")?,
                model.real("noib")?,
                model.real("noic")?,
            ],
        })
    }
}

/// Strong-inversion noise uses the native mode-selected, uncorrected VGS
/// and VDS and the *total* native CD ask, unlike later BSIM3 revisions.
struct StrongInversion<'a> {
    instance: &'a Bsim3V0InstanceSetup,
    channel: &'a Bsim3V0ChannelPoint,
    total_current: f64,
    drain: f64,
}

impl StrongInversion<'_> {
    fn numerator(&self, gate: f64) -> f64 {
        let p = self.instance;
        let model = &p.noise_model;
        let length = p.geometry.leff;
        let width = p.geometry.weff;
        let cox = p.channel_model.cox;
        let mobility = self.channel.mobility;
        // The v3.0 source passes the already-Kelvin CKTtemp and then
        // adds CONSTCtoK again in its flicker law. Retain the native revision.
        let thermal = 8.62e-5 * (p.temperature + C_TO_K);
        let vgst = gate - self.channel.threshold;
        let n0 = (cox * vgst / NOISE_CHARGE).max(0.);
        let nl = (cox * (vgst - self.drain.min(self.channel.vdsat)) / NOISE_CHARGE).max(0.);
        let density_drop = n0 - nl;
        let log_ratio = (density_drop / (nl + TRAP_OFFSET)).ln_1p();
        let [a, b, c] = model.trap;
        let trap_integral =
            (0.5 * c * density_drop).mul_add(n0 + nl, b.mul_add(density_drop, a * log_ratio));
        let trap_end = (c * nl).mul_add(nl, b.mul_add(nl, a));
        let del_clm = if self.drain > self.channel.vdsat {
            let esat = 2. * p.thermal.vsattemp / mobility;
            let ratio =
                ((self.drain - self.channel.vdsat) / p.electrostatics.litl + model.em) / esat;
            p.electrostatics.litl * ratio.max(MIN_LOG).ln()
        } else {
            0.
        };
        let first =
            NOISE_CHARGE * NOISE_CHARGE * thermal * self.total_current * mobility * trap_integral
                / (1e8 * cox * length * length);
        let second = thermal * self.total_current * self.total_current
            / (1e8 * length * length * width * p.multiplier)
            * del_clm
            * trap_end
            / (nl + TRAP_OFFSET).powi(2);
        first + second
    }

    fn blended(&self, gate: f64) -> f64 {
        if gate >= self.channel.threshold + 0.1 {
            return self.numerator(gate);
        }
        let p = self.instance;
        let weak = p.noise_model.trap[0] * 8.62e-5 * (p.temperature + C_TO_K)
            / (p.geometry.weff * p.multiplier * p.geometry.leff * 4e36)
            * self.total_current
            * self.total_current;
        let limit = self.numerator(self.channel.threshold + 0.1);
        let sum = weak + limit;
        if sum > 0. { limit * (weak / sum) } else { 0. }
    }
}

impl Bsim3V0InstanceSetup {
    /// Evaluate the native noise source conductances and frequency-free
    /// flicker numerator at normalized intrinsic bias. The total drain ask
    /// includes physical bulk-drain current, but not circuit Gmin.
    ///
    /// # Errors
    /// Invalid bias or nonfinite/nonphysical source density.
    pub fn noise_densities(&self, bias: Bsim3V0Bias) -> Result<NoiseDensities, ModelError> {
        let mut guards = GuardRecorder::disabled();
        let channel = self.evaluate_channel(bias, &mut guards)?;
        let junctions = self.evaluate_junctions(bias.vbs - bias.vds, bias.vbs, &mut guards)?;
        let model = &self.noise_model;
        let total_current = ((channel.ids - junctions.drain.current_a) * self.multiplier).abs();
        let (conductance, numerator, factors) = if model.selector == 2 {
            let drain = bias.vds.abs();
            let gate = if channel.reverse {
                bias.vgs + drain
            } else {
                bias.vgs
            };
            let strong = StrongInversion {
                instance: self,
                channel: &channel,
                total_current,
                drain,
            };
            (
                channel.mobility * (channel.qinv * self.multiplier).abs()
                    / self.geometry.leff.powi(2),
                strong.blended(gate),
                [1.; 3],
            )
        } else {
            // In reverse orientation signed I has original-coordinate
            // derivatives [Gds+Gm+Gmb, -Gm, -Gmb].
            let gm_gds = if channel.reverse {
                channel.dids[0] + channel.dids[2]
            } else {
                channel.dids[0] + channel.dids[1]
            };
            (
                (2. / 3.) * gm_gds.abs() * self.multiplier,
                model.kf * (model.af * total_current.max(MIN_LOG).ln()).exp(),
                [
                    self.geometry.leff,
                    self.geometry.leff,
                    self.channel_model.cox,
                ],
            )
        };
        let result = NoiseDensities {
            drain_conductance: self.drain.series_conductance * self.multiplier,
            source_conductance: self.source.series_conductance * self.multiplier,
            channel: conductance,
            flicker_numerator: numerator,
            flicker_factors: factors,
            flicker_exponent: model.ef,
        };
        if ![
            result.drain_conductance,
            result.source_conductance,
            result.channel,
            result.flicker_numerator,
        ]
        .into_iter()
        .all(|v| v.is_finite() && v >= 0.)
            || !result.flicker_exponent.is_finite()
        {
            return Err(ModelError::InvalidPhysicalParameter(
                "BSIM3v0 noise density",
            ));
        }
        Ok(result)
    }
}
