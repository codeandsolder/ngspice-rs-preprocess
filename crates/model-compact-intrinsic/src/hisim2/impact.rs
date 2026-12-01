//! Enhancement-mode impact ionization and induced bulk-potential current.
//! Copyright (C) 2014 Hiroshima University & STARC; see package LICENSE.

use super::{
    HiSim2BiasDifferential, HiSim2ChannelPreparation, HiSim2ChannelSolution,
    HiSim2EnhancementInput, HiSim2Geometry, HiSim2SurfaceZone, HiSim2Temperature,
    channel_charge::bulk_moment_ratio_delta,
    electrostatic::{BiasSeed, jet, smooth_zero},
    integer, real,
    temperature::binned,
};
use crate::{BoundParameters, ModelError, differential::Jet};

type D = Jet<f64, 3>;
const IONIZATION_SMOOTHING: f64 = 1e-3;
const SOURCE_FLOOR: f64 = 1e-50;

/// Local enhancement-channel state for impact ionization.
/// Differential inputs use normalized internal bias coordinates.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2ImpactInput {
    /// Internal biases and native symmetry addition.
    pub bias: HiSim2EnhancementInput,
    /// Effective gate voltage after threshold and poly corrections.
    pub effective_gate: HiSim2BiasDifferential,
    /// Symmetry-modified source potential.
    pub symmetric_surface: HiSim2BiasDifferential,
    /// Source-side surface potential.
    pub source: HiSim2BiasDifferential,
    /// Channel-end potential difference.
    pub difference: HiSim2BiasDifferential,
    /// Total threshold reduction.
    pub threshold_reduction: HiSim2BiasDifferential,
    /// Main plus STI current after intrinsic resistance correction.
    pub current: HiSim2BiasDifferential,
    /// Velocity-limited main-channel mobility.
    pub mobility: HiSim2BiasDifferential,
    /// Conductive channel length.
    pub channel_length: HiSim2BiasDifferential,
    /// Source electrostatic region.
    pub zone: HiSim2SurfaceZone,
}

/// Impact-ionization and bulk-potential correction before multiplicity.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2ImpactPoint {
    /// Saturation surface potential.
    pub saturation: HiSim2BiasDifferential,
    /// Positive ionization voltage.
    pub ionization_voltage: HiSim2BiasDifferential,
    /// Substrate current in amperes.
    pub substrate_current: HiSim2BiasDifferential,
    /// Impact-induced body-potential change.
    pub body_shift: HiSim2BiasDifferential,
    /// Additional channel current in amperes.
    pub channel_correction: HiSim2BiasDifferential,
}

impl HiSim2ImpactPoint {
    fn from_fields(fields: [D; 5]) -> Self {
        let [
            saturation,
            ionization_voltage,
            substrate_current,
            body_shift,
            channel_correction,
        ] = fields.map(Into::into);
        Self {
            saturation,
            ionization_voltage,
            substrate_current,
            body_shift,
            channel_correction,
        }
    }

    fn external(self, solution: &HiSim2ChannelSolution) -> Self {
        let map = |field| solution.external_differential(field);
        Self {
            saturation: map(self.saturation),
            ionization_voltage: map(self.ionization_voltage),
            substrate_current: map(self.substrate_current),
            body_shift: map(self.body_shift),
            channel_correction: map(self.channel_correction),
        }
    }
}

/// Frozen enhancement impact-ionization law.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2ImpactIonization {
    substrate: [f64; 5],
    drain_weight: f64,
    gate_weight: f64,
    saturation_scale: f64,
    thermal_voltage: f64,
    bulk_coefficient: f64,
    width: f64,
    feedback: [f64; 2],
}

impl HiSim2ImpactIonization {
    /// Evaluate the local constitutive law after intrinsic series resistance.
    ///
    /// The impact-induced current does not feed back into the native
    /// series-resistance iteration.
    ///
    /// # Errors
    /// Returns an error for nonfinite input or nonfinite constitutive output.
    pub fn evaluate(self, input: &HiSim2ImpactInput) -> Result<HiSim2ImpactPoint, ModelError> {
        self.evaluate_seeded(input, BiasSeed::Voltage)
    }

    pub(super) fn evaluate_seeded(
        self,
        input: &HiSim2ImpactInput,
        seed: BiasSeed,
    ) -> Result<HiSim2ImpactPoint, ModelError> {
        if matches!(
            input.zone,
            HiSim2SurfaceZone::Accumulation | HiSim2SurfaceZone::Depletion
        ) {
            return Ok(HiSim2ImpactPoint::from_fields([D::constant(0.); 5]));
        }
        let [body, drain, _] = input.bias.bias;
        let shift = seed.shift(input.bias.symmetry);
        let body = seed.coordinate(body, 0);
        let shifted_body = body + shift;
        let shifted_drain = shift * 2. + seed.coordinate(drain, 1);
        let [gate_scale, body_scale, _, amplitude, activation] = self.substrate;
        let target = jet(input.effective_gate) * gate_scale;
        let overdrive = target - self.thermal_voltage - shifted_body * body_scale;
        let argument = overdrive * (2. / self.saturation_scale) + 1.;
        let root = (smooth_zero(argument, IONIZATION_SMOOTHING) + SOURCE_FLOOR).sqrt();
        let saturation = target + (-root + 1.) * self.saturation_scale;
        let ionization_voltage = smooth_zero(
            shifted_drain * self.drain_weight + jet(input.symmetric_surface)
                - saturation * self.gate_weight,
            IONIZATION_SMOOTHING,
        ) + SOURCE_FLOOR;
        let substrate_current = ionization_voltage
            * (D::constant(-activation) / ionization_voltage).exp()
            * jet(input.current)
            * amplitude;
        let (body_shift, channel_correction) = self.feedback(input, body, substrate_current);
        let fields = [
            saturation,
            ionization_voltage,
            substrate_current,
            body_shift,
            channel_correction,
        ];
        if !fields.into_iter().all(D::finite) {
            return Err(ModelError::InvalidPhysicalParameter(
                "enhancement impact ionization",
            ));
        }
        Ok(HiSim2ImpactPoint::from_fields(fields))
    }

    fn feedback(self, input: &HiSim2ImpactInput, body: D, substrate: D) -> (D, D) {
        let [amplitude, threshold_weight] = self.feedback;
        if amplitude == 0. || substrate.value <= 0. {
            return (D::constant(0.), D::constant(0.));
        }
        let shift =
            (jet(input.threshold_reduction) * threshold_weight + 1.) * substrate * amplitude;
        let chi = (jet(input.source) - body) / self.thermal_voltage;
        let delta = jet(input.difference) / self.thermal_voltage;
        // betaWL * beta cancels the thermal voltage. Factored moment
        // differences retain the correct tiny-drop current instead of
        // subtracting nearly equal channel-end moment ratios.
        let correction = shift
            * bulk_moment_ratio_delta(chi, delta)
            * jet(input.mobility)
            * (self.width * self.bulk_coefficient)
            / jet(input.channel_length);
        (shift, correction)
    }

    /// Evaluate the effect on a converged enhancement-channel solution,
    /// returning derivatives with respect to the confined external biases.
    ///
    /// # Errors
    /// Returns an error for nonfinite constitutive output.
    pub fn evaluate_channel(
        self,
        solution: &HiSim2ChannelSolution,
    ) -> Result<HiSim2ImpactPoint, ModelError> {
        let point = self.evaluate_intrinsic(
            solution.internal_bias.map(|b| b.value),
            &solution.intrinsic,
            BiasSeed::Voltage,
        )?;
        Ok(point.external(solution))
    }

    pub(super) fn evaluate_intrinsic(
        self,
        bias: [f64; 3],
        p: &super::HiSim2IntrinsicChannelPoint,
        seed: BiasSeed,
    ) -> Result<HiSim2ImpactPoint, ModelError> {
        self.evaluate_seeded(
            &HiSim2ImpactInput {
                bias: HiSim2EnhancementInput {
                    bias,
                    symmetry: p.symmetry,
                },
                effective_gate: p.electrostatics.effective_gate,
                symmetric_surface: p.electrostatics.symmetric_surface,
                source: p.electrostatics.source,
                difference: p.electrostatics.difference,
                threshold_reduction: p.electrostatics.threshold_reduction,
                current: p.current,
                mobility: p.conduction.mobility,
                channel_length: p.conduction.channel_length,
                zone: p.electrostatics.zone,
            },
            seed,
        )
    }
}

pub(super) fn prepare_impact(
    model: &BoundParameters,
    values: &[Option<f64>],
    channel: &HiSim2ChannelPreparation,
    geometry: HiSim2Geometry,
    temperature: &HiSim2Temperature,
) -> Result<Option<HiSim2ImpactIonization>, ModelError> {
    if integer(model, "coisub")? == 0
        || channel.depletion_mode.is_some()
        || binned(values, "sub1")? <= 0.
        || binned(values, "vmax")? <= 0.
    {
        return Ok(None);
    }
    let substrate = channel.transport.substrate_current;
    let inverse_oxide = real(model, "tox")? / channel.electrostatics.oxide_permittivity;
    let saturation_scale = channel.electrostatics.charge_density[1] * inverse_oxide * inverse_oxide;
    let gate_weight = geometry.gate_length_m / (geometry.gate_length_m + substrate[2]);
    let drain_weight = binned(values, "svds")?;
    let feedback = [binned(values, "ibpc1")?, binned(values, "ibpc2")?];
    if ![saturation_scale, gate_weight, drain_weight]
        .into_iter()
        .chain(feedback)
        .all(f64::is_finite)
        || saturation_scale <= 0.
    {
        return Err(ModelError::InvalidPhysicalParameter(
            "impact-ionization preparation",
        ));
    }
    Ok(Some(HiSim2ImpactIonization {
        substrate,
        drain_weight,
        gate_weight,
        saturation_scale,
        thermal_voltage: temperature.thermal_voltage_v,
        bulk_coefficient: channel.electrostatics.bulk_charge[0],
        width: geometry.effective_width_m,
        feedback,
    }))
}
