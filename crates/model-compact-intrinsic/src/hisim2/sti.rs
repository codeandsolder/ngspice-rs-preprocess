//! Enhancement-mode STI edge-channel current.
//! Copyright (C) 2014 Hiroshima University & STARC; see package LICENSE.

use super::{
    HiSim2BiasDifferential, HiSim2ChannelPreparation, HiSim2SymmetryAddition, HiSim2Temperature,
    channel::SILICON_PERMITTIVITY,
    channel_charge::eighth_root_plus_one,
    electrostatic::{BiasSeed, smooth_zero},
    instance::positive,
    integer, real,
    temperature::binned,
    threshold::reference_body_potential,
};
use crate::{BoundParameters, ModelError, differential::Jet};

type D = Jet<f64, 3>;
const SURFACE_GATE_SMOOTHING: f64 = 5e-3;
const SURFACE_JOIN_SMOOTHING: f64 = 2e-3;
const CHARGE_SMOOTHING: f64 = 1e-2;
const SATURATION_SMOOTHING: f64 = 0.1;
const SOURCE_FLOOR: f64 = 1e-50;
const NATIVE_EPSILON: f64 = 10. * f64::EPSILON;

/// Independent internal-bias state for the STI edge channel.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2StiInput {
    /// Normalized internal VBS, VDS, VGS.
    pub bias: [f64; 3],
    /// Native voltage symmetry addition.
    pub symmetry: HiSim2SymmetryAddition,
    /// Quantum-corrected inverse oxide capacitance per area.
    pub inverse_oxide_capacitance: HiSim2BiasDifferential,
    /// Main channel velocity-limited mobility in square meters per volt-second.
    pub mobility: HiSim2BiasDifferential,
    /// Main conductive channel length in meters.
    pub channel_length: HiSim2BiasDifferential,
}

/// STI edge-channel state and its normalized internal-bias derivatives.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2StiPoint {
    /// STI short-channel threshold reduction in volts.
    pub threshold_reduction: HiSim2BiasDifferential,
    /// Corrected edge gate potential in volts.
    pub effective_gate: HiSim2BiasDifferential,
    /// Depletion-side surface-potential approximation.
    pub depletion_surface: HiSim2BiasDifferential,
    /// Inversion-side surface-potential approximation.
    pub inversion_surface: HiSim2BiasDifferential,
    /// Smoothed edge surface potential.
    pub surface: HiSim2BiasDifferential,
    /// Source-side edge inversion charge density in coulombs per square meter.
    pub inversion_charge: HiSim2BiasDifferential,
    /// Positive smoothed saturation voltage.
    pub saturation_voltage: HiSim2BiasDifferential,
    /// Saturation-weighted normalized drain voltage.
    pub drain_factor: HiSim2BiasDifferential,
    /// Edge-channel current in amperes before multiplicity.
    pub current: HiSim2BiasDifferential,
}

/// Prepared coefficients of the optional STI leakage model.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2Sti {
    thermal_voltage: f64,
    reference_bulk: f64,
    flatband: f64,
    short_scale: f64,
    short_coefficients: [f64; 2],
    threshold_offset: f64,
    drain_offset: f64,
    charge_coefficient: f64,
    log_carrier_ratio: f64,
    width: f64,
}

fn positive_half_sum(value: D, radicand: D) -> D {
    let root = (value * value + radicand).sqrt();
    if value.value < 0. {
        radicand / (root - value) * 0.5
    } else {
        (root + value) * 0.5
    }
}

fn capped_ratio(drain: D, saturation: D) -> D {
    if drain.value > saturation.value {
        let [root, ..] = eighth_root_plus_one(saturation / drain);
        D::constant(1.) / root
    } else {
        let ratio = drain / saturation;
        let [root, ..] = eighth_root_plus_one(ratio);
        ratio / root
    }
}

fn edge_inversion(base: D, increment: D) -> D {
    // Difference of the two smoothed square roots. The original C
    // subtraction can erase arbitrarily small positive inversion density.
    let shifted = base + increment;
    let low = smooth_zero(base, CHARGE_SMOOTHING);
    let high = smooth_zero(shifted, CHARGE_SMOOTHING);
    let smoothing = D::constant(2. * CHARGE_SMOOTHING);
    let norm = base.hypot(smoothing) + shifted.hypot(smoothing);
    increment * ((low + high) / norm)
        / ((low + NATIVE_EPSILON).sqrt() + (high + NATIVE_EPSILON).sqrt())
}

impl HiSim2Sti {
    fn surface(self, shifted_bias: [D; 3], drain: D, inverse: D) -> [D; 5] {
        let [shifted_body, shifted_drain, shifted_gate] = shifted_bias;
        let beta = self.thermal_voltage.recip();
        let body_potential = reference_body_potential(shifted_body, self.reference_bulk);
        let reduction = inverse
            * self.short_scale
            * body_potential.sqrt()
            * (shifted_drain * self.short_coefficients[1] + self.short_coefficients[0]);
        let effective_gate = shifted_gate - self.flatband + self.threshold_offset
            - drain * self.drain_offset
            + reduction;
        let scale = inverse * self.charge_coefficient;
        let scale_squared = scale * scale;
        let transition = -scale_squared * (beta * 0.25) + self.thermal_voltage + self.flatband
            - self.threshold_offset
            - reduction
            + SOURCE_FLOOR;
        let displacement = shifted_gate - transition - SURFACE_GATE_SMOOTHING;
        let abs_transition = if transition.value < 0. {
            -transition
        } else {
            transition
        };
        let smoothed =
            positive_half_sum(displacement, abs_transition * (4. * SURFACE_GATE_SMOOTHING));
        // T10 - Vfb + Vthsti + dVthSCSTI cancels analytically.
        let overdrive =
            -scale_squared * (beta * 0.25) + self.thermal_voltage + SOURCE_FLOOR + smoothed
                - shifted_body;
        let radicand = (overdrive * beta - 1.) * 4. / (scale_squared * beta * beta) + 1.;
        let root = (smooth_zero(radicand, CHARGE_SMOOTHING) + SOURCE_FLOOR).sqrt();
        let depletion_surface = effective_gate + (-root + 1.) * scale_squared * (beta * 0.5);
        let abs_gate = if effective_gate.value < 0. {
            -effective_gate
        } else {
            effective_gate
        };
        let log_argument = (abs_gate.ln() - scale.ln()) * 2. - self.log_carrier_ratio;
        let shifted = effective_gate + SOURCE_FLOOR;
        let inversion_surface = log_argument * shifted / (shifted * beta + 2.);
        let difference = inversion_surface - depletion_surface - SURFACE_JOIN_SMOOTHING;
        let surface = inversion_surface
            - positive_half_sum(
                difference,
                inversion_surface * (4. * SURFACE_JOIN_SMOOTHING),
            );
        [
            reduction,
            effective_gate,
            depletion_surface,
            inversion_surface,
            surface,
        ]
    }

    /// Evaluate the optional edge current in the conducting source regions.
    ///
    /// The caller omits this law in accumulation, matching the native
    /// evaluator's early return. Series-resistance correction of the main
    /// channel precedes addition of this current.
    ///
    /// # Errors
    /// Nonfinite input/output, singular edge-potential approximation or
    /// nonpositive oxide capacitance/channel length.
    pub fn evaluate(self, input: &HiSim2StiInput) -> Result<HiSim2StiPoint, ModelError> {
        self.evaluate_seeded(input, BiasSeed::Voltage)
    }

    pub(super) fn evaluate_seeded(
        self,
        input: &HiSim2StiInput,
        seed: BiasSeed,
    ) -> Result<HiSim2StiPoint, ModelError> {
        let [body, drain, gate] = seed.coordinates(input.bias);
        let shift = seed.shift(input.symmetry);
        let shifted_body = body + shift;
        let shifted_drain = drain + shift * 2.;
        let shifted_gate = gate + shift;
        let inverse = super::electrostatic::jet(input.inverse_oxide_capacitance);
        let mobility = super::electrostatic::jet(input.mobility);
        let length = super::electrostatic::jet(input.channel_length);
        if ![body, drain, gate, shift, inverse, mobility, length]
            .into_iter()
            .all(D::finite)
            || drain.value < 0.
            || inverse.value <= 0.
            || length.value <= 0.
            || mobility.value < 0.
        {
            return Err(ModelError::InvalidPhysicalParameter("STI input"));
        }
        let [
            reduction,
            effective_gate,
            depletion_surface,
            inversion_surface,
            surface,
        ] = self.surface([shifted_body, shifted_drain, shifted_gate], drain, inverse);
        let beta = self.thermal_voltage.recip();
        let carrier = (surface * beta + self.log_carrier_ratio).exp();
        let inversion_charge =
            edge_inversion((surface - shifted_body) * beta - 1., carrier) * self.charge_coefficient;
        let saturation =
            smooth_zero(depletion_surface - surface, SATURATION_SMOOTHING) + NATIVE_EPSILON;
        let factor = capped_ratio(drain, saturation);
        let current = mobility * inversion_charge * factor / length
            * (2. * self.width * self.thermal_voltage);
        if ![
            reduction,
            effective_gate,
            depletion_surface,
            inversion_surface,
            surface,
            inversion_charge,
            saturation,
            factor,
            current,
        ]
        .into_iter()
        .all(D::finite)
        {
            return Err(ModelError::InvalidPhysicalParameter("STI output"));
        }
        Ok(HiSim2StiPoint {
            threshold_reduction: reduction.into(),
            effective_gate: effective_gate.into(),
            depletion_surface: depletion_surface.into(),
            inversion_surface: inversion_surface.into(),
            surface: surface.into(),
            inversion_charge: inversion_charge.into(),
            saturation_voltage: saturation.into(),
            drain_factor: factor.into(),
            current: current.into(),
        })
    }
}

pub(super) fn prepare_sti(
    model: &BoundParameters,
    values: &[Option<f64>],
    channel: &HiSim2ChannelPreparation,
    temperature: &HiSim2Temperature,
    fingers: f64,
) -> Result<Option<HiSim2Sti>, ModelError> {
    if integer(model, "coisti")? == 0 || channel.depletion_mode.is_some() {
        return Ok(None);
    }
    let electro = channel.electrostatics;
    let width = channel.transport.sti_width_m * fingers;
    if width == 0. {
        return Ok(None);
    }
    let width = positive(width, "STI width")?;
    let reference_bulk = electro.bulk_potentials_v[1];
    let length = channel.transport.short_channel_length_m - real(model, "parl2")?;
    Ok(Some(HiSim2Sti {
        thermal_voltage: temperature.thermal_voltage_v,
        reference_bulk,
        flatband: binned(values, "vfbc")?,
        short_scale: 2.
            * (real(model, "vbi")? - reference_bulk)
            * SILICON_PERMITTIVITY
            * electro.depletion_width[0]
            / positive(length * length, "STI short channel length")?,
        short_coefficients: [binned(values, "scsti1")?, binned(values, "scsti2")?],
        threshold_offset: binned(values, "vthsti")?,
        drain_offset: real(model, "vdsti")?,
        charge_coefficient: electro.sti[1],
        log_carrier_ratio: positive(electro.sti[2], "STI carrier ratio")?.ln(),
        width,
    }))
}
