//! Gate tunneling and gate-induced junction leakage in `HiSIM2`.
//! Copyright (C) 2014 Hiroshima University & STARC; see package LICENSE.

use super::{
    HiSim2BiasDifferential, HiSim2ChannelPreparation, HiSim2ChannelSolution,
    HiSim2EnhancementInput, HiSim2Geometry, HiSim2ImpactIonization, HiSim2SurfaceZone,
    HiSim2Temperature,
    channel_charge::charge_coordinates,
    electrostatic::{BiasSeed, compose, jet, smooth_zero},
    impact::prepare_impact,
    integer, real,
    temperature::{ELECTRON_CHARGE, binned},
};
use crate::{BoundParameters, ModelError, differential::Jet};

type D = Jet<f64, 3>;
const SOURCE_FLOOR: f64 = 1e-50;
const NATIVE_EPSILON: f64 = 10. * f64::EPSILON;
const EXPONENT_CUTOFF: f64 = -34.;
const GATE_FIELD_SMOOTHING: f64 = 0.01;
const JUNCTION_FIELD_SMOOTHING: f64 = 1.;
const JUNCTION_VOLTAGE_WEIGHT: f64 = 0.5;
const GATE_SYMMETRY_SMOOTHING: f64 = 0.001;
const GATE_SYMMETRY_SCALE: f64 = 0.1;
const OVERDRIVE_FIELD_CUTOFF: f64 = 1e-12;
const CM_PER_M: f64 = 100.;

/// Local physical state after the intrinsic resistance solve.
/// All differentials use the normalized internal body, drain and gate biases.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2LeakageInput {
    /// Internal biases and native bias symmetry addition.
    pub bias: HiSim2EnhancementInput,
    /// Whether the source electrostatic region supports channel tunneling.
    pub channel_active: bool,
    /// Source-side inversion overdrive Qn0/COX.
    pub inversion_overdrive: f64,
    /// Average inversion charge density.
    pub inversion_charge: HiSim2BiasDifferential,
    /// Longitudinal channel field in V/m.
    pub longitudinal_field: HiSim2BiasDifferential,
    /// Symmetrized source surface potential.
    pub symmetric_surface: HiSim2BiasDifferential,
    /// Complete threshold reduction.
    pub threshold_reduction: HiSim2BiasDifferential,
    /// Polysilicon depletion voltage.
    pub poly_depletion: HiSim2BiasDifferential,
    /// Short-channel and pocket threshold reduction (excludes narrow width).
    pub short_pocket_reduction: HiSim2BiasDifferential,
    /// Inverse quantum-corrected oxide capacitance per area.
    pub inverse_oxide: HiSim2BiasDifferential,
}

/// Polarity-normalized leakage currents before multiplicity and orientation mapping.
///
/// The direct gate-overlap terms follow the native sign convention: they
/// are subtracted from the corresponding gate-to-channel partition. The
/// channel tunneling current is divided equally between the two diffusions.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2LeakagePoint {
    /// Total gate-to-channel tunneling current.
    pub channel_gate: HiSim2BiasDifferential,
    /// Direct gate/source overlap current in the native sign convention.
    pub source_gate: HiSim2BiasDifferential,
    /// Direct gate/drain overlap current in the native sign convention.
    pub drain_gate: HiSim2BiasDifferential,
    /// Direct gate/body tunneling current.
    pub body_gate: HiSim2BiasDifferential,
    /// Gate-induced drain-to-body leakage.
    pub drain_body: HiSim2BiasDifferential,
    /// Gate-induced source-to-body leakage.
    pub source_body: HiSim2BiasDifferential,
}

impl HiSim2LeakagePoint {
    fn from_fields(fields: [D; 6]) -> Self {
        let [
            channel_gate,
            source_gate,
            drain_gate,
            body_gate,
            drain_body,
            source_body,
        ] = fields.map(Into::into);
        Self {
            channel_gate,
            source_gate,
            drain_gate,
            body_gate,
            drain_body,
            source_body,
        }
    }

    fn external(self, solution: &HiSim2ChannelSolution) -> Self {
        let map = |field| solution.external_differential(field);
        Self {
            channel_gate: map(self.channel_gate),
            source_gate: map(self.source_gate),
            drain_gate: map(self.drain_gate),
            body_gate: map(self.body_gate),
            drain_body: map(self.drain_body),
            source_body: map(self.source_body),
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct GateTunneling {
    overlap: [f64; 3],
    body: [f64; 3],
    channel: [f64; 6],
    nominal_oxide: f64,
    bulk_coefficient: f64,
    symmetry_zero: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct InducedJunction {
    amplitude: f64,
    activation: f64,
    exponent: f64,
    drain_weight: f64,
    drain_offset: f64,
    short_pocket_weight: f64,
    body_weight: f64,
    bulk_potential: f64,
    twice_charge: f64,
}

/// Frozen gate and gate-induced junction leakage laws.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2Leakage {
    inverse_thickness: f64,
    flatband: f64,
    gate: Option<GateTunneling>,
    induced: Option<InducedJunction>,
}

#[derive(Clone, Copy)]
struct Bias {
    body: D,
    drain: D,
    gate: D,
    shift: D,
}

impl Bias {
    fn new(input: HiSim2EnhancementInput, seed: BiasSeed) -> Self {
        let [body, drain, gate] = seed.coordinates(input.bias);
        let shift = seed.shift(input.symmetry);
        Self {
            body,
            drain,
            gate,
            shift,
        }
    }
}

fn activated_field(field: D, activation: f64, exponent: f64) -> D {
    let argument = D::constant(-activation) / field.powf(exponent);
    if argument.value < EXPONENT_CUTOFF {
        D::constant(0.)
    } else {
        field * field * argument.exp()
    }
}

impl GateTunneling {
    fn overlap(self, voltage: D) -> D {
        let [amplitude, slope, offset] = self.overlap;
        let square = voltage * voltage;
        let signed = if voltage.value < 0. { square } else { -square };
        signed * (voltage * slope + offset).exp() * amplitude
    }

    fn body(self, bias: Bias, leakage: HiSim2Leakage) -> D {
        let [amplitude, activation, offset] = self.body;
        let field = smooth_zero(
            (bias.body - bias.gate + leakage.flatband + offset) * leakage.inverse_thickness,
            GATE_FIELD_SMOOTHING,
        ) + SOURCE_FLOOR;
        activated_field(field, activation, 1.) * amplitude
    }

    fn channel(self, bias: Bias, leakage: HiSim2Leakage, input: &HiSim2LeakageInput) -> D {
        if !input.channel_active {
            return D::constant(0.);
        }
        let [
            amplitude,
            activation,
            surface_weight,
            threshold_weight,
            field_scale,
            drain_scale,
        ] = self.channel;
        let shifted_gate = bias.gate + bias.shift;
        let shifted_drain = bias.drain + bias.shift * 2.;
        let surface = jet(input.symmetric_surface) + shifted_drain - NATIVE_EPSILON;
        let oxide_field = (shifted_gate - leakage.flatband
            + (jet(input.threshold_reduction) - jet(input.poly_depletion)) * threshold_weight
            - surface * surface_weight)
            * leakage.inverse_thickness;
        let longitudinal = if input.inversion_overdrive <= OVERDRIVE_FIELD_CUTOFF {
            D::constant(0.)
        } else {
            jet(input.longitudinal_field)
        };
        let field = smooth_zero(
            oxide_field * (longitudinal / field_scale + 1.),
            GATE_FIELD_SMOOTHING,
        );
        let gate_ratio = (smooth_zero(shifted_gate, GATE_SYMMETRY_SMOOTHING) - self.symmetry_zero)
            / GATE_SYMMETRY_SCALE;
        let gate_square = gate_ratio * gate_ratio;
        let field = field * gate_square / (gate_square + 1.);
        let drain_weight = D::constant(drain_scale) / (shifted_drain + drain_scale);
        let population = ((jet(input.inversion_charge)
            + self.nominal_oxide * OVERDRIVE_FIELD_CUTOFF)
            / self.bulk_coefficient)
            .sqrt();
        // The native denominator includes a floor, but the squared field
        // does not. Retain the cutoff before evaluating the exponential.
        let argument = D::constant(-activation) / (field + SOURCE_FLOOR);
        if argument.value < EXPONENT_CUTOFF {
            D::constant(0.)
        } else {
            field * field * argument.exp() * drain_weight * population * amplitude
        }
    }
}

impl InducedJunction {
    fn current(self, field: D, reverse: D) -> D {
        if reverse.value <= 0. {
            return D::constant(0.);
        }
        let field = smooth_zero(field, JUNCTION_FIELD_SMOOTHING) + SOURCE_FLOOR;
        // The derivative of the actual exponent is used, including GIDL7.
        // The original hand-written derivative omitted this factor for GIDL7 != 1.
        let cube = reverse * reverse * reverse;
        activated_field(field, self.activation, self.exponent) * self.amplitude * cube
            / (cube + JUNCTION_VOLTAGE_WEIGHT)
    }

    fn evaluate(self, bias: Bias, input: &HiSim2LeakageInput, inverse: f64) -> [D; 2] {
        let bulk = if self.body_weight == 0. {
            D::constant(0.)
        } else {
            ((-bias.body - bias.shift + self.bulk_potential) * self.twice_charge).sqrt()
                * jet(input.inverse_oxide)
                * self.body_weight
        };
        let common =
            jet(input.short_pocket_reduction) * self.short_pocket_weight - bulk - bias.gate
                + self.drain_weight * self.drain_offset;
        let drain_field = (common + bias.drain * self.drain_weight) * inverse;
        let source_field = (common + bias.drain * (1. - self.drain_weight)) * inverse;
        [
            self.current(drain_field, bias.drain - bias.body),
            self.current(source_field, -bias.body),
        ]
    }
}

impl HiSim2Leakage {
    /// Evaluate all six local leakage components.
    ///
    /// # Errors
    /// Invalid or nonfinite constitutive output.
    pub fn evaluate(self, input: &HiSim2LeakageInput) -> Result<HiSim2LeakagePoint, ModelError> {
        self.evaluate_seeded(input, BiasSeed::Voltage)
    }

    pub(super) fn evaluate_seeded(
        self,
        input: &HiSim2LeakageInput,
        seed: BiasSeed,
    ) -> Result<HiSim2LeakagePoint, ModelError> {
        let bias = Bias::new(input.bias, seed);
        let zero = D::constant(0.);
        let [channel, source, drain, body] = self.gate.map_or([zero; 4], |law| {
            [
                law.channel(bias, self, input),
                law.overlap(bias.gate),
                law.overlap(bias.gate - bias.drain),
                law.body(bias, self),
            ]
        });
        let [drain_body, source_body] = self.induced.map_or([zero; 2], |law| {
            law.evaluate(bias, input, self.inverse_thickness)
        });
        let fields = [channel, source, drain, body, drain_body, source_body];
        if !fields.into_iter().all(D::finite) {
            return Err(ModelError::InvalidPhysicalParameter(
                "HiSIM2 leakage output",
            ));
        }
        Ok(HiSim2LeakagePoint::from_fields(fields))
    }

    /// Compose leakage derivatives through the converged enhancement-channel
    /// intrinsic resistance map. Body extrapolation and orientation are
    /// applied later during complete terminal assembly.
    ///
    /// # Errors
    /// Invalid or nonfinite constitutive output.
    pub fn evaluate_channel(
        self,
        solution: &HiSim2ChannelSolution,
    ) -> Result<HiSim2LeakagePoint, ModelError> {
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
    ) -> Result<HiSim2LeakagePoint, ModelError> {
        let coordinates = charge_coordinates(bias[0], &p.electrostatics, seed);
        let input = HiSim2LeakageInput {
            bias: HiSim2EnhancementInput {
                bias,
                symmetry: p.symmetry,
            },
            channel_active: !matches!(
                p.electrostatics.zone,
                HiSim2SurfaceZone::Accumulation | HiSim2SurfaceZone::Depletion
            ),
            inversion_overdrive: p.charge.source_inversion.value
                * p.electrostatics.gate.inverse_oxide_capacitance.value,
            inversion_charge: compose(
                p.charge.inversion.value,
                p.charge.inversion.partials,
                coordinates,
            )
            .into(),
            longitudinal_field: p.conduction.longitudinal_field,
            symmetric_surface: p.electrostatics.symmetric_surface,
            threshold_reduction: p.electrostatics.threshold_reduction,
            poly_depletion: p.electrostatics.poly_depletion,
            short_pocket_reduction: p.electrostatics.short_pocket_reduction,
            inverse_oxide: p.electrostatics.gate.inverse_oxide_capacitance,
        };
        self.evaluate_seeded(&input, seed)
    }
}

fn prepare_gate(
    model: &BoundParameters,
    values: &[Option<f64>],
    channel: &HiSim2ChannelPreparation,
    geometry: HiSim2Geometry,
    temperature: &HiSim2Temperature,
) -> Result<Option<GateTunneling>, ModelError> {
    if integer(model, "coiigs")? == 0 {
        return Ok(None);
    }
    let thickness = real(model, "tox")?;
    let inverse = thickness.recip();
    let width = geometry.effective_width_m;
    let length = geometry.effective_length_m;
    let area = width * length;
    let [energy_root, energy_three_halves] = temperature.gate_tunneling_energy_powers;
    let area_scale = real(model, "gleak7")? / CM_PER_M.powi(2);
    let amplitude = binned(values, "gleak1")? * ELECTRON_CHARGE * area / energy_root
        * (area_scale / (area_scale + area));
    Ok(Some(GateTunneling {
        overlap: [
            binned(values, "glksd1")? / 1e6 * width * inverse * inverse,
            -binned(values, "glksd2")? * thickness,
            real(model, "glksd3")? * CM_PER_M * thickness,
        ],
        body: [
            binned(values, "glkb1")? * area,
            binned(values, "glkb2")?,
            real(model, "glkb3")?,
        ],
        channel: [
            amplitude,
            binned(values, "gleak2")? * energy_three_halves,
            binned(values, "gleak3")?,
            real(model, "gleak4")? * CM_PER_M * length,
            real(model, "gleak5")? * CM_PER_M,
            binned(values, "gleak6")?,
        ],
        nominal_oxide: channel.electrostatics.oxide_permittivity * inverse,
        bulk_coefficient: channel.electrostatics.bulk_charge[0],
        symmetry_zero: real(model, "vzadd0")?,
    }))
}

fn prepare_induced(
    model: &BoundParameters,
    values: &[Option<f64>],
    channel: &HiSim2ChannelPreparation,
    geometry: HiSim2Geometry,
    temperature: &HiSim2Temperature,
) -> Result<Option<InducedJunction>, ModelError> {
    if integer(model, "cogidl")? == 0 {
        return Ok(None);
    }
    let [energy_root, energy_three_halves] = temperature.gate_tunneling_energy_powers;
    Ok(Some(InducedJunction {
        amplitude: binned(values, "gidl1")? * ELECTRON_CHARGE * geometry.effective_width_m
            / energy_root,
        activation: binned(values, "gidl2")? * energy_three_halves,
        exponent: real(model, "gidl7")?,
        drain_weight: real(model, "gidl3")?,
        drain_offset: real(model, "gidl4")?,
        short_pocket_weight: real(model, "gidl5")?,
        body_weight: real(model, "gidl6")?,
        bulk_potential: channel.electrostatics.bulk_potentials_v[1],
        twice_charge: 2. * channel.electrostatics.charge_density[1],
    }))
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct AuxiliaryCurrents {
    pub(super) impact: Option<HiSim2ImpactIonization>,
    pub(super) leakage: HiSim2Leakage,
}

pub(super) fn prepare_auxiliary_currents(
    model: &BoundParameters,
    values: &[Option<f64>],
    channel: &HiSim2ChannelPreparation,
    geometry: HiSim2Geometry,
    temperature: &HiSim2Temperature,
    flatband: f64,
) -> Result<AuxiliaryCurrents, ModelError> {
    Ok(AuxiliaryCurrents {
        impact: prepare_impact(model, values, channel, geometry, temperature)?,
        leakage: HiSim2Leakage {
            inverse_thickness: real(model, "tox")?.recip(),
            flatband,
            gate: prepare_gate(model, values, channel, geometry, temperature)?,
            induced: prepare_induced(model, values, channel, geometry, temperature)?,
        },
    })
}
