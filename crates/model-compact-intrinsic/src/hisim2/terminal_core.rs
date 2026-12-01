//! Conservative physical terminal core for enhancement-mode `HiSIM2`.
//! Copyright (C) 2014 Hiroshima University & STARC; see package LICENSE.

use super::{
    HiSim2BodyBiasRegion, HiSim2ChannelInput, HiSim2ChannelSolution, HiSim2ConfinedBodyBias,
    HiSim2CoordinateDifferential, HiSim2EnhancementChannel, HiSim2Geometry, HiSim2ImpactIonization,
    HiSim2IntrinsicChannelPoint, HiSim2Junction, HiSim2JunctionDifferential, HiSim2Leakage,
    HiSim2NqsSample, HiSim2Orientation,
    additional_charge::{AdditionalCharge, LocalAdditional},
    channel_solution::current_slope,
    electrostatic::{BiasSeed, compose, jet},
    nqs::{NqsLocal, NqsPreparation},
    terminal_charge::integrate_intrinsic,
};
use crate::{ModelError, MosPolarity, bsim3_common::terminal::branch, differential::Jet};

type D = Jet<f64, 3>;
type NqsPhysical = (
    [HiSim2CoordinateDifferential<6>; 2],
    [HiSim2CoordinateDifferential<6>; 2],
    HiSim2CoordinateDifferential<6>,
);
const DRAIN: usize = 0;
const GATE: usize = 1;
const SOURCE: usize = 2;
const BULK: usize = 3;
const DRAIN_BODY: usize = 4;
const SOURCE_BODY: usize = 5;

/// Intrinsic channel and junction residual in physical D, G, S, B, DB, SB order.
///
/// The two junction-body roles are distinct; a circuit without body resistance
/// aliases both to B when assembling its topology. Voltages are the prime-node
/// voltages, not the external resistor terminals. Currents enter the device.
/// Stored charges include intrinsic QS, overlap, lateral-field and junction
/// charge, but not non-quasi-static state contributions.
#[derive(Clone, Debug, PartialEq)]
pub struct HiSim2CorePoint {
    /// Physical terminal currents in amperes, including instance multiplicity.
    pub current: [f64; 6],
    /// Conductance matrix in physical voltage order.
    ///
    /// In reverse body extrapolation this is the native Newton tangent,
    /// not the mixed second derivatives of the extrapolated value.
    pub conductance: [[f64; 6]; 6],
    /// Physical stored charges in coulombs, including instance multiplicity.
    pub charge: [f64; 6],
    /// Charge voltage matrix, using the same body-extrapolation tangent policy.
    pub capacitance: [[f64; 6]; 6],
    /// Body bias region determining whether the matrices are exact derivatives
    /// or the source-model reverse-extrapolation tangent.
    pub body_region: HiSim2BodyBiasRegion,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct TerminalScale {
    sign: f64,
    multiplier: f64,
}

impl TerminalScale {
    pub(super) const fn new(polarity: MosPolarity, multiplier: f64) -> Self {
        Self {
            sign: match polarity {
                MosPolarity::Nmos => 1.,
                MosPolarity::Pmos => -1.,
            },
            multiplier,
        }
    }
}

/// Frozen enhancement-mode physical channel and junction core.
#[derive(Clone, Debug, PartialEq)]
pub struct HiSim2EnhancementCore {
    pub(super) channel: HiSim2EnhancementChannel,
    pub(super) geometry: HiSim2Geometry,
    pub(super) impact: Option<HiSim2ImpactIonization>,
    pub(super) leakage: HiSim2Leakage,
    pub(super) junctions: [HiSim2Junction; 2],
    pub(super) scale: TerminalScale,
    pub(super) additional_charge: AdditionalCharge,
    pub(super) nqs: Option<NqsPreparation>,
}

#[derive(Clone, Copy)]
struct Orientation {
    high: usize,
    low: usize,
    mode: HiSim2Orientation,
}

impl Orientation {
    fn new(voltage: [f64; 6], sign: f64) -> Self {
        if sign * (voltage[DRAIN] - voltage[SOURCE]) >= 0. {
            Self {
                high: DRAIN,
                low: SOURCE,
                mode: HiSim2Orientation::Normal,
            }
        } else {
            Self {
                high: SOURCE,
                low: DRAIN,
                mode: HiSim2Orientation::Reverse,
            }
        }
    }

    fn gradient(self, [body, drain, gate]: [f64; 3], multiplier: f64) -> [f64; 6] {
        let mut result = [0.; 6];
        result[BULK] = body * multiplier;
        result[GATE] = gate * multiplier;
        result[self.high] = drain * multiplier;
        result[self.low] = -(result[BULK] + result[GATE] + result[self.high]);
        result
    }
}

// Complete external-body derivative at the already converged internal point.
// The extra direction is differentiated analytically at fixed internal bias,
// so there is no subtraction of similar Jacobians or extra series root solve.
struct ExternalMap {
    internal_bias: [D; 3],
    current: D,
    shift_slope: f64,
}

impl ExternalMap {
    fn new(
        channel: &HiSim2EnhancementChannel,
        input: HiSim2ChannelInput,
        solution: &HiSim2ChannelSolution,
        sensitivity: Option<&HiSim2IntrinsicChannelPoint>,
        shift_slope: f64,
    ) -> Self {
        let mut internal_bias = solution.internal_bias.map(jet);
        let mut current = jet(solution.current);
        let body_slope = input.body.evaluation_slope;
        let resistance = channel.implicit_resistance(input.orientation);
        let shift_current = sensitivity.map_or(0., |p| p.current.gradient[0]);
        let extra =
            shift_slope * shift_current / current_slope(solution.intrinsic.current, resistance);
        for (field, r) in internal_bias.iter_mut().zip(resistance) {
            field.gradient[0] = (-r).mul_add(extra, field.gradient[0] * body_slope);
        }
        current.gradient[0] = current.gradient[0].mul_add(body_slope, extra);
        Self {
            internal_bias,
            current,
            shift_slope,
        }
    }

    fn map(&self, local: D, sensitivity: D) -> D {
        let mut field = compose(local.value, local.gradient, self.internal_bias);
        field.gradient[0] = self
            .shift_slope
            .mul_add(sensitivity.gradient[0], field.gradient[0]);
        field
    }
}

#[derive(Clone, Copy)]
struct LocalFields {
    correction: D,
    substrate: D,
    channel_gate: D,
    source_gate: D,
    drain_gate: D,
    body_gate: D,
    drain_body: D,
    source_body: D,
    bulk_charge: D,
    inversion_charge: D,
    drain_charge: D,
    additional: LocalAdditional,
    nqs: Option<NqsLocal>,
}

impl LocalFields {
    fn map(self, direction: Self, map: &ExternalMap) -> Self {
        Self {
            correction: map.map(self.correction, direction.correction),
            substrate: map.map(self.substrate, direction.substrate),
            channel_gate: map.map(self.channel_gate, direction.channel_gate),
            source_gate: map.map(self.source_gate, direction.source_gate),
            drain_gate: map.map(self.drain_gate, direction.drain_gate),
            body_gate: map.map(self.body_gate, direction.body_gate),
            drain_body: map.map(self.drain_body, direction.drain_body),
            source_body: map.map(self.source_body, direction.source_body),
            bulk_charge: map.map(self.bulk_charge, direction.bulk_charge),
            inversion_charge: map.map(self.inversion_charge, direction.inversion_charge),
            drain_charge: map.map(self.drain_charge, direction.drain_charge),
            nqs: self
                .nqs
                .zip(direction.nqs)
                .map(|(local, direction)| NqsLocal {
                    delay: std::array::from_fn(|i| map.map(local.delay[i], direction.delay[i])),
                    fraction: map.map(local.fraction, direction.fraction),
                }),
            additional: LocalAdditional {
                gate_overlap: std::array::from_fn(|i| {
                    map.map(
                        self.additional.gate_overlap[i],
                        direction.additional.gate_overlap[i],
                    )
                }),
                fringe: std::array::from_fn(|i| {
                    map.map(self.additional.fringe[i], direction.additional.fringe[i])
                }),
                lateral: map.map(self.additional.lateral, direction.additional.lateral),
            },
        }
    }

    fn extend(self, delta: f64) -> Self {
        Self {
            correction: self.correction,
            substrate: extrapolate(self.substrate, delta, true),
            channel_gate: extrapolate(self.channel_gate, delta, true),
            source_gate: extrapolate(self.source_gate, delta, true),
            drain_gate: extrapolate(self.drain_gate, delta, true),
            body_gate: extrapolate(self.body_gate, delta, true),
            drain_body: extrapolate(self.drain_body, delta, true),
            source_body: extrapolate(self.source_body, delta, true),
            bulk_charge: extrapolate(self.bulk_charge, delta, false),
            inversion_charge: extrapolate(self.inversion_charge, delta, true),
            drain_charge: extrapolate(self.drain_charge, delta, true),
            nqs: self.nqs.map(|local| NqsLocal {
                fraction: extrapolate(local.fraction, delta, true),
                delay: local.delay.map(|delay| extrapolate(delay, delta, true)),
            }),
            additional: LocalAdditional {
                gate_overlap: self
                    .additional
                    .gate_overlap
                    .map(|q| extrapolate(q, delta, true)),
                fringe: self.additional.fringe,
                lateral: extrapolate(self.additional.lateral, delta, true),
            },
        }
    }
}

fn extrapolate(mut field: D, delta: f64, preserve_sign: bool) -> D {
    let value = delta.mul_add(field.gradient[0], field.value);
    if preserve_sign
        && value != 0.
        && field.value != 0.
        && value.is_sign_positive() != field.value.is_sign_positive()
    {
        D::constant(0.)
    } else {
        field.value = value;
        field
    }
}

struct Assembler {
    point: HiSim2CorePoint,
    orientation: Orientation,
    scale: TerminalScale,
}

impl Assembler {
    const fn new(
        orientation: Orientation,
        scale: TerminalScale,
        region: HiSim2BodyBiasRegion,
    ) -> Self {
        Self {
            point: HiSim2CorePoint {
                current: [0.; 6],
                conductance: [[0.; 6]; 6],
                charge: [0.; 6],
                capacitance: [[0.; 6]; 6],
                body_region: region,
            },
            orientation,
            scale,
        }
    }

    fn current(&mut self, from: usize, to: usize, field: D) {
        branch(
            &mut self.point.current,
            &mut self.point.conductance,
            from,
            to,
            field.value * self.scale.sign * self.scale.multiplier,
            self.orientation
                .gradient(field.gradient, self.scale.multiplier),
        );
    }

    fn charge(&mut self, from: usize, to: usize, field: D) {
        branch(
            &mut self.point.charge,
            &mut self.point.capacitance,
            from,
            to,
            field.value * self.scale.sign * self.scale.multiplier,
            self.orientation
                .gradient(field.gradient, self.scale.multiplier),
        );
    }

    fn channel(&mut self, current: D, fields: &LocalFields, intrinsic_charge: bool) {
        let Orientation { high, low, .. } = self.orientation;
        self.current(high, low, current);
        self.current(high, BULK, fields.substrate + fields.drain_body);
        self.current(low, BULK, fields.source_body);
        self.current(GATE, high, fields.channel_gate * 0.5 - fields.drain_gate);
        self.current(GATE, low, fields.channel_gate * 0.5 - fields.source_gate);
        self.current(GATE, BULK, -fields.body_gate);
        if intrinsic_charge {
            self.charge(BULK, GATE, fields.bulk_charge);
            self.charge(high, GATE, fields.drain_charge);
            self.charge(low, GATE, fields.inversion_charge - fields.drain_charge);
        }
    }

    fn additional(&mut self, local: &LocalAdditional, doped: [[D; 2]; 2], partition: f64) {
        let Orientation { high, low, .. } = self.orientation;
        for (i, node) in [high, low].into_iter().enumerate() {
            self.charge(GATE, node, local.gate_overlap[i] + local.fringe[i]);
            self.charge(node, GATE, doped[i][0]);
            self.charge(BULK, GATE, doped[i][1]);
        }
        self.charge(GATE, BULK, local.gate_overlap[2]);
        self.charge(GATE, high, local.lateral * partition);
        self.charge(GATE, low, local.lateral * (1. - partition));
    }

    fn junction(
        &mut self,
        body: usize,
        diffusion: usize,
        current: HiSim2JunctionDifferential,
        charge: HiSim2JunctionDifferential,
    ) {
        // Junction laws already include M. Polarity cancels in voltage derivatives.
        let gradient = |field: HiSim2JunctionDifferential| {
            let mut result = [0.; 6];
            result[body] = field.voltage;
            result[diffusion] = -field.voltage;
            result
        };
        branch(
            &mut self.point.current,
            &mut self.point.conductance,
            body,
            diffusion,
            self.scale.sign * current.value,
            gradient(current),
        );
        branch(
            &mut self.point.charge,
            &mut self.point.capacitance,
            body,
            diffusion,
            self.scale.sign * charge.value,
            gradient(charge),
        );
    }
}

impl HiSim2EnhancementCore {
    fn local(
        &self,
        bias: [f64; 3],
        point: &HiSim2IntrinsicChannelPoint,
        seed: BiasSeed,
        orientation: HiSim2Orientation,
    ) -> Result<LocalFields, ModelError> {
        let [correction, substrate] = if let Some(law) = self.impact {
            let impact = law.evaluate_intrinsic(bias, point, seed)?;
            [
                jet(impact.channel_correction),
                jet(impact.substrate_current),
            ]
        } else {
            [D::constant(0.); 2]
        };
        let leakage = self.leakage.evaluate_intrinsic(bias, point, seed)?;
        let charges = integrate_intrinsic(self.geometry, bias[0], point, seed);
        Ok(LocalFields {
            correction,
            substrate,
            channel_gate: jet(leakage.channel_gate),
            source_gate: jet(leakage.source_gate),
            drain_gate: jet(leakage.drain_gate),
            body_gate: jet(leakage.body_gate),
            drain_body: jet(leakage.drain_body),
            source_body: jet(leakage.source_body),
            bulk_charge: jet(charges.bulk),
            inversion_charge: jet(charges.inversion),
            drain_charge: jet(charges.drain),
            additional: self.additional_charge.local(bias, point, orientation, seed),
            nqs: self.nqs.map(|nqs| nqs.local(bias[0], point, seed)),
        })
    }

    fn confined_fields(&self, input: HiSim2ChannelInput) -> Result<(D, LocalFields), ModelError> {
        let solution = self.channel.evaluate(input)?;
        let bias = solution.internal_bias.map(|b| b.value);
        let local = self.local(
            bias,
            &solution.intrinsic,
            BiasSeed::Voltage,
            input.orientation,
        )?;
        let shift_slope = self
            .channel
            .bias
            .external_symmetry_body_slope(input.body, bias[1]);
        let sensitivity = if shift_slope == 0. {
            None
        } else {
            Some(
                self.channel
                    .intrinsic_seeded(input, bias, BiasSeed::Symmetry)?,
            )
        };
        let direction = sensitivity.as_ref().map_or(Ok(local), |point| {
            self.local(bias, point, BiasSeed::Symmetry, input.orientation)
        })?;
        let map = ExternalMap::new(
            &self.channel,
            input,
            &solution,
            sensitivity.as_ref(),
            shift_slope,
        );
        let fields = local.map(direction, &map);
        Ok((map.current + fields.correction, fields))
    }

    fn evaluate_channel(
        &self,
        body: HiSim2ConfinedBodyBias,
        drain: f64,
        gate: f64,
        orientation: HiSim2Orientation,
    ) -> Result<(D, LocalFields), ModelError> {
        let (current, fields) = self.confined_fields(HiSim2ChannelInput {
            body,
            drain_v: drain,
            gate_v: gate,
            orientation,
        })?;
        if body.region == HiSim2BodyBiasRegion::ReverseExtrapolation {
            let delta = body.external_v - body.confined_v;
            Ok((extrapolate(current, delta, true), fields.extend(delta)))
        } else {
            Ok((current, fields))
        }
    }

    /// Evaluate physical prime-node currents and quasi-static terminal charges.
    ///
    /// Supply physical D, G, S, B, DB, SB potentials in volts. For an
    /// occurrence without explicit body-resistance nodes, supply B for both
    /// DB and SB and alias their residual rows and voltage columns in the
    /// caller's circuit topology. Passive networks are not included here.
    ///
    /// # Errors
    /// Nonfinite voltage, invalid gmin, nonphysical constitutive state or
    /// failure of the intrinsic series/electrostatic solve.
    pub fn evaluate(&self, voltage: [f64; 6], gmin: f64) -> Result<HiSim2CorePoint, ModelError> {
        self.sample(voltage, gmin, false).map(|(point, _)| point)
    }

    /// Evaluate the physical instantaneous terminal storage and NQS coefficients.
    /// Both charge states are independent of the integration method.
    ///
    /// # Errors
    /// NQS disabled, invalid voltage or failure of the constitutive solve.
    pub fn nqs_sample(&self, voltage: [f64; 6], gmin: f64) -> Result<HiSim2NqsSample, ModelError> {
        let (instantaneous, nqs) = self.sample(voltage, gmin, true)?;
        let (equilibrium, delay, drain_fraction) =
            nqs.ok_or(ModelError::InvalidPhysicalParameter("HiSIM2 NQS disabled"))?;
        Ok(HiSim2NqsSample {
            instantaneous,
            equilibrium,
            delay,
            drain_fraction,
        })
    }

    fn sample(
        &self,
        voltage: [f64; 6],
        gmin: f64,
        dynamic: bool,
    ) -> Result<(HiSim2CorePoint, Option<NqsPhysical>), ModelError> {
        if !voltage.into_iter().all(f64::is_finite) {
            return Err(ModelError::InvalidPhysicalParameter("HiSIM2 core voltage"));
        }
        let sign = self.scale.sign;
        let orientation = Orientation::new(voltage, sign);
        let low = voltage[orientation.low];
        let body = self
            .channel
            .bias
            .confine_body(sign * (voltage[BULK] - low))?;
        let drain = sign * (voltage[orientation.high] - low);
        let gate = sign * (voltage[GATE] - low);
        let (current, fields) = self.evaluate_channel(body, drain, gate, orientation.mode)?;
        let mut assembly = Assembler::new(orientation, self.scale, body.region);
        assembly.channel(current, &fields, !dynamic);
        assembly.additional(
            &fields.additional,
            self.additional_charge
                .doped([body.external_v, drain, gate], self.channel.bias)?,
            self.additional_charge.partition(),
        );

        for ((body, diffusion), law) in [(DRAIN_BODY, DRAIN), (SOURCE_BODY, SOURCE)]
            .into_iter()
            .zip(self.junctions)
        {
            let junction = law.evaluate(sign * (voltage[body] - voltage[diffusion]), gmin)?;
            assembly.junction(body, diffusion, junction.current, junction.charge);
        }
        let point = assembly.point;
        if !point
            .current
            .into_iter()
            .chain(point.charge)
            .chain(point.conductance.into_iter().flatten())
            .chain(point.capacitance.into_iter().flatten())
            .all(f64::is_finite)
        {
            return Err(ModelError::InvalidPhysicalParameter("HiSIM2 core residual"));
        }
        let nqs = fields.nqs.map(|local| {
            let scalar = |field: D, factor: f64| HiSim2CoordinateDifferential {
                value: field.value * factor,
                partials: orientation.gradient(field.gradient, factor * sign),
            };
            let equilibrium = [fields.inversion_charge, fields.bulk_charge]
                .map(|field| scalar(field, sign * self.scale.multiplier));
            let delay = local.delay.map(|field| scalar(field, 1.));
            let fraction = scalar(
                if orientation.mode == HiSim2Orientation::Normal {
                    local.fraction
                } else {
                    D::constant(1.) - local.fraction
                },
                1.,
            );
            (equilibrium, delay, fraction)
        });
        Ok((point, nqs))
    }
}
