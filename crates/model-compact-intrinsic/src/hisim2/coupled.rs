//! Coupled enhancement-mode source/drain electrostatics for `HiSIM2`.
//! Copyright (C) 2014 Hiroshima University & STARC; see package LICENSE.

use super::{
    HiSim2BiasDifferential, HiSim2ChannelPoisson, HiSim2EffectiveDrain, HiSim2GateElectrostatics,
    HiSim2GatePoint, HiSim2PoissonInput, HiSim2PolyDepletion, HiSim2SurfaceZone,
    HiSim2SymmetryAddition, HiSim2Threshold, HiSim2ThresholdInput,
    bias::symmetry_polynomial,
    electrostatic::{BiasSeed, compose},
};
use crate::{ModelError, differential::Jet};

type D = Jet<f64, 4>;

const SURFACE_ADDITION_FLOOR: f64 = 10. * f64::EPSILON;
const FEEDBACK_TOLERANCE: f64 = 1e-12;
const FEEDBACK_ITERATIONS: usize = 32;
const MAX_BACKTRACKS: usize = 16;

/// Normalized internal biases and the native body-confinement symmetry shift.
///
/// Series-resistance iteration and polarity/orientation normalization belong
/// outside this constitutive evaluation, as does reverse-bias extrapolation.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2EnhancementInput {
    /// Normalized internal VBS, VDS, VGS.
    pub bias: [f64; 3],
    /// Symmetry addition computed from the body-confinement evaluation point.
    pub symmetry: HiSim2SymmetryAddition,
}

/// Coupled source/drain electrostatic state and full internal-bias Jacobians.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2EnhancementPoint {
    /// Bias-dependent quantum oxide coefficients.
    pub gate: HiSim2GatePoint,
    /// Polysilicon depletion voltage.
    pub poly_depletion: HiSim2BiasDifferential,
    /// Total threshold reduction.
    pub threshold_reduction: HiSim2BiasDifferential,
    /// Combined short-channel and pocket threshold reduction.
    pub short_pocket_reduction: HiSim2BiasDifferential,
    /// Operating-point threshold.
    pub threshold: HiSim2BiasDifferential,
    /// Effective gate voltage with threshold and poly corrections.
    pub effective_gate: HiSim2BiasDifferential,
    /// Effective drain bias in the channel-end Poisson equation.
    pub effective_drain: HiSim2BiasDifferential,
    /// Source-side surface potential.
    pub source: HiSim2BiasDifferential,
    /// Drain-side surface potential.
    pub drain: HiSim2BiasDifferential,
    /// Nonnegative channel-end surface potential difference.
    pub difference: HiSim2BiasDifferential,
    /// Symmetry-modified source potential for reciprocal SCE and leakage.
    pub symmetric_surface: HiSim2BiasDifferential,
    /// Source-side electrostatic region.
    pub zone: HiSim2SurfaceZone,
}

/// Prepared enhancement electrostatics, with no mutable trial or accepted state.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2Enhancement {
    pub(super) gate: HiSim2GateElectrostatics,
    pub(super) threshold: HiSim2Threshold,
    pub(super) poly: HiSim2PolyDepletion,
    pub(super) drain: HiSim2EffectiveDrain,
    pub(super) poisson: HiSim2ChannelPoisson,
    pub(super) surface_symmetry: f64,
}

const fn lift(field: HiSim2BiasDifferential) -> D {
    D {
        value: field.value,
        gradient: [field.gradient[0], field.gradient[1], field.gradient[2], 0.],
    }
}

fn collapse(field: D, feedback: [f64; 3]) -> HiSim2BiasDifferential {
    HiSim2BiasDifferential {
        value: field.value,
        gradient: std::array::from_fn(|i| {
            field.gradient[3].mul_add(feedback[i], field.gradient[i])
        }),
    }
}

#[derive(Clone, Copy)]
struct BiasState {
    body: D,
    drain: D,
    gate: D,
    shift: D,
    oxide: HiSim2GatePoint,
    poly: HiSim2BiasDifferential,
}

#[derive(Clone, Copy)]
struct Trial {
    reduction: D,
    short_pocket: D,
    threshold: D,
    effective_gate: D,
    effective_drain: D,
    source: D,
    drain: D,
    difference: D,
    symmetric: D,
    zone: HiSim2SurfaceZone,
}

impl HiSim2Enhancement {
    fn prepare_bias(
        self,
        input: HiSim2EnhancementInput,
        seed: BiasSeed,
    ) -> Result<BiasState, ModelError> {
        let oxide = self.gate.evaluate_seeded(input.bias, seed)?;
        let shift = lift(seed.shift(input.symmetry).into());
        if !shift.finite() || shift.value < 0. {
            return Err(ModelError::InvalidPhysicalParameter(
                "enhancement symmetry shift",
            ));
        }
        let [body, drain, gate] = seed.coordinates(input.bias).map(|field| lift(field.into()));
        let poly = self.poly.evaluate(collapse(gate + shift, [0.; 3]))?;
        Ok(BiasState {
            body,
            drain,
            gate,
            shift,
            oxide,
            poly,
        })
    }

    fn potential(self, inputs: [D; 5]) -> Result<(D, Option<D>, HiSim2SurfaceZone), ModelError> {
        let [body, drain, gate, scale, minimum] = inputs.map(|input| input.value);
        let (point, raw) = self.poisson.evaluate_with_offset(HiSim2PoissonInput {
            body,
            effective_drain: drain,
            effective_gate: gate,
            poisson_scale: scale,
            minimum_surface_potential: minimum,
        })?;
        Ok((
            compose(point.potential_v, point.partials, inputs),
            raw.map(|raw| compose(raw.value, raw.partials, inputs)),
            point.zone,
        ))
    }

    fn symmetric_surface(self, source: D, difference: D, drain: D) -> D {
        let gap = drain - difference;
        let (value, slope) = symmetry_polynomial(gap.value, self.surface_symmetry);
        let addition = if value < SURFACE_ADDITION_FLOOR {
            D::constant(SURFACE_ADDITION_FLOOR)
        } else {
            D {
                value,
                gradient: gap.gradient.map(|d| d * slope),
            }
        };
        source + addition
    }

    fn trial(self, bias: &BiasState, surface: f64) -> Result<Trial, ModelError> {
        let inverse = lift(bias.oxide.inverse_oxide_capacitance);
        let minimum = lift(bias.oxide.minimum_surface_potential_v);
        let scale = lift(bias.oxide.poisson_scale_v);
        let shifted_body = bias.body + bias.shift;
        let shifted_drain = bias.drain + bias.shift * 2.;
        let inputs = [
            shifted_body,
            shifted_drain,
            inverse,
            minimum,
            D::coordinate(surface, 3),
        ];
        let threshold = self.threshold.evaluate(
            HiSim2ThresholdInput {
                shifted_body_v: shifted_body.value,
                shifted_drain_v: shifted_drain.value,
                inverse_oxide_capacitance: inverse.value,
                minimum_surface_v: minimum.value,
                reciprocal_surface_v: surface,
            },
            bias.oxide.quantum_active,
        )?;
        let reduction = compose(
            threshold.reduction.value,
            threshold.reduction.partials,
            inputs,
        );
        let short_pocket = compose(
            threshold.short_channel.value,
            threshold.short_channel.partials,
            inputs,
        ) + compose(threshold.pocket.value, threshold.pocket.partials, inputs);
        let threshold = compose(
            threshold.threshold.value,
            threshold.threshold.partials,
            inputs,
        );
        let effective_gate = bias.gate - self.threshold.flatband() + reduction - lift(bias.poly);
        let (source, raw, zone) =
            self.potential([bias.body, D::constant(0.), effective_gate, scale, minimum])?;
        let (effective_drain, difference) = if let Some(raw) = raw {
            let [_, effective] = self.drain.evaluate_jets(
                bias.drain,
                effective_gate + bias.shift,
                shifted_body,
                inverse,
            )?;
            let inputs = [bias.body, effective, raw, scale];
            let (drop, partials) = self.poisson.evaluate_drop(inputs.map(|v| v.value))?;
            (effective, compose(drop, partials, inputs))
        } else {
            (D::constant(0.), D::constant(0.))
        };
        let drain = source + difference;
        let symmetric = self.symmetric_surface(source, difference, bias.drain);
        if ![
            reduction,
            short_pocket,
            threshold,
            effective_gate,
            effective_drain,
            source,
            drain,
            difference,
            symmetric,
        ]
        .into_iter()
        .all(D::finite)
        {
            return Err(ModelError::InvalidPhysicalParameter(
                "coupled enhancement electrostatics",
            ));
        }
        Ok(Trial {
            reduction,
            short_pocket,
            threshold,
            effective_gate,
            effective_drain,
            source,
            drain,
            difference,
            symmetric,
            zone,
        })
    }

    fn feedback(self, bias: &BiasState) -> Result<(Trial, [f64; 3]), ModelError> {
        if !self.threshold.reciprocal() {
            return Ok((self.trial(bias, 0.)?, [0.; 3]));
        }
        let base_gate = bias.gate - self.threshold.flatband() - lift(bias.poly);
        let (initial, _, _) = self.potential([
            bias.body,
            D::constant(0.),
            base_gate,
            lift(bias.oxide.poisson_scale_v),
            lift(bias.oxide.minimum_surface_potential_v),
        ])?;
        let mut surface = self
            .symmetric_surface(initial, D::constant(0.), bias.drain)
            .value;
        let mut trial = self.trial(bias, surface)?;
        for _ in 0..FEEDBACK_ITERATIONS {
            let residual = surface - trial.symmetric.value;
            let slope = 1. - trial.symmetric.gradient[3];
            if residual.abs() <= FEEDBACK_TOLERANCE * surface.abs().max(1.) {
                let partials = std::array::from_fn(|i| trial.symmetric.gradient[i] / slope);
                if partials.into_iter().all(f64::is_finite) {
                    return Ok((trial, partials));
                }
                return Err(ModelError::InvalidPhysicalParameter(
                    "singular reciprocal electrostatics",
                ));
            }
            // The feedback root includes both channel ends and the dependence
            // of effective drain voltage on the trial threshold. Backtracking
            // requires an actual residual reduction, not a smaller update alone.
            let step = -residual / slope;
            let mut factor = 1.;
            let mut accepted = None;
            for _ in 0..MAX_BACKTRACKS {
                let candidate = step.mul_add(factor, surface);
                if let Ok(next) = self.trial(bias, candidate)
                    && (candidate - next.symmetric.value).abs() < residual.abs()
                {
                    accepted = Some((candidate, next));
                    break;
                }
                factor *= 0.5;
            }
            let Some((candidate, next)) = accepted else {
                return Err(ModelError::InvalidPhysicalParameter(
                    "reciprocal electrostatics convergence",
                ));
            };
            surface = candidate;
            trial = next;
        }
        Err(ModelError::InvalidPhysicalParameter(
            "reciprocal electrostatics iteration limit",
        ))
    }

    /// Evaluate full enhancement-mode electrostatic feedback at normalized biases.
    ///
    /// The returned derivatives eliminate the reciprocal surface coordinate
    /// using the implicit equation, not the derivative of a finite iteration.
    /// No solver bypass or accepted-state mutation is performed here.
    ///
    /// # Errors
    /// Invalid bias, nonphysical coefficients or failure of the coupled solve.
    pub fn evaluate(
        self,
        input: HiSim2EnhancementInput,
    ) -> Result<HiSim2EnhancementPoint, ModelError> {
        self.evaluate_seeded(input, BiasSeed::Voltage)
    }

    pub(super) fn evaluate_seeded(
        self,
        input: HiSim2EnhancementInput,
        seed: BiasSeed,
    ) -> Result<HiSim2EnhancementPoint, ModelError> {
        let bias = self.prepare_bias(input, seed)?;
        let (trial, feedback) = self.feedback(&bias)?;
        Ok(HiSim2EnhancementPoint {
            gate: bias.oxide,
            poly_depletion: bias.poly,
            threshold_reduction: collapse(trial.reduction, feedback),
            short_pocket_reduction: collapse(trial.short_pocket, feedback),
            threshold: collapse(trial.threshold, feedback),
            effective_gate: collapse(trial.effective_gate, feedback),
            effective_drain: collapse(trial.effective_drain, feedback),
            source: collapse(trial.source, feedback),
            drain: collapse(trial.drain, feedback),
            difference: collapse(trial.difference, feedback),
            symmetric_surface: collapse(trial.symmetric, feedback),
            zone: trial.zone,
        })
    }
}
