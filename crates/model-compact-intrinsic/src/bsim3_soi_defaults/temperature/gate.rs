//! Native BSIM3SOI poly-gate depletion and gate-induced junction leakage.
//! Copyright 1990, 1999 Regents of the University of California; see package LICENSE.
use super::{
    Bsim3SoiElectrostatics, Bsim3SoiMaterial, Bsim3SoiPreparedOccurrence, Bsim3SoiSurfaceState,
    Context,
};
use crate::{ModelError, ModelVariant, MosPolarity, bsim3_common::gate::PolyGate};
use model_kernel_api::taylor::{GuardPredicate, GuardRecorder, arithmetic::Scalar};

#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct GateLaw {
    poly: PolyGate,
    leakage: Option<Leakage>,
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct Leakage {
    scale: [f64; 2],
    field_scale: f64,
    field_offset: f64,
    field_decay: f64,
    tail_threshold: f64,
    tail_factor: f64,
}

/// Gate-induced leakage current and physical voltage partials.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Bsim3SoiLeakagePoint<S = f64> {
    /// Current from the diffusion terminal toward the body.
    pub current: S,
    /// Partial derivative with respect to physical gate-source voltage.
    pub gate_slope: S,
    /// Partial derivative with respect to physical drain-source voltage.
    pub drain_slope: S,
}

/// Mode-selected effective gate voltage and source-order junction currents.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Bsim3SoiGatePoint<S = f64> {
    /// Physical gate voltage relative to the mode-selected source.
    pub effective_gate: S,
    /// Effective gate voltage derivative with respect to gate voltage.
    pub gate_slope: S,
    /// Effective gate voltage derivative with respect to physical VDS.
    pub drain_slope: S,
    /// Physical drain and source currents, in source terminal order.
    pub leakage: [Bsim3SoiLeakagePoint<S>; 2],
}

impl GateLaw {
    pub(super) fn prepare(
        ctx: &Context<'_>,
        material: &Bsim3SoiMaterial,
        electrostatics: &Bsim3SoiElectrostatics,
    ) -> Result<Self, ModelError> {
        let poly = PolyGate::new(
            electrostatics.flat_band,
            ctx.s("ngate")?,
            material.oxide_capacitance,
        );
        let variant = ctx.source.parameters().variant();
        let geometry = ctx.geometry.geometry();
        let a = ctx.s("agidl")?;
        let b = ctx.s("bgidl")?;
        let leakage = if variant == ModelVariant::Bsim3SoiFd || a <= 0.0 || b <= 0.0 {
            None
        } else {
            let widths = geometry
                .pd
                .map_or([geometry.dc.width_m; 2], |pd| pd.diode_width);
            let scale = widths.map(|width| width * a);
            let field_scale = 3.0 * ctx.m("tox")?;
            let field_offset = ctx.s("ngidl")?;
            let (tail_threshold, tail_factor) = if ctx.pd() {
                (100.0, 3.720_075_976e-44)
            } else {
                (34.0, 1.713_908_431e-15)
            };
            super::all_finite(
                [scale[0], scale[1], field_scale, field_offset, b],
                "SOI leakage preparation",
            )?;
            Some(Leakage {
                scale,
                field_scale,
                field_offset,
                field_decay: b,
                tail_threshold,
                tail_factor,
            })
        };
        Ok(Self { poly, leakage })
    }
}

impl<S: Scalar> Bsim3SoiLeakagePoint<S> {
    fn zero() -> Self {
        Self {
            current: S::constant(0.0),
            gate_slope: S::constant(0.0),
            drain_slope: S::constant(0.0),
        }
    }
}

impl Leakage {
    // Current and derivative with respect to the unscaled field voltage.
    fn evaluate<S: Scalar>(
        &self,
        field_voltage: S,
        index: usize,
        site: u16,
        guards: &mut GuardRecorder<'_>,
    ) -> (S, S) {
        let zero = S::constant(0.0);
        if self.scale[index] == 0.0
            || !guards.select(site, GuardPredicate::Greater, field_voltage, zero, true)
        {
            return (zero, zero);
        }
        let field = field_voltage / S::constant(self.field_scale);
        // Compare in voltage space: the reciprocal would overflow at a tiny field.
        if guards.select(
            site + 1,
            GuardPredicate::Greater,
            field,
            S::constant(self.field_decay / self.tail_threshold),
            true,
        ) {
            let exponent = S::constant(self.field_decay) / field;
            let density = (-exponent).exp().scale(self.scale[index]);
            (
                density * field,
                density * exponent.offset(1.0) / S::constant(self.field_scale),
            )
        } else {
            let density = self.scale[index] * self.tail_factor;
            (
                field.scale(density),
                S::constant(density / self.field_scale),
            )
        }
    }
}

impl Bsim3SoiPreparedOccurrence {
    /// Evaluate effective gate voltage and both gate-induced body-junction currents.
    ///
    /// Inputs are physical VGS and VDS at the intrinsic terminals. Negative
    /// normalized VDS reverses the internal source and drain; leakage outputs
    /// and partial derivatives remain in the original physical coordinates.
    /// The frozen surface potential is supplied by the solver, not differentiated
    /// with respect to the current trial thermal coordinate. No multiplicity
    /// or artificial solver conductance is included.
    ///
    /// # Errors
    /// Nonfinite input or nonrepresentable output.
    pub fn evaluate_gate<S: Scalar>(
        &self,
        vgs: S,
        vds: S,
        surface: Bsim3SoiSurfaceState,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<Bsim3SoiGatePoint<S>, ModelError> {
        if !vgs.is_finite() || !vds.is_finite() {
            return Err(ModelError::InvalidPhysicalParameter("SOI gate voltage"));
        }
        let polarity = match self.polarity() {
            MosPolarity::Nmos => 1.0,
            MosPolarity::Pmos => -1.0,
        };
        let gs = vgs.scale(polarity);
        let ds = vds.scale(polarity);
        let inverse = guards.select(17, GuardPredicate::Less, ds, S::constant(0.0), true);
        let (local_gate, local_drain) = if inverse { (gs - ds, -ds) } else { (gs, ds) };
        let (effective, slope) = self.gate.poly.evaluate(local_gate, surface.phi, 18, guards);
        let mut leakage = [Bsim3SoiLeakagePoint::zero(); 2];
        if let Some(law) = self.gate.leakage {
            let fields = [
                local_drain - effective - S::constant(law.field_offset),
                -effective - S::constant(law.field_offset),
            ];
            for (mode_index, field) in fields.into_iter().enumerate() {
                let index = if inverse { 1 - mode_index } else { mode_index };
                let (current, field_slope) =
                    law.evaluate(field, index, 19 + 2 * u16::from(index != 0), guards);
                let gate_slope = -field_slope * slope;
                let local_drain_slope = if mode_index == 0 {
                    field_slope
                } else {
                    S::constant(0.0)
                };
                let drain_slope = if inverse {
                    -gate_slope - local_drain_slope
                } else {
                    local_drain_slope
                };
                leakage[index] = Bsim3SoiLeakagePoint {
                    current: current.scale(polarity),
                    gate_slope,
                    drain_slope,
                };
            }
        }
        let result = Bsim3SoiGatePoint {
            effective_gate: effective.scale(polarity),
            gate_slope: slope,
            drain_slope: if inverse { -slope } else { S::constant(0.0) },
            leakage,
        };
        if !result.effective_gate.is_finite()
            || !slope.is_finite()
            || leakage.iter().any(|point| {
                !point.current.is_finite()
                    || !point.gate_slope.is_finite()
                    || !point.drain_slope.is_finite()
            })
        {
            return Err(ModelError::InvalidPhysicalParameter("SOI gate evaluation"));
        }
        Ok(result)
    }
}
