//! Two independent enhancement-mode charge relaxation equations for `HiSIM2`.
//! Copyright (C) 2014 Hiroshima University & STARC; see package LICENSE.

use super::{
    HiSim2BodyBiasRegion, HiSim2CoordinateDifferential, HiSim2CorePoint,
    HiSim2IntrinsicChannelPoint, HiSim2SurfaceZone,
    channel_charge::charge_coordinates,
    electrostatic::{BiasSeed, compose, jet},
    integer, real,
};
use crate::{BoundParameters, ModelError, bsim3_common::terminal::branch, differential::Jet};

type D = Jet<f64, 3>;
type Physical = HiSim2CoordinateDifferential<6>;

/// Physical coulombs per unit of an aggregate charge-state coordinate.
pub const HISIM2_NQS_STATE_SCALE: f64 = crate::bsim3_common::nqs::NQS_STATE_SCALE;

#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) struct NqsPreparation {
    delay: [f64; 3],
}

pub(super) fn prepare_nqs(model: &BoundParameters) -> Result<Option<NqsPreparation>, ModelError> {
    if integer(model, "conqs")? == 0 {
        return Ok(None);
    }
    let delay = [
        real(model, "dly1")?,
        real(model, "dly2")?,
        real(model, "dly3")? / 1e4,
    ];
    if !delay.into_iter().all(|v| v.is_finite() && v >= 0.) {
        return Err(ModelError::InvalidPhysicalParameter(
            "HiSIM2 charge relaxation",
        ));
    }
    Ok(Some(NqsPreparation { delay }))
}

#[derive(Clone, Copy)]
pub(super) struct NqsLocal {
    pub(super) delay: [D; 2],
    pub(super) fraction: D,
}

impl NqsPreparation {
    pub(super) fn local(
        self,
        body: f64,
        point: &HiSim2IntrinsicChannelPoint,
        seed: BiasSeed,
    ) -> NqsLocal {
        let coordinates = charge_coordinates(body, &point.electrostatics, seed);
        let source = point.charge.source_inversion;
        let fraction = point.charge.drain_fraction;
        let cox = jet(point.electrostatics.gate.oxide_capacitance_f_m2);
        let [dly1, dly2, dly3] = self.delay;
        let inversion_delay = match point.charge.zone {
            HiSim2SurfaceZone::Accumulation | HiSim2SurfaceZone::Depletion => D::constant(dly1),
            HiSim2SurfaceZone::Transition | HiSim2SurfaceZone::Inversion => {
                let overdrive = compose(source.value, source.partials, coordinates) / cox;
                let length = jet(point.conduction.channel_length);
                let diffusion = length * length * dly2;
                let drift = jet(point.conduction.mobility) * overdrive * dly1;
                diffusion / (diffusion + drift + 1e-50) * dly1
            }
        };
        NqsLocal {
            delay: [inversion_delay, cox * dly3],
            fraction: compose(fraction.value, fraction.partials, coordinates),
        }
    }
}

/// Physical six-terminal instantaneous storage and two independent relaxation
/// laws. Derivatives follow physical D, G, S, B, DB, SB voltage order.
#[derive(Clone, Debug, PartialEq)]
pub struct HiSim2NqsSample {
    /// Currents and instantaneous (non-relaxing) charges, including multiplicity.
    pub instantaneous: HiSim2CorePoint,
    /// Equilibrium inversion and bulk charges, signed and including multiplicity.
    pub equilibrium: [Physical; 2],
    /// Inversion and bulk relaxation times in seconds.
    pub delay: [Physical; 2],
    /// Fraction of mobile charge assigned to the physical drain.
    pub drain_fraction: Physical,
}

/// Ten-role constitutive residual.
///
/// First six roles are physical prime terminals, followed by scaled aggregate
/// inversion and bulk charge, then their two
/// algebraic relaxation currents in amperes. Internal rows are not terminal KCL.
#[derive(Clone, Debug, PartialEq)]
pub struct HiSim2NqsPoint {
    /// Static electrical currents and state relaxation residuals.
    pub current: [f64; 10],
    /// Terminal and internal state storage.
    pub charge: [f64; 10],
    /// Jacobian of the static residual.
    pub conductance: [[f64; 10]; 10],
    /// Jacobian of storage.
    pub capacitance: [[f64; 10]; 10],
    /// Native reverse-extrapolation tangent policy, when applicable.
    pub body_region: HiSim2BodyBiasRegion,
}

impl HiSim2NqsSample {
    /// Equilibrium scaled state coordinates, for DC initialization.
    #[must_use = "these coordinates initialize both relaxation equations"]
    pub fn equilibrium_state(&self) -> [f64; 4] {
        let [inversion, bulk] = self.equilibrium.map(|q| q.value / HISIM2_NQS_STATE_SCALE);
        [inversion, bulk, 0., 0.]
    }

    /// Assemble the history-free DAE: F = r, Q = q, and the algebraic
    /// constraint q - qeq - tau*r = 0. Charge-state rows keep their storage
    /// even when the delay crosses zero; there is no division by tau or
    /// derivative of tau*q. All terminal charge is assembled conservatively.
    ///
    /// State coordinates are aggregate inversion and bulk charge divided by
    /// the documented scale, followed by inversion and bulk relaxation current
    /// in amperes. Algebraic residuals are scaled by the charge coordinate scale.
    ///
    /// # Errors
    /// Nonfinite states or nonphysical/nonfinite constitutive coefficients.
    pub fn evaluate(&self, state: [f64; 4]) -> Result<HiSim2NqsPoint, ModelError> {
        let base = &self.instantaneous;
        let mut result = HiSim2NqsPoint {
            current: [0.; 10],
            charge: [0.; 10],
            conductance: [[0.; 10]; 10],
            capacitance: [[0.; 10]; 10],
            body_region: base.body_region,
        };
        result.current[..6].copy_from_slice(&base.current);
        result.charge[..6].copy_from_slice(&base.charge);
        for i in 0..6 {
            result.conductance[i][..6].copy_from_slice(&base.conductance[i]);
            result.capacitance[i][..6].copy_from_slice(&base.capacitance[i]);
        }
        let q = [state[0], state[1]].map(|value| value * HISIM2_NQS_STATE_SCALE);
        let fraction = self.drain_fraction;
        let mut drain_gradient = [0.; 10];
        for (partial, derivative) in drain_gradient.iter_mut().zip(fraction.partials) {
            *partial = q[0] * derivative;
        }
        drain_gradient[6] = fraction.value * HISIM2_NQS_STATE_SCALE;
        let mut source_gradient = drain_gradient.map(|value| -value);
        source_gradient[6] += HISIM2_NQS_STATE_SCALE;
        let mut bulk_gradient = [0.; 10];
        bulk_gradient[7] = HISIM2_NQS_STATE_SCALE;
        for (node, value, gradient) in [
            (0, q[0] * fraction.value, drain_gradient),
            (2, q[0] * (1. - fraction.value), source_gradient),
            (3, q[1], bulk_gradient),
        ] {
            branch(
                &mut result.charge,
                &mut result.capacitance,
                node,
                1,
                value,
                gradient,
            );
        }
        for (index, ((charge, equilibrium), delay)) in q
            .into_iter()
            .zip(self.equilibrium)
            .zip(self.delay)
            .enumerate()
        {
            let row = index + 6;
            let algebraic = index + 8;
            let rate = state[algebraic - 6];
            if delay.value < 0. {
                return Err(ModelError::InvalidPhysicalParameter(
                    "HiSIM2 negative NQS delay",
                ));
            }
            result.current[row] = rate;
            result.charge[row] = charge;
            result.conductance[row][algebraic] = 1.;
            result.capacitance[row][row] = HISIM2_NQS_STATE_SCALE;
            result.current[algebraic] =
                (-delay.value).mul_add(rate, charge - equilibrium.value) / HISIM2_NQS_STATE_SCALE;
            result.conductance[algebraic][row] = 1.;
            result.conductance[algebraic][algebraic] = -delay.value / HISIM2_NQS_STATE_SCALE;
            for i in 0..6 {
                result.conductance[algebraic][i] = (-rate)
                    .mul_add(delay.partials[i], -equilibrium.partials[i])
                    / HISIM2_NQS_STATE_SCALE;
            }
        }

        if !result
            .current
            .into_iter()
            .chain(result.charge)
            .chain(result.conductance.into_iter().flatten())
            .chain(result.capacitance.into_iter().flatten())
            .all(f64::is_finite)
        {
            return Err(ModelError::InvalidPhysicalParameter("HiSIM2 NQS residual"));
        }
        Ok(result)
    }
}
