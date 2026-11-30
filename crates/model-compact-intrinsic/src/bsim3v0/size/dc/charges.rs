//! Native v3.0 quasi-static channel and overlap storage.
use super::{
    Bsim3V0Bias, Bsim3V0ChannelPoint, Bsim3V0InstanceSetup, ChannelState, EXP_THRESHOLD, Jet,
    ModelError,
};
use crate::bsim3_common::charge::{
    abrupt_overlap, channel, depletion, overlap_cv, saturated, smooth_drain,
};
use model_kernel_api::taylor::{GuardPredicate, GuardRecorder, arithmetic::Scalar};
use std::cmp::Ordering;

/// Per-occurrence normalized terminal charge, excluding junction storage.
/// Rows are drain, gate, source, body; columns are VDS, VGS, VBS.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Bsim3V0ChargePoint<S = f64> {
    /// Intrinsic equilibrium terminal charges, before overlap.
    pub intrinsic: [S; 4],
    /// Local voltage partials of intrinsic charges.
    pub intrinsic_jacobian: [[S; 3]; 4],
    /// Gate overlap terminal charges, with the original terminal orientation.
    pub overlap: [S; 4],
    /// Local voltage partials of overlap charges.
    pub overlap_jacobian: [[S; 3]; 4],
    /// Equilibrium mobile channel charge for NQS.
    pub mobile: S,
    /// Local voltage partials of equilibrium mobile charge.
    pub mobile_gradient: [S; 3],
}

fn flatband_drop<S: Scalar>(
    flatband: Jet<S>,
    gate: Jet<S>,
    body: Jet<S>,
    guards: &mut GuardRecorder<'_>,
) -> Jet<S> {
    const DELTA: f64 = 0.02;
    let offset = flatband - gate + body - DELTA;
    let magnitude = if guards.select(
        44,
        GuardPredicate::Greater,
        flatband.value,
        S::constant(0.),
        true,
    ) {
        flatband
    } else {
        -flatband
    };
    let addend = magnitude * (4. * DELTA);
    let root = (offset * offset + addend).sqrt();
    if offset.value.compare(0.) == Some(Ordering::Less) {
        addend * 0.5 / (root - offset)
    } else {
        (offset + root) * 0.5
    }
}

fn conservative<S: Scalar>(drain: Jet<S>, gate: Jet<S>, bulk: Jet<S>) -> [Jet<S>; 4] {
    [drain, gate, -(drain + gate + bulk), bulk]
}

impl Bsim3V0InstanceSetup {
    fn intrinsic_charge<S: Scalar>(
        &self,
        state: &ChannelState<S>,
        guards: &mut GuardRecorder<'_>,
    ) -> ([Jet<S>; 4], Jet<S>) {
        let model = &self.channel_model;
        let xpart = model.xpart;
        if xpart < 0. {
            return ([Jet::constant(0.); 4], Jet::constant(0.));
        }
        let surface = &state.surface;
        let overdrive = &surface.overdrive;
        // v3.0 changes the DC overdrive only in the strict interior of
        // the native exponential regime. Both exterior branches retain DC.
        let cv_overdrive = if guards.select(
            40,
            GuardPredicate::Greater,
            overdrive.normalized.value,
            S::constant(-EXP_THRESHOLD),
            true,
        ) && guards.select(
            41,
            GuardPredicate::Less,
            overdrive.normalized.value,
            S::constant(EXP_THRESHOLD),
            true,
        ) {
            let argument = overdrive.normalized * 2.;
            // Stable softplus, including the native upper interior near exp(68).
            let softplus = if argument.value.compare(0.) == Some(Ordering::Greater) {
                argument + (-argument).exp().ln_1p()
            } else {
                argument.exp().ln_1p()
            };
            overdrive.thermal * 0.5 * softplus
        } else {
            overdrive.dc
        };
        let phi = self.electrostatics.phi;
        let body = if guards.select(
            42,
            GuardPredicate::Less,
            surface.vbseff.value,
            S::constant(0.),
            true,
        ) {
            surface.vbseff
        } else {
            Jet::constant(phi) - surface.phis
        };
        let k1 = self.binned.k1;
        let flatband = surface.threshold - phi - surface.sqrt_phis * k1;
        let abrupt = model.capmod == 1;
        let raw_arg = overdrive.gate - body - flatband;
        let qbase = if abrupt {
            if guards.select(
                43,
                GuardPredicate::Greater,
                raw_arg.value,
                S::constant(0.),
                true,
            ) {
                depletion(raw_arg - cv_overdrive, k1)
            } else {
                raw_arg - cv_overdrive
            }
        } else {
            let drop = flatband_drop(flatband, overdrive.gate, body, guards);
            depletion(raw_arg + drop - cv_overdrive, k1) - drop
        };
        let abulk = state.transport.abulk0 * self.thermal.abulkcvfactor;
        let saturation = cv_overdrive / abulk;
        let [gate, bulk, source, mobile] = if abrupt
            && !guards.select(
                45,
                GuardPredicate::Less,
                state.drain.value,
                saturation.value,
                true,
            ) {
            saturated(cv_overdrive, saturation, xpart)
        } else {
            let drain = if abrupt {
                state.drain
            } else {
                smooth_drain(saturation, state.drain)
            };
            channel(
                cv_overdrive,
                abulk,
                drain,
                if abrupt { 0. } else { 1e-20 },
                xpart,
            )
        };
        let cox_area = model.cox * self.geometry.weff_cv * self.geometry.leff_cv;
        let gate = (gate + qbase) * cox_area;
        let bulk = (bulk - qbase) * cox_area;
        let source = source * cox_area;
        let drain = mobile * cox_area - source;
        let terminals = if state.reverse {
            conservative(source, gate, bulk)
        } else {
            conservative(drain, gate, bulk)
        };
        (terminals, mobile * cox_area)
    }

    fn overlap_charge<S: Scalar>(
        &self,
        bias: Bsim3V0Bias<S>,
        guards: &mut GuardRecorder<'_>,
    ) -> [Jet<S>; 4] {
        let drain = Jet::coordinate(bias.vds, 0);
        let gate = Jet::coordinate(bias.vgs, 1);
        let bulk = Jet::coordinate(bias.vbs, 2);
        let overlap =
            |voltage: Jet<S>, base: f64, edge: f64, site: u16, guards: &mut GuardRecorder<'_>| {
                let extra = self.geometry.weff_cv * edge;
                let (slope, charge) = if self.channel_model.capmod == 1 {
                    abrupt_overlap(voltage.value, base, extra, self.binned.ckappa, site, guards)
                } else {
                    overlap_cv(voltage.value, base, extra, self.binned.ckappa)
                };
                Jet {
                    value: charge,
                    gradient: voltage.gradient.map(|d| d * slope),
                }
            };
        let qgd = overlap(
            gate - drain,
            self.thermal.cgdo,
            self.binned.cgdl,
            46,
            guards,
        );
        let qgs = overlap(gate, self.thermal.cgso, self.binned.cgsl, 47, guards);
        let qgb = (gate - bulk) * self.thermal.cgbo;
        conservative(-qgd, qgd + qgs + qgb, -qgb)
    }

    fn charges_from_state<S: Scalar>(
        &self,
        bias: Bsim3V0Bias<S>,
        state: &ChannelState<S>,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<Bsim3V0ChargePoint<S>, ModelError> {
        let (intrinsic, mobile) = self.intrinsic_charge(state, guards);
        let overlap = self.overlap_charge(bias, guards);
        if !intrinsic
            .into_iter()
            .chain(overlap)
            .chain([mobile])
            .all(Jet::finite)
        {
            return Err(ModelError::InvalidPhysicalParameter("BSIM3v0 charge law"));
        }
        Ok(Bsim3V0ChargePoint {
            intrinsic: intrinsic.map(|q| q.value),
            intrinsic_jacobian: intrinsic.map(|q| q.gradient),
            overlap: overlap.map(|q| q.value),
            overlap_jacobian: overlap.map(|q| q.gradient),
            mobile: mobile.value,
            mobile_gradient: mobile.gradient,
        })
    }

    /// Evaluate conserved equilibrium channel and overlap charges.
    /// # Errors
    /// Invalid bias or nonrepresentable charge or derivative.
    pub fn evaluate_charges<S: Scalar>(
        &self,
        bias: Bsim3V0Bias<S>,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<Bsim3V0ChargePoint<S>, ModelError> {
        let state = self.channel_state(bias, guards)?;
        self.charges_from_state(bias, &state, guards)
    }

    /// Evaluate intrinsic channel current and storage using a single shared
    /// electrostatic/transport calculation and one trace of physical guards.
    /// # Errors
    /// Invalid bias or nonrepresentable current, charge or derivative.
    pub fn evaluate_intrinsic<S: Scalar>(
        &self,
        bias: Bsim3V0Bias<S>,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<(Bsim3V0ChannelPoint<S>, Bsim3V0ChargePoint<S>), ModelError> {
        let state = self.channel_state(bias, guards)?;
        let current = self.channel_current(
            state.drain,
            &state.surface,
            &state.transport,
            state.reverse,
            guards,
        )?;
        let charge = self.charges_from_state(bias, &state, guards)?;
        Ok((current, charge))
    }
}
