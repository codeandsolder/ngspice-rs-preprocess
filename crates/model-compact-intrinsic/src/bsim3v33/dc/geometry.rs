//! Effective channel width, resistance, bulk factors and mobility.
//!
//! Transport partials use effective gate overdrive and effective body
//! voltage as independent coordinates, plus the mode-selected drain voltage.
//! This matches the scalar load's derivative convention and permits exact
//! physical differentiation through the electrostatic coordinate map.

use super::{DcModel, Electrostatics};
use model_kernel_api::taylor::{
    GuardPredicate, GuardRecorder,
    arithmetic::{Lift, Scalar},
};

#[derive(Clone, Copy)]
pub(super) struct TransportGeometry<S> {
    pub(super) weff: S,
    pub(super) dweff_dvg: S,
    pub(super) dweff_dvb: S,
    pub(super) rds: S,
    pub(super) drds_dvg: S,
    pub(super) drds_dvb: S,
    pub(super) abulk0: S,
    pub(super) dabulk0_dvb: S,
    pub(super) abulk: S,
    pub(super) dabulk_dvg: S,
    pub(super) dabulk_dvb: S,
    pub(super) noise_abulk: S,
    pub(super) ueff: S,
    pub(super) dueff_dvg: S,
    pub(super) dueff_dvd: S,
    pub(super) dueff_dvb: S,
}

/// Continue the bulk factor below 0.1, preserving its value and first
/// derivative at the join. The signed branch is part of the constitutive law.
fn bulk_factor<S: Scalar>(
    value: S,
    site: u16,
    active: bool,
    guards: &mut GuardRecorder<'_>,
) -> (S, S) {
    if guards.select(site, GuardPredicate::Less, value, S::constant(0.1), active) {
        let inverse = S::constant(20.).mul_add(-value, S::constant(3.)).recip();
        ((S::constant(0.2) - value) * inverse, inverse * inverse)
    } else {
        (value, S::constant(1.))
    }
}

/// The native KETA and PDIBLCB reciprocal continuation and its local slope.
/// The returned slope is with respect to the input factor, before its body
/// coefficient is applied.
pub(super) fn inverse_body_factor<S: Scalar>(
    value: S,
    site: u16,
    active: bool,
    guards: &mut GuardRecorder<'_>,
) -> (S, S) {
    if guards.select(site, GuardPredicate::Less, value, S::constant(-0.9), active) {
        let inverse = value.offset(0.8).recip();
        (
            S::constant(20.).mul_add(value, S::constant(17.)) * inverse,
            -inverse * inverse,
        )
    } else {
        let inverse = value.offset(1.).recip();
        (inverse, -inverse * inverse)
    }
}

impl<P: Scalar, J> DcModel<'_, P, J> {
    pub(super) fn transport_geometry<S: Scalar + Lift<P>, const PHYSICAL: bool>(
        &self,
        e: &Electrostatics<S>,
        guards: &mut GuardRecorder<'_>,
    ) -> TransportGeometry<S> {
        let p = self.setup;
        let m = self.model;
        let tox = m.values.tox.value;
        let leff = p.leff;
        let Electrostatics {
            vbseff,
            sqrt_phis,
            dsqrt_phis_dvb,
            xdep,
            dxdep_dvb,
            vth,
            dvth_dvd,
            dvth_dvb,
            vgsteff,
            ..
        } = *e;
        // Effective channel width.
        let t9 = sqrt_phis.offset_by(-p.derived.sqrtphi);
        let mut weff = S::constant(2.).mul_add(
            -S::lift(p.binned.dwb).mul_add(t9, vgsteff.scale_by(p.binned.dwg)),
            S::lift(p.weff),
        );
        let mut dweff_dvg = S::lift(P::constant(-2.) * p.binned.dwg);
        let mut dweff_dvb = dsqrt_phis_dvb.scale_by(P::constant(-2.) * p.binned.dwb);
        if guards.select(
            12,
            GuardPredicate::Less,
            weff,
            S::constant(2e-8),
            !p.binned.dwg.is_zero() || !p.binned.dwb.is_zero(),
        ) {
            let inverse = S::constant(2.).mul_add(-weff, S::constant(6e-8)).recip();
            weff = S::constant(2e-8) * (S::constant(4e-8) - weff) * inverse;
            let factor = (inverse * inverse).scale(4e-16);
            dweff_dvg = dweff_dvg * factor;
            dweff_dvb = dweff_dvb * factor;
        }
        // Internal series resistance.
        let t0 = S::lift(p.binned.prwb).mul_add(t9, vgsteff.scale_by(p.binned.prwg));
        let (rds, drds_dvg, drds_dvb) = if guards.select(
            13,
            GuardPredicate::Less,
            t0,
            S::constant(-0.9),
            !p.thermal.rds0.is_zero() && (!p.binned.prwb.is_zero() || !p.binned.prwg.is_zero()),
        ) {
            let inverse = S::constant(20.).mul_add(t0, S::constant(17.)).recip();
            let slope = inverse * inverse;
            (
                S::lift(p.thermal.rds0) * t0.offset(0.8) * inverse,
                S::lift(p.thermal.rds0 * p.binned.prwg) * slope,
                dsqrt_phis_dvb.scale_by(p.thermal.rds0 * p.binned.prwb) * slope,
            )
        } else {
            (
                t0.offset(1.).scale_by(p.thermal.rds0),
                S::lift(p.thermal.rds0 * p.binned.prwg),
                dsqrt_phis_dvb.scale_by(p.thermal.rds0 * p.binned.prwb),
            )
        };
        // Bulk-charge factors, before and after the gate term.
        let t1 = S::lift(P::constant(0.5) * p.derived.k1ox) / sqrt_phis;
        let dt1_dvb = -t1 / sqrt_phis * dsqrt_phis_dvb;
        let t9 = xdep.scale_by(p.binned.xj).sqrt();
        let tmp1 = S::constant(2.).mul_add(t9, S::lift(leff));
        let t5 = S::lift(leff) / tmp1;
        let tmp2a = t5.scale_by(p.binned.a0);
        let tmp4a = p.binned.b0 / (p.weff + p.binned.b1);
        let t2a = tmp2a.offset_by(tmp4a);
        let dt2_dvb = -t9 / tmp1 / xdep * dxdep_dvb;
        let t6 = t5 * t5;
        let t7 = t5 * t6;
        let raw_abulk0 = t1.mul_add(t2a, S::constant(1.));
        let mut dabulk0_dvb = t2a.mul_add(dt1_dvb, t1 * tmp2a * dt2_dvb);
        let t8 = t7.scale_by(p.binned.ags * p.binned.a0);
        let mut dabulk_dvg = -t1 * t8;
        let raw_abulk = dabulk_dvg.mul_add(vgsteff, raw_abulk0);
        let mut dabulk_dvb =
            (t8 * vgsteff).mul_add(-t1.scale(3.).mul_add(dt2_dvb, dt1_dvb), dabulk0_dvb);
        let active =
            !p.derived.k1ox.is_zero() && (!p.binned.a0.is_zero() || !p.binned.b0.is_zero());
        let (mut abulk0, slope0) = bulk_factor(raw_abulk0, 14, active, guards);
        let (mut abulk, slope) = bulk_factor(raw_abulk, 15, active, guards);
        dabulk0_dvb = dabulk0_dvb * slope0;
        dabulk_dvb = dabulk_dvb * slope;
        if PHYSICAL || m.revision() != crate::Bsim3Revision::V32(crate::bsim3v32::Revision::V320) {
            dabulk_dvg = dabulk_dvg * slope;
        }
        let noise_abulk = abulk;
        let (t0k, body_slope) = inverse_body_factor(
            vbseff.scale_by(p.binned.keta),
            16,
            !p.binned.keta.is_zero(),
            guards,
        );
        let dt0_dvb = body_slope.scale_by(p.binned.keta);
        dabulk_dvg = dabulk_dvg * t0k;
        dabulk_dvb = abulk.mul_add(dt0_dvb, dabulk_dvb * t0k);
        dabulk0_dvb = abulk0.mul_add(dt0_dvb, dabulk0_dvb * t0k);
        abulk = abulk * t0k;
        abulk0 = abulk0 * t0k;

        // The three native mobility selectors share the same continuation.
        let (t5m, mut denomi_dvg, mut denomi_dvd, mut denomi_dvb) = match m.values.mobmod.value {
            1 => {
                let t0 = vgsteff + vth + vth;
                let t2 = S::lift(p.binned.uc).mul_add(vbseff, S::lift(p.binned.ua));
                let t3 = t0 / S::lift(tox);
                let t5m = t3 * S::lift(p.binned.ub).mul_add(t3, t2);
                let denomi_dvg =
                    S::lift(P::constant(2.) * p.binned.ub).mul_add(t3, t2) / S::lift(tox);
                (
                    t5m,
                    denomi_dvg,
                    denomi_dvg.scale(2.) * dvth_dvd,
                    S::lift(p.binned.uc).mul_add(t3, denomi_dvg.scale(2.) * dvth_dvb),
                )
            }
            2 => {
                let t2 = S::lift(p.binned.uc).mul_add(vbseff, S::lift(p.binned.ua));
                let t5m =
                    vgsteff / S::lift(tox) * (t2 + vgsteff.scale_by(p.binned.ub) / S::lift(tox));
                let denomi_dvg = (t2
                    + vgsteff.scale_by(P::constant(2.) * p.binned.ub) / S::lift(tox))
                    / S::lift(tox);
                (
                    t5m,
                    denomi_dvg,
                    S::constant(0.),
                    vgsteff.scale_by(p.binned.uc) / S::lift(tox),
                )
            }
            _ => {
                let t0 = vgsteff + vth + vth;
                let t2 = S::lift(p.binned.uc).mul_add(vbseff, S::constant(1.));
                let t3 = t0 / S::lift(tox);
                let t4 = t3 * S::lift(p.binned.ub).mul_add(t3, S::lift(p.binned.ua));
                let t5m = t4 * t2;
                let denomi_dvg =
                    S::lift(P::constant(2.) * p.binned.ub).mul_add(t3, S::lift(p.binned.ua)) * t2
                        / S::lift(tox);
                (
                    t5m,
                    denomi_dvg,
                    denomi_dvg.scale(2.) * dvth_dvd,
                    S::lift(p.binned.uc).mul_add(t4, denomi_dvg.scale(2.) * dvth_dvb),
                )
            }
        };
        let denomi = if guards.select(
            17,
            GuardPredicate::Less,
            t5m,
            S::constant(-0.8),
            !p.binned.ua.is_zero() || !p.binned.ub.is_zero() || !p.binned.uc.is_zero(),
        ) {
            let inverse = S::constant(10.).mul_add(t5m, S::constant(7.)).recip();
            let slope = inverse * inverse;
            denomi_dvg = denomi_dvg * slope;
            denomi_dvd = denomi_dvd * slope;
            denomi_dvb = denomi_dvb * slope;
            t5m.offset(0.6) * inverse
        } else {
            t5m.offset(1.)
        };
        let ueff = S::lift(p.u0temp) / denomi;
        let slope = -ueff / denomi;
        TransportGeometry {
            weff,
            dweff_dvg,
            dweff_dvb,
            rds,
            drds_dvg,
            drds_dvb,
            abulk0,
            dabulk0_dvb,
            abulk,
            dabulk_dvg,
            dabulk_dvb,
            noise_abulk,
            ueff,
            dueff_dvg: slope * denomi_dvg,
            dueff_dvd: slope * denomi_dvd,
            dueff_dvb: slope * denomi_dvb,
        }
    }
}
