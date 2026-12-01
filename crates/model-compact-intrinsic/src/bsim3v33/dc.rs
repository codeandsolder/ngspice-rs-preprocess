// BSIM3v3.3.0 numerical extraction from codeandsolder/ngspice-rs-fast
// revision 439ea0903380e7f5e2a651653f595150bad61e9e. See package LICENSE.
//! BSIM3v3.3 DC evaluation, a port of the bias-dependent part of `b3ld.c`.
//!
//! This is the physics core only: it takes terminal voltages and returns the
//! DC currents, conductances and observables C stores on the instance. It does
//! not limit voltages (`DEVfetlim`, `DEVpnjlim`, `DEVlimvds`), bypass points or
//! assemble matrix stamps — those belong to the solver loop and the device
//! implementation. Charges (`capMod`), NQS, AC and noise are not evaluated.
#![expect(
    clippy::similar_names,
    reason = "C-translated equation symbols keep their original distinct names for source-level audit"
)]
#![expect(
    clippy::float_cmp,
    reason = "C device branches compare floating-point values exactly, including nonfinite cases"
)]
#![expect(
    clippy::too_many_lines,
    reason = "a complete translated C numerical routine remains contiguous for equation parity review"
)]

use super::defaults::ModelDefaults;
use super::setup::InstanceSetup;
use super::temperature::TemperatureModel;
use super::{Error, Result};
use model_kernel_api::taylor::{
    GuardPredicate, GuardRecorder,
    arithmetic::{Lift, Scalar},
};
use std::cmp::Ordering;

mod electrostatics;
mod geometry;
use electrostatics::Electrostatics;
use geometry::TransportGeometry;

const EXP_THRESHOLD: f64 = 34.0;
const MIN_EXP: f64 = 1.713_908_431e-15;
const MAX_EXP: f64 = 5.834_617_425e14;
const EPS_SI: f64 = 1.035_94e-10;
const CHARGE_Q: f64 = 1.602_19e-19;

/// Scale times softplus(voltage/scale), with its local voltage and scale
/// partials. The positive-side identity retains the small nonlinear tail
/// without cancellation between the large exponential and logarithm series.
pub(super) fn scaled_softplus<S: Scalar>(voltage: S, scale: S) -> (S, S, S) {
    let normalized = voltage / scale;
    let magnitude = normalized.abs();
    let tail = (-magnitude).exp();
    let log_tail = tail.ln_1p();
    let denominator = tail.offset(1.);
    let (value, voltage_slope) = if normalized.compare(0.) == Some(Ordering::Less) {
        (scale * log_tail, tail / denominator)
    } else {
        (scale.mul_add(log_tail, voltage), denominator.recip())
    };
    (
        value,
        voltage_slope,
        magnitude * tail / denominator + log_tail,
    )
}

/// Terminal bias applied to the intrinsic device (the `dNodePrime`/
/// `sNodePrime` reference C uses), already multiplied by the model polarity.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Bias<S = f64> {
    /// Body-source voltage.
    pub vbs: S,
    /// Gate-source voltage.
    pub vgs: S,
    /// Drain-source voltage.
    pub vds: S,
}

/// Bias-dependent intermediates `b3ld.c` computes before the charge block and
/// the charge preamble (`b3acld.c`/`b3ld.c` C-V) reuses.
///
/// They are carried out of the DC evaluation rather than recomputed so the
/// charge model sees exactly the values (and rounding) C's single pass used.
/// Derivatives are with respect to the polarity-scaled device bias.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CvIntermediates<S = f64> {
    /// Thermal voltage (C `model->BSIM3vtm`).
    pub vtm: S,
    /// Oxide capacitance per area (C `model->BSIM3cox`).
    pub cox: S,
    /// Oxide thickness in metres (C `model->BSIM3tox`).
    pub tox: S,
    /// Surface potential parameter (C `pParam->BSIM3phi`).
    pub phi: S,
    /// Effective gate-source voltage after poly depletion.
    pub vgs_eff: S,
    /// Its gate derivative.
    pub d_vgs_eff_dvg: S,
    /// Threshold voltage.
    pub vth: S,
    /// Its drain derivative.
    pub d_vth_dvd: S,
    /// Its body derivative.
    pub d_vth_dvb: S,
    /// `vgs_eff - vth`, before the subthreshold smoothing.
    pub vgst: S,
    /// Smoothed body-source voltage.
    pub vbseff: S,
    /// Its body derivative.
    pub d_vbseff_dvb: S,
    /// Surface potential at `vbseff` (C `Phis`).
    pub phis: S,
    /// Its body derivative (C `dPhis_dVb`).
    pub d_phis_dvb: S,
    /// Square root of the surface potential (C `sqrtPhis`).
    pub sqrt_phis: S,
    /// C `dsqrtPhis_dVb`.
    pub d_sqrt_phis_dvb: S,
    /// Bulk-charge factor before the mobility gate term.
    pub abulk0: S,
    /// Its body derivative.
    pub d_abulk0_dvb: S,
    /// Subthreshold slope factor.
    pub n: S,
    /// Its drain derivative.
    pub d_n_dvd: S,
    /// Its body derivative.
    pub d_n_dvb: S,
    /// Smoothed gate overdrive used by the DC current.
    pub vgsteff: S,
    /// Its gate derivative.
    pub d_vgsteff_dvg: S,
    /// Its drain derivative.
    pub d_vgsteff_dvd: S,
    /// Its body derivative.
    pub d_vgsteff_dvb: S,
}

/// DC currents, conductances and observables from one `b3ld.c` evaluation.
///
/// Currents are the C instance values (`here->BSIM3cd`, `cbs`, ...) before the
/// multiplicity multiplier, which `*ask.c` applies separately.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DcEvaluation<S = f64> {
    /// Drain current (C `here->BSIM3cd`).
    pub ids: S,
    /// Transconductance (C `here->BSIM3gm`).
    pub gm: S,
    /// Output conductance (C `here->BSIM3gds`).
    pub gds: S,
    /// Body transconductance (C `here->BSIM3gmbs`).
    pub gmbs: S,
    /// Substrate current (C `here->BSIM3csub`).
    pub isub: S,
    /// Substrate-current derivatives (C `gbgs`, `gbds`, `gbbs`).
    pub gbgs: S,
    /// Substrate-current drain derivative.
    pub gbds: S,
    /// Substrate-current body derivative.
    pub gbbs: S,
    /// Source junction current (C `here->BSIM3cbs`).
    pub cbs: S,
    /// Drain junction current (C `here->BSIM3cbd`).
    pub cbd: S,
    /// Source junction conductance, including gmin.
    pub gbs: S,
    /// Drain junction conductance, including gmin.
    pub gbd: S,
    /// Source-body voltage used, after mode selection.
    pub vbs: S,
    /// Drain-body voltage computed as `vbs - vds`.
    pub vbd: S,
    /// Gate-source voltage used, after mode selection.
    pub vgs: S,
    /// Drain-source voltage used, after mode selection.
    pub vds: S,
    /// Normal (+1) or inverse (-1) mode.
    pub mode: i8,
    /// Threshold voltage reported by `@m1[vth]` (C `here->BSIM3von`).
    pub von: S,
    /// Effective gate overdrive.
    pub vgsteff: S,
    /// Effective drain voltage.
    pub vdseff: S,
    /// Saturation voltage.
    pub vdsat: S,
    /// Bulk-charge factor.
    pub abulk: S,
    /// Bulk-charge factor cached by the native noise law before KETA scaling.
    pub noise_abulk: S,
    /// Effective mobility.
    pub ueff: S,
    /// Series resistance used.
    pub rds: S,
    /// DC inversion charge, before charge-mode-specific corrections.
    pub dc_inversion_charge: S,
    /// C `here->BSIM3thetavth`.
    pub thetavth: S,
    /// C `here->BSIM3AbovVgst2Vtm`.
    pub abulk_over_vgst2vtm: S,
    /// Intermediates the charge model (`b3ld.c` C-V) reads back.
    pub cv: CvIntermediates<S>,
}

/// Channel revision policy, separate from the model-card schema.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum ChannelRevision {
    V31,
    Later(crate::Bsim3Revision),
}

impl ChannelRevision {
    const fn historical_newton(self) -> bool {
        matches!(
            self,
            Self::V31 | Self::Later(crate::Bsim3Revision::V32(crate::bsim3v32::Revision::V320))
        )
    }
}

/// Only the electrostatic quantities required by the shared transport law.
#[derive(Clone, Copy, Debug)]
struct ChannelElectrostatics<P> {
    phi: P,
    phis3: P,
    sqrtphi: P,
    xdep0: P,
    vbi: P,
    litl: P,
    cdep0: P,
    vbsc: P,
    theta0vb0: P,
    thetarout: P,
    k1ox: P,
    k2ox: P,
}

#[derive(Clone, Copy, Debug)]
struct ChannelSize<'a, P> {
    binned: &'a super::setup::BinnedParameters<P>,
    thermal: &'a super::setup::ThermalParameters<P>,
    derived: ChannelElectrostatics<P>,
    leff: P,
    weff: P,
    polarity: i8,
    vth0: P,
    vfb: P,
    u0temp: P,
}

/// Common BSIM3 transport evaluator. Each revision supplies its own
/// checked model/size state, never another revision's prepared instance.
#[derive(Debug, Clone, Copy)]
pub struct DcModel<'a, P = f64> {
    setup: ChannelSize<'a, P>,
    temperature: &'a TemperatureModel<P>,
    oxide_capacitance: P,
    tox: P,
    mobmod: i32,
    revision: ChannelRevision,
}

impl<'a, P: Scalar> DcModel<'a, P> {
    pub(super) const fn new<J>(
        model: &ModelDefaults<P>,
        temperature: &'a TemperatureModel<P>,
        setup: &'a InstanceSetup<P, J>,
    ) -> Self {
        Self {
            setup: ChannelSize {
                binned: &setup.binned,
                thermal: &setup.thermal,
                derived: ChannelElectrostatics {
                    phi: setup.derived.phi,
                    phis3: setup.derived.phis3,
                    sqrtphi: setup.derived.sqrtphi,
                    xdep0: setup.derived.xdep0,
                    vbi: setup.derived.vbi,
                    litl: setup.derived.litl,
                    cdep0: setup.derived.cdep0,
                    vbsc: setup.derived.vbsc,
                    theta0vb0: setup.derived.theta0vb0,
                    thetarout: setup.derived.thetarout,
                    k1ox: setup.derived.k1ox,
                    k2ox: setup.derived.k2ox,
                },
                leff: setup.leff,
                weff: setup.weff,
                polarity: setup.polarity,
                vth0: setup.vth0,
                vfb: setup.vfb,
                u0temp: setup.u0temp,
            },
            temperature,
            oxide_capacitance: model.oxide_capacitance,
            tox: model.values.tox.value,
            mobmod: model.values.mobmod.value,
            revision: ChannelRevision::Later(model.revision()),
        }
    }
}

impl<'a> DcModel<'a> {
    pub(crate) const fn v31(
        model: &crate::bsim3v31::ModelDefaults,
        temperature: &'a TemperatureModel,
        adjusted: &'a super::setup::AdjustedSize,
        electrostatics: &super::setup::Electrostatics,
    ) -> Self {
        let binned = &adjusted.binned;
        Self {
            setup: ChannelSize {
                binned,
                thermal: &adjusted.thermal,
                derived: ChannelElectrostatics {
                    phi: electrostatics.phi,
                    phis3: electrostatics.phis3,
                    sqrtphi: electrostatics.sqrt_phi,
                    xdep0: electrostatics.xdep0,
                    vbi: electrostatics.vbi,
                    litl: electrostatics.litl,
                    cdep0: electrostatics.cdep0,
                    vbsc: electrostatics.vbsc,
                    theta0vb0: electrostatics.theta0vb0,
                    thetarout: electrostatics.thetarout,
                    k1ox: binned.k1,
                    k2ox: binned.k2,
                },
                leff: adjusted.geometry.leff,
                weff: adjusted.geometry.weff,
                polarity: match model.polarity {
                    crate::MosPolarity::Nmos => 1,
                    crate::MosPolarity::Pmos => -1,
                },
                vth0: binned.vth0,
                vfb: binned.vfb,
                u0temp: adjusted.thermal.u0temp,
            },
            temperature,
            oxide_capacitance: model.oxide_capacitance,
            tox: model.values.tox.value,
            mobmod: model.values.mobmod.value,
            revision: ChannelRevision::V31,
        }
    }
}

/// Bias-dependent body electrostatics. Slopes with respect to the effective
/// body potential stay distinct from the smoothing derivative. Both the
/// scalar C-style load and the physical differential load consume this law.
#[derive(Clone, Copy)]
struct BodySurface<S> {
    vbseff: S,
    dvbseff_dvb: S,
    phis: S,
    dphis_dvb: S,
    sqrt_phis: S,
    dsqrt_phis_dvb: S,
}

fn body_surface<S: Scalar + Lift<P>, P: Scalar>(
    vbs: S,
    vbsc: P,
    phi: P,
    phis3: P,
    guards: &mut GuardRecorder<'_>,
) -> BodySurface<S> {
    let t0 = vbs.offset_by(-vbsc).offset(-0.001);
    let t1 = S::constant(0.004).mul_add(S::lift(-vbsc), t0 * t0).sqrt();
    // The reference clamps the smoothed potential to the applied body
    // voltage. At a constant zero bias take the forward derivative; a
    // nonconstant zero germ selects its actual right-hand branch.
    let (vbseff, dvbseff_dvb) =
        if guards.select(1, GuardPredicate::Less, vbs, S::constant(0.), true) {
            let conjugate = t1 + vbs.offset_by(-vbsc).offset(0.001);
            let value = if t0.compare(0.) == Some(Ordering::Less) {
                S::lift(vbsc) + t0.midpoint(t1)
            } else {
                vbs - vbs.scale(0.002) / conjugate
            };
            (value, S::constant(1.).midpoint(t0 / t1))
        } else {
            (vbs, S::constant(1.))
        };
    let (phis, dphis_dvb, sqrt_phis, dsqrt_phis_dvb) =
        if guards.select(2, GuardPredicate::Greater, vbseff, S::constant(0.), true) {
            let t0 = S::lift(phi) / (S::lift(phi) + vbseff);
            let sqrt_phis = S::lift(phis3) / S::constant(0.5).mul_add(vbseff, S::lift(phi));
            (
                t0.scale_by(phi),
                -t0 * t0,
                sqrt_phis,
                sqrt_phis.scale(-0.5) * sqrt_phis / S::lift(phis3),
            )
        } else {
            let phis = S::lift(phi) - vbseff;
            let root = phis.sqrt();
            (phis, S::constant(-1.), root, S::constant(-0.5) / root)
        };
    BodySurface {
        vbseff,
        dvbseff_dvb,
        phis,
        dphis_dvb,
        sqrt_phis,
        dsqrt_phis_dvb,
    }
}

impl<P: Scalar> DcModel<'_, P> {
    /// Shared point and exact differential-series law. PHYSICAL selects
    /// the physical one-sided derivative at joins where the native C load
    /// uses a special Newton convention. The constitutive values are shared.
    pub(crate) fn evaluate_law<S: Scalar + Lift<P>, const PHYSICAL: bool>(
        &self,
        bias: Bias<S>,
        gmin: f64,
        [drain, source]: [crate::MosJunctionPoint<S>; 2],
        guards: &mut GuardRecorder<'_>,
    ) -> Result<DcEvaluation<S>> {
        let c = S::constant;
        let p = self.setup;
        let t = self.temperature;
        let cox = self.oxide_capacitance;
        let tox = self.tox;
        let vtm = t.vtm;

        let gbs = source.conductance_s + c(gmin);
        let gbd = drain.conductance_s + c(gmin);
        let cbs = c(gmin).mul_add(bias.vbs, source.current_a);
        let cbd = c(gmin).mul_add(bias.vbs - bias.vds, drain.current_a);

        // Normal versus inverse mode. The inverse case mirrors gate/drain.
        let (mode, vds, vgs, vbs) =
            if guards.select(18, GuardPredicate::Less, bias.vds, c(0.), true) {
                (-1, -bias.vds, bias.vgs - bias.vds, bias.vbs - bias.vds)
            } else {
                (1, bias.vds, bias.vgs, bias.vbs)
            };

        let phi = p.derived.phi;
        let leff = p.leff;
        // A doping-range switch is not a continuous poly-depletion law
        // at an already inverted gate. Reject a germ entering that law
        // rather than return the zero derivative of the disabled branch.
        let ngate = p.binned.ngate;
        if ngate.degree() != 0
            && ((ngate.value() == 1e18 && ngate.compare(1e18) == Some(Ordering::Greater))
                || (ngate.value() == 1e25 && ngate.compare(1e25) == Some(Ordering::Less)))
            && vgs.value() > (p.vfb + phi).value()
        {
            return Err(Error::Domain(
                "BSIM3 NGATE sensitivity enters a discontinuous poly-depletion law".into(),
            ));
        }
        let electrostatics = self.electrostatics::<S, PHYSICAL>(Bias { vbs, vgs, vds }, guards);
        let TransportGeometry {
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
            dueff_dvg,
            dueff_dvd,
            dueff_dvb,
        } = self.transport_geometry::<S, PHYSICAL>(&electrostatics, guards);
        let Electrostatics {
            vbseff,
            dvbseff_dvb,
            phis,
            dphis_dvb,
            sqrt_phis,
            dsqrt_phis_dvb,
            thetavth,
            vth,
            dvth_dvb,
            dvth_dvd,
            n,
            dn_dvb,
            dn_dvd,
            vgs_eff,
            dvgseff_dvg,
            vgst,
            vgsteff,
            dvgsteff_dvg,
            dvgsteff_dvd,
            dvgsteff_dvb,
            ..
        } = electrostatics;
        let von = vth;

        // Saturation drain voltage.
        let wvcox = weff * S::lift(p.thermal.vsattemp) * S::lift(cox);
        let wvcoxrds = wvcox * rds;
        let esat = S::lift(P::constant(2.) * p.thermal.vsattemp) / ueff;
        let esatl = esat * S::lift(leff);
        let t0e = -esatl / ueff;
        let desatl_dvg = t0e * dueff_dvg;
        let desatl_dvd = t0e * dueff_dvd;
        let desatl_dvb = t0e * dueff_dvb;

        let a1v = S::lift(p.binned.a1);
        let a2v = S::lift(p.binned.a2);
        let (lambda, dlambda_dvg) = if a1v.is_zero() {
            (a2v, c(0.0))
        } else if a1v.compare(0.) == Some(Ordering::Greater) {
            let t0 = c(1.0) - a2v;
            let t1 = a1v.mul_add(-vgsteff, t0) - c(0.0001);
            let t2 = c(0.0004).mul_add(t0, t1 * t1).sqrt();
            (
                a2v + t0 - t1.midpoint(t2),
                c(0.5) * a1v * (c(1.0) + t1 / t2),
            )
        } else {
            let t1 = a1v.mul_add(vgsteff, a2v) - c(0.0001);
            let t2 = c(0.0004).mul_add(a2v, t1 * t1).sqrt();
            (t1.midpoint(t2), c(0.5) * a1v * (c(1.0) + t1 / t2))
        };

        let vgst2vtm = c(2.0).mul_add(S::lift(vtm), vgsteff);
        let abulk_over_vgst2vtm = abulk / vgst2vtm;
        // Differentiate the product W*VSAT*COX*RDS directly. The
        // logarithmic derivative dRDS/RDS is singular at zero resistance,
        // although every place that uses it multiplies by this product.
        let (dwvcoxrds_dvg, dwvcoxrds_dvb) = if rds.compare(0.) == Some(Ordering::Greater) {
            (
                wvcox.mul_add(drds_dvg, wvcoxrds * (dweff_dvg / weff)),
                wvcox.mul_add(drds_dvb, wvcoxrds * (dweff_dvb / weff)),
            )
        } else {
            (wvcoxrds * (dweff_dvg / weff), wvcoxrds * (dweff_dvb / weff))
        };

        let (vdsat, dvdsat_dvg, dvdsat_dvd, dvdsat_dvb, tmp1v);
        let simple = if PHYSICAL {
            p.thermal.rds0.is_zero() && p.binned.a1.is_zero() && p.binned.a2.offset(-1.).is_zero()
        } else {
            rds.is_zero() && lambda.value() == 1.
        };
        if simple {
            let t0 = c(1.0) / abulk.mul_add(esatl, vgst2vtm);
            tmp1v = c(0.0);
            let t1v = t0 * t0;
            let t2 = vgst2vtm * t0;
            let t3 = esatl * vgst2vtm;
            vdsat = t3 * t0;
            let dt0_dvg = -(esatl.mul_add(dabulk_dvg, abulk * desatl_dvg) + c(1.0)) * t1v;
            let dt0_dvd = -(abulk * desatl_dvd) * t1v;
            let dt0_dvb = -dabulk_dvb.mul_add(esatl, abulk * desatl_dvb) * t1v;
            dvdsat_dvg = esatl.mul_add(t0, t2.mul_add(desatl_dvg, t3 * dt0_dvg));
            dvdsat_dvd = t2.mul_add(desatl_dvd, t3 * dt0_dvd);
            dvdsat_dvb = t2.mul_add(desatl_dvb, t3 * dt0_dvb);
        } else {
            tmp1v = dlambda_dvg / (lambda * lambda);
            let t9 = abulk * wvcoxrds;
            let t7 = vgst2vtm * t9;
            let t6 = vgst2vtm * wvcoxrds;
            let t0 = c(2.0) * abulk * (t9 - c(1.0) + c(1.0) / lambda);
            let dt0_dvg = c(2.0)
                * (c(2.0).mul_add(t9, c(1.0) / lambda) - c(1.0)).mul_add(
                    dabulk_dvg,
                    abulk.mul_add(-tmp1v, abulk * abulk * dwvcoxrds_dvg),
                );
            let dt0_dvb = c(2.0)
                * Scalar::mul_add(
                    c(1.0) / lambda - c(1.0),
                    dabulk_dvb,
                    (c(2.0) * t9).mul_add(dabulk_dvb, abulk * abulk * dwvcoxrds_dvb),
                );
            let t1v = c(3.0).mul_add(
                t7,
                abulk.mul_add(esatl, vgst2vtm * (c(2.0) / lambda - c(1.0))),
            );
            let dt1_dvg = c(3.0).mul_add(
                t6.mul_add(dabulk_dvg, (vgst2vtm * abulk).mul_add(dwvcoxrds_dvg, t9)),
                esatl.mul_add(
                    dabulk_dvg,
                    abulk.mul_add(
                        desatl_dvg,
                        (c(2.0) * vgst2vtm).mul_add(-tmp1v, c(2.0) / lambda - c(1.0)),
                    ),
                ),
            );
            let dt1_dvb = c(3.0).mul_add(
                (vgst2vtm * abulk).mul_add(dwvcoxrds_dvb, t6 * dabulk_dvb),
                esatl.mul_add(dabulk_dvb, abulk * desatl_dvb),
            );
            let dt1_dvd = abulk * desatl_dvd;
            let t2v = vgst2vtm * c(2.0).mul_add(t6, esatl);
            let dt2_dvg = (c(2.0) * vgst2vtm * vgst2vtm).mul_add(
                dwvcoxrds_dvg,
                c(4.0).mul_add(t6, vgst2vtm.mul_add(desatl_dvg, esatl)),
            );
            let dt2_dvb = vgst2vtm * (c(2.0) * vgst2vtm).mul_add(dwvcoxrds_dvb, desatl_dvb);
            let dt2_dvd = vgst2vtm * desatl_dvd;
            // The common stable saturation root also covers the linear limit.
            let (root, t3) = crate::bsim3_common::saturation_root(t0, t1v, t2v);
            vdsat = root;
            let half_square = c(0.5) * vdsat * vdsat;
            dvdsat_dvg = dt0_dvg.mul_add(half_square, dt1_dvg.mul_add(-vdsat, dt2_dvg)) / t3;
            dvdsat_dvb = dt0_dvb.mul_add(half_square, dt1_dvb.mul_add(-vdsat, dt2_dvb)) / t3;
            dvdsat_dvd = dt1_dvd.mul_add(-vdsat, dt2_dvd) / t3;
        }

        // Effective drain voltage.
        let (mut vdseff, dvdseff_dvg, dvdseff_dvd, dvdseff_dvb, physical_diff) =
            if PHYSICAL && p.binned.delta.is_zero() {
                if guards.select(19, GuardPredicate::Less, vds, vdsat, true) {
                    (vds, c(0.), c(1.), c(0.), c(0.))
                } else {
                    (vdsat, dvdsat_dvg, dvdsat_dvd, dvdsat_dvb, vds - vdsat)
                }
            } else if PHYSICAL && vdsat.value() > 0. && p.binned.delta.value() > 0. {
                // The two positive roots describe complementary voltage drops.
                // Rationalize the smaller drop, and differentiate the quadratic
                // implicitly instead of subtracting nearly equal partials.
                let delta = S::lift(p.binned.delta);
                let offset = vdsat - vds + delta;
                let root = (c(4.) * delta).mul_add(vds, offset * offset).sqrt();
                let diff = if offset.value() >= 0. {
                    c(2.) * delta * vds / (root + offset)
                } else {
                    (root - offset) * c(0.5)
                };
                let effective = c(2.) * vdsat * vds / (vdsat + vds + delta + root);
                let sat_offset = vdsat - vds - delta;
                let sat_diff = if sat_offset.value() < 0. {
                    c(2.) * delta * vdsat / (root - sat_offset)
                } else {
                    (root + sat_offset) * c(0.5)
                };
                (
                    effective,
                    diff * dvdsat_dvg / root,
                    diff.mul_add(dvdsat_dvd, sat_diff) / root,
                    diff * dvdsat_dvb / root,
                    diff,
                )
            } else {
                let delta = S::lift(p.binned.delta);
                let t1d = vdsat - vds - delta;
                let dt1_dvg = dvdsat_dvg;
                let dt1_dvd = dvdsat_dvd - c(1.0);
                let dt1_dvb = dvdsat_dvb;
                let t2d = (c(4.0) * delta).mul_add(vdsat, t1d * t1d).sqrt();
                let t0d = t1d / t2d;
                let t3d = c(2.0) * delta / t2d;
                let dt2_dvg = t3d.mul_add(dvdsat_dvg, t0d * dt1_dvg);
                let dt2_dvd = t3d.mul_add(dvdsat_dvd, t0d * dt1_dvd);
                let dt2_dvb = t3d.mul_add(dvdsat_dvb, t0d * dt1_dvb);
                let (vdseff, dvdseff_dvg, dvdseff_dvb) =
                    if vds.is_zero() && (PHYSICAL || !self.revision.historical_newton()) {
                        (c(0.0), c(0.0), c(0.0))
                    } else {
                        (
                            // Conjugate of vdsat - (t1d + t2d)/2. This retains
                            // first-order dependence on vds even far below an ulp
                            // of vdsat, in the physical positive-root region.
                            if vdsat.compare(0.) == Some(Ordering::Greater)
                                && p.binned.delta.value() >= 0.
                            {
                                vds * (c(2.0) * (vdsat / (vdsat + vds + delta + t2d)))
                            } else {
                                vdsat - t1d.midpoint(t2d)
                            },
                            dvdsat_dvg - dt1_dvg.midpoint(dt2_dvg),
                            dvdsat_dvb - dt1_dvb.midpoint(dt2_dvb),
                        )
                    };
                let dvdseff_dvd = dvdsat_dvd - dt1_dvd.midpoint(dt2_dvd);

                (vdseff, dvdseff_dvg, dvdseff_dvd, dvdseff_dvb, vds - vdseff)
            };

        // Early voltage: saturation, CLM and DIBL components.
        let tmp4v = c(1.0) - c(0.5) * abulk * vdsat / vgst2vtm;
        let t9v = wvcoxrds * vgsteff;
        let t8v = t9v / vgst2vtm;
        let t0v = (c(2.0) * t9v).mul_add(tmp4v, esatl + vdsat);
        let t7v = c(2.0) * wvcoxrds * tmp4v;
        let dt0_dvg = t8v.mul_add(
            -Scalar::mul_add(
                vdsat,
                dabulk_dvg,
                abulk.mul_add(dvdsat_dvg, -(abulk * vdsat / vgst2vtm)),
            ),
            (c(2.0) * tmp4v * vgsteff).mul_add(dwvcoxrds_dvg, t7v + desatl_dvg + dvdsat_dvg),
        );
        let dt0_dvb = t8v.mul_add(
            -abulk.mul_add(dvdsat_dvb, dabulk_dvb * vdsat),
            (c(2.0) * tmp4v * vgsteff).mul_add(dwvcoxrds_dvb, desatl_dvb + dvdsat_dvb),
        );
        let dt0_dvd = (t8v * abulk).mul_add(-dvdsat_dvd, desatl_dvd + dvdsat_dvd);
        let t9e = wvcoxrds * abulk;
        let t1e = c(2.0) / lambda - c(1.0) + t9e;
        let dt1_dvg = abulk.mul_add(dwvcoxrds_dvg, wvcoxrds.mul_add(dabulk_dvg, -c(2.0) * tmp1v));
        let dt1_dvb = abulk.mul_add(dwvcoxrds_dvb, dabulk_dvb * wvcoxrds);
        let vasat = t0v / t1e;
        let dvasat_dvg = vasat.mul_add(-dt1_dvg, dt0_dvg) / t1e;
        let dvasat_dvb = vasat.mul_add(-dt1_dvb, dt0_dvb) / t1e;
        let dvasat_dvd = dt0_dvd / t1e;
        // For nonnegative mode-selected VDS and DELTA the exact
        // smoothed law is <= VDS; this clamp corrects roundoff, not a
        // distinct physical constitutive surface. Retain the germ's
        // higher coefficients if the rounded constant exceeds VDS.
        if vdseff.value() > vds.value() {
            vdseff = if PHYSICAL {
                vdseff.with_value(vds.value())
            } else {
                vds
            };
        }
        let diff_vds = if PHYSICAL {
            physical_diff
        } else {
            vds - vdseff
        };

        // The native disabled early-voltage terms use a finite MAX_EXP
        // sentinel, not the infinite positive-side limit of the enabled
        // law. A nonzero channel drop makes that switch discontinuous.
        if diff_vds.value() > 0.
            && [p.binned.pclm, p.derived.thetarout, p.binned.pscbe2]
                .iter()
                .any(|v| v.value() == 0. && v.compare(0.) == Some(Ordering::Greater))
        {
            return Err(Error::Domain(
                "BSIM3 sensitivity activates a discontinuous early-voltage term".into(),
            ));
        }

        let (vaclm, dvaclm_dvg, dvaclm_dvd, dvaclm_dvb) = if p.binned.pclm.value() > 0.
            && guards.select(20, GuardPredicate::Greater, diff_vds, c(1e-10), true)
        {
            let t0 = c(1.0) / (S::lift(p.binned.pclm) * abulk * S::lift(p.derived.litl));
            let dt0_dvb = -t0 / abulk * dabulk_dvb;
            let dt0_dvg = -t0 / abulk * dabulk_dvg;
            let t2 = vgsteff / esatl;
            let t1 = S::lift(leff) * (abulk + t2);
            let dt1_dvg = S::lift(leff) * (t2.mul_add(-desatl_dvg, c(1.0)) / esatl + dabulk_dvg);
            let dt1_dvb = S::lift(leff) * (dabulk_dvb - t2 * desatl_dvb / esatl);
            // The LEFF factor in d(leff * t2)/dVd cancels the
            // length in EsatL; this is also the native C expression.
            let dt1_dvd = -t2 * desatl_dvd / esat;
            let t9 = t0 * t1;
            let vaclm = t9 * diff_vds;
            (
                vaclm,
                (t1 * diff_vds).mul_add(dt0_dvg, t9.mul_add(-dvdseff_dvg, t0 * dt1_dvg * diff_vds)),
                t9.mul_add(c(1.0) - dvdseff_dvd, t0 * dt1_dvd * diff_vds),
                t9.mul_add(-dvdseff_dvb, t0.mul_add(dt1_dvb, dt0_dvb * t1) * diff_vds),
            )
        } else {
            (c(MAX_EXP), c(0.0), c(0.0), c(0.0))
        };

        let (vadibl, dvadibl_dvg, dvadibl_dvd, dvadibl_dvb) = if p.derived.thetarout.value() > 0. {
            let t8 = abulk * vdsat;
            let t0 = vgst2vtm * t8;
            let dt0_dvg =
                (vgst2vtm * vdsat).mul_add(dabulk_dvg, (vgst2vtm * abulk).mul_add(dvdsat_dvg, t8));
            let dt0_dvb = vgst2vtm * abulk.mul_add(dvdsat_dvb, dabulk_dvb * vdsat);
            let dt0_dvd = vgst2vtm * abulk * dvdsat_dvd;
            let t1 = vgst2vtm + t8;
            let dt1_dvg = Scalar::mul_add(vdsat, dabulk_dvg, abulk.mul_add(dvdsat_dvg, c(1.0)));
            let dt1_dvb = dabulk_dvb.mul_add(vdsat, abulk * dvdsat_dvb);
            let dt1_dvd = abulk * dvdsat_dvd;
            let t9 = t1 * t1;
            let t2 = S::lift(p.derived.thetarout);
            let mut vadibl = (vgst2vtm - t0 / t1) / t2;
            let mut dvadibl_dvg = (c(1.0) - dt0_dvg / t1 + t0 * dt1_dvg / t9) / t2;
            let mut dvadibl_dvb = (-dt0_dvb / t1 + t0 * dt1_dvb / t9) / t2;
            let mut dvadibl_dvd = (-dt0_dvd / t1 + t0 * dt1_dvd / t9) / t2;
            let t7 = S::lift(p.binned.pdiblcb) * vbseff;
            if guards.select(
                21,
                GuardPredicate::Less,
                t7,
                c(-0.9),
                !p.binned.pdiblcb.is_zero(),
            ) {
                let t4 = c(1.0) / (c(0.8) + t7);
                let t3 = c(20.0).mul_add(t7, c(17.0)) * t4;
                dvadibl_dvg = dvadibl_dvg * t3;
                dvadibl_dvb =
                    (vadibl * S::lift(p.binned.pdiblcb) * t4).mul_add(-t4, dvadibl_dvb * t3);
                dvadibl_dvd = dvadibl_dvd * t3;
                vadibl = vadibl * t3;
            } else {
                let t3 = c(1.0) / (c(1.0) + t7);
                vadibl = vadibl * t3;
                dvadibl_dvg = dvadibl_dvg * t3;
                dvadibl_dvb = vadibl.mul_add(-S::lift(p.binned.pdiblcb), dvadibl_dvb) * t3;
                dvadibl_dvd = dvadibl_dvd * t3;
            }
            (vadibl, dvadibl_dvg, dvadibl_dvd, dvadibl_dvb)
        } else {
            (c(MAX_EXP), c(0.0), c(0.0), c(0.0))
        };

        let t8a = S::lift(p.binned.pvag) / esatl;
        let t9a = t8a * vgsteff;
        let (t0a, dt0_dvg, dt0_dvd, dt0_dvb);
        if guards.select(
            22,
            GuardPredicate::Greater,
            t9a,
            c(-0.9),
            !p.binned.pvag.is_zero(),
        ) {
            t0a = c(1.0) + t9a;
            dt0_dvg = t8a * (c(1.0) - vgsteff * desatl_dvg / esatl);
            dt0_dvb = -t9a * desatl_dvb / esatl;
            dt0_dvd = -t9a * desatl_dvd / esatl;
        } else {
            let mut t1a = c(1.0) / c(20.0).mul_add(t9a, c(17.0));
            t0a = (c(0.8) + t9a) * t1a;
            t1a = t1a * t1a;
            dt0_dvg = t8a * (c(1.0) - vgsteff * desatl_dvg / esatl) * t1a;
            let t9b = t9a * t1a / esatl;
            dt0_dvb = -t9b * desatl_dvb;
            dt0_dvd = -t9b * desatl_dvd;
        }

        let tmp1a = vaclm * vaclm;
        let tmp2a2 = vadibl * vadibl;
        let mut tmp3a2 = vaclm + vadibl;
        let t1a = vaclm * vadibl / tmp3a2;
        tmp3a2 = tmp3a2 * tmp3a2;
        let dt1_dvg = Scalar::mul_add(tmp2a2, dvaclm_dvg, tmp1a * dvadibl_dvg) / tmp3a2;
        let dt1_dvd = Scalar::mul_add(tmp2a2, dvaclm_dvd, tmp1a * dvadibl_dvd) / tmp3a2;
        let dt1_dvb = Scalar::mul_add(tmp2a2, dvaclm_dvb, tmp1a * dvadibl_dvb) / tmp3a2;
        let va = Scalar::mul_add(t0a, t1a, vasat);
        let dva_dvg = Scalar::mul_add(t0a, dt1_dvg, Scalar::mul_add(t1a, dt0_dvg, dvasat_dvg));
        let dva_dvd = Scalar::mul_add(t0a, dt1_dvd, Scalar::mul_add(t1a, dt0_dvd, dvasat_dvd));
        let dva_dvb = Scalar::mul_add(t0a, dt1_dvb, Scalar::mul_add(t1a, dt0_dvb, dvasat_dvb));

        let scbe_exponent = if p.binned.pscbe2.value() > 0.
            && guards.select(
                23,
                GuardPredicate::Greater,
                diff_vds,
                S::lift(p.binned.pscbe1 * p.derived.litl / P::constant(EXP_THRESHOLD)),
                true,
            ) {
            Some(S::lift(p.binned.pscbe1) * S::lift(p.derived.litl) / diff_vds)
        } else {
            None
        };

        // Drain current and its derivatives.
        let coxwovl = S::lift(cox) * weff / S::lift(leff);
        let beta = ueff * coxwovl;
        let dbeta_dvg = coxwovl.mul_add(dueff_dvg, beta * dweff_dvg / weff);
        let dbeta_dvd = coxwovl * dueff_dvd;
        let dbeta_dvb = coxwovl.mul_add(dueff_dvb, beta * dweff_dvb / weff);

        let t0 = c(1.0) - c(0.5) * abulk * vdseff / vgst2vtm;
        let dt0_dvg = -c(0.5)
            * Scalar::mul_add(
                vdseff,
                dabulk_dvg,
                abulk.mul_add(dvdseff_dvg, -(abulk * vdseff / vgst2vtm)),
            )
            / vgst2vtm;
        let dt0_dvd = -c(0.5) * abulk * dvdseff_dvd / vgst2vtm;
        let dt0_dvb = -c(0.5) * dabulk_dvb.mul_add(vdseff, abulk * dvdseff_dvb) / vgst2vtm;

        let fgche1 = vgsteff * t0;
        let dfgche1_dvg = Scalar::mul_add(vgsteff, dt0_dvg, t0);
        let dfgche1_dvd = vgsteff * dt0_dvd;
        let dfgche1_dvb = vgsteff * dt0_dvb;

        let t9f = vdseff / esatl;
        let fgche2 = c(1.0) + t9f;
        let dfgche2_dvg = t9f.mul_add(-desatl_dvg, dvdseff_dvg) / esatl;
        let dfgche2_dvd = t9f.mul_add(-desatl_dvd, dvdseff_dvd) / esatl;
        let dfgche2_dvb = t9f.mul_add(-desatl_dvb, dvdseff_dvb) / esatl;

        let gche = beta * fgche1 / fgche2;
        let dgche_dvg =
            gche.mul_add(-dfgche2_dvg, fgche1.mul_add(dbeta_dvg, beta * dfgche1_dvg)) / fgche2;
        let dgche_dvd =
            gche.mul_add(-dfgche2_dvd, fgche1.mul_add(dbeta_dvd, beta * dfgche1_dvd)) / fgche2;
        let dgche_dvb =
            gche.mul_add(-dfgche2_dvb, fgche1.mul_add(dbeta_dvb, beta * dfgche1_dvb)) / fgche2;

        let t0i = gche.mul_add(rds, c(1.0));
        let t9i = vdseff / t0i;
        let idl = gche * t9i;
        let didl_dvg =
            (idl * gche / t0i).mul_add(-drds_dvg, t9i.mul_add(dgche_dvg, gche * dvdseff_dvg) / t0i);
        let didl_dvd = t9i.mul_add(dgche_dvd, gche * dvdseff_dvd) / t0i;
        let didl_dvb =
            (idl * drds_dvb).mul_add(-gche, t9i.mul_add(dgche_dvb, gche * dvdseff_dvb)) / t0i;

        let t9s = diff_vds / va;
        let t0s = c(1.0) + t9s;
        let idsa = idl * t0s;
        let didsa_dvg = t0s.mul_add(didl_dvg, -(idl * t9s.mul_add(dva_dvg, dvdseff_dvg) / va));
        let didsa_dvd = t0s.mul_add(
            didl_dvd,
            idl * t9s.mul_add(-dva_dvd, c(1.0) - dvdseff_dvd) / va,
        );
        let didsa_dvb = t0s.mul_add(didl_dvb, -(idl * t9s.mul_add(dva_dvb, dvdseff_dvb) / va));

        // In the physical germ, evaluate the SCBE correction directly as
        // diff * exp(-exponent) * PSCBE2 / LEFF. Dividing by the large
        // positive exponential introduces avoidable cancellation in its
        // reciprocal series. Differentiate the product analytically.
        let (t9c2, scbe_dvg, scbe_dvd, scbe_dvb, scbe_divisor) = if PHYSICAL {
            let (inverse, slope) = scbe_exponent.map_or_else(
                || {
                    let inverse = if p.binned.pscbe2.value() > 0. {
                        S::lift(p.binned.pscbe2 / (P::constant(MAX_EXP) * leff))
                    } else {
                        c(1. / MAX_EXP)
                    };
                    (inverse, inverse)
                },
                |exponent| {
                    let inverse = (-exponent).exp() * S::lift(p.binned.pscbe2 / leff);
                    (inverse, inverse * (c(1.) + exponent))
                },
            );
            (
                diff_vds * inverse,
                -slope * dvdseff_dvg,
                slope * (c(1.) - dvdseff_dvd),
                -slope * dvdseff_dvb,
                c(1.),
            )
        } else {
            // Preserve the reference scalar Newton formula and operation
            // ordering, including its saturated exponential branch.
            let (vascbe, dvascbe_dvg, dvascbe_dvd, dvascbe_dvb) = scbe_exponent.map_or_else(
                || {
                    if p.binned.pscbe2.value() > 0. {
                        (
                            S::lift(P::constant(MAX_EXP) * leff / p.binned.pscbe2),
                            c(0.),
                            c(0.),
                            c(0.),
                        )
                    } else {
                        (c(MAX_EXP), c(0.), c(0.), c(0.))
                    }
                },
                |exponent| {
                    let vascbe = S::lift(leff) * exponent.exp() / S::lift(p.binned.pscbe2);
                    let t1 = exponent * vascbe / diff_vds;
                    (
                        vascbe,
                        t1 * dvdseff_dvg,
                        -t1 * (c(1.) - dvdseff_dvd),
                        t1 * dvdseff_dvb,
                    )
                },
            );
            let ratio = diff_vds / vascbe;
            (
                ratio,
                -Scalar::mul_add(ratio, dvascbe_dvg, dvdseff_dvg),
                Scalar::mul_add(ratio, -dvascbe_dvd, c(1.) - dvdseff_dvd),
                -Scalar::mul_add(ratio, dvascbe_dvb, dvdseff_dvb),
                vascbe,
            )
        };
        let t0c = c(1.0) + t9c2;
        let ids = idsa * t0c;
        let mut gds = Scalar::mul_add(t0c, didsa_dvd, idsa * scbe_dvd / scbe_divisor);
        let mut gmbs = Scalar::mul_add(t0c, didsa_dvb, idsa * scbe_dvb / scbe_divisor);
        let mut gm = Scalar::mul_add(t0c, didsa_dvg, idsa * scbe_dvg / scbe_divisor);

        gds = gm.mul_add(dvgsteff_dvd, gds);
        gmbs = gm.mul_add(dvgsteff_dvb, gmbs);
        gm = gm * dvgsteff_dvg;
        gmbs = gmbs * dvbseff_dvb;

        // Substrate current.
        let tmp = S::lift(p.binned.alpha1.mul_add(leff, p.binned.alpha0));
        let beta0 = p.binned.beta0;
        if beta0.value() == 0.
            && beta0.compare(0.) == Some(Ordering::Greater)
            && tmp.value() > 0.
            && diff_vds.value() > 0.
            && idsa.value() != 0.
        {
            return Err(Error::Domain(
                "BSIM3 BETA0 sensitivity enters a discontinuous substrate-current law".into(),
            ));
        }
        let (isub, gbgs, gbds, gbbs) = if tmp.compare(0.) != Some(Ordering::Greater)
            || beta0.compare(0.) != Some(Ordering::Greater)
        {
            (c(0.0), c(0.0), c(0.0), c(0.0))
        } else {
            let t2 = tmp / S::lift(leff);
            let (t1, dt1_dvg, dt1_dvd, dt1_dvb) = if guards.select(
                24,
                GuardPredicate::Greater,
                diff_vds,
                S::lift(p.binned.beta0 / P::constant(EXP_THRESHOLD)),
                true,
            ) {
                let t0 = -S::lift(p.binned.beta0) / diff_vds;
                let t1 = t2 * diff_vds * t0.exp();
                let t3 = t1 / diff_vds * (t0 - c(1.0));
                (
                    t1,
                    t3 * dvdseff_dvg,
                    t3 * (dvdseff_dvd - c(1.0)),
                    t3 * dvdseff_dvb,
                )
            } else {
                let t3 = t2 * c(MIN_EXP);
                (
                    t3 * diff_vds,
                    -t3 * dvdseff_dvg,
                    t3 * (c(1.0) - dvdseff_dvd),
                    -t3 * dvdseff_dvb,
                )
            };
            let isub = t1 * idsa;
            let mut gbg = idsa.mul_add(dt1_dvg, t1 * didsa_dvg);
            let mut gbd = idsa.mul_add(dt1_dvd, t1 * didsa_dvd);
            let mut gbb = idsa.mul_add(dt1_dvb, t1 * didsa_dvb);
            gbd = gbg.mul_add(dvgsteff_dvd, gbd);
            gbb = gbg.mul_add(dvgsteff_dvb, gbb);
            gbg = gbg * dvgsteff_dvg;
            gbb = gbb * dvbseff_dvb;
            (isub, gbg, gbd, gbb)
        };

        let result = DcEvaluation {
            ids,
            gm,
            gds,
            gmbs,
            isub,
            gbgs,
            gbds,
            gbbs,
            cbs,
            cbd,
            gbs,
            gbd,
            vbs,
            vbd: vbs - vds,
            vgs,
            vds,
            mode,
            von,
            vgsteff,
            vdseff,
            vdsat,
            abulk,
            noise_abulk,
            ueff,
            rds,
            dc_inversion_charge: -S::lift(cox * leff)
                * weff
                * vgsteff
                * (c(1.) - c(0.5) * abulk * vdseff / vgst2vtm),
            thetavth,
            abulk_over_vgst2vtm,
            cv: CvIntermediates {
                vtm: S::lift(vtm),
                cox: S::lift(cox),
                tox: S::lift(tox),
                phi: S::lift(phi),
                vgs_eff,
                d_vgs_eff_dvg: dvgseff_dvg,
                vth,
                d_vth_dvd: dvth_dvd,
                d_vth_dvb: dvth_dvb,
                vgst,
                vbseff,
                d_vbseff_dvb: dvbseff_dvb,
                phis,
                d_phis_dvb: dphis_dvb,
                sqrt_phis,
                d_sqrt_phis_dvb: dsqrt_phis_dvb,
                abulk0,
                d_abulk0_dvb: dabulk0_dvb,
                n,
                d_n_dvd: dn_dvd,
                d_n_dvb: dn_dvb,
                vgsteff,
                d_vgsteff_dvg: dvgsteff_dvg,
                d_vgsteff_dvd: dvgsteff_dvd,
                d_vgsteff_dvb: dvgsteff_dvb,
            },
        };
        for (name, value) in [
            ("ids", result.ids),
            ("gm", result.gm),
            ("gds", result.gds),
            ("gmbs", result.gmbs),
            ("von", result.von),
            ("ueff", result.ueff),
            ("vdseff", result.vdseff),
            ("cbs", result.cbs),
            ("cbd", result.cbd),
        ] {
            if !value.is_finite() {
                return Err(Error::Numerical {
                    context: "BSIM3 DC evaluation (bsim3/b3ld.c)".into(),
                    message: format!("{name} is not finite"),
                });
            }
        }
        Ok(result)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use model_kernel_api::taylor::{GuardTrace, arithmetic::Series};

    fn sample(germ: &Series, time: f64) -> f64 {
        (0..=germ.order())
            .rev()
            .fold(0., |sum: f64, n| sum.mul_add(time, germ.coefficient(n)))
    }

    fn close(actual: f64, expected: f64) {
        let tolerance = 2e-11_f64.mul_add(actual.abs().max(expected.abs()), 2e-14);
        assert!(
            actual.is_finite() && expected.is_finite() && (actual - expected).abs() <= tolerance,
            "{actual:.17e} != {expected:.17e}"
        );
    }

    fn check_chain(value: &Series, slope: &Series, coordinate: &Series, order: usize) {
        for (n, degree) in (1_u32..).take(order).enumerate() {
            let expected = (1_u32..=degree)
                .rev()
                .enumerate()
                .map(|(k, factor)| {
                    slope.coefficient(k) * f64::from(factor) * coordinate.coefficient(n - k + 1)
                })
                .sum::<f64>();
            close(f64::from(degree) * value.coefficient(n + 1), expected);
        }
    }

    #[test]
    fn body_surface_series_follow_physical_voltage_and_chain_rules()
    -> std::result::Result<(), model_kernel_api::Error> {
        for bias in [-5., -2., -0.5, -1e-8, 0., 0.02, 0.5] {
            for rate in [-0.03, 0.03] {
                let mut coefficients = [0.; 13];
                coefficients[..3].copy_from_slice(&[bias, rate, -0.002]);
                let voltage = Series::from_coefficients(coefficients)?;
                let mut trace = GuardTrace::default();
                let germ = body_surface(
                    voltage,
                    -2.,
                    0.7,
                    0.7_f64.powf(1.5),
                    &mut GuardRecorder::new(&mut trace),
                );
                assert_eq!(trace.records().len(), 2);
                assert_eq!(
                    trace.records()[0].selected,
                    bias < 0. || (bias == 0. && rate < 0.)
                );
                check_chain(&germ.vbseff, &germ.dvbseff_dvb, &voltage, 12);
                check_chain(&germ.phis, &germ.dphis_dvb, &germ.vbseff, 12);
                check_chain(&germ.sqrt_phis, &germ.dsqrt_phis_dvb, &germ.vbseff, 12);
                // Near the clamp, do not evaluate outside the selected germ.
                let time = if bias.abs() < 1e-6 && bias != 0. {
                    1e-8
                } else {
                    1e-3
                };
                let point = body_surface(
                    sample(&voltage, time),
                    -2.,
                    0.7,
                    0.7_f64.powf(1.5),
                    &mut GuardRecorder::disabled(),
                );
                for (value, expected) in [
                    (germ.vbseff, point.vbseff),
                    (germ.phis, point.phis),
                    (germ.sqrt_phis, point.sqrt_phis),
                    (germ.dvbseff_dvb, point.dvbseff_dvb),
                    (germ.dphis_dvb, point.dphis_dvb),
                    (germ.dsqrt_phis_dvb, point.dsqrt_phis_dvb),
                ] {
                    close(sample(&value, time), expected);
                }
            }
        }
        Ok(())
    }
}
