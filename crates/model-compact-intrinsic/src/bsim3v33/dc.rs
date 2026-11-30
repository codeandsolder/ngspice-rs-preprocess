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
use model_kernel_api::taylor::{GuardPredicate, GuardRecorder, arithmetic::Scalar};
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

/// Terminal bias applied to the intrinsic device (the `dNodePrime`/
/// `sNodePrime` reference C uses), already multiplied by the model polarity.
#[derive(Debug, Clone, Copy, PartialEq)]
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
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CvIntermediates<S = f64> {
    /// Thermal voltage (C `model->BSIM3vtm`).
    pub vtm: f64,
    /// Oxide capacitance per area (C `model->BSIM3cox`).
    pub cox: f64,
    /// Oxide thickness in metres (C `model->BSIM3tox`).
    pub tox: f64,
    /// Surface potential parameter (C `pParam->BSIM3phi`).
    pub phi: f64,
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
#[derive(Debug, Clone, PartialEq)]
pub struct DcEvaluation {
    /// Drain current (C `here->BSIM3cd`).
    pub ids: f64,
    /// Transconductance (C `here->BSIM3gm`).
    pub gm: f64,
    /// Output conductance (C `here->BSIM3gds`).
    pub gds: f64,
    /// Body transconductance (C `here->BSIM3gmbs`).
    pub gmbs: f64,
    /// Substrate current (C `here->BSIM3csub`).
    pub isub: f64,
    /// Substrate-current derivatives (C `gbgs`, `gbds`, `gbbs`).
    pub gbgs: f64,
    /// Substrate-current drain derivative.
    pub gbds: f64,
    /// Substrate-current body derivative.
    pub gbbs: f64,
    /// Source junction current (C `here->BSIM3cbs`).
    pub cbs: f64,
    /// Drain junction current (C `here->BSIM3cbd`).
    pub cbd: f64,
    /// Source junction conductance, including gmin.
    pub gbs: f64,
    /// Drain junction conductance, including gmin.
    pub gbd: f64,
    /// Source-body voltage used, after mode selection.
    pub vbs: f64,
    /// Drain-body voltage computed as `vbs - vds`.
    pub vbd: f64,
    /// Gate-source voltage used, after mode selection.
    pub vgs: f64,
    /// Drain-source voltage used, after mode selection.
    pub vds: f64,
    /// Normal (+1) or inverse (-1) mode.
    pub mode: i8,
    /// Threshold voltage reported by `@m1[vth]` (C `here->BSIM3von`).
    pub von: f64,
    /// Effective gate overdrive.
    pub vgsteff: f64,
    /// Effective drain voltage.
    pub vdseff: f64,
    /// Saturation voltage.
    pub vdsat: f64,
    /// Bulk-charge factor.
    pub abulk: f64,
    /// Bulk-charge factor cached by the native noise law before KETA scaling.
    pub noise_abulk: f64,
    /// Effective mobility.
    pub ueff: f64,
    /// Series resistance used.
    pub rds: f64,
    /// C `here->BSIM3thetavth`.
    pub thetavth: f64,
    /// C `here->BSIM3AbovVgst2Vtm`.
    pub abulk_over_vgst2vtm: f64,
    /// Intermediates the charge model (`b3ld.c` C-V) reads back.
    pub cv: CvIntermediates,
}

/// The BSIM3 DC core for one defaulted model and one set-up instance.
#[derive(Debug, Clone, Copy)]
pub struct DcModel<'a> {
    /// The defaulted model (`b3set.c`).
    pub model: &'a ModelDefaults,
    /// The model-level temperature pass (`b3temp.c`).
    pub temperature: &'a TemperatureModel,
    /// This instance's effective parameters (`b3temp.c`).
    pub setup: &'a InstanceSetup,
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

fn body_surface<S: Scalar>(
    vbs: S,
    vbsc: f64,
    phi: f64,
    phis3: f64,
    guards: &mut GuardRecorder<'_>,
) -> BodySurface<S> {
    let t0 = vbs.offset(-vbsc).offset(-0.001);
    let t1 = S::constant(0.004)
        .mul_add(S::constant(-vbsc), t0 * t0)
        .sqrt();
    // The reference clamps the smoothed potential to the applied body
    // voltage. At a constant zero bias take the forward derivative; a
    // nonconstant zero germ selects its actual right-hand branch.
    let (vbseff, dvbseff_dvb) =
        if guards.select(1, GuardPredicate::Less, vbs, S::constant(0.), true) {
            let conjugate = t1 + vbs.offset(-vbsc).offset(0.001);
            let value = if t0.compare(0.) == Some(Ordering::Less) {
                S::constant(vbsc) + t0.midpoint(t1)
            } else {
                vbs - vbs.scale(0.002) / conjugate
            };
            (value, S::constant(1.).midpoint(t0 / t1))
        } else {
            (vbs, S::constant(1.))
        };
    let (phis, dphis_dvb, sqrt_phis, dsqrt_phis_dvb) =
        if guards.select(2, GuardPredicate::Greater, vbseff, S::constant(0.), true) {
            let t0 = S::constant(phi) / (S::constant(phi) + vbseff);
            let sqrt_phis = S::constant(phis3) / S::constant(0.5).mul_add(vbseff, S::constant(phi));
            (
                t0.scale(phi),
                -t0 * t0,
                sqrt_phis,
                sqrt_phis.scale(-0.5) * sqrt_phis / S::constant(phis3),
            )
        } else {
            let phis = S::constant(phi) - vbseff;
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

impl DcModel<'_> {
    /// Evaluate the DC currents and conductances at `bias`.
    ///
    /// `gmin` is C's `CKTgmin`, added to both junction conductances.
    ///
    /// # Errors
    /// A nonfinite intermediate that C would silently propagate into the
    /// matrix.
    pub fn evaluate(
        &self,
        bias: Bias,
        gmin: f64,
        [drain, source]: [crate::MosJunctionPoint; 2],
    ) -> Result<DcEvaluation> {
        let p = self.setup;
        let m = self.model;
        let t = self.temperature;
        let cox = m.oxide_capacitance;
        let tox = m.values.tox.value;
        let vtm = t.vtm;

        let gbs = source.conductance_s + gmin;
        let gbd = drain.conductance_s + gmin;
        let cbs = gmin.mul_add(bias.vbs, source.current_a);
        let cbd = gmin.mul_add(bias.vbs - bias.vds, drain.current_a);

        // Normal versus inverse mode. The inverse case mirrors gate/drain.
        let (mode, vds, vgs, vbs) = if bias.vds >= 0.0 {
            (1, bias.vds, bias.vgs, bias.vbs)
        } else {
            (-1, -bias.vds, bias.vgs - bias.vds, bias.vbs - bias.vds)
        };

        let phi = p.derived.phi;
        let leff = p.leff;
        let electrostatics =
            self.electrostatics(Bias { vbs, vgs, vds }, &mut GuardRecorder::disabled());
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
        } = self.transport_geometry(&electrostatics, &mut GuardRecorder::disabled());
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
        let wvcox = weff * p.thermal.vsattemp * cox;
        let wvcoxrds = wvcox * rds;
        let esat = 2.0 * p.thermal.vsattemp / ueff;
        let esatl = esat * leff;
        let t0e = -esatl / ueff;
        let desatl_dvg = t0e * dueff_dvg;
        let desatl_dvd = t0e * dueff_dvd;
        let desatl_dvb = t0e * dueff_dvb;

        let a1v = p.binned.a1;
        let a2v = p.binned.a2;
        let (lambda, dlambda_dvg) = if a1v == 0.0 {
            (a2v, 0.0)
        } else if a1v > 0.0 {
            let t0 = 1.0 - a2v;
            let t1 = a1v.mul_add(-vgsteff, t0) - 0.0001;
            let t2 = 0.0004f64.mul_add(t0, t1 * t1).sqrt();
            (
                a2v + t0 - f64::midpoint(t1, t2),
                0.5 * a1v * (1.0 + t1 / t2),
            )
        } else {
            let t1 = a1v.mul_add(vgsteff, a2v) - 0.0001;
            let t2 = 0.0004f64.mul_add(a2v, t1 * t1).sqrt();
            (f64::midpoint(t1, t2), 0.5 * a1v * (1.0 + t1 / t2))
        };

        let vgst2vtm = 2.0f64.mul_add(vtm, vgsteff);
        let abulk_over_vgst2vtm = abulk / vgst2vtm;
        let (tmp2v, tmp3v) = if rds > 0.0 {
            (
                drds_dvg / rds + dweff_dvg / weff,
                drds_dvb / rds + dweff_dvb / weff,
            )
        } else {
            (dweff_dvg / weff, dweff_dvb / weff)
        };

        let (vdsat, dvdsat_dvg, dvdsat_dvd, dvdsat_dvb, tmp1v);
        if rds == 0.0 && lambda == 1.0 {
            let t0 = 1.0 / abulk.mul_add(esatl, vgst2vtm);
            tmp1v = 0.0;
            let t1v = t0 * t0;
            let t2 = vgst2vtm * t0;
            let t3 = esatl * vgst2vtm;
            vdsat = t3 * t0;
            let dt0_dvg = -(esatl.mul_add(dabulk_dvg, abulk * desatl_dvg) + 1.0) * t1v;
            let dt0_dvd = -(abulk * desatl_dvd) * t1v;
            let dt0_dvb = -dabulk_dvb.mul_add(esatl, abulk * desatl_dvb) * t1v;
            dvdsat_dvg = esatl.mul_add(t0, t2.mul_add(desatl_dvg, t3 * dt0_dvg));
            dvdsat_dvd = t2.mul_add(desatl_dvd, t3 * dt0_dvd);
            dvdsat_dvb = t2.mul_add(desatl_dvb, t3 * dt0_dvb);
        } else {
            tmp1v = dlambda_dvg / (lambda * lambda);
            let t9 = abulk * wvcoxrds;
            let t8 = abulk * t9;
            let t7 = vgst2vtm * t9;
            let t6 = vgst2vtm * wvcoxrds;
            let t0 = 2.0 * abulk * (t9 - 1.0 + 1.0 / lambda);
            let dt0_dvg = 2.0
                * (2.0f64.mul_add(t9, 1.0 / lambda) - 1.0)
                    .mul_add(dabulk_dvg, abulk.mul_add(-tmp1v, t8 * tmp2v));
            let dt0_dvb = 2.0
                * f64::mul_add(
                    1.0 / lambda - 1.0,
                    dabulk_dvb,
                    t8 * (2.0 / abulk).mul_add(dabulk_dvb, tmp3v),
                );
            let t1v = 3.0f64.mul_add(t7, abulk.mul_add(esatl, vgst2vtm * (2.0 / lambda - 1.0)));
            let dt1_dvg = 3.0f64.mul_add(
                t6.mul_add(dabulk_dvg, t7.mul_add(tmp2v, t9)),
                esatl.mul_add(
                    dabulk_dvg,
                    abulk.mul_add(
                        desatl_dvg,
                        (2.0 * vgst2vtm).mul_add(-tmp1v, 2.0 / lambda - 1.0),
                    ),
                ),
            );
            let dt1_dvb = 3.0f64.mul_add(
                t7.mul_add(tmp3v, t6 * dabulk_dvb),
                esatl.mul_add(dabulk_dvb, abulk * desatl_dvb),
            );
            let dt1_dvd = abulk * desatl_dvd;
            let t2v = vgst2vtm * 2.0f64.mul_add(t6, esatl);
            let dt2_dvg = t6.mul_add(
                (2.0 * vgst2vtm).mul_add(tmp2v, 4.0),
                vgst2vtm.mul_add(desatl_dvg, esatl),
            );
            let dt2_dvb = vgst2vtm * (2.0 * t6).mul_add(tmp3v, desatl_dvb);
            let dt2_dvd = vgst2vtm * desatl_dvd;
            let t3 = (2.0 * t0).mul_add(-t2v, t1v * t1v).sqrt();
            // Root of t0*x² - 2*t1v*x + 2*t2v = 0. For t1v > 0
            // the conjugate avoids subtracting nearly equal roots and
            // remains valid in the linear (t0 == 0) limit. Differentiate
            // the quadratic implicitly: its derivative denominator is
            // the same discriminant root, not the small coefficient t0.
            vdsat = if t1v > 0.0 {
                2.0 * (t2v / (t1v + t3))
            } else {
                (t1v - t3) / t0
            };
            let half_square = 0.5 * vdsat * vdsat;
            dvdsat_dvg = dt0_dvg.mul_add(half_square, dt1_dvg.mul_add(-vdsat, dt2_dvg)) / t3;
            dvdsat_dvb = dt0_dvb.mul_add(half_square, dt1_dvb.mul_add(-vdsat, dt2_dvb)) / t3;
            dvdsat_dvd = dt1_dvd.mul_add(-vdsat, dt2_dvd) / t3;
        }

        // Effective drain voltage.
        let delta = p.binned.delta;
        let t1d = vdsat - vds - delta;
        let dt1_dvg = dvdsat_dvg;
        let dt1_dvd = dvdsat_dvd - 1.0;
        let dt1_dvb = dvdsat_dvb;
        let t2d = (4.0 * delta).mul_add(vdsat, t1d * t1d).sqrt();
        let t0d = t1d / t2d;
        let t3d = 2.0 * delta / t2d;
        let dt2_dvg = t3d.mul_add(dvdsat_dvg, t0d * dt1_dvg);
        let dt2_dvd = t3d.mul_add(dvdsat_dvd, t0d * dt1_dvd);
        let dt2_dvb = t3d.mul_add(dvdsat_dvb, t0d * dt1_dvb);
        let (mut vdseff, dvdseff_dvg, dvdseff_dvb) = if vds == 0.0 {
            (0.0, 0.0, 0.0)
        } else {
            (
                // Conjugate of vdsat - (t1d + t2d)/2. This retains
                // first-order dependence on vds even far below an ulp
                // of vdsat, in the physical positive-root region.
                if vdsat > 0.0 && delta >= 0.0 {
                    vds * (2.0 * (vdsat / (vdsat + vds + delta + t2d)))
                } else {
                    vdsat - f64::midpoint(t1d, t2d)
                },
                dvdsat_dvg - f64::midpoint(dt1_dvg, dt2_dvg),
                dvdsat_dvb - f64::midpoint(dt1_dvb, dt2_dvb),
            )
        };
        let dvdseff_dvd = dvdsat_dvd - f64::midpoint(dt1_dvd, dt2_dvd);

        // Early voltage: saturation, CLM and DIBL components.
        let tmp4v = 1.0 - 0.5 * abulk * vdsat / vgst2vtm;
        let t9v = wvcoxrds * vgsteff;
        let t8v = t9v / vgst2vtm;
        let t0v = (2.0 * t9v).mul_add(tmp4v, esatl + vdsat);
        let t7v = 2.0 * wvcoxrds * tmp4v;
        let dt0_dvg = t8v.mul_add(
            -f64::mul_add(
                vdsat,
                dabulk_dvg,
                abulk.mul_add(dvdsat_dvg, -(abulk * vdsat / vgst2vtm)),
            ),
            t7v.mul_add(f64::mul_add(tmp2v, vgsteff, 1.0), desatl_dvg + dvdsat_dvg),
        );
        let dt0_dvb = t8v.mul_add(
            -abulk.mul_add(dvdsat_dvb, dabulk_dvb * vdsat),
            (t7v * tmp3v).mul_add(vgsteff, desatl_dvb + dvdsat_dvb),
        );
        let dt0_dvd = (t8v * abulk).mul_add(-dvdsat_dvd, desatl_dvd + dvdsat_dvd);
        let t9e = wvcoxrds * abulk;
        let t1e = 2.0 / lambda - 1.0 + t9e;
        let dt1_dvg = wvcoxrds.mul_add(abulk.mul_add(tmp2v, dabulk_dvg), -2.0 * tmp1v);
        let dt1_dvb = t9e.mul_add(tmp3v, dabulk_dvb * wvcoxrds);
        let vasat = t0v / t1e;
        let dvasat_dvg = vasat.mul_add(-dt1_dvg, dt0_dvg) / t1e;
        let dvasat_dvb = vasat.mul_add(-dt1_dvb, dt0_dvb) / t1e;
        let dvasat_dvd = dt0_dvd / t1e;
        if vdseff > vds {
            vdseff = vds;
        }
        let diff_vds = vds - vdseff;

        let (vaclm, dvaclm_dvg, dvaclm_dvd, dvaclm_dvb) = if p.binned.pclm > 0.0
            && diff_vds > 1.0e-10
        {
            let t0 = 1.0 / (p.binned.pclm * abulk * p.derived.litl);
            let dt0_dvb = -t0 / abulk * dabulk_dvb;
            let dt0_dvg = -t0 / abulk * dabulk_dvg;
            let t2 = vgsteff / esatl;
            let t1 = leff * (abulk + t2);
            let dt1_dvg = leff * (t2.mul_add(-desatl_dvg, 1.0) / esatl + dabulk_dvg);
            let dt1_dvb = leff * (dabulk_dvb - t2 * desatl_dvb / esatl);
            // b3ld.c divides by Esat (not EsatL) here; keep that.
            let dt1_dvd = -t2 * desatl_dvd / esat;
            let t9 = t0 * t1;
            let vaclm = t9 * diff_vds;
            (
                vaclm,
                (t1 * diff_vds).mul_add(dt0_dvg, t9.mul_add(-dvdseff_dvg, t0 * dt1_dvg * diff_vds)),
                t9.mul_add(1.0 - dvdseff_dvd, t0 * dt1_dvd * diff_vds),
                t9.mul_add(-dvdseff_dvb, t0.mul_add(dt1_dvb, dt0_dvb * t1) * diff_vds),
            )
        } else {
            (MAX_EXP, 0.0, 0.0, 0.0)
        };

        let (vadibl, dvadibl_dvg, dvadibl_dvd, dvadibl_dvb) = if p.derived.thetarout > 0.0 {
            let t8 = abulk * vdsat;
            let t0 = vgst2vtm * t8;
            let dt0_dvg =
                (vgst2vtm * vdsat).mul_add(dabulk_dvg, (vgst2vtm * abulk).mul_add(dvdsat_dvg, t8));
            let dt0_dvb = vgst2vtm * abulk.mul_add(dvdsat_dvb, dabulk_dvb * vdsat);
            let dt0_dvd = vgst2vtm * abulk * dvdsat_dvd;
            let t1 = vgst2vtm + t8;
            let dt1_dvg = f64::mul_add(vdsat, dabulk_dvg, abulk.mul_add(dvdsat_dvg, 1.0));
            let dt1_dvb = dabulk_dvb.mul_add(vdsat, abulk * dvdsat_dvb);
            let dt1_dvd = abulk * dvdsat_dvd;
            let t9 = t1 * t1;
            let t2 = p.derived.thetarout;
            let mut vadibl = (vgst2vtm - t0 / t1) / t2;
            let mut dvadibl_dvg = (1.0 - dt0_dvg / t1 + t0 * dt1_dvg / t9) / t2;
            let mut dvadibl_dvb = (-dt0_dvb / t1 + t0 * dt1_dvb / t9) / t2;
            let mut dvadibl_dvd = (-dt0_dvd / t1 + t0 * dt1_dvd / t9) / t2;
            let t7 = p.binned.pdiblcb * vbseff;
            if t7 >= -0.9 {
                let t3 = 1.0 / (1.0 + t7);
                vadibl *= t3;
                dvadibl_dvg *= t3;
                dvadibl_dvb = vadibl.mul_add(-p.binned.pdiblcb, dvadibl_dvb) * t3;
                dvadibl_dvd *= t3;
            } else {
                let t4 = 1.0 / (0.8 + t7);
                let t3 = 20.0f64.mul_add(t7, 17.0) * t4;
                dvadibl_dvg *= t3;
                dvadibl_dvb = (vadibl * p.binned.pdiblcb * t4).mul_add(-t4, dvadibl_dvb * t3);
                dvadibl_dvd *= t3;
                vadibl *= t3;
            }
            (vadibl, dvadibl_dvg, dvadibl_dvd, dvadibl_dvb)
        } else {
            (MAX_EXP, 0.0, 0.0, 0.0)
        };

        let t8a = p.binned.pvag / esatl;
        let t9a = t8a * vgsteff;
        let (t0a, dt0_dvg, dt0_dvd, dt0_dvb);
        if t9a > -0.9 {
            t0a = 1.0 + t9a;
            dt0_dvg = t8a * (1.0 - vgsteff * desatl_dvg / esatl);
            dt0_dvb = -t9a * desatl_dvb / esatl;
            dt0_dvd = -t9a * desatl_dvd / esatl;
        } else {
            let mut t1a = 1.0 / 20.0f64.mul_add(t9a, 17.0);
            t0a = (0.8 + t9a) * t1a;
            t1a *= t1a;
            dt0_dvg = t8a * (1.0 - vgsteff * desatl_dvg / esatl) * t1a;
            let t9b = t9a * t1a / esatl;
            dt0_dvb = -t9b * desatl_dvb;
            dt0_dvd = -t9b * desatl_dvd;
        }

        let tmp1a = vaclm * vaclm;
        let tmp2a2 = vadibl * vadibl;
        let mut tmp3a2 = vaclm + vadibl;
        let t1a = vaclm * vadibl / tmp3a2;
        tmp3a2 *= tmp3a2;
        let dt1_dvg = f64::mul_add(tmp2a2, dvaclm_dvg, tmp1a * dvadibl_dvg) / tmp3a2;
        let dt1_dvd = f64::mul_add(tmp2a2, dvaclm_dvd, tmp1a * dvadibl_dvd) / tmp3a2;
        let dt1_dvb = f64::mul_add(tmp2a2, dvaclm_dvb, tmp1a * dvadibl_dvb) / tmp3a2;
        let va = f64::mul_add(t0a, t1a, vasat);
        let dva_dvg = f64::mul_add(t0a, dt1_dvg, f64::mul_add(t1a, dt0_dvg, dvasat_dvg));
        let dva_dvd = f64::mul_add(t0a, dt1_dvd, f64::mul_add(t1a, dt0_dvd, dvasat_dvd));
        let dva_dvb = f64::mul_add(t0a, dt1_dvb, f64::mul_add(t1a, dt0_dvb, dvasat_dvb));

        let (vascbe, dvascbe_dvg, dvascbe_dvd, dvascbe_dvb) = if p.binned.pscbe2 > 0.0 {
            if diff_vds > p.binned.pscbe1 * p.derived.litl / EXP_THRESHOLD {
                let t0 = p.binned.pscbe1 * p.derived.litl / diff_vds;
                let vascbe = leff * t0.exp() / p.binned.pscbe2;
                let t1 = t0 * vascbe / diff_vds;
                (
                    vascbe,
                    t1 * dvdseff_dvg,
                    -t1 * (1.0 - dvdseff_dvd),
                    t1 * dvdseff_dvb,
                )
            } else {
                (MAX_EXP * leff / p.binned.pscbe2, 0.0, 0.0, 0.0)
            }
        } else {
            (MAX_EXP, 0.0, 0.0, 0.0)
        };

        // Drain current and its derivatives.
        let coxwovl = cox * weff / leff;
        let beta = ueff * coxwovl;
        let dbeta_dvg = coxwovl.mul_add(dueff_dvg, beta * dweff_dvg / weff);
        let dbeta_dvd = coxwovl * dueff_dvd;
        let dbeta_dvb = coxwovl.mul_add(dueff_dvb, beta * dweff_dvb / weff);

        let t0 = 1.0 - 0.5 * abulk * vdseff / vgst2vtm;
        let dt0_dvg =
            -0.5 * f64::mul_add(
                vdseff,
                dabulk_dvg,
                abulk.mul_add(dvdseff_dvg, -(abulk * vdseff / vgst2vtm)),
            ) / vgst2vtm;
        let dt0_dvd = -0.5 * abulk * dvdseff_dvd / vgst2vtm;
        let dt0_dvb = -0.5 * dabulk_dvb.mul_add(vdseff, abulk * dvdseff_dvb) / vgst2vtm;

        let fgche1 = vgsteff * t0;
        let dfgche1_dvg = f64::mul_add(vgsteff, dt0_dvg, t0);
        let dfgche1_dvd = vgsteff * dt0_dvd;
        let dfgche1_dvb = vgsteff * dt0_dvb;

        let t9f = vdseff / esatl;
        let fgche2 = 1.0 + t9f;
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

        let t0i = gche.mul_add(rds, 1.0);
        let t9i = vdseff / t0i;
        let idl = gche * t9i;
        let didl_dvg =
            (idl * gche / t0i).mul_add(-drds_dvg, t9i.mul_add(dgche_dvg, gche * dvdseff_dvg) / t0i);
        let didl_dvd = t9i.mul_add(dgche_dvd, gche * dvdseff_dvd) / t0i;
        let didl_dvb =
            (idl * drds_dvb).mul_add(-gche, t9i.mul_add(dgche_dvb, gche * dvdseff_dvb)) / t0i;

        let t9s = diff_vds / va;
        let t0s = 1.0 + t9s;
        let idsa = idl * t0s;
        let didsa_dvg = t0s.mul_add(didl_dvg, -(idl * t9s.mul_add(dva_dvg, dvdseff_dvg) / va));
        let didsa_dvd = t0s.mul_add(
            didl_dvd,
            idl * t9s.mul_add(-dva_dvd, 1.0 - dvdseff_dvd) / va,
        );
        let didsa_dvb = t0s.mul_add(didl_dvb, -(idl * t9s.mul_add(dva_dvb, dvdseff_dvb) / va));

        let t9c2 = diff_vds / vascbe;
        let t0c = 1.0 + t9c2;
        let ids = idsa * t0c;
        let mut gds = f64::mul_add(
            t0c,
            didsa_dvd,
            idsa * f64::mul_add(t9c2, -dvascbe_dvd, 1.0 - dvdseff_dvd) / vascbe,
        );
        let mut gmbs = f64::mul_add(
            t0c,
            didsa_dvb,
            -(idsa * f64::mul_add(t9c2, dvascbe_dvb, dvdseff_dvb) / vascbe),
        );
        let mut gm = f64::mul_add(
            t0c,
            didsa_dvg,
            -(idsa * f64::mul_add(t9c2, dvascbe_dvg, dvdseff_dvg) / vascbe),
        );

        gds = gm.mul_add(dvgsteff_dvd, gds);
        gmbs = gm.mul_add(dvgsteff_dvb, gmbs);
        gm *= dvgsteff_dvg;
        gmbs *= dvbseff_dvb;

        // Substrate current.
        let tmp = p.binned.alpha1.mul_add(leff, p.binned.alpha0);
        let (isub, gbgs, gbds, gbbs) = if tmp <= 0.0 || p.binned.beta0 <= 0.0 {
            (0.0, 0.0, 0.0, 0.0)
        } else {
            let t2 = tmp / leff;
            let (t1, dt1_dvg, dt1_dvd, dt1_dvb) = if diff_vds > p.binned.beta0 / EXP_THRESHOLD {
                let t0 = -p.binned.beta0 / diff_vds;
                let t1 = t2 * diff_vds * t0.exp();
                let t3 = t1 / diff_vds * (t0 - 1.0);
                (
                    t1,
                    t3 * dvdseff_dvg,
                    t3 * (dvdseff_dvd - 1.0),
                    t3 * dvdseff_dvb,
                )
            } else {
                let t3 = t2 * MIN_EXP;
                (
                    t3 * diff_vds,
                    -t3 * dvdseff_dvg,
                    t3 * (1.0 - dvdseff_dvd),
                    -t3 * dvdseff_dvb,
                )
            };
            let isub = t1 * idsa;
            let mut gbg = idsa.mul_add(dt1_dvg, t1 * didsa_dvg);
            let mut gbd = idsa.mul_add(dt1_dvd, t1 * didsa_dvd);
            let mut gbb = idsa.mul_add(dt1_dvb, t1 * didsa_dvb);
            gbd = gbg.mul_add(dvgsteff_dvd, gbd);
            gbb = gbg.mul_add(dvgsteff_dvb, gbb);
            gbg *= dvgsteff_dvg;
            gbb *= dvbseff_dvb;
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
            thetavth,
            abulk_over_vgst2vtm,
            cv: CvIntermediates {
                vtm,
                cox,
                tox,
                phi,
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

/// `@inst[param]` values C's `b3ask.c` reads from the instance after a load.
impl DcEvaluation {
    /// The value of a DC operating-point ask keyword, before multiplicity.
    /// These are C's `IFparm` keywords; `cbs`/`cbd` are capacitances in C and are
    /// therefore absent, while `ibs`/`ibd` are the junction currents. Charge,
    /// NQS, noise and gate-current asks are not part of this core.
    #[must_use = "the returned option distinguishes a supported operating-point observation from an unknown keyword"]
    pub fn ask(&self, keyword: &str) -> Option<f64> {
        match keyword.to_ascii_lowercase().as_str() {
            "id" => Some(self.ids),
            "gm" => Some(self.gm),
            "gds" => Some(self.gds),
            "gmbs" => Some(self.gmbs),
            "gbd" => Some(self.gbd),
            "gbs" => Some(self.gbs),
            "vth" => Some(self.von),
            "vbs" => Some(self.vbs),
            "vgs" => Some(self.vgs),
            "vds" => Some(self.vds),
            "vdsat" => Some(self.vdsat),
            "ibs" => Some(self.cbs),
            "ibd" => Some(self.cbd),
            _ => None,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use model_kernel_api::taylor::{GuardTrace, arithmetic::Series};

    fn sample(germ: Series, time: f64) -> f64 {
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

    fn check_chain(value: Series, slope: Series, coordinate: Series, order: usize) {
        for n in 0..order {
            let expected = (0..=n)
                .map(|k| {
                    slope.coefficient(k) * (n - k + 1) as f64 * coordinate.coefficient(n - k + 1)
                })
                .sum::<f64>();
            close((n + 1) as f64 * value.coefficient(n + 1), expected);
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
                check_chain(germ.vbseff, germ.dvbseff_dvb, voltage, 12);
                check_chain(germ.phis, germ.dphis_dvb, germ.vbseff, 12);
                check_chain(germ.sqrt_phis, germ.dsqrt_phis_dvb, germ.vbseff, 12);
                // Near the clamp, do not evaluate outside the selected germ.
                let time = if bias.abs() < 1e-6 && bias != 0. {
                    1e-8
                } else {
                    1e-3
                };
                let point = body_surface(
                    sample(voltage, time),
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
                    close(sample(value, time), expected);
                }
            }
        }
        Ok(())
    }
}
