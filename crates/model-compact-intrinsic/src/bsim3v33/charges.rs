// BSIM3v3.3.0 numerical extraction from codeandsolder/ngspice-rs-fast
// revision 439ea0903380e7f5e2a651653f595150bad61e9e. See package LICENSE.
//! BSIM3v3.3 charge (C-V) model, a port of `b3ld.c`'s charge block.
//!
//! Each quasi-static CAPMOD selects its own constitutive law.
//!
//! This ports the `capMod == 3` path (C's default, the "charge thickness"
//! model): the C-V preamble (`VbseffCV`, `CoxWL`, the `noff`/`voffcv`
//! `Vgsteff`), the CTM charge/capacitance block, bias-dependent overlap
//! capacitances for `capMod >= 2`, and composes independently evaluated
//! source/drain junction charge. CAPMOD 0, 1 and 2 use the earlier
//! partitioned channel laws, with constant, abrupt, or smoothed overlap.
//!
//! Every output keeps C's sign convention: charges on the gate, bulk and
//! drain and the nine `c*xb` capacitance derivatives, before the multiplicity
//! multiplier and before the overlap-charge adjustment the caller performs.
#![expect(
    clippy::similar_names,
    reason = "C-translated equation symbols keep their original distinct names for source-level audit"
)]
#![expect(
    clippy::too_many_lines,
    reason = "a complete translated C numerical routine remains contiguous for equation parity review"
)]

use super::dc::{Bias, CvIntermediates, DcEvaluation};
use super::defaults::ModelDefaults;
use super::setup::InstanceSetup;
use super::{Error, Result};
use crate::differential::Jet;
use model_kernel_api::taylor::{GuardPredicate, GuardRecorder, arithmetic::Scalar};
use std::cmp::Ordering;

mod earlier;

const EXP_THRESHOLD: f64 = 34.0;
const MIN_EXP: f64 = 1.713_908_431e-15;
const MAX_EXP: f64 = 5.834_617_425e14;
/// `b3ld.c` `EPSSI` (rounded, not the platform's permittivity).
const EPS_SI: f64 = 1.035_94e-10;
/// `b3ld.c` `DELTA_1`.
const DELTA_1: f64 = 0.02;
/// `b3ld.c` `DELTA_3`.
const DELTA_3: f64 = 0.02;
/// `b3ld.c` `DELTA_4`.
const DELTA_4: f64 = 0.02;

/// Intrinsic charges, the nine capacitance derivatives and the junction C-V
/// of one `b3ld.c` charge evaluation at a fixed bias.
///
/// Charges are the mode-selected intrinsic instance values before the
/// multiplicity multiplier and the overlap-charge adjustment. `qbs`/`qbd` are C's `CKTstate0` junction charges.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ChargeEvaluation<S = f64> {
    /// Intrinsic gate charge (C `qgate` after the selected charge block).
    pub qgate: S,
    /// Intrinsic bulk charge (C `qbulk`).
    pub qbulk: S,
    /// Intrinsic drain charge (C `qdrn`).
    pub qdrn: S,
    /// Intrinsic source charge (C `qsrc`, from the XPART partition).
    pub qsrc: S,
    /// C `here->BSIM3cggb`.
    pub cggb: S,
    /// C `here->BSIM3cgdb`.
    pub cgdb: S,
    /// C `here->BSIM3cgsb`.
    pub cgsb: S,
    /// C `here->BSIM3cdgb`.
    pub cdgb: S,
    /// C `here->BSIM3cddb`.
    pub cddb: S,
    /// C `here->BSIM3cdsb`.
    pub cdsb: S,
    /// C `here->BSIM3cbgb`.
    pub cbgb: S,
    /// C `here->BSIM3cbdb`.
    pub cbdb: S,
    /// C `here->BSIM3cbsb`.
    pub cbsb: S,
    /// Bias-dependent gate-drain overlap capacitance (C `here->BSIM3cgdo`).
    pub cgdo: S,
    /// Bias-dependent gate-source overlap capacitance (C `here->BSIM3cgso`).
    pub cgso: S,
    /// Gate-bulk overlap capacitance (C `pParam->BSIM3cgbo`).
    pub cgbo: S,
    /// Gate-drain overlap charge (C `qgdo`), for the gate/drain adjustment.
    pub qgdo: S,
    /// Gate-source overlap charge (C `qgso`).
    pub qgso: S,
    /// Source junction capacitance (C `here->BSIM3capbs`).
    pub capbs: S,
    /// Drain junction capacitance (C `here->BSIM3capbd`).
    pub capbd: S,
    /// Source junction charge (C `CKTstate0[here->BSIM3qbs]`).
    pub qbs: S,
    /// Drain junction charge (C `CKTstate0[here->BSIM3qbd]`).
    pub qbd: S,
    /// Direct gate/drain/bulk charge partials in the effective body coordinate.
    /// Retain the physical derivatives before translating to C source columns.
    pub(super) body_partials: [S; 3],
    /// Inversion charge for the noise model (C `here->BSIM3qinv`).
    pub qinv: S,
}

impl<S: Scalar> ChargeEvaluation<S> {
    /// C's overlap-charge adjustment and `qd`/`qb` derivation, in C's order.
    ///
    /// `mode` is the DC mode (>= 0 normal, < 0 inverse). Returns
    /// `CKTstate0`'s `qg`, `qd` and `qb` (C's `qgate`/`qdrn` are updated in
    /// place because the terminal currents read them).
    #[must_use = "the returned charges include the overlap contributions and terminal-mode redistribution"]
    pub fn with_overlap(&self, mode: i8, vgb: S) -> OverlapCharges<S> {
        let qgd = self.qgdo;
        let qgs = self.qgso;
        let qgb = self.cgbo * vgb;
        let qgate = self.qgate + qgd + qgs + qgb;
        let qbulk = self.qbulk - qgb;
        let (qdrn, qsrc) = if mode >= 0 {
            let qdrn = self.qdrn - qgd;
            (qdrn, -(qgate + qbulk + qdrn))
        } else {
            let qsrc = self.qdrn - qgs;
            (-(qgate + qbulk + qsrc), qsrc)
        };
        OverlapCharges {
            qgate,
            qbulk,
            qdrn,
            qsrc,
            // C stores the state after the adjustment; the junction charges
            // are already on the bulk/drain nodes.
            qg: qgate,
            qd: qdrn - self.qbd,
            qb: qbulk + self.qbd + self.qbs,
        }
    }
}

/// C's `qgate`/`qbulk`/`qdrn`/`qsrc` after the overlap-charge adjustment and
/// the `CKTstate0` charge values `b3ask.c` reports.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct OverlapCharges<S = f64> {
    /// Gate charge including overlaps and gate-bulk.
    pub qgate: S,
    /// Bulk charge including gate-bulk.
    pub qbulk: S,
    /// Drain charge including the gate-drain overlap.
    pub qdrn: S,
    /// Source charge (C solves it from the node-charge sum).
    pub qsrc: S,
    /// C `CKTstate0[here->BSIM3qg]`.
    pub qg: S,
    /// C `CKTstate0[here->BSIM3qd]`.
    pub qd: S,
    /// C `CKTstate0[here->BSIM3qb]`.
    pub qb: S,
}

/// The BSIM3 charge core for one defaulted model and one set-up instance.
#[derive(Debug, Clone, Copy)]
pub struct ChargeModel<'a> {
    /// The defaulted model (`b3set.c`).
    pub model: &'a ModelDefaults,
    /// This instance's effective parameters (`b3temp.c`).
    pub setup: &'a InstanceSetup,
}

/// Intrinsic charges and their source-referenced derivatives before overlap.
struct ChannelCharge<S = f64> {
    qgate: S,
    qbulk: S,
    qdrn: S,
    qsrc: S,
    cggb: S,
    cgdb: S,
    cgsb: S,
    cdgb: S,
    cddb: S,
    cdsb: S,
    cbgb: S,
    cbdb: S,
    cbsb: S,
    qinv: S,
    body_partials: [S; 3],
}

impl<S: Scalar> ChannelCharge<S> {
    fn differentiated(gate: Jet<S>, bulk: Jet<S>, drain: Jet<S>, source: Jet<S>, qinv: S) -> Self {
        let [cggb, cgdb, cgb] = gate.gradient;
        let [cdgb, cddb, cdb] = drain.gradient;
        let [cbgb, cbdb, cbb] = bulk.gradient;
        Self {
            qgate: gate.value,
            qbulk: bulk.value,
            qdrn: drain.value,
            qsrc: source.value,
            cggb,
            cgdb,
            cgsb: -(cggb + cgdb + cgb),
            cdgb,
            cddb,
            cdsb: -(cdgb + cddb + cdb),
            cbgb,
            cbdb,
            cbsb: -(cbgb + cbdb + cbb),
            body_partials: [cgb, cdb, cbb],
            qinv,
        }
    }
}

/// Common C-V overdrive and effective body-potential intermediates.
/// Derivatives here use the DC core's effective body coordinate.
#[derive(Clone, Copy)]
struct CvPreamble<S = f64> {
    body: S,
    body_slope: S,
    overdrive: S,
    gradient: [S; 3],
}

impl ChargeModel<'_> {
    /// Evaluate the charge model at `bias`, reusing the DC evaluation's
    /// intermediates.
    ///
    /// # Errors
    /// An unsupported charge selector or a nonfinite result.
    pub(super) fn evaluate_law<S: Scalar, const PHYSICAL: bool>(
        &self,
        dc: &DcEvaluation<S>,
        bias: Bias<S>,
        [drain, source]: [crate::MosJunctionPoint<S>; 2],
        guards: &mut GuardRecorder<'_>,
    ) -> Result<ChargeEvaluation<S>> {
        let p = self.setup;
        let capmod = self.model.values.capmod.value;
        let vgs = bias.vgs;
        let vds = bias.vds;
        let channel = match capmod {
            0 => self.capmod_zero(dc, bias, guards),
            1 | 2 => self.capmod_one_two(dc, self.cv_preamble(&dc.cv, guards), capmod, guards),
            3 => self.ctm::<S, PHYSICAL>(dc, self.cv_preamble(&dc.cv, guards), guards),
            _ => {
                return Err(Error::unsupported(
                    "unqualified BSIM3 charge selector",
                    "b3ld.c",
                ));
            }
        };
        // Shared overlap and junction assembly, independently of intrinsic law.
        let cgdo_param = p.cgdo;
        let cgso_param = p.cgso;
        let ck = p.binned.ckappa;
        let vgd = vgs - vds;

        let mut overlap = |voltage: S, base, extra, site| match capmod {
            0 => (S::constant(base), voltage.scale(base)),
            1 => earlier::abrupt_overlap(voltage, base, extra, ck, site, guards),
            _ => overlap_cv(voltage, base, extra, ck),
        };
        let (cgdo, qgdo) = overlap(vgd, cgdo_param, p.weff_cv * p.binned.cgdl, 150);
        let (cgso, qgso) = overlap(vgs, cgso_param, p.weff_cv * p.binned.cgsl, 151);

        let cgbo = S::constant(p.derived.cgbo);

        let (qbs, capbs) = (source.charge_c, source.capacitance_f);
        let (qbd, capbd) = (drain.charge_c, drain.capacitance_f);

        let result = ChargeEvaluation {
            qgate: channel.qgate,
            qbulk: channel.qbulk,
            qdrn: channel.qdrn,
            qsrc: channel.qsrc,
            cggb: channel.cggb,
            cgdb: channel.cgdb,
            cgsb: channel.cgsb,
            cdgb: channel.cdgb,
            cddb: channel.cddb,
            cdsb: channel.cdsb,
            cbgb: channel.cbgb,
            cbdb: channel.cbdb,
            cbsb: channel.cbsb,
            cgdo,
            cgso,
            cgbo,
            qgdo,
            qgso,
            capbs,
            capbd,
            qbs,
            qbd,
            qinv: channel.qinv,
            body_partials: channel.body_partials,
        };
        for (name, value) in [
            ("qgate", result.qgate),
            ("qbulk", result.qbulk),
            ("qdrn", result.qdrn),
            ("qsrc", result.qsrc),
            ("qbs", result.qbs),
            ("qbd", result.qbd),
            ("capbs", result.capbs),
            ("capbd", result.capbd),
            ("cggb", result.cggb),
            ("cgdb", result.cgdb),
            ("cgsb", result.cgsb),
            ("cdgb", result.cdgb),
            ("cddb", result.cddb),
            ("cdsb", result.cdsb),
            ("cbgb", result.cbgb),
            ("cbdb", result.cbdb),
            ("cbsb", result.cbsb),
            ("cgdo", result.cgdo),
            ("cgso", result.cgso),
            ("cgbo", result.cgbo),
            ("qgdo", result.qgdo),
            ("qgso", result.qgso),
            ("qinv", result.qinv),
        ] {
            if !value.is_finite() {
                return Err(Error::Numerical {
                    context: "BSIM3 charge evaluation (bsim3/b3ld.c)".into(),
                    message: format!("{name} is not finite"),
                });
            }
        }
        Ok(result)
    }

    fn cv_preamble<S: Scalar>(
        &self,
        cv: &CvIntermediates<S>,
        guards: &mut GuardRecorder<'_>,
    ) -> CvPreamble<S> {
        let p = self.setup;
        let (vbseff_cv, dvbseff_cv_dvb) =
            if guards.select(80, GuardPredicate::Less, cv.vbseff, S::constant(0.), true) {
                (cv.vbseff, S::constant(1.))
            } else {
                (S::constant(cv.phi) - cv.phis, -cv.d_phis_dvb)
            };
        let noff = cv.n.scale(p.binned.noff);
        let dnoff_dvd = cv.d_n_dvd.scale(p.binned.noff);
        let dnoff_dvb = cv.d_n_dvb.scale(p.binned.noff);
        let t0 = noff.scale(cv.vtm);
        let vgst = cv.vgst.offset(-p.binned.voffcv);
        let vgst_nvt = vgst / t0;
        let (vgsteff, dvgsteff_dvg, dvgsteff_dvd, dvgsteff_dvb) = if guards.select(
            81,
            GuardPredicate::Greater,
            vgst_nvt,
            S::constant(EXP_THRESHOLD),
            true,
        ) {
            (vgst, cv.d_vgs_eff_dvg, -cv.d_vth_dvd, -cv.d_vth_dvb)
        } else if guards.select(
            82,
            GuardPredicate::Less,
            vgst_nvt,
            S::constant(-EXP_THRESHOLD),
            true,
        ) {
            let vgsteff = t0.scale(MIN_EXP.ln_1p());
            let dvd = vgsteff / noff;
            (vgsteff, S::constant(0.), dvd * dnoff_dvd, dvd * dnoff_dvb)
        } else {
            // Scaled softplus: the positive-side identity retains the
            // small nonlinear tail without subtracting nearly equal
            // large terms in its voltage and scale derivatives.
            let magnitude = vgst_nvt.abs();
            let tail = (-magnitude).exp();
            let log_tail = tail.ln_1p();
            let denominator = tail.offset(1.);
            let (vgsteff, dvg) = if vgst_nvt.compare(0.) == Some(Ordering::Less) {
                (t0 * log_tail, tail / denominator)
            } else {
                (t0.mul_add(log_tail, vgst), denominator.recip())
            };
            let scale_slope = (magnitude * tail / denominator + log_tail).scale(cv.vtm);
            let dvd = scale_slope.mul_add(dnoff_dvd, -dvg * cv.d_vth_dvd);
            let dvb = scale_slope.mul_add(dnoff_dvb, -dvg * cv.d_vth_dvb);
            (vgsteff, dvg * cv.d_vgs_eff_dvg, dvd, dvb)
        };
        CvPreamble {
            body: vbseff_cv,
            body_slope: dvbseff_cv_dvb,
            overdrive: vgsteff,
            gradient: [dvgsteff_dvg, dvgsteff_dvd, dvgsteff_dvb],
        }
    }

    fn ctm<S: Scalar, const PHYSICAL: bool>(
        &self,
        dc: &DcEvaluation<S>,
        preamble: CvPreamble<S>,
        guards: &mut GuardRecorder<'_>,
    ) -> ChannelCharge<S> {
        let c = S::constant;
        let p = self.setup;
        let m = self.model;
        let cv = &dc.cv;
        let vds_mode = dc.vds;
        let cox = c(m.oxide_capacitance);
        let cox_wl = cox * c(p.weff_cv) * c(p.leff_cv);
        let CvPreamble {
            body: vbseff_cv,
            body_slope: dvbseff_cv_dvb,
            overdrive: vgsteff,
            gradient: [dvgsteff_dvg, dvgsteff_dvd, dvgsteff_dvb],
        } = preamble;
        // ---- capMod == 3, the charge-thickness model (CTM).
        let vfbzb = c(p.vfbzb);
        let v3 = vfbzb - cv.vgs_eff + vbseff_cv - c(DELTA_3);
        let discriminant_addend = c(4.0) * c(DELTA_3) * vfbzb.abs();
        let t0 = if PHYSICAL && p.vfbzb == 0. {
            c(0.)
        } else {
            v3.mul_add(v3, discriminant_addend).sqrt()
        };
        let (flatband_drop, t1) = if PHYSICAL && p.vfbzb == 0. {
            if guards.select(120, GuardPredicate::Less, v3, c(0.), true) {
                (c(0.), c(0.))
            } else {
                (v3, c(1.))
            }
        } else if v3.value() < 0. {
            let conjugate = t0 - v3;
            let drop = c(0.5) * discriminant_addend / conjugate;
            (drop, drop / t0)
        } else {
            (Scalar::midpoint(v3, t0), Scalar::midpoint(c(1.0), v3 / t0))
        };
        let vfbeff = vfbzb - flatband_drop;
        let dvfbeff_dvg = t1 * cv.d_vgs_eff_dvg;
        let dvfbeff_dvb = -t1 * dvbseff_cv_dvb;

        let tox = c(m.values.tox.value);
        // C `Tox = 1.0e8 * model->BSIM3tox` (centimetres for the ACDE exponent).
        let mut tox_cm = c(1.0e8) * tox;
        let t0 = (cv.vgs_eff - vbseff_cv - vfbzb) / tox_cm;
        let dt0_dvg = cv.d_vgs_eff_dvg / tox_cm;
        let dt0_dvb = -dvbseff_cv_dvb / tox_cm;

        let acde = c(p.binned.acde);
        let ldeb = c(p.derived.ldeb);
        let tmp = t0 * acde;
        let (tcen, mut dtcen_dvg, mut dtcen_dvb) = if guards.select(
            121,
            GuardPredicate::Greater,
            tmp,
            c(-EXP_THRESHOLD),
            p.binned.acde != 0.,
        ) && guards.select(
            122,
            GuardPredicate::Less,
            tmp,
            c(EXP_THRESHOLD),
            p.binned.acde != 0.,
        ) {
            let tcen = ldeb * tmp.exp();
            let mut dvg = acde * tcen;
            let dvb = dvg * dt0_dvb;
            dvg = dvg * dt0_dvg;
            (tcen, dvg, dvb)
        } else if tmp.compare(-EXP_THRESHOLD) != Some(Ordering::Greater) {
            (ldeb * c(MIN_EXP), c(0.0), c(0.0))
        } else {
            (ldeb * c(MAX_EXP), c(0.0), c(0.0))
        };

        let link = c(1.0e-3) * tox;
        // C reuses V3/V4/T1 here, after the Vfb-eff computation.
        let v3 = ldeb - tcen - link;
        let v4 = (c(4.0) * link).mul_add(ldeb, v3 * v3).sqrt();
        let tcen = if p.derived.ldeb > 0. && tcen.value() >= 0. {
            tcen * (c(2.0) * (ldeb / (ldeb + tcen + link + v4)))
        } else {
            ldeb - Scalar::midpoint(v3, v4)
        };
        let t1 = Scalar::midpoint(c(1.0), v3 / v4);
        dtcen_dvg = dtcen_dvg * t1;
        dtcen_dvb = dtcen_dvb * t1;

        let ccen = c(EPS_SI) / tcen;
        let t2 = cox / (cox + ccen);
        let coxeff = t2 * ccen;
        let t3 = -ccen / tcen;
        let mut dcoxeff_dvg = t2 * t2 * t3;
        let dcoxeff_dvb = dcoxeff_dvg * dtcen_dvb;
        dcoxeff_dvg = dcoxeff_dvg * dtcen_dvg;
        let cox_wl_cen = cox_wl * coxeff / cox;

        let qac0 = -cox_wl_cen * flatband_drop;
        let qov_cox = qac0 / coxeff;
        let dqac0_dvg = qov_cox.mul_add(dcoxeff_dvg, cox_wl_cen * dvfbeff_dvg);
        let dqac0_dvb = qov_cox.mul_add(dcoxeff_dvb, cox_wl_cen * dvfbeff_dvb);

        // Poly-gate depletion share of the bulk charge.
        let k1ox = c(p.derived.k1ox);
        let t0 = c(0.5) * k1ox;
        let t3 = cv.vgs_eff - vfbeff - vbseff_cv - vgsteff;
        let negative_depletion =
            guards.select(123, GuardPredicate::Less, t3, c(0.), p.derived.k1ox != 0.);
        let (t1, t2) = if p.derived.k1ox == 0. {
            (c(0.0), c(0.0))
        } else if negative_depletion {
            (t0 + t3 / k1ox, cox_wl_cen)
        } else {
            let t1 = t0.mul_add(t0, t3).sqrt();
            (t1, cox_wl_cen * t0 / t1)
        };

        let potential_drop = if p.derived.k1ox == 0. {
            c(0.0)
        } else if negative_depletion {
            t3 / k1ox
        } else if t0.value() >= 0. {
            t3 / (t1 + t0)
        } else {
            t1 - t0
        };
        let qsub0 = cox_wl_cen * k1ox * potential_drop;
        let qov_cox = qsub0 / coxeff;
        let dqsub0_dvg = qov_cox.mul_add(
            dcoxeff_dvg,
            t2 * (cv.d_vgs_eff_dvg - dvfbeff_dvg - dvgsteff_dvg),
        );
        let dqsub0_dvd = -t2 * dvgsteff_dvd;
        let dqsub0_dvb = qov_cox.mul_add(
            dcoxeff_dvb,
            -t2 * (dvfbeff_dvb + dvbseff_cv_dvb + dvgsteff_dvb),
        );

        // Gate-bias-dependent surface potential (C's "Delta Phis").
        let (denomi, t0) = if p.derived.k1ox <= 0. {
            (
                c(0.25) * c(p.binned.moin) * c(cv.vtm),
                c(0.5) * c(p.derived.sqrtphi),
            )
        } else {
            (
                c(p.binned.moin) * c(cv.vtm) * k1ox * k1ox,
                k1ox * c(p.derived.sqrtphi),
            )
        };
        let t1 = c(2.0).mul_add(t0, vgsteff);
        let delta_phi = c(cv.vtm) * (t1 * vgsteff / denomi).ln_1p();
        let ddelta_phi_dvg = c(2.0) * c(cv.vtm) * (t1 - t0) / Scalar::mul_add(t1, vgsteff, denomi);

        // Effective gate overdrive, `VgDP`.
        let t0 = vgsteff - delta_phi - c(0.001);
        let dt0_dvg = c(1.0) - ddelta_phi_dvg;
        let t1 = Scalar::mul_add(vgsteff, c(0.004), t0 * t0).sqrt();
        let vgdp = if t0.value() < 0. {
            c(0.002) * vgsteff / (t1 - t0)
        } else {
            Scalar::midpoint(t0, t1)
        };
        let dvgdp_dvg = Scalar::midpoint(dt0_dvg, t0.mul_add(dt0_dvg, c(0.002)) / t1);

        // Bias-dependent channel thickness for the inversion charge.
        let t3 = c(4.0) * (cv.vth - vfbzb - c(cv.phi));
        tox_cm = tox_cm + tox_cm;
        let (t0, dt0_dvd, dt0_dvb) = if guards.select(124, GuardPredicate::Less, t3, c(0.), true) {
            (
                (vgsteff + c(1.0e-20)) / tox_cm,
                dvgsteff_dvd / tox_cm,
                dvgsteff_dvb / tox_cm,
            )
        } else {
            (
                (vgsteff + t3) / tox_cm,
                c(4.0).mul_add(cv.d_vth_dvd, dvgsteff_dvd) / tox_cm,
                c(4.0).mul_add(cv.d_vth_dvb, dvgsteff_dvb) / tox_cm,
            )
        };
        let tmp = (c(0.7) * t0.ln()).exp();
        let t1 = c(1.0) + tmp;
        let t2 = c(0.7) * tmp / (t0 * tox_cm);
        let tcen = c(1.9e-9) / t1;
        let mut dtcen_dvg2 = -c(1.9e-9) * t2 / t1 / t1;
        let mut dtcen_dvd = tox_cm * dtcen_dvg2;
        let dtcen_dvb2 = dtcen_dvd * dt0_dvb;
        dtcen_dvd = dtcen_dvd * dt0_dvd;
        dtcen_dvg2 = dtcen_dvg2 * dvgsteff_dvg;

        let ccen = c(EPS_SI) / tcen;
        let t0 = cox / (cox + ccen);
        let coxeff = t0 * ccen;
        let t1 = -ccen / tcen;
        let mut dcoxeff_dvg = t0 * t0 * t1;
        let dcoxeff_dvd = dcoxeff_dvg * dtcen_dvd;
        let dcoxeff_dvb = dcoxeff_dvg * dtcen_dvb2;
        dcoxeff_dvg = dcoxeff_dvg * dtcen_dvg2;
        let cox_wl_cen = cox_wl * coxeff / cox;

        // Effective drain voltage for C-V.
        let abulk_cv = cv.abulk0 * c(p.thermal.abulkcvfactor);
        let dabulk_cv_dvb = c(p.thermal.abulkcvfactor) * cv.d_abulk0_dvb;
        let vdsat_cv = vgdp / abulk_cv;
        let t0 = vdsat_cv - vds_mode - c(DELTA_4);
        let dt0_dvg = dvgdp_dvg / abulk_cv;
        let dt0_dvb = -vdsat_cv * dabulk_cv_dvb / abulk_cv;
        let t1 = (c(4.0) * c(DELTA_4)).mul_add(vdsat_cv, t0 * t0).sqrt();
        let dt1_dvg0 = (t0 + c(DELTA_4) + c(DELTA_4)) / t1;
        let dt1_dvd = -t0 / t1;
        let dt1_dvb0 = dt1_dvg0 * dt0_dvb;
        let dt1_dvg = dt1_dvg0 * dt0_dvg;
        let (mut vdseff_cv, mut dvdseff_cv_dvg, dvdseff_cv_dvd, mut dvdseff_cv_dvb) =
            if t0.value() >= 0. {
                (
                    if vdsat_cv.value() > 0. {
                        vds_mode * (c(2.0) * (vdsat_cv / (vdsat_cv + vds_mode + c(DELTA_4) + t1)))
                    } else {
                        vdsat_cv - Scalar::midpoint(t0, t1)
                    },
                    c(0.5) * (dt0_dvg - dt1_dvg),
                    c(0.5) * (c(1.0) - dt1_dvd),
                    c(0.5) * (dt0_dvb - dt1_dvb0),
                )
            } else {
                let twice_delta = c(DELTA_4) + c(DELTA_4);
                let t3 = twice_delta / (t1 - t0);
                let t4 = c(1.0) - t3;
                let t5 = vdsat_cv * t3 / (t1 - t0);
                (
                    vdsat_cv * t4,
                    t5.mul_add(dt1_dvg - dt0_dvg, dt0_dvg * t4),
                    t5 * (dt1_dvd + c(1.0)),
                    // Differentiate VdsatCV * T4. Upstream b3ld.c uses
                    // (1 - T5) here, omitting T4 in the product rule.
                    t5.mul_add(dt1_dvb0, dt0_dvb * (t4 - t5)),
                )
            };
        // C zeroes VdseffCV's gate/body derivatives at Vds = 0 (not the drain
        // one, which the published code leaves alone).
        if vds_mode.is_zero() {
            vdseff_cv = c(0.0);
            dvdseff_cv_dvg = c(0.0);
            dvdseff_cv_dvb = c(0.0);
        }

        // Gate charge and its derivatives.
        let t0 = abulk_cv * vdseff_cv;
        let t1 = vgdp;
        let t2 = c(12.0) * (c(0.5).mul_add(-t0, t1) + c(1.0e-20));
        let t3 = t0 / t2;
        let t4 = (c(12.0) * t3).mul_add(-t3, c(1.0));
        let partition_overdrive = if PHYSICAL { t1 + c(1e-20) } else { t1 };
        let t5 = abulk_cv
            * (c(6.0) * t0 * c(4.0).mul_add(partition_overdrive, -t0) / (t2 * t2) - c(0.5));
        let t6 = t5 * vdseff_cv / abulk_cv;

        let qgate = cox_wl_cen * t0.mul_add(-(c(0.5) - t3), t1);
        let qinoi = qgate;
        let qov_cox = qgate / coxeff;
        let mut cgg1 = cox_wl_cen * t5.mul_add(dvdseff_cv_dvg, t4 * dvgdp_dvg);
        let cgd1 = qov_cox.mul_add(
            dcoxeff_dvd,
            cgg1.mul_add(dvgsteff_dvd, cox_wl_cen * t5 * dvdseff_cv_dvd),
        );
        let cgb1 = qov_cox.mul_add(
            dcoxeff_dvb,
            cgg1.mul_add(
                dvgsteff_dvb,
                cox_wl_cen * t6.mul_add(dabulk_cv_dvb, t5 * dvdseff_cv_dvb),
            ),
        );
        cgg1 = qov_cox.mul_add(dcoxeff_dvg, cgg1 * dvgsteff_dvg);

        // Bulk charge and its derivatives.
        let t7 = c(1.0) - abulk_cv;
        let t8 = t2 * t2;
        let t9 = c(12.0) * t7 * t0 * t0 / (t8 * abulk_cv);
        let t10 = t9 * dvgdp_dvg;
        let t11 = -t7 * t5 / abulk_cv;
        let t12 = -Scalar::mul_add(
            vdseff_cv,
            c(0.5) - t0 / t2,
            t9 * partition_overdrive / abulk_cv,
        );

        let qbulk = cox_wl_cen * t7 * c(0.5).mul_add(vdseff_cv, -(t0 * vdseff_cv / t2));
        let qov_cox = qbulk / coxeff;
        let mut cbg1 = cox_wl_cen * t11.mul_add(dvdseff_cv_dvg, t10);
        let cbd1 = qov_cox.mul_add(
            dcoxeff_dvd,
            cbg1.mul_add(dvgsteff_dvd, cox_wl_cen * t11 * dvdseff_cv_dvd),
        );
        let cbb1 = qov_cox.mul_add(
            dcoxeff_dvb,
            cbg1.mul_add(
                dvgsteff_dvb,
                cox_wl_cen * t12.mul_add(dabulk_cv_dvb, t11 * dvdseff_cv_dvb),
            ),
        );
        cbg1 = qov_cox.mul_add(dcoxeff_dvg, cbg1 * dvgsteff_dvg);

        // Source charge partition (XPART: > 0.5 = 0/100, < 0.5 = 40/60).
        let xpart = m.values.xpart.value;
        let (qsrc, csg, csd, mut csb);
        if xpart > 0.5 {
            let qsrc0 = -cox_wl_cen * (t1 / c(2.0) + t0 / c(4.0) - c(0.5) * t0 * t0 / t2);
            let qov_cox = qsrc0 / coxeff;
            let t2 = t2 + t2;
            let t3 = t2 * t2;
            let t7p = -(c(0.25) - c(12.0) * t0 * c(4.0).mul_add(partition_overdrive, -t0) / t3);
            let t4p = -(c(0.5) + c(24.0) * t0 * t0 / t3) * dvgdp_dvg;
            let t5p = t7p * abulk_cv;
            let t6p = t7p * vdseff_cv;
            let csg0 = cox_wl_cen * t5p.mul_add(dvdseff_cv_dvg, t4p);
            let csd0 = qov_cox.mul_add(
                dcoxeff_dvd,
                csg0.mul_add(dvgsteff_dvd, cox_wl_cen * t5p * dvdseff_cv_dvd),
            );
            let csb0 = qov_cox.mul_add(
                dcoxeff_dvb,
                csg0.mul_add(
                    dvgsteff_dvb,
                    cox_wl_cen * t6p.mul_add(dabulk_cv_dvb, t5p * dvdseff_cv_dvb),
                ),
            );
            let csg1 = qov_cox.mul_add(dcoxeff_dvg, csg0 * dvgsteff_dvg);
            qsrc = qsrc0;
            csg = csg1;
            csd = csd0;
            csb = csb0;
        } else if xpart < 0.5 {
            // 40/60 partition, C's default (`b3set.c` xpart = 0).
            let t2 = t2 / c(12.0);
            let t3 = c(0.5) * cox_wl_cen / (t2 * t2);
            let t4 = Scalar::mul_add(
                t1,
                Scalar::mul_add(t1, t1 - c(4.0) * t0 / c(3.0), c(2.0) * t0 * t0 / c(3.0)),
                -(c(2.0) * t0 * t0 * t0 / c(15.0)),
            );
            let qsrc0 = -t3 * t4;
            let qov_cox = qsrc0 / coxeff;
            let t8 = (c(0.4) * t0).mul_add(t0, c(4.0) / c(3.0) * t1 * (t1 - t0));
            let t5 = t3.mul_add(
                -Scalar::mul_add(
                    t1,
                    c(3.0).mul_add(t1, -(c(8.0) * t0 / c(3.0))),
                    c(2.0) * t0 * t0 / c(3.0),
                ),
                -c(2.0) * qsrc0 / t2,
            );
            let t6 = abulk_cv * t3.mul_add(t8, qsrc0 / t2);
            let t7 = t6 * vdseff_cv / abulk_cv;
            let csg0 = t6.mul_add(dvdseff_cv_dvg, t5 * dvgdp_dvg);
            let csd0 =
                qov_cox.mul_add(dcoxeff_dvd, t6.mul_add(dvdseff_cv_dvd, csg0 * dvgsteff_dvd));
            let csb0 = qov_cox.mul_add(
                dcoxeff_dvb,
                t7.mul_add(
                    dabulk_cv_dvb,
                    t6.mul_add(dvdseff_cv_dvb, csg0 * dvgsteff_dvb),
                ),
            );
            let csg1 = qov_cox.mul_add(dcoxeff_dvg, csg0 * dvgsteff_dvg);
            qsrc = qsrc0;
            csg = csg1;
            csd = csd0;
            csb = csb0;
        } else {
            let qsrc0 = -c(0.5) * qgate;
            qsrc = qsrc0;
            csg = -c(0.5) * cgg1;
            csd = -c(0.5) * cgd1;
            csb = -c(0.5) * cgb1;
        }

        // Fold the accumulation/subthreshold charges into gate and bulk.
        let qgate = qgate + qac0 + qsub0 - qbulk;
        let qbulk = qbulk - (qac0 + qsub0);
        let qdrn = -(qgate + qbulk + qsrc);

        let cbg = cbg1 - dqac0_dvg - dqsub0_dvg;
        let cbd = cbd1 - dqsub0_dvd;
        let mut cbb = cbb1 - dqac0_dvb - dqsub0_dvb;

        let cgg = cgg1 - cbg;
        let cgd = cgd1 - cbd;
        let mut cgb = cgb1 - cbb;
        cgb = cgb * cv.d_vbseff_dvb;
        cbb = cbb * cv.d_vbseff_dvb;
        csb = csb * cv.d_vbseff_dvb;

        let cggb = cgg;
        let cgsb = -(cgg + cgd + cgb);
        let cgdb = cgd;
        let cdgb = -(cgg + cbg + csg);
        let cdsb = cgg + cgd + cgb + cbg + cbd + cbb + csg + csd + csb;
        let cddb = -(cgd + cbd + csd);
        let cbgb = cbg;
        let cbsb = -(cbg + cbd + cbb);
        let cbdb = cbd;

        ChannelCharge {
            qgate,
            qbulk,
            qdrn,
            qsrc,
            cggb,
            cgdb,
            cgsb,
            cdgb,
            cddb,
            cdsb,
            cbgb,
            cbdb,
            cbsb,
            qinv: -qinoi,
            body_partials: [cgb, -(cgb + cbb + csb), cbb],
        }
    }
}

/// Bias-dependent overlap charge and its derivative. Rationalized
/// square-root offsets retain the small correction for large positive bias.
fn overlap_cv<S: Scalar>(v: S, base: f64, extra: f64, kappa: f64) -> (S, S) {
    let offset = v.offset(DELTA_1);
    let root = offset.mul_add(offset, S::constant(4.0 * DELTA_1)).sqrt();
    let negative_half = if offset.compare(0.) == Some(Ordering::Greater) {
        S::constant(-2.0 * DELTA_1) / (offset + root)
    } else {
        (offset - root).scale(0.5)
    };
    let ratio = negative_half.scale(-4.) / S::constant(kappa);
    let secondary = ratio.offset(1.).sqrt();
    let secondary_offset = ratio / secondary.offset(1.);
    let correction = secondary_offset / secondary * (-negative_half / root);
    let capacitance = S::constant(extra).mul_add(-correction, S::constant(base + extra));
    let charge = S::constant(extra).mul_add(
        -negative_half * (secondary_offset / secondary.offset(1.)),
        v.scale(base + extra),
    );
    (capacitance, charge)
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

    #[track_caller]
    fn close(actual: f64, expected: f64) {
        let tolerance = 2e-11_f64.mul_add(actual.abs().max(expected.abs()), 1e-26);
        assert!(
            actual.is_finite() && expected.is_finite() && (actual - expected).abs() <= tolerance,
            "{actual:.17e} != {expected:.17e}"
        );
    }

    // Independent analytic inputs emulate an upstream constitutive producer;
    // all voltage partials have known closed form, including n and vth.
    fn cv_inputs<S: Scalar>([gate, drain, body]: [S; 3]) -> CvIntermediates<S> {
        let vgs_eff = gate.scale(0.9);
        let vth = S::constant(0.7) - drain.scale(0.02) - body.scale(0.2);
        let n = S::constant(1.4) + drain.scale(0.04) - body.scale(0.1);
        let phis = S::constant(0.7) - body;
        let root = phis.sqrt();
        CvIntermediates {
            vtm: 0.028,
            cox: 0.01,
            tox: 1e-8,
            phi: 0.7,
            vgs_eff,
            d_vgs_eff_dvg: S::constant(0.9),
            vth,
            d_vth_dvd: S::constant(-0.02),
            d_vth_dvb: S::constant(-0.2),
            vgst: vgs_eff - vth,
            vbseff: body,
            d_vbseff_dvb: S::constant(1.),
            phis,
            d_phis_dvb: S::constant(-1.),
            sqrt_phis: root,
            d_sqrt_phis_dvb: S::constant(-0.5) / root,
            abulk0: S::constant(1.),
            d_abulk0_dvb: S::constant(0.),
            n,
            d_n_dvd: S::constant(0.04),
            d_n_dvb: S::constant(-0.1),
            vgsteff: S::constant(0.),
            d_vgsteff_dvg: S::constant(0.),
            d_vgsteff_dvd: S::constant(0.),
            d_vgsteff_dvb: S::constant(0.),
        }
    }

    #[test]
    fn cv_overdrive_series_and_partials_cover_all_exponential_regimes()
    -> std::result::Result<(), Box<dyn std::error::Error>> {
        use crate::{
            BoundParameters, ModelVariant, MosPolarity, ParameterScope,
            ParameterValue::Real,
            bsim3v33::{ModelDefaults, ModelSetup, SelectedVersion, bind_instance},
        };
        let params = BoundParameters::bind(
            ModelVariant::Bsim3V33,
            ParameterScope::Model,
            [("noff", Real(1.2)), ("voffcv", Real(0.03))],
        )?;
        let mut setup = ModelSetup::new(
            ModelDefaults::prepare(
                &params,
                MosPolarity::Nmos,
                300.15,
                SelectedVersion::select(None)?,
            )?,
            330.,
        )?;
        let instance =
            setup.prepare_instance(&bind_instance([("l", Real(1e-6)), ("w", Real(5e-6))])?)?;
        let model = ChargeModel {
            model: &instance.model,
            setup: &instance.setup,
        };
        for gate in [-3., 0.3, 0.8, 1.5, 4.] {
            for body in [-0.2, 0.1] {
                let base = [gate, 0.4, body];
                let rates = [0.12, -0.07, 0.02];
                let curve = [-0.01, 0.004, -0.003];
                let germs = std::array::from_fn(|i| {
                    Series::from_coefficients([base[i], rates[i], curve[i], 0., 0., 0., 0., 0., 0.])
                        .unwrap()
                });
                let mut trace = GuardTrace::default();
                let result =
                    model.cv_preamble(&cv_inputs(germs), &mut GuardRecorder::new(&mut trace));
                assert!(trace.records().iter().any(|guard| guard.site == 81));
                // The exact time derivative is the contraction of the three
                // local partials with their independent coordinate rates.
                for n in 0..8 {
                    let mut expected = 0.;
                    for (derivative, input) in result.gradient.iter().zip(germs) {
                        for k in 0..=n {
                            expected += derivative.coefficient(k)
                                * (n - k + 1) as f64
                                * input.coefficient(n - k + 1);
                        }
                    }
                    close(
                        (n + 1) as f64 * result.overdrive.coefficient(n + 1),
                        expected,
                    );
                }
                for time in [0., 0.001, 0.002] {
                    let point = model.cv_preamble(
                        &cv_inputs(germs.map(|germ| sample(germ, time))),
                        &mut GuardRecorder::disabled(),
                    );
                    close(sample(result.overdrive, time), point.overdrive);
                    for (actual, expected) in result.gradient.iter().zip(point.gradient) {
                        close(sample(*actual, time), expected);
                    }
                }
            }
        }
        Ok(())
    }

    #[test]
    fn overlap_series_match_charge_derivative_and_one_sided_joins()
    -> std::result::Result<(), model_kernel_api::Error> {
        for bias in [-2., -0.02, -1e-8, 0., 0.4, 3.] {
            for rate in [-0.07, 0.07] {
                for capmod in [1, 2] {
                    let mut coefficients = [0.; 65];
                    coefficients[..3].copy_from_slice(&[bias, rate, -0.003]);
                    let v = Series::from_coefficients(coefficients)?;
                    let mut trace = GuardTrace::default();
                    let (cap, charge) = if capmod == 1 {
                        earlier::abrupt_overlap(
                            v,
                            1e-12,
                            3e-12,
                            0.6,
                            150,
                            &mut GuardRecorder::new(&mut trace),
                        )
                    } else {
                        overlap_cv(v, 1e-12, 3e-12, 0.6)
                    };
                    assert!(cap.is_finite() && charge.is_finite());
                    if capmod == 1 {
                        let [guard] = trace.records() else {
                            panic!("expected one overlap guard")
                        };
                        assert_eq!(guard.selected, bias < 0. || (bias == 0. && rate < 0.));
                    }
                    for n in 0..64 {
                        let expected = (0..=n)
                            .map(|k| {
                                cap.coefficient(k) * (n - k + 1) as f64 * v.coefficient(n - k + 1)
                            })
                            .sum::<f64>();
                        close((n + 1) as f64 * charge.coefficient(n + 1), expected);
                    }
                    let time = if bias.abs() < 1e-6 && bias != 0. {
                        1e-8
                    } else {
                        1e-3
                    };
                    let voltage = sample(v, time);
                    let (c, q) = if capmod == 1 {
                        earlier::abrupt_overlap(
                            voltage,
                            1e-12,
                            3e-12,
                            0.6,
                            150,
                            &mut GuardRecorder::disabled(),
                        )
                    } else {
                        overlap_cv(voltage, 1e-12, 3e-12, 0.6)
                    };
                    close(sample(cap, time), c);
                    close(sample(charge, time), q);
                }
            }
        }
        Ok(())
    }
}
