//! Shared BSIM3 electrostatic threshold and gate-overdrive equations.
//!
//! The local slopes here are in the mode-selected coordinates, with body
//! partials taken at the effective body voltage. The caller applies the
//! physical body smoothing derivative once, after transport differentiation.

use super::{
    Bias, CHARGE_Q, DcModel, EPS_SI, EXP_THRESHOLD, MIN_EXP, body_surface, scaled_softplus,
};
use model_kernel_api::taylor::{
    GuardPredicate, GuardRecorder,
    arithmetic::{Lift, Scalar},
};

#[derive(Clone, Copy)]
pub(super) struct Electrostatics<S> {
    pub(super) vbseff: S,
    pub(super) dvbseff_dvb: S,
    pub(super) phis: S,
    pub(super) dphis_dvb: S,
    pub(super) sqrt_phis: S,
    pub(super) dsqrt_phis_dvb: S,
    pub(super) xdep: S,
    pub(super) dxdep_dvb: S,
    pub(super) thetavth: S,
    pub(super) vth: S,
    pub(super) dvth_dvb: S,
    pub(super) dvth_dvd: S,
    pub(super) n: S,
    pub(super) dn_dvb: S,
    pub(super) dn_dvd: S,
    pub(super) vgs_eff: S,
    pub(super) dvgseff_dvg: S,
    pub(super) vgst: S,
    pub(super) vgsteff: S,
    pub(super) dvgsteff_dvg: S,
    pub(super) dvgsteff_dvd: S,
    pub(super) dvgsteff_dvb: S,
}

/// The two DVT2 length corrections and the subthreshold slope factor use the
/// same native rational continuation at -1/2. Keep the derivative multiplier
/// separate: callers apply it to the relevant local partials.
fn slope_factor<S: Scalar>(
    value: S,
    site: u16,
    active: bool,
    guards: &mut GuardRecorder<'_>,
) -> (S, S) {
    if guards.select(site, GuardPredicate::Less, value, S::constant(-0.5), active) {
        let inverse = S::constant(8.).mul_add(value, S::constant(3.)).recip();
        (
            S::constant(3.).mul_add(value, S::constant(1.)) * inverse,
            inverse * inverse,
        )
    } else {
        (value.offset(1.), S::constant(1.))
    }
}

fn short_channel<S: Scalar + Lift<P>, P: Scalar>(
    numerator: P,
    length: S,
    length_slope: S,
    site: u16,
    active: bool,
    guards: &mut GuardRecorder<'_>,
) -> (S, S) {
    let exponent = S::lift(numerator) / length;
    if guards.select(
        site,
        GuardPredicate::Greater,
        exponent,
        S::constant(-EXP_THRESHOLD),
        active,
    ) {
        let exponential = exponent.exp();
        let slope = -exponent / length * exponential * length_slope;
        (
            exponential * S::constant(2.).mul_add(exponential, S::constant(1.)),
            S::constant(4.).mul_add(exponential, S::constant(1.)) * slope,
        )
    } else {
        (
            S::constant(MIN_EXP * 2.0_f64.mul_add(MIN_EXP, 1.)),
            S::constant(0.),
        )
    }
}

impl<P: Scalar> DcModel<'_, P> {
    pub(super) fn electrostatics<S: Scalar + Lift<P>, const PHYSICAL: bool>(
        &self,
        Bias { vbs, vgs, vds }: Bias<S>,
        guards: &mut GuardRecorder<'_>,
    ) -> Electrostatics<S> {
        let p = self.setup;
        let t = self.temperature;
        let cox = self.oxide_capacitance;
        let tox = self.tox;
        let vtm = t.vtm;
        let phi = p.derived.phi;
        let type_ = f64::from(p.polarity);
        let mut body = body_surface(vbs, p.derived.vbsc, phi, p.derived.phis3, guards);
        let native_v31 = !PHYSICAL && self.revision == super::ChannelRevision::V31;
        if native_v31 {
            let t0 = vbs.offset_by(-p.derived.vbsc).offset(-0.001);
            let root = S::constant(0.004)
                .mul_add(S::lift(-p.derived.vbsc), t0 * t0)
                .sqrt();
            // The original load retains the smoothed Newton slope even
            // when its potential is clamped to the applied body voltage.
            body.dvbseff_dvb = S::constant(1.).midpoint(t0 / root);
        }
        let vbseff = body.vbseff;
        let sqrt_phis = body.sqrt_phis;
        let dsqrt_phis_dvb = body.dsqrt_phis_dvb;
        let xdep = sqrt_phis.scale_by(p.derived.xdep0) / S::lift(p.derived.sqrtphi);
        let dxdep_dvb = dsqrt_phis_dvb.scale_by(p.derived.xdep0 / p.derived.sqrtphi);
        let leff = p.leff;
        let v0 = p.derived.vbi - phi;
        let t3 = xdep.sqrt();
        let factor1 = t.factor1;

        let (t1, multiplier) = slope_factor(
            vbseff.scale_by(p.binned.dvt2),
            3,
            !p.binned.dvt2.is_zero(),
            guards,
        );
        let t2 = multiplier.scale_by(p.binned.dvt2);
        let lt1 = S::lift(factor1) * t3 * t1;
        let dlt1_dvb = t3
            .mul_add(t2, S::constant(0.5) / t3 * t1 * dxdep_dvb)
            .scale_by(factor1);
        let (t1, multiplier) = slope_factor(
            vbseff.scale_by(p.binned.dvt2w),
            4,
            !p.binned.dvt2w.is_zero(),
            guards,
        );
        let t2 = multiplier.scale_by(p.binned.dvt2w);
        let ltw = S::lift(factor1) * t3 * t1;
        let dltw_dvb = t3
            .mul_add(t2, S::constant(0.5) / t3 * t1 * dxdep_dvb)
            .scale_by(factor1);

        let (theta0, dtheta0_dvb) = short_channel(
            P::constant(-0.5) * p.binned.dvt1 * leff,
            lt1,
            dlt1_dvb,
            5,
            !p.binned.dvt1.is_zero(),
            guards,
        );
        let thetavth = theta0.scale_by(p.binned.dvt0);
        let delt_vth = thetavth.scale_by(v0);
        let ddelt_vth_dvb = dtheta0_dvb.scale_by(p.binned.dvt0).scale_by(v0);
        let (t2w, dt2w_dvb) = short_channel(
            P::constant(-0.5) * p.binned.dvt1w * p.weff * leff,
            ltw,
            dltw_dvb,
            6,
            !p.binned.dvt1w.is_zero(),
            guards,
        );
        let t2 = t2w.scale_by(p.binned.dvt0w).scale_by(v0);
        let dt2_dvb = dt2w_dvb.scale_by(p.binned.dvt0w).scale_by(v0);

        let temp_ratio = (t.temp - t.tnom) / t.tnom;
        let length_ratio = p.binned.nlx / leff;
        let root_offset = length_ratio / (length_ratio.offset(1.).sqrt().offset(1.));
        let t1 = S::lift(p.binned.kt2)
            .mul_add(vbseff, S::lift(p.binned.kt1 + p.binned.kt1l / leff))
            .mul_add(
                S::lift(temp_ratio),
                S::lift(p.derived.k1ox * root_offset * p.derived.sqrtphi),
            );
        let tmp2 = tox * phi / (p.weff + p.binned.w0);
        let t3eta = S::lift(p.binned.etab).mul_add(vbseff, S::lift(p.binned.eta0));
        let (t3eta, t4) = if guards.select(
            7,
            GuardPredicate::Less,
            t3eta,
            S::constant(1e-4),
            !p.binned.etab.is_zero() && !p.derived.theta0vb0.is_zero(),
        ) {
            let t9 = S::constant(2e4).mul_add(-t3eta, S::constant(3.)).recip();
            ((S::constant(2e-4) - t3eta) * t9, t9 * t9)
        } else {
            (t3eta, S::constant(1.))
        };
        let ddibl_sft_dvd = t3eta.scale_by(p.derived.theta0vb0);
        let dibl_sft = ddibl_sft_dvd * vds;
        let vth = S::lift(p.binned.k3b)
            .mul_add(vbseff, S::lift(p.binned.k3))
            .mul_add(
                S::lift(tmp2),
                S::lift(p.derived.k2ox).mul_add(
                    -vbseff,
                    S::lift(p.derived.k1ox).mul_add(
                        sqrt_phis,
                        S::lift(p.binned.k1.mul_add(-p.derived.sqrtphi, p.vth0.scale(type_))),
                    ),
                ) - delt_vth
                    - t2,
            )
            + t1
            - dibl_sft;
        let dvth_dvb = S::lift(p.binned.kt2).mul_add(
            S::lift(temp_ratio),
            (S::lift(p.binned.etab) * vds * S::lift(p.derived.theta0vb0)).mul_add(
                -t4,
                S::lift(p.binned.k3b).mul_add(
                    S::lift(tmp2),
                    S::lift(p.derived.k1ox).mul_add(dsqrt_phis_dvb, S::lift(-p.derived.k2ox))
                        - ddelt_vth_dvb
                        - dt2_dvb,
                ),
            ),
        );
        let dvth_dvd = -ddibl_sft_dvd;

        let tmp2n = S::lift(p.binned.nfactor.scale(EPS_SI)) / xdep;
        let tmp3n = S::lift(p.binned.cdscd).mul_add(
            vds,
            S::lift(p.binned.cdscb).mul_add(vbseff, S::lift(p.binned.cdsc)),
        );
        let tmp4 = tmp3n.mul_add(theta0, tmp2n).offset_by(p.binned.cit) / S::lift(cox);
        let (n, multiplier) = slope_factor(tmp4, 8, true, guards);
        let dn_dvb = S::lift(p.binned.cdscb).mul_add(
            theta0,
            tmp3n.mul_add(dtheta0_dvb, -tmp2n / xdep * dxdep_dvb),
        ) / S::lift(cox)
            * multiplier;
        let dn_dvd = theta0.scale_by(p.binned.cdscd) / S::lift(cox) * multiplier;

        let t0 = p.vfb + phi;
        let (vgs_eff, dvgseff_dvg) = if p.binned.ngate.compare(1e18)
            == Some(std::cmp::Ordering::Greater)
            && p.binned.ngate.compare(1e25) == Some(std::cmp::Ordering::Less)
            && guards.select(9, GuardPredicate::Greater, vgs, S::lift(t0), true)
        {
            let t1 = P::constant(1e6 * CHARGE_Q * EPS_SI) * p.binned.ngate / (cox * cox);
            let t4 = ((vgs - S::lift(t0)).scale(2.) / S::lift(t1))
                .offset(1.)
                .sqrt();
            let t2 = (vgs - S::lift(t0)).scale(2.) / t4.offset(1.);
            let t3 = S::constant(0.5) * t2 * t2 / S::lift(t1);
            let t7 = S::constant(1.07) - t3;
            let t6 = t7.mul_add(t7, S::constant(0.224)).sqrt();
            let t5 = t3.scale(2.24) / (S::constant(2.24) - t7 + t6);
            (
                vgs - t5,
                (t2.scale(0.5) / (S::lift(t1) * t4))
                    .mul_add(-(t7 / t6).offset(1.), S::constant(1.)),
            )
        } else {
            (vgs, S::constant(1.))
        };
        let vgst = vgs_eff - vth;
        let t10 = S::constant(2.) * n * S::lift(vtm);
        let vgst_nvt = vgst / t10;
        let exp_arg = S::constant(2.).mul_add(S::lift(p.binned.voff), -vgst) / t10;
        let (vgsteff, dvgsteff_dvg, dvgsteff_dvd, dvgsteff_dvb) = if guards.select(
            10,
            GuardPredicate::Greater,
            vgst_nvt,
            S::constant(EXP_THRESHOLD),
            true,
        ) {
            (vgst, dvgseff_dvg, -dvth_dvd, -dvth_dvb)
        } else if guards.select(
            11,
            GuardPredicate::Greater,
            exp_arg,
            S::constant(EXP_THRESHOLD),
            true,
        ) {
            let t0 = vgst.offset_by(-p.binned.voff) / n.scale_by(vtm);
            let exp_vgst = t0.exp();
            let vgsteff = exp_vgst.scale_by(vtm * p.derived.cdep0 / cox);
            let slope = vgsteff / n.scale_by(vtm);
            (
                vgsteff,
                slope * dvgseff_dvg,
                -slope * t0.scale_by(vtm).mul_add(dn_dvd, dvth_dvd),
                -slope * t0.scale_by(vtm).mul_add(dn_dvb, dvth_dvb),
            )
        } else {
            let (t1, dt1_dvg, dt1_dvb, dt1_dvd) = if PHYSICAL {
                let (value, voltage_slope, scale_slope) = scaled_softplus(vgst, t10);
                let thermal_slope = scale_slope.scale_by(vtm.scale(2.));
                (
                    value,
                    voltage_slope,
                    thermal_slope.mul_add(dn_dvb, -voltage_slope * dvth_dvb),
                    thermal_slope.mul_add(dn_dvd, -voltage_slope * dvth_dvd),
                )
            } else {
                let exp_vgst = vgst_nvt.exp();
                let t1 = t10
                    * if native_v31 {
                        exp_vgst.offset(1.).ln()
                    } else {
                        exp_vgst.ln_1p()
                    };
                let dt1_dvg = exp_vgst / exp_vgst.offset(1.);
                let dt1_dvb =
                    (t1 / n).mul_add(dn_dvb, -dt1_dvg * (vgst / n).mul_add(dn_dvb, dvth_dvb));
                let dt1_dvd =
                    (t1 / n).mul_add(dn_dvd, -dt1_dvg * (vgst / n).mul_add(dn_dvd, dvth_dvd));
                (t1, dt1_dvg, dt1_dvb, dt1_dvd)
            };
            let dt2_dvg = exp_arg.exp().scale_by(-cox / (vtm * p.derived.cdep0));
            let t2v = t10.mul_add(-dt2_dvg, S::constant(1.));
            let denominator_correction = if PHYSICAL {
                -t10 * dt2_dvg
            } else {
                t2v.offset(-1.)
            };
            let dt2_dvd = (denominator_correction / n).mul_add(
                dn_dvd,
                -dt2_dvg * exp_arg.scale_by(vtm.scale(2.)).mul_add(-dn_dvd, dvth_dvd),
            );
            let dt2_dvb = (denominator_correction / n).mul_add(
                dn_dvb,
                -dt2_dvg * exp_arg.scale_by(vtm.scale(2.)).mul_add(-dn_dvb, dvth_dvb),
            );
            if PHYSICAL {
                let value = t1 / t2v;
                (
                    value,
                    value.mul_add(-dt2_dvg, dt1_dvg) / t2v * dvgseff_dvg,
                    value.mul_add(-dt2_dvd, dt1_dvd) / t2v,
                    value.mul_add(-dt2_dvb, dt1_dvb) / t2v,
                )
            } else {
                let t3 = t2v * t2v;
                (
                    t1 / t2v,
                    t1.mul_add(-dt2_dvg, t2v * dt1_dvg) / t3 * dvgseff_dvg,
                    t1.mul_add(-dt2_dvd, t2v * dt1_dvd) / t3,
                    t1.mul_add(-dt2_dvb, t2v * dt1_dvb) / t3,
                )
            }
        };
        Electrostatics {
            vbseff,
            dvbseff_dvb: body.dvbseff_dvb,
            phis: body.phis,
            dphis_dvb: body.dphis_dvb,
            sqrt_phis,
            dsqrt_phis_dvb,
            xdep,
            dxdep_dvb,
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
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        BoundParameters, ModelVariant, MosPolarity, ParameterScope,
        ParameterValue::{Integer, Real},
        bsim3v33::{ModelDefaults, ModelSetup, SelectedVersion, bind_instance},
    };
    use model_kernel_api::taylor::{GuardTrace, arithmetic::Series};

    const ORDER: usize = 12;

    fn sample(germ: &Series, time: f64) -> f64 {
        (0..=germ.order())
            .rev()
            .fold(0., |sum: f64, n| sum.mul_add(time, germ.coefficient(n)))
    }

    fn germ(base: f64, slope: f64) -> model_kernel_api::Result<Series> {
        let mut coefficients = [0.; ORDER + 1];
        coefficients[..3].copy_from_slice(&[base, slope, -0.03 * slope]);
        Series::from_coefficients(coefficients)
    }

    #[track_caller]
    fn close(actual: f64, expected: f64, scale: f64, context: &str) {
        let tolerance = f64::mul_add(
            64. * f64::EPSILON,
            scale,
            2e-11 * actual.abs().max(expected.abs()),
        ) + 1e-15;
        assert!(
            actual.is_finite() && expected.is_finite() && (actual - expected).abs() <= tolerance,
            "{context}: {actual:.17e} != {expected:.17e}, tolerance {tolerance:.3e}"
        );
    }

    /// Check the coefficientwise total derivative against independent local
    /// partials, including cancellation in the direction contraction.
    fn chain(value: &Series, pairs: &[(&Series, &Series)], context: &str) {
        for (n, degree) in (1_u32..).take(ORDER).enumerate() {
            let mut sum = 0.;
            let mut scale = 0.;
            for &(slope, coordinate) in pairs {
                for (k, factor) in (1_u32..=degree).rev().enumerate() {
                    let term = slope.coefficient(k)
                        * f64::from(factor)
                        * coordinate.coefficient(n - k + 1);
                    sum += term;
                    scale += term.abs();
                }
            }
            close(
                f64::from(degree) * value.coefficient(n + 1),
                sum,
                scale,
                context,
            );
        }
    }

    #[test]
    fn electrostatics_and_transport_geometry_series_cover_all_physical_branches()
    -> std::result::Result<(), Box<dyn std::error::Error>> {
        let parameter_sets: &[&[(&str, f64)]] = &[
            &[],
            &[
                ("ngate", 1e20),
                ("dvt2", 0.8),
                ("dvt2w", 1.2),
                ("dvt1w", 1e3),
                ("dvt0w", 0.2),
                ("cdscb", 0.0001),
                ("cdscd", 0.0002),
                ("etab", 0.02),
                ("eta0", 0.005),
                ("kt2", 0.05),
            ],
            &[
                ("ngate", 3e19),
                ("nfactor", -10.),
                ("cdsc", -0.001),
                ("cdscb", -0.0002),
                ("cdscd", -0.0003),
                ("etab", -0.04),
                ("voff", -0.15),
            ],
            &[
                ("dvt1", 5.),
                ("dvt1w", 1e12),
                ("dvt2", -0.8),
                ("dvt2w", -1.2),
                ("dvt0w", 0.3),
                ("voff", -0.05),
            ],
            &[
                ("dwg", 1e-6),
                ("dwb", 0.1e-6),
                ("rdsw", 200.),
                ("prwg", -2.),
                ("prwb", -0.5),
                ("a0", 2.),
                ("ags", 3.),
                ("keta", 0.8),
                ("ua", -3e-8),
                ("ub", 0.),
                ("uc", 0.),
            ],
            &[
                ("a0", -5.),
                ("b0", -4e-6),
                ("b1", 1e-6),
                ("rdsw", 100.),
                ("prwg", 0.8),
                ("prwb", 0.3),
            ],
        ];
        let mut branches = [[false; 2]; 18];
        for params in parameter_sets {
            for mobmod in 1..=3 {
                let source = BoundParameters::bind(
                    ModelVariant::Bsim3V33,
                    ParameterScope::Model,
                    params
                        .iter()
                        .map(|&(name, value)| (name, Real(value)))
                        .chain([("mobmod", Integer(mobmod))]),
                )?;
                let mut setup = ModelSetup::new(
                    ModelDefaults::prepare(
                        &source,
                        MosPolarity::Nmos,
                        300.15,
                        SelectedVersion::select(None)?,
                    )?,
                    350.,
                )?;
                let instance = setup
                    .prepare_instance(&bind_instance([("l", Real(0.7e-6)), ("w", Real(2e-6))])?)?;
                let model = DcModel::new(&instance.model, &instance.temperature, &instance.setup);
                for vgs in [-4., -1., 0.2, 0.8, 1.7, 5.] {
                    for vds in [0.02, 0.5, 1.8] {
                        for vbs in [-2., -0.4, 0.15, 0.8] {
                            for rates in [
                                [0.08, 0., 0.],
                                [0., 0.07, 0.],
                                [0., 0., 0.06],
                                [0.08, -0.05, 0.03],
                            ] {
                                let vgs = germ(vgs, rates[0])?;
                                let vds = germ(vds, rates[1])?;
                                let vbs = germ(vbs, rates[2])?;
                                let mut trace = GuardTrace::default();
                                let e = model.electrostatics::<_, true>(
                                    Bias { vbs, vgs, vds },
                                    &mut GuardRecorder::new(&mut trace),
                                );
                                let g = model.transport_geometry::<_, true>(
                                    &e,
                                    &mut GuardRecorder::new(&mut trace),
                                );
                                for guard in trace.records() {
                                    branches[usize::from(guard.site)]
                                        [usize::from(guard.selected)] = true;
                                }
                                let context = format!(
                                    "params={params:?} vgs={} vds={} vbs={} rates={rates:?}",
                                    vgs.value(),
                                    vds.value(),
                                    vbs.value()
                                );
                                chain(
                                    &e.vth,
                                    &[(&e.dvth_dvd, &vds), (&e.dvth_dvb, &e.vbseff)],
                                    &format!("threshold {context}"),
                                );
                                chain(
                                    &e.n,
                                    &[(&e.dn_dvd, &vds), (&e.dn_dvb, &e.vbseff)],
                                    &format!("subthreshold factor {context}"),
                                );
                                chain(
                                    &e.vgs_eff,
                                    &[(&e.dvgseff_dvg, &vgs)],
                                    &format!("poly gate {context}"),
                                );
                                chain(
                                    &e.vgsteff,
                                    &[
                                        (&e.dvgsteff_dvg, &vgs),
                                        (&e.dvgsteff_dvd, &vds),
                                        (&e.dvgsteff_dvb, &e.vbseff),
                                    ],
                                    &format!("overdrive {context}"),
                                );
                                chain(
                                    &g.weff,
                                    &[(&g.dweff_dvg, &e.vgsteff), (&g.dweff_dvb, &e.vbseff)],
                                    &format!("width {context}"),
                                );
                                chain(
                                    &g.rds,
                                    &[(&g.drds_dvg, &e.vgsteff), (&g.drds_dvb, &e.vbseff)],
                                    &format!("resistance {context}"),
                                );
                                chain(
                                    &g.abulk0,
                                    &[(&g.dabulk0_dvb, &e.vbseff)],
                                    &format!("bulk0 {context}"),
                                );
                                chain(
                                    &g.abulk,
                                    &[(&g.dabulk_dvg, &e.vgsteff), (&g.dabulk_dvb, &e.vbseff)],
                                    &format!("bulk {context}"),
                                );
                                chain(
                                    &g.ueff,
                                    &[
                                        (&g.dueff_dvg, &e.vgsteff),
                                        (&g.dueff_dvd, &vds),
                                        (&g.dueff_dvb, &e.vbseff),
                                    ],
                                    &format!("mobility {mobmod} {context}"),
                                );
                                let time = 0.001;
                                let point = model.electrostatics::<_, true>(
                                    Bias {
                                        vgs: sample(&vgs, time),
                                        vds: sample(&vds, time),
                                        vbs: sample(&vbs, time),
                                    },
                                    &mut GuardRecorder::disabled(),
                                );
                                let gp = model.transport_geometry::<_, true>(
                                    &point,
                                    &mut GuardRecorder::disabled(),
                                );
                                for (series, scalar) in [
                                    (g.weff, gp.weff),
                                    (g.dweff_dvg, gp.dweff_dvg),
                                    (g.dweff_dvb, gp.dweff_dvb),
                                    (g.rds, gp.rds),
                                    (g.drds_dvg, gp.drds_dvg),
                                    (g.drds_dvb, gp.drds_dvb),
                                    (g.abulk0, gp.abulk0),
                                    (g.dabulk0_dvb, gp.dabulk0_dvb),
                                    (g.abulk, gp.abulk),
                                    (g.dabulk_dvg, gp.dabulk_dvg),
                                    (g.dabulk_dvb, gp.dabulk_dvb),
                                    (g.noise_abulk, gp.noise_abulk),
                                    (g.ueff, gp.ueff),
                                    (g.dueff_dvg, gp.dueff_dvg),
                                    (g.dueff_dvd, gp.dueff_dvd),
                                    (g.dueff_dvb, gp.dueff_dvb),
                                    (e.vth, point.vth),
                                    (e.n, point.n),
                                    (e.vgs_eff, point.vgs_eff),
                                    (e.vgsteff, point.vgsteff),
                                    (e.dvth_dvd, point.dvth_dvd),
                                    (e.dvth_dvb, point.dvth_dvb),
                                    (e.dn_dvd, point.dn_dvd),
                                    (e.dn_dvb, point.dn_dvb),
                                    (e.dvgseff_dvg, point.dvgseff_dvg),
                                    (e.dvgsteff_dvg, point.dvgsteff_dvg),
                                    (e.dvgsteff_dvd, point.dvgsteff_dvd),
                                    (e.dvgsteff_dvb, point.dvgsteff_dvb),
                                ] {
                                    close(sample(&series, time), scalar, scalar.abs(), &context);
                                }
                            }
                        }
                    }
                }
            }
        }
        for (site, coverage) in branches.iter().enumerate().skip(1) {
            assert_eq!(
                *coverage,
                [true, true],
                "physical guard site {site} missing a branch"
            );
        }
        Ok(())
    }
}
