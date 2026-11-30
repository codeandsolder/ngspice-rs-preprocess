//! BSIM3 v3.3 earlier quasi-static storage laws.
//! Charge equations from the Berkeley b3ld.c CAPMOD 0–2 blocks. See LICENSE.
//! Differentiate the actual conserved charge expressions, rather than copying
//! separate native capacitance formulas (some omit chain-rule terms).

use crate::differential::Jet;
use model_kernel_api::taylor::{GuardPredicate, GuardRecorder, arithmetic::Scalar};
use std::cmp::Ordering;

use super::{Bias, ChannelCharge, ChargeModel, CvPreamble, DELTA_3, DELTA_4, DcEvaluation};

/// Physical gate, drain and body derivatives in the mode-selected coordinates.
fn gate<S: Scalar>(dc: &DcEvaluation<S>) -> Jet<S> {
    Jet {
        value: dc.cv.vgs_eff,
        gradient: [dc.cv.d_vgs_eff_dvg, S::constant(0.), S::constant(0.)],
    }
}

fn body_dependent<S: Scalar>(dc: &DcEvaluation<S>, value: S, slope: S) -> Jet<S> {
    Jet {
        value,
        gradient: [S::constant(0.), S::constant(0.), slope * dc.cv.d_vbseff_dvb],
    }
}

/// Rationalized square-root depletion potential, retaining small increments.
fn depletion<S: Scalar>(arg: Jet<S>, k1: f64) -> Jet<S> {
    let half = 0.5 * k1;
    let root = (arg + half * half).sqrt();
    if half >= 0. {
        arg / (root + half) * k1
    } else {
        (root - half) * k1
    }
}

/// Flatband smoothing used by CAPMOD=2.
fn flatband_drop<S: Scalar>(
    gate: Jet<S>,
    body: Jet<S>,
    flatband: f64,
    guards: &mut GuardRecorder<'_>,
) -> Jet<S> {
    let offset = body - gate + (flatband - DELTA_3);
    let addend = 4. * DELTA_3 * flatband.abs();
    // For zero flatband the exact formula is max(offset, 0), with
    // the same one-sided convention as the hard accumulation branch.
    if addend == 0. {
        return if guards.select(
            104,
            GuardPredicate::Less,
            offset.value,
            S::constant(0.),
            true,
        ) {
            Jet::constant(0.)
        } else {
            offset
        };
    }
    let root = (offset * offset + addend).sqrt();
    if offset.value.compare(0.) == Some(Ordering::Less) {
        Jet::constant(0.5 * addend) / (root - offset)
    } else {
        (offset + root) * 0.5
    }
}

/// Smooth saturation voltage from CAPMOD=2, in a cancellation-resistant form.
fn smooth_drain<S: Scalar>(saturation: Jet<S>, drain: Jet<S>) -> Jet<S> {
    let offset = saturation - drain - DELTA_4;
    let root = (offset * offset + saturation * (4. * DELTA_4)).sqrt();
    if offset.value.compare(0.) == Some(Ordering::Less) {
        saturation * (Jet::constant(1.) - Jet::constant(2. * DELTA_4) / (root - offset))
    } else {
        drain * (saturation * 2. / (saturation + drain + DELTA_4 + root))
    }
}

/// Channel charge per oxide capacitance in the linear region (and the
/// smoothed CAPMOD=2 regime). The partition polynomials are evaluated in
/// normalized coordinates, avoiding cubic powers of tiny overdrive voltages.
pub(super) fn channel<S: Scalar>(
    overdrive: Jet<S>,
    abulk: Jet<S>,
    drain: Jet<S>,
    epsilon: f64,
    xpart: f64,
) -> [Jet<S>; 4] {
    let drop = abulk * drain;
    let mean = overdrive - drop * 0.5 + epsilon;
    let ratio = drop / mean;
    let correction = drain * ratio / 12.;
    let gate = overdrive - drain * 0.5 + correction;
    let bulk = (Jet::constant(1.) - abulk) * (drain * 0.5 - correction);
    let mobile = -(overdrive - drop * 0.5 + drop * ratio / 12.);
    let source = if xpart > 0.5 {
        -(overdrive * 0.5 + drop * 0.25 - drop * ratio / 24.)
    } else if xpart < 0.5 {
        let u = overdrive / mean;
        let polynomial = u * (u * (u - ratio * (4. / 3.)) + ratio * ratio * (2. / 3.))
            - ratio * ratio * ratio * (2. / 15.);
        -mean * polynomial * 0.5
    } else {
        mobile * 0.5
    };
    [gate, bulk, source, mobile]
}

fn saturated<S: Scalar>(overdrive: Jet<S>, saturation: Jet<S>, xpart: f64) -> [Jet<S>; 4] {
    let gate = overdrive - saturation / 3.;
    let bulk = (saturation - overdrive) / 3.;
    let source = overdrive
        * if xpart > 0.5 {
            -2. / 3.
        } else if xpart < 0.5 {
            -0.4
        } else {
            -1. / 3.
        };
    [gate, bulk, source, overdrive * (-2. / 3.)]
}

impl ChargeModel<'_> {
    fn oxide_area(&self) -> f64 {
        self.model.oxide_capacitance * self.setup.weff_cv * self.setup.leff_cv
    }

    fn bulk_factor<S: Scalar>(&self, dc: &DcEvaluation<S>) -> Jet<S> {
        let factor = self.setup.thermal.abulkcvfactor;
        body_dependent(
            dc,
            dc.cv.abulk0.scale(factor),
            dc.cv.d_abulk0_dvb.scale(factor),
        )
    }

    pub(super) fn capmod_zero<S: Scalar>(
        &self,
        dc: &DcEvaluation<S>,
        bias: Bias<S>,
        guards: &mut GuardRecorder<'_>,
    ) -> ChannelCharge<S> {
        let cv = &dc.cv;
        let g = gate(dc);
        let body = if guards.select(107, GuardPredicate::Less, cv.vbseff, S::constant(0.), true) {
            Jet::coordinate(
                if dc.mode >= 0 {
                    bias.vbs
                } else {
                    bias.vbs - bias.vds
                },
                2,
            )
        } else {
            body_dependent(dc, S::constant(cv.phi) - cv.phis, -cv.d_phis_dvb)
        };
        let values = EarlierBias {
            gate: g,
            body,
            sqrt_phis: body_dependent(dc, cv.sqrt_phis, cv.d_sqrt_phis_dvb),
            bulk_factor: self.bulk_factor(dc),
            drain: Jet::coordinate(dc.vds, 1),
            overdrive: Jet::constant(0.),
        };
        self.earlier_law(values, 0, guards).point()
    }

    pub(super) fn capmod_one_two<S: Scalar>(
        &self,
        dc: &DcEvaluation<S>,
        cv: CvPreamble<S>,
        capmod: i32,
        guards: &mut GuardRecorder<'_>,
    ) -> ChannelCharge<S> {
        let values = EarlierBias {
            gate: gate(dc),
            body: body_dependent(dc, cv.body, cv.body_slope),
            sqrt_phis: Jet::constant(0.),
            bulk_factor: self.bulk_factor(dc),
            drain: Jet::coordinate(dc.vds, 1),
            overdrive: Jet {
                value: cv.overdrive,
                gradient: [
                    cv.gradient[0],
                    cv.gradient[1],
                    cv.gradient[2] * dc.cv.d_vbseff_dvb,
                ],
            },
        };
        self.earlier_law(values, capmod, guards).point()
    }

    fn earlier_law<S: Scalar>(
        &self,
        values: EarlierBias<S>,
        capmod: i32,
        guards: &mut GuardRecorder<'_>,
    ) -> EarlierCharge<S> {
        let EarlierBias {
            gate: g,
            body,
            sqrt_phis,
            bulk_factor: abulk,
            drain,
            overdrive,
        } = values;
        let flatband = if capmod == 0 {
            self.setup.binned.vfbcv
        } else {
            self.setup.vfbzb
        };
        let k1 = self.setup.derived.k1ox;
        let cox = self.oxide_area();
        let xpart = self.model.values.xpart.value;
        if capmod == 0 {
            let phi = self.setup.derived.phi;
            let overdrive = g - (flatband + phi) - sqrt_phis * k1;
            let arg = g - body - flatband;
            let accumulation = !guards.select(
                100,
                GuardPredicate::Greater,
                arg.value,
                S::constant(0.),
                true,
            );
            if accumulation
                || !guards.select(
                    101,
                    GuardPredicate::Greater,
                    overdrive.value,
                    S::constant(0.),
                    true,
                )
            {
                let qgate = if accumulation {
                    arg
                } else {
                    depletion(arg, k1)
                } * cox;
                return EarlierCharge {
                    gate: qgate,
                    bulk: -qgate,
                    drain: Jet::constant(0.),
                    source: Jet::constant(0.),
                    inversion: Jet::constant(0.),
                };
            }
            let saturation = overdrive / abulk;
            let [g_channel, _, source, mobile] = if guards.select(
                102,
                GuardPredicate::Less,
                drain.value,
                saturation.value,
                true,
            ) {
                channel(overdrive, abulk, drain, 0., xpart)
            } else {
                saturated(overdrive, saturation, xpart)
            };
            // CAPMOD=0 uses a hard threshold rather than the independent
            // accumulation/depletion term of the later models.
            let qgate = (g_channel + g - (flatband + phi) - overdrive) * cox;
            let total = mobile * cox;
            let qbulk = -qgate - total;
            let qsrc = source * cox;
            return EarlierCharge {
                gate: qgate,
                bulk: qbulk,
                drain: total - qsrc,
                source: qsrc,
                inversion: total,
            };
        }
        let qbase = if capmod == 1 {
            let arg = g - body - flatband - overdrive;
            if guards.select(
                103,
                GuardPredicate::Greater,
                arg.value,
                S::constant(0.),
                true,
            ) {
                depletion(arg, k1)
            } else {
                arg
            }
        } else {
            let drop = flatband_drop(g, body, flatband, guards);
            let arg = g - flatband + drop - body - overdrive;
            let sub = if k1 == 0. {
                Jet::constant(0.)
            } else if guards.select(105, GuardPredicate::Less, arg.value, S::constant(0.), true) {
                arg
            } else {
                depletion(arg, k1)
            };
            sub - drop
        };
        let saturation = overdrive / abulk;
        let [g_channel, b_channel, source, mobile] = if capmod == 1
            && guards.select(
                106,
                GuardPredicate::Greater,
                drain.value,
                saturation.value,
                true,
            ) {
            saturated(overdrive, saturation, xpart)
        } else {
            let effective = if capmod == 2 {
                smooth_drain(saturation, drain)
            } else {
                drain
            };
            channel(overdrive, abulk, effective, 1e-20, xpart)
        };
        let qgate = (qbase + g_channel) * cox;
        let qbulk = (b_channel - qbase) * cox;
        let qsrc = source * cox;
        let qinv = mobile * cox;
        EarlierCharge {
            gate: qgate,
            bulk: qbulk,
            drain: qinv - qsrc,
            source: qsrc,
            inversion: qinv,
        }
    }
}

/// Mode-selected physical intermediates and their local voltage partials.
#[derive(Clone, Copy)]
struct EarlierBias<S> {
    gate: Jet<S>,
    body: Jet<S>,
    sqrt_phis: Jet<S>,
    bulk_factor: Jet<S>,
    drain: Jet<S>,
    overdrive: Jet<S>,
}

struct EarlierCharge<S> {
    gate: Jet<S>,
    bulk: Jet<S>,
    drain: Jet<S>,
    source: Jet<S>,
    inversion: Jet<S>,
}

impl<S: Scalar> EarlierCharge<S> {
    fn point(self) -> ChannelCharge<S> {
        ChannelCharge::differentiated(
            self.gate,
            self.bulk,
            self.drain,
            self.source,
            self.inversion,
        )
    }
}

/// CAPMOD=1 has an abrupt overlap branch, unlike the smoothed CAPMOD>=2 law.
pub(super) fn abrupt_overlap<S: Scalar>(
    v: S,
    base: f64,
    extra: f64,
    kappa: f64,
    site: u16,
    guards: &mut GuardRecorder<'_>,
) -> (S, S) {
    if guards.select(site, GuardPredicate::Less, v, S::constant(0.), extra != 0.) {
        let root = (S::constant(1.) - v.scale(4.) / S::constant(kappa)).sqrt();
        (
            S::constant(base) + S::constant(extra) / root,
            (S::constant(base) + S::constant(2. * extra) / root.offset(1.)) * v,
        )
    } else {
        (S::constant(base + extra), v.scale(base + extra))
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

    fn sample(germ: Series, time: f64) -> f64 {
        (0..=germ.order())
            .rev()
            .fold(0., |sum: f64, n| sum.mul_add(time, germ.coefficient(n)))
    }

    fn coordinates<S: Scalar>(v: [S; 6]) -> EarlierBias<S> {
        EarlierBias {
            gate: Jet::coordinate(v[0], 0),
            body: Jet::coordinate(v[1], 2),
            sqrt_phis: Jet::coordinate(v[2], 2),
            bulk_factor: Jet::coordinate(v[3], 2),
            drain: Jet::coordinate(v[4], 1),
            overdrive: Jet::coordinate(v[5], 0),
        }
    }

    fn assert_close(actual: f64, expected: f64) {
        let error = (actual - expected).abs();
        let tolerance = 2e-10_f64.mul_add(expected.abs().max(actual.abs()), 2e-26);
        assert!(
            actual.is_finite() && expected.is_finite() && error <= tolerance,
            "{actual:.17e} != {expected:.17e}; error {error:.3e}, tolerance {tolerance:.3e}"
        );
    }

    #[test]
    fn earlier_charge_series_reconstruct_scalar_trajectories_and_local_partials()
    -> Result<(), Box<dyn std::error::Error>> {
        for capmod in 0..=2 {
            for xpart in [0., 0.5, 1.] {
                let params = BoundParameters::bind(
                    ModelVariant::Bsim3V33,
                    ParameterScope::Model,
                    [("capmod", Integer(capmod)), ("xpart", Real(xpart))],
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
                let instance = setup
                    .prepare_instance(&bind_instance([("l", Real(1e-6)), ("w", Real(5e-6))])?)?;
                let model = ChargeModel {
                    model: &instance.model,
                    setup: &instance.setup,
                };
                // Sample accumulation, depletion, strong inversion, linear and saturated regions.
                for gate in [-1.5, -0.5, 0.8, 1.8] {
                    for drain in [0.04, 0.8, 1.7] {
                        let base = [gate, -0.2, 0.9, 1.2, drain, (gate + 0.6_f64).max(0.02)];
                        let rate = [0.13, -0.08, 0.04, -0.05, 0.11, 0.07];
                        let curvature = [-0.02, 0.03, -0.01, 0.02, 0.015, -0.03];
                        let germs = std::array::from_fn(|i| {
                            Series::from_coefficients([
                                base[i],
                                rate[i],
                                curvature[i],
                                0.,
                                0.,
                                0.,
                                0.,
                                0.,
                                0.,
                            ])
                            .unwrap()
                        });
                        let mut trace = GuardTrace::default();
                        let series = model.earlier_law(
                            coordinates(germs),
                            capmod,
                            &mut GuardRecorder::new(&mut trace),
                        );
                        assert!(!trace.records().is_empty());
                        let outputs = [series.gate, series.bulk, series.drain, series.source];
                        for n in 0..=8 {
                            let sum = outputs.iter().map(|q| q.value.coefficient(n)).sum::<f64>();
                            assert!(sum.abs() < 2e-26, "nonconserved coefficient {n}: {sum}");
                            for column in 0..3 {
                                let sum = outputs
                                    .iter()
                                    .map(|q| q.gradient[column].coefficient(n))
                                    .sum::<f64>();
                                assert!(
                                    sum.abs() < 2e-26,
                                    "nonconserved Jacobian coefficient {n}: {sum}"
                                );
                            }
                        }
                        for time in [0., 0.0005, 0.001, 0.002] {
                            let point = model.earlier_law(
                                coordinates(germs.map(|germ| sample(germ, time))),
                                capmod,
                                &mut GuardRecorder::disabled(),
                            );
                            let expected = [point.gate, point.bulk, point.drain, point.source];
                            for (actual, expected) in outputs.iter().zip(expected) {
                                assert_close(sample(actual.value, time), expected.value);
                                for (actual, expected) in
                                    actual.gradient.iter().zip(expected.gradient)
                                {
                                    assert_close(sample(*actual, time), expected);
                                }
                            }
                            assert_close(
                                sample(series.inversion.value, time),
                                point.inversion.value,
                            );
                        }
                    }
                }
            }
        }
        Ok(())
    }

    #[test]
    fn zero_flatband_selects_the_right_hand_germ() -> Result<(), model_kernel_api::Error> {
        for slope in [-1., 1.] {
            let gate = Jet::coordinate(Series::from_coefficients([-DELTA_3, slope, 0.])?, 0);
            let body = Jet::constant(0.);
            let mut trace = GuardTrace::default();
            let result = flatband_drop(gate, body, 0., &mut GuardRecorder::new(&mut trace));
            let [guard] = trace.records() else {
                panic!("expected one flatband guard")
            };
            assert_eq!(guard.site, 104);
            assert_eq!(guard.selected, slope > 0.);
            assert_close(result.value.coefficient(1), (-slope).max(0.));
            assert_close(
                result.gradient[0].coefficient(0),
                if slope > 0. { 0. } else { -1. },
            );
        }
        Ok(())
    }
}
