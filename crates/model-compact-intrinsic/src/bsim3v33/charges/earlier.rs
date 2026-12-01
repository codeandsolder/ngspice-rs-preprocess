//! BSIM3 v3.3 earlier quasi-static storage laws.
//! Charge equations from the Berkeley b3ld.c CAPMOD 0–2 blocks. See LICENSE.
//! Differentiate the actual conserved charge expressions, rather than copying
//! separate native capacitance formulas (some omit chain-rule terms).

use crate::{
    bsim3_common::charge::{channel, depletion, saturated, smooth_drain},
    differential::Jet,
};
use model_kernel_api::taylor::{
    GuardPredicate, GuardRecorder,
    arithmetic::{Lift, Scalar},
};
use std::cmp::Ordering;

use super::{Bias, ChannelCharge, ChargeModel, CvPreamble, DELTA_3, DcEvaluation};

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

/// Flatband smoothing used by CAPMOD=2. Earlier releases supply a
/// bias-dependent flatband, while later releases supply a constant.
fn flatband_drop<S: Scalar>(
    gate: Jet<S>,
    body: Jet<S>,
    flatband: Jet<S>,
    variable: bool,
    guards: &mut GuardRecorder<'_>,
) -> Jet<S> {
    let offset = body - gate + flatband - DELTA_3;
    let positive = if variable {
        guards.select(
            108,
            GuardPredicate::Greater,
            flatband.value,
            S::constant(0.),
            true,
        )
    } else {
        flatband.value.compare(0.) == Some(Ordering::Greater)
    };
    let magnitude = if positive { flatband } else { -flatband };
    let addend = magnitude * (4. * DELTA_3);
    if !variable && addend.value.is_zero() {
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
        addend * 0.5 / (root - offset)
    } else {
        (offset + root) * 0.5
    }
}

#[derive(Clone, Copy)]
struct EarlierLaw<P> {
    phi: P,
    k1: P,
    cox: P,
    xpart: f64,
}

impl<P: Scalar, J> ChargeModel<'_, P, J> {
    fn oxide_area(&self) -> P {
        self.model.oxide_capacitance * self.setup.weff_cv * self.setup.leff_cv
    }

    fn bulk_factor<S: Scalar + Lift<P>>(&self, dc: &DcEvaluation<S>) -> Jet<S> {
        let factor = self.setup.thermal.abulkcvfactor;
        body_dependent(
            dc,
            dc.cv.abulk0.scale_by(factor),
            dc.cv.d_abulk0_dvb.scale_by(factor),
        )
    }

    pub(super) fn capmod_zero<S: Scalar + Lift<P>>(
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
            body_dependent(dc, cv.phi - cv.phis, -cv.d_phis_dvb)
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

    pub(super) fn capmod_one_two<S: Scalar + Lift<P>>(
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

    fn earlier_law<S: Scalar + Lift<P>>(
        &self,
        values: EarlierBias<S>,
        capmod: i32,
        guards: &mut GuardRecorder<'_>,
    ) -> EarlierCharge<S> {
        EarlierLaw {
            phi: self.setup.derived.phi,
            k1: self.setup.derived.k1ox,
            cox: self.oxide_area(),
            xpart: self.model.values.xpart.value.value(),
        }
        .evaluate(
            values,
            Jet::constant_value(S::lift(if capmod == 0 {
                self.setup.binned.vfbcv
            } else {
                self.setup.vfbzb
            })),
            capmod,
            false,
            guards,
        )
    }
}

impl<P: Scalar> EarlierLaw<P> {
    fn evaluate<S: Scalar + Lift<P>>(
        self,
        values: EarlierBias<S>,
        flatband: Jet<S>,
        capmod: i32,
        variable_flatband: bool,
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
        let Self {
            phi,
            k1,
            cox,
            xpart,
        } = self;
        let phi = Jet::constant_value(S::lift(phi));
        let cox = Jet::constant_value(S::lift(cox));
        if capmod == 0 {
            let overdrive = g - (flatband + phi) - sqrt_phis * Jet::constant_value(S::lift(k1));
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
            let drop = flatband_drop(g, body, flatband, variable_flatband, guards);
            let arg = g - flatband + drop - body - overdrive;
            let sub = if k1.is_zero() {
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

/// Native v3.1 storage uses a bias-dependent flatband in CAPMOD 1/2
/// and reuses the DC overdrive outside the strict exponential interior.
pub(super) fn v31<S: Scalar>(
    instance: &crate::bsim3v31::PreparedInstance,
    dc: &DcEvaluation<S>,
    bias: Bias<S>,
    capmod: i32,
    guards: &mut GuardRecorder<'_>,
) -> ChannelCharge<S> {
    let adjusted = &instance.size.adjusted;
    let binned = &adjusted.binned;
    let cv = &dc.cv;
    let law = EarlierLaw {
        phi: instance.electrostatics.phi,
        k1: binned.k1,
        cox: instance.model.oxide_capacitance
            * adjusted.geometry.weff_cv
            * adjusted.geometry.leff_cv,
        xpart: instance.model.values.xpart.value,
    };
    if law.xpart < 0. {
        return ChannelCharge::differentiated(
            Jet::constant(0.),
            Jet::constant(0.),
            Jet::constant(0.),
            Jet::constant(0.),
            Jet::constant(0.),
        );
    }
    let negative_body = guards.select(107, GuardPredicate::Less, cv.vbseff, S::constant(0.), true);
    let body = if negative_body {
        if capmod == 0 {
            Jet::coordinate(
                if dc.mode >= 0 {
                    bias.vbs
                } else {
                    bias.vbs - bias.vds
                },
                2,
            )
        } else {
            body_dependent(dc, cv.vbseff, S::constant(1.))
        }
    } else {
        body_dependent(dc, cv.phi - cv.phis, -cv.d_phis_dvb)
    };
    let sqrt_phis = body_dependent(dc, cv.sqrt_phis, cv.d_sqrt_phis_dvb);
    let gate = gate(dc);
    let threshold = Jet {
        value: cv.vth,
        gradient: [
            S::constant(0.),
            cv.d_vth_dvd,
            cv.d_vth_dvb * cv.d_vbseff_dvb,
        ],
    };
    let flatband = if capmod == 0 {
        Jet::constant(binned.vfbcv)
    } else {
        threshold - Jet::constant_value(cv.phi) - sqrt_phis * binned.k1
    };
    let n = Jet {
        value: cv.n,
        gradient: [S::constant(0.), cv.d_n_dvd, cv.d_n_dvb * cv.d_vbseff_dvb],
    };
    let thermal = n * Jet::constant_value(cv.vtm);
    let vgst = gate - threshold;
    let normalized = vgst / (thermal * 2.);
    let overdrive = if capmod == 0 {
        Jet::constant(0.)
    } else if guards.select(
        81,
        GuardPredicate::Greater,
        normalized.value,
        S::constant(-super::EXP_THRESHOLD),
        true,
    ) && guards.select(
        82,
        GuardPredicate::Less,
        normalized.value,
        S::constant(super::EXP_THRESHOLD),
        true,
    ) {
        // The native load squares the previously computed exponential.
        // When the DC deep-subthreshold branch was selected (possible with
        // positive VOFF), its exponent is (Vgst-VOFF)/(n*Vtm), not Vgst/(2*n*Vtm).
        let exp_arg = (Jet::constant(2. * binned.voff) - vgst) / (thermal * 2.);
        let voltage = if guards.select(
            83,
            GuardPredicate::Greater,
            exp_arg.value,
            S::constant(super::EXP_THRESHOLD),
            true,
        ) {
            (vgst - binned.voff) * 2.
        } else {
            vgst
        };
        let (value, dv, dt) = super::super::dc::scaled_softplus(voltage.value, thermal.value);
        Jet {
            value,
            gradient: std::array::from_fn(|i| {
                dv.mul_add(voltage.gradient[i], dt * thermal.gradient[i])
            }),
        }
    } else {
        Jet {
            value: cv.vgsteff,
            gradient: [
                cv.d_vgsteff_dvg,
                cv.d_vgsteff_dvd,
                cv.d_vgsteff_dvb * cv.d_vbseff_dvb,
            ],
        }
    };
    let factor = adjusted.thermal.abulkcvfactor;
    law.evaluate(
        EarlierBias {
            gate,
            body,
            sqrt_phis,
            bulk_factor: body_dependent(dc, cv.abulk0.scale(factor), cv.d_abulk0_dvb.scale(factor)),
            drain: Jet::coordinate(dc.vds, 1),
            overdrive,
        },
        flatband,
        capmod,
        capmod != 0,
        guards,
    )
    .point()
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
            let result = flatband_drop(
                gate,
                body,
                Jet::constant(0.),
                false,
                &mut GuardRecorder::new(&mut trace),
            );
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
