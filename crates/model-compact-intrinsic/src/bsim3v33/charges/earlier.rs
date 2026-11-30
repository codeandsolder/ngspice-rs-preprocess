//! BSIM3 v3.3 earlier quasi-static storage laws.
//! Charge equations from the Berkeley b3ld.c CAPMOD 0–2 blocks. See LICENSE.
//! Differentiate the actual conserved charge expressions, rather than copying
//! separate native capacitance formulas (some omit chain-rule terms).

use crate::differential::Jet;

use super::{Bias, ChannelCharge, ChargeModel, CvPreamble, DELTA_3, DELTA_4, DcEvaluation};

/// Physical gate, drain and body derivatives in the mode-selected coordinates.
const fn gate(dc: &DcEvaluation) -> Jet {
    Jet {
        value: dc.cv.vgs_eff,
        gradient: [dc.cv.d_vgs_eff_dvg, 0., 0.],
    }
}

fn body_dependent(dc: &DcEvaluation, value: f64, slope: f64) -> Jet {
    Jet {
        value,
        gradient: [0., 0., slope * dc.cv.d_vbseff_dvb],
    }
}

/// Rationalized square-root depletion potential, retaining small increments.
fn depletion(arg: Jet, k1: f64) -> Jet {
    let half = 0.5 * k1;
    let root = (arg + half * half).sqrt();
    if half >= 0. {
        arg / (root + half) * k1
    } else {
        (root - half) * k1
    }
}

/// Flatband smoothing used by CAPMOD=2.
fn flatband_drop(gate: Jet, body: Jet, flatband: f64) -> Jet {
    let offset = body - gate + (flatband - DELTA_3);
    let addend = 4. * DELTA_3 * flatband.abs();
    // For zero flatband the exact formula is max(offset, 0), with
    // the same one-sided convention as the hard accumulation branch.
    if addend == 0. {
        return offset.max(0.);
    }
    let root = (offset * offset + addend).sqrt();
    if offset.value < 0. {
        Jet::constant(0.5 * addend) / (root - offset)
    } else {
        (offset + root) * 0.5
    }
}

/// Smooth saturation voltage from CAPMOD=2, in a cancellation-resistant form.
fn smooth_drain(saturation: Jet, drain: Jet) -> Jet {
    let offset = saturation - drain - DELTA_4;
    let root = (offset * offset + saturation * (4. * DELTA_4)).sqrt();
    if offset.value >= 0. {
        drain * (saturation * 2. / (saturation + drain + DELTA_4 + root))
    } else {
        saturation * (Jet::constant(1.) - Jet::constant(2. * DELTA_4) / (root - offset))
    }
}

/// Channel charge per oxide capacitance in the linear region (and the
/// smoothed CAPMOD=2 regime). The partition polynomials are evaluated in
/// normalized coordinates, avoiding cubic powers of tiny overdrive voltages.
pub(super) fn channel(
    overdrive: Jet,
    abulk: Jet,
    drain: Jet,
    epsilon: f64,
    xpart: f64,
) -> [Jet; 4] {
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

fn saturated(overdrive: Jet, saturation: Jet, xpart: f64) -> [Jet; 4] {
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

    fn bulk_factor(&self, dc: &DcEvaluation) -> Jet {
        let factor = self.setup.thermal.abulkcvfactor;
        body_dependent(dc, dc.cv.abulk0 * factor, dc.cv.d_abulk0_dvb * factor)
    }

    pub(super) fn capmod_zero(&self, dc: &DcEvaluation, bias: Bias) -> ChannelCharge {
        let cv = &dc.cv;
        let g = gate(dc);
        let b = if cv.vbseff < 0. {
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
        let flatband = self.setup.binned.vfbcv;
        let k1 = self.setup.derived.k1ox;
        let overdrive =
            g - (flatband + cv.phi) - body_dependent(dc, cv.sqrt_phis, cv.d_sqrt_phis_dvb) * k1;
        let arg = g - b - flatband;
        let cox = self.oxide_area();
        if arg.value <= 0. || overdrive.value <= 0. {
            let qgate = if arg.value <= 0. {
                arg
            } else {
                depletion(arg, k1)
            } * cox;
            return ChannelCharge::differentiated(
                qgate,
                -qgate,
                Jet::constant(0.),
                Jet::constant(0.),
                Jet::constant(0.),
            );
        }
        let abulk = self.bulk_factor(dc);
        let saturation = overdrive / abulk;
        let vds = Jet::coordinate(dc.vds, 1);
        let xpart = self.model.values.xpart.value;
        let [g_channel, _, source, mobile] = if vds.value >= saturation.value {
            saturated(overdrive, saturation, xpart)
        } else {
            channel(overdrive, abulk, vds, 0., xpart)
        };
        // CAPMOD=0 uses a hard threshold rather than the independent
        // accumulation/depletion term of the later models.
        let qgate = (g_channel + g - (flatband + cv.phi) - overdrive) * cox;
        let total = mobile * cox;
        let qbulk = -qgate - total;
        let qsrc = source * cox;
        ChannelCharge::differentiated(qgate, qbulk, total - qsrc, qsrc, total)
    }

    pub(super) fn capmod_one_two(
        &self,
        dc: &DcEvaluation,
        cv: CvPreamble,
        capmod: i32,
    ) -> ChannelCharge {
        let g = gate(dc);
        let body = body_dependent(dc, cv.body, cv.body_slope);
        let overdrive = Jet {
            value: cv.overdrive,
            gradient: [
                cv.gradient[0],
                cv.gradient[1],
                cv.gradient[2] * dc.cv.d_vbseff_dvb,
            ],
        };
        let flatband = self.setup.vfbzb;
        let k1 = self.setup.derived.k1ox;
        let qbase = if capmod == 1 {
            let arg = g - body - flatband - overdrive;
            if arg.value <= 0. {
                arg
            } else {
                depletion(arg, k1)
            }
        } else {
            let drop = flatband_drop(g, body, flatband);
            let arg = g - flatband + drop - body - overdrive;
            let sub = if k1 == 0. {
                Jet::constant(0.)
            } else if arg.value < 0. {
                arg
            } else {
                depletion(arg, k1)
            };
            sub - drop
        };
        let abulk = self.bulk_factor(dc);
        let saturation = overdrive / abulk;
        let drain = Jet::coordinate(dc.vds, 1);
        let xpart = self.model.values.xpart.value;
        let [g_channel, b_channel, source, mobile] =
            if capmod == 1 && drain.value > saturation.value {
                saturated(overdrive, saturation, xpart)
            } else {
                let effective = if capmod == 2 {
                    smooth_drain(saturation, drain)
                } else {
                    drain
                };
                channel(overdrive, abulk, effective, 1e-20, xpart)
            };
        let cox = self.oxide_area();
        let qgate = (qbase + g_channel) * cox;
        let qbulk = (b_channel - qbase) * cox;
        let qsrc = source * cox;
        let channel = mobile * cox;
        ChannelCharge::differentiated(qgate, qbulk, channel - qsrc, qsrc, channel)
    }
}

/// CAPMOD=1 has an abrupt overlap branch, unlike the smoothed CAPMOD>=2 law.
pub(super) fn abrupt_overlap(v: f64, base: f64, extra: f64, kappa: f64) -> (f64, f64) {
    if v < 0. {
        let root = (1. - 4. * v / kappa).sqrt();
        (base + extra / root, (base + 2. * extra / (root + 1.)) * v)
    } else {
        (base + extra, (base + extra) * v)
    }
}
