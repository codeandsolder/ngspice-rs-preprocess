//! Native BSIM3 v3.0 intrinsic channel law. Source: b3v0ld.c.
//! Derivatives are taken through the actual value law, not through the C
//! Newton linearization (which is not always its mathematical derivative).
mod charges;
pub use charges::Bsim3V0ChargePoint;

use super::{Bsim3V0InstanceSetup, Bsim3V0ModelSetup, CHARGE, EPS_SI, slot};
use crate::{ModelError, MosPolarity, bsim3_common::saturation_root, differential::Jet};
use model_kernel_api::taylor::{
    GuardPredicate, GuardRecorder,
    arithmetic::{DifferentiableScalar, Scalar},
};

const EXP_THRESHOLD: f64 = 34.;
const MIN_EXP: f64 = 1.713_908_431e-15;
const MAX_EXP: f64 = 5.834_617_425e14;

/// Intrinsic terminal biases, already normalized by the model polarity.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Bsim3V0Bias<S = f64> {
    /// Drain relative to source.
    pub vds: S,
    /// Gate relative to source.
    pub vgs: S,
    /// Body relative to source.
    pub vbs: S,
}

/// Intrinsic channel result per unit occurrence, excluding diffusion diodes,
/// sheet resistances, and multiplier. Gradients are in VDS, VGS, VBS order.
#[derive(Clone, Debug)]
pub struct Bsim3V0ChannelPoint<S = f64> {
    /// Signed normalized drain-to-source current.
    pub ids: S,
    /// Physical derivative of the signed drain-to-source current.
    pub dids: [S; 3],
    /// Native impact-ionization current, redistributed by the terminal law.
    pub isub: S,
    /// Derivative of impact-ionization current in the original coordinates.
    pub disub: [S; 3],
    /// Mode-selected threshold voltage.
    pub threshold: S,
    /// Mode-selected saturation voltage.
    pub vdsat: S,
    /// Mode-selected effective drain voltage.
    pub vdseff: S,
    /// Effective mobility.
    pub mobility: S,
    /// Inversion charge proxy used in the native noise law.
    pub qinv: S,
    /// True if the mode-selected drain is the original source.
    pub reverse: bool,
}

#[derive(Clone, Debug, PartialEq)]
pub(super) struct ChannelModel {
    pub(super) cox: f64,
    tox: f64,
    tnom: f64,
    mobmod: i32,
    ngate_given: bool,
    capmod: i32,
    pub(super) xpart: f64,
}

impl ChannelModel {
    pub(super) fn new(model: &Bsim3V0ModelSetup) -> Result<Self, ModelError> {
        Ok(Self {
            cox: model.oxide_capacitance(),
            tox: model.real("tox")?,
            tnom: model.real("tnom")?,
            mobmod: model.integer("mobmod")?,
            ngate_given: model.is_given(slot("ngate")?),
            capmod: model.integer("capmod")?,
            xpart: model.real("xpart")?,
        })
    }
}

/// Internal normalized electrostatic coordinates shared with subsequent CV.
struct Surface<S: Scalar> {
    vbseff: Jet<S>,
    sqrt_phis: Jet<S>,
    phis: Jet<S>,
    xdep: Jet<S>,
    threshold: Jet<S>,
    overdrive: Overdrive<S>,
}

struct Overdrive<S: Scalar> {
    gate: Jet<S>,
    normalized: Jet<S>,
    thermal: Jet<S>,
    dc: Jet<S>,
}

fn floor<S: Scalar>(
    value: Jet<S>,
    minimum: f64,
    site: u16,
    guards: &mut GuardRecorder<'_>,
) -> Jet<S> {
    if guards.select(
        site,
        GuardPredicate::Less,
        value.value,
        S::constant(minimum),
        true,
    ) {
        Jet::constant(minimum)
    } else {
        value
    }
}

fn ceiling<S: Scalar>(
    value: Jet<S>,
    maximum: f64,
    site: u16,
    guards: &mut GuardRecorder<'_>,
) -> Jet<S> {
    if guards.select(
        site,
        GuardPredicate::Greater,
        value.value,
        S::constant(maximum),
        true,
    ) {
        Jet::constant(maximum)
    } else {
        value
    }
}

fn short_channel<S: Scalar>(exponent: Jet<S>, site: u16, guards: &mut GuardRecorder<'_>) -> Jet<S> {
    let term = if guards.select(
        site,
        GuardPredicate::Greater,
        exponent.value,
        S::constant(-EXP_THRESHOLD),
        true,
    ) {
        exponent.exp()
    } else {
        Jet::constant(MIN_EXP)
    };
    term * (term * 2. + 1.)
}

impl Bsim3V0InstanceSetup {
    fn surface<S: Scalar>(
        &self,
        drain: Jet<S>,
        gate: Jet<S>,
        bulk: Jet<S>,
        guards: &mut GuardRecorder<'_>,
    ) -> Surface<S> {
        let p = &self.binned;
        let e = &self.electrostatics;
        let m = &self.channel_model;
        let t0 = bulk - e.vbsc - 0.001;
        let root = (t0 * t0 - 0.004 * e.vbsc).sqrt();
        // Algebraically equivalent to vbsc + (t0 + root)/2; avoid losing
        // small body biases by cancellation near VBS=0.
        let vbseff = if t0.value.value() >= 0. {
            bulk - (bulk * 0.002) / (root + bulk - e.vbsc + 0.001)
        } else {
            Jet::constant(e.vbsc) - Jet::constant(0.002 * e.vbsc) / (root - t0)
        };
        let (phis, sqrt_phis) = if guards.select(
            1,
            GuardPredicate::Greater,
            vbseff.value,
            S::constant(0.),
            true,
        ) {
            (
                Jet::constant(e.phi * e.phi) / (vbseff + e.phi),
                Jet::constant(e.phi_three_halves) / (vbseff * 0.5 + e.phi),
            )
        } else {
            let phis = Jet::constant(e.phi) - vbseff;
            (phis, phis.sqrt())
        };
        let xdep = sqrt_phis * (e.xdep0 / e.sqrt_phi);
        let length = self.geometry.leff;
        let width = self.geometry.weff;
        let base_length = xdep.sqrt() * self.factor1;
        let lt = base_length * floor(vbseff * p.dvt2 + 1., 1e-10, 2, guards);
        let ltw = base_length * floor(vbseff * p.dvt2w + 1., 1e-10, 3, guards);
        let theta = short_channel(Jet::constant(-0.5 * p.dvt1 * length) / lt, 4, guards);
        let theta_w = short_channel(
            Jet::constant(-0.5 * p.dvt1w * width * length) / ltw,
            5,
            guards,
        );
        let ratio = self.temperature / m.tnom - 1.;
        let temp_shift = (vbseff * p.kt2 + (p.kt1 + p.kt1l / length)) * ratio;
        let narrow = (vbseff * p.k3b + p.k3) * (m.tox / (width + p.w0) * e.phi);
        let dibl = (vbseff * p.etab + p.eta0) * e.theta0vb0 * drain;
        let polarity = if self.polarity == MosPolarity::Nmos {
            1.
        } else {
            -1.
        };
        let lateral = p.k1 * ((1. + p.nlx / length).sqrt() - 1.) * e.sqrt_phi;
        let threshold = (sqrt_phis - e.sqrt_phi) * p.k1
            - vbseff * p.k2
            - theta * (p.dvt0 * (e.vbi - e.phi))
            - theta_w * (p.dvt0w * (e.vbi - e.phi))
            + narrow
            + temp_shift
            + lateral
            + polarity * p.vth0
            - dibl;
        let n = floor(
            (Jet::constant(p.nfactor * EPS_SI) / xdep
                + (vbseff * p.cdscb + drain * p.cdscd + p.cdsc) * theta
                + p.cit)
                / m.cox
                + 1.,
            1.,
            6,
            guards,
        );
        let overdrive = self.effective_overdrive(gate, threshold, n, guards);
        Surface {
            vbseff,
            sqrt_phis,
            phis,
            xdep,
            threshold,
            overdrive,
        }
    }

    fn effective_overdrive<S: Scalar>(
        &self,
        gate: Jet<S>,
        threshold: Jet<S>,
        n: Jet<S>,
        guards: &mut GuardRecorder<'_>,
    ) -> Overdrive<S> {
        let p = &self.binned;
        let e = &self.electrostatics;
        let m = &self.channel_model;
        let gate_onset = e.vfb + e.phi;
        let effective_gate = if m.ngate_given
            && guards.select(
                7,
                GuardPredicate::Greater,
                gate.value,
                S::constant(gate_onset),
                true,
            ) {
            let doping = 1e6 * CHARGE * EPS_SI * p.ngate / (m.cox * m.cox);
            let root = ((gate - gate_onset) * (2. / doping) + 1.).sqrt();
            let drop = (gate - gate_onset) * 2. / (root + 1.);
            let poly = drop * drop * (0.5 / doping);
            if guards.select(8, GuardPredicate::Less, poly.value, S::constant(1.12), true) {
                drop + gate_onset
            } else {
                gate - 1.12
            }
        } else {
            gate
        };
        let vgst = effective_gate - threshold;
        let thermal = n * (2. * self.thermal_voltage);
        let normalized = vgst / thermal;
        let numerator = if guards.select(
            9,
            GuardPredicate::Less,
            normalized.value,
            S::constant(-EXP_THRESHOLD),
            true,
        ) {
            thermal * MIN_EXP
        } else if guards.select(
            10,
            GuardPredicate::Greater,
            normalized.value,
            S::constant(EXP_THRESHOLD),
            true,
        ) {
            vgst
        } else {
            thermal * normalized.exp().ln_1p()
        };
        let exponent = (Jet::constant(2. * p.voff) - vgst) / thermal;
        let denominator = if guards.select(
            11,
            GuardPredicate::Less,
            exponent.value,
            S::constant(-EXP_THRESHOLD),
            true,
        ) {
            Jet::constant(1.)
        } else {
            let exp = if guards.select(
                12,
                GuardPredicate::Greater,
                exponent.value,
                S::constant(EXP_THRESHOLD),
                true,
            ) {
                Jet::constant(MAX_EXP)
            } else {
                exponent.exp()
            };
            n * (2. * m.cox / e.cdep0) * exp + 1.
        };
        Overdrive {
            gate: effective_gate,
            normalized,
            thermal,
            dc: numerator / denominator,
        }
    }

    fn transport<S: Scalar>(
        &self,
        surface: &Surface<S>,
        guards: &mut GuardRecorder<'_>,
    ) -> Transport<S> {
        let p = &self.binned;
        let e = &self.electrostatics;
        let m = &self.channel_model;
        let g = self.geometry;
        let overdrive = surface.overdrive.dc;
        let body = surface.sqrt_phis - e.sqrt_phi;
        let width = floor(
            Jet::constant(g.weff) - (overdrive * p.dwg + body * p.dwb) * 2.,
            1e-8,
            13,
            guards,
        );
        let resistance = floor(
            (overdrive * p.prwg + body * p.prwb + 1.) * self.thermal.rds0,
            0.,
            14,
            guards,
        );
        let body_factor = Jet::constant(1.) / (surface.vbseff * p.keta + 1.);
        let t1 = Jet::constant(0.5 * p.k1) / surface.sqrt_phis;
        let length_fraction = Jet::constant(g.leff) / ((surface.xdep * p.xj).sqrt() * 2. + g.leff);
        let t2 = length_fraction * p.a0 + p.b0 / (g.weff + p.b1);
        let abulk0 = floor(body_factor * (t1 * t2 + 1.), 0.01, 15, guards);
        let gate_term = length_fraction * length_fraction * length_fraction * (p.ags * p.a0);
        let abulk = floor(
            abulk0 - t1 * body_factor * gate_term * overdrive,
            0.01,
            16,
            guards,
        );
        let field = if m.mobmod == 2 {
            overdrive / m.tox
        } else {
            (overdrive + surface.threshold * 2.) / m.tox
        };
        let denominator = if m.mobmod == 1 || m.mobmod == 2 {
            field * (surface.vbseff * p.uc + p.ua + field * p.ub) + 1.
        } else {
            field * (field * p.ub + p.ua) * (surface.vbseff * p.uc + 1.) + 1.
        };
        let mobility = Jet::constant(self.thermal.u0temp) / denominator;
        Transport {
            width,
            resistance,
            abulk,
            abulk0,
            mobility,
        }
    }
}

#[derive(Clone, Copy)]
struct Transport<S: Scalar> {
    width: Jet<S>,
    resistance: Jet<S>,
    abulk: Jet<S>,
    abulk0: Jet<S>,
    mobility: Jet<S>,
}

fn effective_drain<S: Scalar>(
    drain: Jet<S>,
    vdsat: Jet<S>,
    delta: f64,
    guards: &mut GuardRecorder<'_>,
) -> (Jet<S>, Jet<S>) {
    // The conjugate forms of the native smoothing expression retain the
    // linear small-VDS limit and small excess drain voltage independently.
    if delta == 0. {
        let v = if guards.select(18, GuardPredicate::Less, drain.value, vdsat.value, true) {
            drain
        } else {
            vdsat
        };
        (v, drain - v)
    } else {
        let t1 = vdsat - drain - delta;
        let root = (t1 * t1 + vdsat * (4. * delta)).sqrt();
        let vdseff = vdsat * drain * 2. / (vdsat + drain + delta + root);
        let opposite = vdsat - drain + delta;
        let diff = if opposite.value.value() >= 0. {
            drain * (2. * delta) / (root + opposite)
        } else {
            (root - opposite) * 0.5
        };
        (vdseff, diff)
    }
}

struct ChannelState<S: Scalar> {
    drain: Jet<S>,
    surface: Surface<S>,
    transport: Transport<S>,
    reverse: bool,
}

impl Bsim3V0InstanceSetup {
    /// Evaluate intrinsic current and its physical Jacobian, with the same
    /// constitutive law for scalar biases and exact time-series germs.
    ///
    /// # Errors
    /// Nonfinite input or nonrepresentable channel point/derivative.
    pub fn evaluate_channel<S: DifferentiableScalar>(
        &self,
        bias: Bsim3V0Bias<S>,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<Bsim3V0ChannelPoint<S>, ModelError> {
        let state = self.channel_state(bias, guards)?;
        self.channel_current(
            state.drain,
            &state.surface,
            &state.transport,
            state.reverse,
            guards,
        )
    }

    fn channel_state<S: Scalar>(
        &self,
        bias: Bsim3V0Bias<S>,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<ChannelState<S>, ModelError> {
        if ![bias.vds, bias.vgs, bias.vbs]
            .into_iter()
            .all(Scalar::is_finite)
        {
            return Err(ModelError::InvalidPhysicalParameter("BSIM3v0 channel bias"));
        }
        let drain = Jet::coordinate(bias.vds, 0);
        let gate = Jet::coordinate(bias.vgs, 1);
        let bulk = Jet::coordinate(bias.vbs, 2);
        let reverse = guards.select(0, GuardPredicate::Less, drain.value, S::constant(0.), true);
        let (drain, gate, bulk) = if reverse {
            (-drain, gate - drain, bulk - drain)
        } else {
            (drain, gate, bulk)
        };
        let surface = self.surface(drain, gate, bulk, guards);
        let transport = self.transport(&surface, guards);
        Ok(ChannelState {
            drain,
            surface,
            transport,
            reverse,
        })
    }

    fn channel_current<S: DifferentiableScalar>(
        &self,
        drain: Jet<S>,
        surface: &Surface<S>,
        transport: &Transport<S>,
        reverse: bool,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<Bsim3V0ChannelPoint<S>, ModelError> {
        let p = &self.binned;
        let m = &self.channel_model;
        let e = &self.electrostatics;
        let length = self.geometry.leff;
        let Transport {
            width,
            resistance,
            abulk,
            mobility,
            ..
        } = *transport;
        let overdrive = surface.overdrive.dc;
        let vgst2vtm = overdrive + 2. * self.thermal_voltage;
        let esatl = Jet::constant(2. * self.thermal.vsattemp * length) / mobility;
        let wvcoxrds = width * (self.thermal.vsattemp * m.cox) * resistance;
        let lambda = ceiling(overdrive * p.a1 + p.a2, 1., 17, guards);
        let inverse_lambda = Jet::constant(1.) / lambda;
        let t9 = abulk * wvcoxrds;
        let t6 = vgst2vtm * wvcoxrds;
        let quadratic = abulk * (t9 - 1. + inverse_lambda) * 2.;
        let linear = vgst2vtm * (inverse_lambda * 2. - 1.) + abulk * esatl + vgst2vtm * t9 * 3.;
        let constant = vgst2vtm * (esatl + t6 * 2.);
        let (vdsat, _) = saturation_root(quadratic, linear, constant);

        let (vdseff, diff) = effective_drain(drain, vdsat, p.delta, guards);
        let saturation_factor = Jet::constant(1.) - abulk * vdsat * 0.5 / vgst2vtm;
        let early_saturation = (esatl + vdsat + wvcoxrds * overdrive * saturation_factor * 2.)
            / (inverse_lambda * 2. - 1. + wvcoxrds * abulk);
        let vaclm = if p.pclm > 0. {
            (abulk + overdrive / esatl) * length * diff / (abulk * (p.pclm * e.litl))
        } else {
            Jet::constant(MAX_EXP)
        };
        let vadibl = if e.theta_rout > 0. {
            let t = abulk * vdsat;
            (vgst2vtm - vgst2vtm * t / (vgst2vtm + t))
                / ((surface.vbseff * p.pdiblcb + 1.) * e.theta_rout)
        } else {
            Jet::constant(MAX_EXP)
        };
        let va = early_saturation
            + (overdrive * p.pvag / esatl + 1.) * vaclm * vadibl / (vaclm + vadibl);

        let charge_factor = Jet::constant(1.) - abulk * vdseff * 0.5 / vgst2vtm;
        let gche =
            mobility * width * (m.cox / length) * overdrive * charge_factor / (vdseff / esatl + 1.);
        let idl = gche * vdseff / (gche * resistance + 1.);
        let idsa = idl * (diff / va + 1.);

        // Evaluate reciprocal VASCBE directly. This handles PSCBE2=0 without
        // manufacturing infinite intermediate voltages or 0/0 derivatives.
        let scbe = p.pscbe1 * e.litl;
        let scbe_factor = if scbe > 0.
            && guards.select(
                19,
                GuardPredicate::Greater,
                diff.value,
                S::constant(scbe / EXP_THRESHOLD),
                true,
            ) {
            (Jet::constant(-scbe) / diff).exp()
        } else {
            Jet::constant(1. / MAX_EXP)
        };
        let ids = idsa * (diff * (p.pscbe2 / length) * scbe_factor + 1.);
        let isub = if p.alpha0 > 0. && p.beta0 > 0. {
            let positive_diff = floor(diff, 0., 20, guards);
            let exponent = if guards.select(
                21,
                GuardPredicate::Greater,
                positive_diff.value,
                S::constant(p.beta0 / EXP_THRESHOLD),
                true,
            ) {
                (Jet::constant(-p.beta0) / positive_diff).exp()
            } else {
                Jet::constant(MIN_EXP)
            };
            idsa * positive_diff * (p.alpha0 / length) * exponent
        } else {
            Jet::constant(0.)
        };
        let qinv = width * (-m.cox * length) * overdrive * charge_factor;
        let ids = if reverse { -ids } else { ids };
        if ![ids, isub, surface.threshold, vdsat, vdseff, mobility, qinv]
            .into_iter()
            .all(Jet::finite)
        {
            return Err(ModelError::InvalidPhysicalParameter("BSIM3v0 channel law"));
        }
        Ok(Bsim3V0ChannelPoint {
            ids: ids.value,
            dids: ids.gradient,
            isub: isub.value,
            disub: isub.gradient,
            threshold: surface.threshold.value,
            vdsat: vdsat.value,
            vdseff: vdseff.value,
            mobility: mobility.value,
            qinv: qinv.value,
            reverse,
        })
    }
}
