//! Variable collector resistance and epilayer transport, definition §4.7.8.
//!
//! The physical law is evaluated from two independent internal voltage
//! differences. No network solve or hidden state is owned by this module.

use model_kernel_api::{Error, Result, taylor::arithmetic::Scalar};

use crate::{
    Prepared, Temperature,
    math::{density, log1p_relative, positive_root, smooth_positive},
};

/// NPN-normalized collector branch voltage differences.
#[derive(Clone, Copy, Debug)]
pub struct CollectorBias<S> {
    /// Voltage B2-C1 (base to collector-side contact of epilayer).
    pub base_contact: S,
    /// Voltage C1-C2 (across the epilayer itself).
    pub epilayer: S,
}

/// Intrinsic collector operating state used by current, charge and noise laws.
#[derive(Clone, Copy, Debug)]
pub struct Epilayer<S> {
    pub current: S,
    pub quasi_saturation_current: S,
    pub injection_fraction: S,
    pub base_density: S,
    pub contact_density: S,
    /// exp(VB2C2*/VT), without introducing an artificial log at zero density.
    pub reverse_exponential: S,
    /// Effective junction voltage for the depletion charge.
    pub charge_voltage: S,
    pub charge_smoothing_width: S,
    /// Positive 1-Icap/IHC before the current-modulation exponent.
    pub capacitance_ratio: S,
}

impl<S: Scalar> Epilayer<S> {
    fn validate(self) -> Result<Self> {
        if [
            self.current,
            self.quasi_saturation_current,
            self.injection_fraction,
            self.base_density,
            self.contact_density,
            self.reverse_exponential,
            self.charge_voltage,
            self.charge_smoothing_width,
            self.capacitance_ratio,
        ]
        .into_iter()
        .all(Scalar::is_finite)
        {
            Ok(self)
        } else {
            Err(Error::Domain("nonfinite 504.12.1 epilayer state".into()))
        }
    }
}

struct CarrierPair<S> {
    base: S,
    contact: S,
    /// Ec/(VC1C2), evaluated by a regular difference quotient even at zero.
    field_ratio: S,
}

impl<S: Scalar> CarrierPair<S> {
    fn new(base_contact: S, epilayer: S, temperature: Temperature<S>) -> Self {
        let vt = temperature.vt;
        let delta = epilayer / vt;
        let norm = (base_contact - temperature.junction.vdc) / vt;
        let contact_exp = norm.exp();
        let base_exp = (norm + delta).exp();
        let contact = density(contact_exp);
        let base = density(base_exp);
        // Algebraically dp/du = (e_base-e_contact)/(u*(1+p_base+p_contact)).
        // Express the numerator via exprel, keeping tiny voltage differences
        // meaningful even if both exponentials round to the same value.
        let derivative_quotient = if delta.value() > 0. {
            base_exp * (-delta).exprel()
        } else {
            contact_exp * delta.exprel()
        } / (base + contact).offset(1.);
        let smaller = if delta.value() > 0. { contact } else { base };
        let distance = if delta.value() > 0. { delta } else { -delta };
        let ratio = distance * derivative_quotient / smaller.offset(1.);
        // Ec/VC1C2 = (dp/du) [2 - ln(1+|dp|/(1+p_min))/(|dp|)].
        let field_ratio =
            derivative_quotient * (S::constant(2.) - log1p_relative(ratio) / smaller.offset(1.));
        Self {
            base,
            contact,
            field_ratio,
        }
    }
}

struct Forward<S> {
    quasi_saturation_current: S,
    injection_fraction: S,
    base_density: S,
    junction_shift: S,
}

fn alpha_excess<S: Scalar>(normalized_current: S, smoothing: f64) -> S {
    // Eq. 4.102 normalized so alpha(0)=1 exactly. Evaluate alpha-1
    // directly; losing this small quantity also loses injected charge.
    let offset = (-smoothing.recip()).exp();
    let baseline = smoothing * offset.ln_1p();
    let difference = if normalized_current.value() <= 1. {
        normalized_current
            .scale(smoothing.recip())
            .exp_m1()
            .scale(offset / (1. + offset))
            .ln_1p()
            .scale(smoothing)
    } else {
        let excess = normalized_current.offset(-1.);
        excess
            + (-excess)
                .scale(smoothing.recip())
                .exp()
                .ln_1p()
                .scale(smoothing)
            - S::constant(baseline)
    };
    difference.scale((1. + baseline).recip())
}

impl<S: Scalar> Forward<S> {
    fn new(
        current: S,
        contact_density: S,
        base_contact: S,
        temperature: Temperature<S>,
        smoothing: f64,
    ) -> Self {
        let resistance = temperature.resistance;
        let vt = temperature.vt;
        let twice_vt = vt.scale(2.);
        let vdc = temperature.junction.vdc;
        let unbounded =
            vdc + twice_vt * (current * resistance.rcv / twice_vt).ln_1p() - base_contact;
        let onset_voltage = smooth_positive(unbounded, vdc.scale(0.1));
        // Eq. 4.101: the reference's parenthesized denominator is
        // SCRCV*(Vqs+IHC*RCV), consistent with the physical dimensions.
        let critical = resistance.ihc;
        let space_charge = resistance.scrcv;
        let onset_current = onset_voltage * (onset_voltage + critical * space_charge)
            / (space_charge * (onset_voltage + critical * resistance.rcv));
        let excess = alpha_excess(current / onset_current, smoothing);
        let alpha = excess.offset(1.);
        let v = onset_voltage / (critical * space_charge);
        let radicand = alpha * v * v.offset(1.);
        let root = radicand.scale(4.).offset(1.).sqrt();
        let quadratic = alpha * v.offset(1.);
        let y = root.offset(1.) / quadratic.scale(2.);
        // Complement of Eq. 4.105 from the same quadratic, rationalized
        // to retain the low-injection limit alpha-1 -> 0.
        let one_minus_y =
            excess.scale(2.) * v.offset(1.) / (quadratic.scale(2.).offset(-1.) + root);
        let contact_y = contact_density * y;
        let fraction = (one_minus_y + contact_y) / contact_y.offset(1.);
        let g = current * resistance.rcv * fraction / twice_vt;
        let product = g.scale(2.) + contact_density * (contact_density + g.offset(1.));
        let base_density = positive_root(g.offset(-1.).scale(0.5), product);
        let half = space_charge * (current - critical).scale(0.5);
        let junction_shift =
            positive_root(half, space_charge * resistance.rcv * critical * current);
        Self {
            quasi_saturation_current: onset_current,
            injection_fraction: fraction,
            base_density,
            junction_shift,
        }
    }
}

impl Prepared {
    /// Evaluate variable collector transport from NPN-normalized local biases.
    ///
    /// # Errors
    /// Invalid or nonrepresentable physical state.
    pub fn epilayer<S: Scalar>(
        &self,
        temperature: Temperature<S>,
        bias: CollectorBias<S>,
    ) -> Result<Epilayer<S>> {
        let carriers = CarrierPair::new(bias.base_contact, bias.epilayer, temperature);
        let current = bias.epilayer * carriers.field_ratio.offset(1.) / temperature.resistance.rcv;
        let vdc = temperature.junction.vdc;
        let critical = temperature.resistance.ihc;
        let point = if current.value() > 0. {
            let forward = Forward::new(
                current,
                carriers.contact,
                bias.base_contact,
                temperature,
                self.model().collector.axi,
            );
            let p = forward.base_density;
            Epilayer {
                current,
                quasi_saturation_current: forward.quasi_saturation_current,
                injection_fraction: forward.injection_fraction,
                base_density: p,
                contact_density: carriers.contact,
                reverse_exponential: p * p.offset(1.) * (vdc / temperature.vt).exp(),
                charge_voltage: bias.base_contact + forward.junction_shift,
                charge_smoothing_width: vdc
                    * (current.scale(2.) / (current + forward.quasi_saturation_current))
                        .offset(0.1),
                capacitance_ratio: critical / (critical + current),
            }
        } else {
            Epilayer {
                current,
                quasi_saturation_current: S::constant(0.),
                injection_fraction: carriers.field_ratio / carriers.field_ratio.offset(1.),
                base_density: carriers.base,
                contact_density: carriers.contact,
                reverse_exponential: ((bias.base_contact + bias.epilayer) / temperature.vt).exp(),
                charge_voltage: bias.base_contact + bias.epilayer,
                charge_smoothing_width: vdc.scale(0.1),
                capacitance_ratio: S::constant(1.) - current / critical,
            }
        };
        point.validate()
    }
}
