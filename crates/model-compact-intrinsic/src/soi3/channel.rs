//! STAG partially depleted front-channel transport, impact ionization and heat.
//! Source: ngspice 47 soi3load.c. See the package's DERA license.

use super::{
    MAX_EXPONENT, PreparedSoi3Instance, PreparedSoi3Model, Soi3ChannelLengthModulation,
    polarity_sign, real,
};
use crate::{ModelError, differential::Jet};

type D = Jet<f64, 4>;

/// Polarity-normalized potentials relative to the body, plus thermal rise.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Soi3ChannelBias {
    /// Front gate minus body, multiplied by device polarity.
    pub front_gate: f64,
    /// Drain minus body, multiplied by device polarity.
    pub drain: f64,
    /// Source minus body, multiplied by device polarity.
    pub source: f64,
    /// Nonnegative rise above occurrence ambient, in kelvin.
    pub temperature_rise: f64,
}

/// Value and physical partials in [front gate, drain, source, temperature] order.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Soi3ChannelDifferential {
    /// Scalar value.
    pub value: f64,
    /// Partial derivatives in the documented bias coordinates.
    pub gradient: [f64; 4],
}

impl From<D> for Soi3ChannelDifferential {
    fn from(value: D) -> Self {
        Self {
            value: value.value,
            gradient: value.gradient,
        }
    }
}

/// Intrinsic channel contributions, before M scaling and polarity conversion.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Soi3ChannelPoint {
    /// Signed normalized drain-to-source channel current in amperes.
    pub current: Soi3ChannelDifferential,
    /// Impact-ionization current from drain to body.
    pub drain_impact: Soi3ChannelDifferential,
    /// Impact-ionization current from source to body.
    pub source_impact: Soi3ChannelDifferential,
    /// Heat generation in watts, including channel-associated series loss.
    pub heat: Soi3ChannelDifferential,
    /// Effective mobility in m²/(V s).
    pub mobility: Soi3ChannelDifferential,
    /// Intrinsic MOS charge partition, excluding diode, bipolar and overlap charge.
    pub charge: Soi3IntrinsicCharge,
    /// Surface potential at the physical source.
    pub source_surface: Soi3ChannelDifferential,
    /// Surface potential at the physical drain.
    pub drain_surface: Soi3ChannelDifferential,
}

/// Intrinsic MOS charge before M scaling and polarity conversion.
/// Back-gate intrinsic charge is identically zero for STAG's partially
/// depleted model. Its overlap charge is resolved separately.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Soi3IntrinsicCharge {
    /// Front gate charge.
    pub front_gate: Soi3ChannelDifferential,
    /// Drain charge.
    pub drain: Soi3ChannelDifferential,
    /// Source charge.
    pub source: Soi3ChannelDifferential,
    /// Body charge.
    pub body: Soi3ChannelDifferential,
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct ChargeLaw {
    width_oxide: f64,
    length: f64,
    gamma: f64,
    vt: f64,
    share: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct ElectrostaticLaw {
    eta: f64,
    gamma: f64,
    sigma: f64,
    flat_band: f64,
    phi: f64,
    chi_fb: f64,
    chi_phi: f64,
    vt: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct MobilityLaw {
    ambient: f64,
    exponent: f64,
    theta: f64,
    theta2_prefactor: f64,
    nominal_tvf: f64,
    beta: f64,
    mobility: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct ModulationLaw {
    kind: Soi3ChannelLengthModulation,
    lambda: f64,
    lx: f64,
    vp: f64,
    mexp: f64,
    length: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct ImpactLaw {
    eta: f64,
    alpha: f64,
    beta: f64,
    chi_beta: f64,
    lm: f64,
    lm1: f64,
    lm2: f64,
}

/// Immutable prepared intrinsic channel law for a single occurrence.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PreparedSoi3Channel {
    electrostatic: ElectrostaticLaw,
    mobility: MobilityLaw,
    modulation: ModulationLaw,
    impact: ImpactLaw,
    charge: ChargeLaw,
    resistance: f64,
}

#[derive(Clone, Copy)]
struct Bias {
    gate: D,
    drain: D,
    source: D,
    rise: D,
    reversed: bool,
}

impl Bias {
    fn new(bias: Soi3ChannelBias) -> Self {
        let drain = D::coordinate(bias.drain, 1);
        let source = D::coordinate(bias.source, 2);
        let reversed = bias.drain < bias.source;
        let (drain, source) = if reversed {
            (source, drain)
        } else {
            (drain, source)
        };
        Self {
            gate: D::coordinate(bias.front_gate, 0),
            drain,
            source,
            rise: D::coordinate(bias.temperature_rise, 3),
            reversed,
        }
    }

    fn vds(self) -> D {
        self.drain - self.source
    }
}

fn softplus(x: D, scale: f64) -> D {
    // Algebraically equivalent to scale*ln(1+exp(x/scale)), without overflow.
    if x.value > 0.0 {
        x + (-x / scale).exp().ln_1p() * scale
    } else {
        (x / scale).exp().ln_1p() * scale
    }
}

fn softmin(a: D, b: D, scale: f64) -> D {
    if a.value > b.value {
        b - softplus(b - a, scale)
    } else {
        a - softplus(a - b, scale)
    }
}

// Difference of two softplus evaluations given their separation. Retain the
// exponentially small tail and its derivatives when both potentials round to
// the same floating-point value.
fn softplus_difference(base: D, separation: D, scale: f64) -> D {
    let x = base / scale;
    let dx = separation / scale;
    if dx.value < 40.0 {
        let sigmoid = if x.value >= 0.0 {
            D::constant(1.0) / ((-x).exp() + 1.0)
        } else {
            let exp = x.exp();
            exp / (exp + 1.0)
        };
        (sigmoid * dx.exp_m1()).ln_1p() * scale
    } else if (x + dx).value <= 0.0 {
        let ratio = (x + dx).exp() * (-(-dx).exp_m1()) / (x.exp() + 1.0);
        ratio.ln_1p() * scale
    } else {
        softplus(base + separation, scale) - softplus(base, scale)
    }
}

fn smooth_surface(a: D, b: D, vt: f64) -> D {
    softplus(softmin(a, b, vt), vt)
}

fn surface_pair(source: D, drain: D, saturation: D, vt: f64) -> (D, D, D) {
    let source_min = softmin(source, saturation, vt);
    let source_surface = softplus(source_min, vt);
    if drain.value < source.value {
        return (source_surface, source_surface, D::constant(0.0));
    }
    let minimum_difference = softplus_difference(saturation - drain, drain - source, vt);
    let difference = softplus_difference(source_min, minimum_difference, vt);
    (source_surface, source_surface + difference, difference)
}

#[derive(Clone, Copy)]
struct ElectrostaticPoint {
    vg: D,
    psi_i_source: D,
    psi_i_drain: D,
    psi_st: D,
    alpha: D,
    delta: D,
    bf: D,
    vgt: D,
}

impl ElectrostaticLaw {
    fn inversion(self, vg: D, potential: D, rise: D) -> D {
        let a = potential + self.phi;
        let ax = softplus(a, self.vt);
        let constant = ax * self.eta - self.vt * (self.eta - 1.0) + ax.sqrt() * self.gamma;
        let vgx = constant + softplus(vg - constant, 5.0 * self.vt);
        let l = vgx - (a - self.vt) * self.eta;
        let ratio = l / self.gamma;
        let term = (ratio * ratio - a) / self.vt;
        let term = if term.value <= 0.0 {
            D::constant(self.vt / (self.gamma * self.gamma))
        } else {
            term
        };
        a + rise * self.chi_phi + term.ln() * self.vt
    }

    fn evaluate(self, b: Bias) -> ElectrostaticPoint {
        let vg = b.gate - self.flat_band + b.vds() * self.sigma - b.rise * self.chi_fb;
        let vgy = softplus(vg, self.vt);
        let offset = 0.5 * self.gamma / self.eta;
        let root = (vgy / self.eta + offset * offset).sqrt();
        // Rationalized root difference preserves deep-subthreshold resolution.
        let diff = if offset > 0.0 {
            vgy / self.eta / (root + offset)
        } else {
            root - offset
        };
        let weak_inversion_surface = diff * diff;
        let psi_i_source = self.inversion(vg, b.source, b.rise);
        let psi_i_drain = self.inversion(vg, b.drain, b.rise);
        let psi_st = smooth_surface(psi_i_source, weak_inversion_surface, self.vt);
        let delta = D::constant(0.5) / (psi_st + 1.0).sqrt();
        let alpha = delta * self.gamma + self.eta;
        let bf = (psi_st + 1e-25).sqrt() - delta * psi_st;
        let vgt = vg - bf * self.gamma;
        ElectrostaticPoint {
            vg,
            psi_i_source,
            psi_i_drain,
            psi_st,
            alpha,
            delta,
            bf,
            vgt,
        }
    }
}

#[derive(Clone, Copy)]
struct TransportPoint {
    source: D,
    drain: D,
    saturation: D,
    current: D,
    mobility: D,
}

impl MobilityLaw {
    fn evaluate(self, e: &ElectrostaticPoint, b: Bias, vt: f64) -> TransportPoint {
        let thermal = (b.rise / self.ambient + 1.0).powf(-self.exponent);
        let theta2 = if self.theta2_prefactor == 0.0 {
            D::constant(0.0)
        } else {
            let tvf = ((b.rise + self.ambient) / 600.0).exp() * 0.8;
            thermal * (tvf + 1.0) * (self.theta2_prefactor / (1.0 + self.nominal_tvf))
        };
        let mmob = theta2 - 0.5 * self.theta;
        let psi = (e.vgt / e.alpha - e.psi_st).max(0.0);
        let s =
            ((mmob * psi * 2.0 / ((e.vg - e.psi_st) * self.theta + 1.0) + 1.0).sqrt() + 1.0) * 0.5;
        let saturation = e.psi_st + psi / s;
        let (source, drain, difference) =
            surface_pair(e.psi_i_source, e.psi_i_drain, saturation, vt);
        let vgbt = e.vgt + e.alpha * vt;
        let average = (drain + source) * 0.5;
        let fm = (e.vg - average) * self.theta + theta2 * difference + 1.0;
        // Factor fL-f0 rather than subtract two nearly equal surface primitives.
        let current = difference * (vgbt - e.alpha * average) * self.beta / fm * thermal;
        let mobility = thermal * self.mobility / fm;
        TransportPoint {
            source,
            drain,
            saturation,
            current,
            mobility,
        }
    }
}

impl ModulationLaw {
    fn length_change(self, t: TransportPoint, e: &ElectrostaticPoint, vds: D, vt: f64) -> D {
        let vdsat = t.saturation - e.psi_st + vt;
        let excess = if self.mexp > 0.0 {
            if vdsat.value > 0.0 {
                // Native loop multiplies ceil(2*MEXP) times, even for fractional MEXP.
                let exponent = 2.0 * self.mexp;
                let power = exponent.ceil();
                let scale = vds.value.max(vdsat.value);
                let sum = (vds / scale).powf(power) + (vdsat / scale).powf(power);
                let limiter = sum.powf(-1.0 / exponent) * scale.powf(-power / exponent);
                vds - vds * vdsat * limiter
            } else {
                D::constant(0.0)
            }
        } else {
            vds - vdsat
        };
        match self.kind {
            Soi3ChannelLengthModulation::Lambda => excess * self.lambda,
            Soi3ChannelLengthModulation::LxVp => (excess / self.vp).ln_1p() * self.lx,
        }
    }
}

impl ImpactLaw {
    fn evaluate(
        self,
        e: &ElectrostaticPoint,
        t: TransportPoint,
        b: Bias,
        electrostatic: ElectrostaticLaw,
        current: D,
    ) -> D {
        if self.alpha == 0.0 {
            return D::constant(0.0);
        }
        let vm = b.vds() + (t.source - t.saturation) * self.eta;
        let vm = if vm.value > electrostatic.vt * MAX_EXPONENT {
            vm
        } else {
            softplus(vm, electrostatic.vt) + 1e-25
        };
        let gate_to_source = e.vg - b.source;
        let effective_gate = gate_to_source
            - electrostatic.eta * electrostatic.phi
            - electrostatic.gamma * electrostatic.phi.sqrt();
        let x = b.vds() - effective_gate;
        let lm = x * x * self.lm2 + x * self.lm1 + self.lm;
        let lm_scale = self.lm / 40.0;
        let lmeff = (lm / lm_scale.max(1e-10)).min(MAX_EXPONENT).exp().ln_1p() * lm_scale;
        let beta = (b.rise * self.chi_beta + self.beta) * 100.0;
        let multiplication = D::constant(100.0 * self.alpha) / beta
            * vm
            * (-lmeff * beta / vm).min(MAX_EXPONENT).exp();
        multiplication * current
    }
}

impl ChargeLaw {
    fn evaluate(
        self,
        e: &ElectrostaticPoint,
        t: TransportPoint,
        length_change: D,
        reversed: bool,
    ) -> [D; 4] {
        let vqd = e.vgt - e.alpha * t.drain;
        let vqs = e.vgt - e.alpha * t.source;
        let ratio = if vqs.value <= 0.0 {
            D::constant(1.0)
        } else {
            (vqd / vqs).max(0.0)
        };
        let ratio_squared = ratio * ratio;
        let denominator = ratio + 1.0;
        let channel_factor = (ratio_squared + ratio + 1.0) / denominator;
        let drain_factor = (ratio_squared * ratio * 3.0 + ratio_squared * 6.0 + ratio * 4.0 + 2.0)
            / (denominator * denominator);
        // soi3cap.c smooths the otherwise hard sign of the inversion charge.
        let channel_prime = -softplus(vqs * channel_factor * (2.0 / 3.0), 1e-8);
        let drain_prime = -softplus(vqs * drain_factor * (2.0 / 15.0), 1e-8);
        let body_prime = -(e.bf + e.delta / e.alpha * (e.vgt + channel_prime)) * self.gamma;
        let effective = D::constant(self.length) / (length_change / self.length + 1.0);
        let accumulation = softplus(-e.vg, self.vt) * (self.width_oxide * self.length);
        let gca = effective * self.width_oxide;
        let sat = length_change * self.width_oxide;
        let sat_channel = -vqd;
        let sat_body = -(e.bf + e.delta * t.drain) * (self.gamma * self.share);
        let body = gca * body_prime + accumulation + sat * sat_body;
        let gate =
            -gca * (channel_prime + body_prime) - accumulation - sat * (sat_channel + sat_body);
        let drain = gca * drain_prime + sat * sat_channel * 0.5;
        let source = -(gate + body + drain);
        if reversed {
            [gate, source, drain, body]
        } else {
            [gate, drain, source, body]
        }
    }
}

impl PreparedSoi3Channel {
    /// Evaluate intrinsic channel, impact current and heat with physical derivatives.
    ///
    /// # Errors
    /// Invalid or nonfinite physical bias or constitutive evaluation.
    pub fn evaluate(&self, bias: Soi3ChannelBias) -> Result<Soi3ChannelPoint, ModelError> {
        if ![
            bias.front_gate,
            bias.drain,
            bias.source,
            bias.temperature_rise,
        ]
        .into_iter()
        .all(f64::is_finite)
            || bias.temperature_rise < 0.0
        {
            return Err(ModelError::InvalidPhysicalParameter("SOI3 channel bias"));
        }
        let b = Bias::new(bias);
        let e = self.electrostatic.evaluate(b);
        let t = self.mobility.evaluate(&e, b, self.electrostatic.vt);
        let length_change = self
            .modulation
            .length_change(t, &e, b.vds(), self.electrostatic.vt);
        let current = t.current * (length_change / self.modulation.length + 1.0);
        let impact = self.impact.evaluate(&e, t, b, self.electrostatic, current);
        let heat = (b.vds() + current * self.resistance) * current;
        let charge = self.charge.evaluate(&e, t, length_change, b.reversed);
        let zero = D::constant(0.0);
        let (current, drain_impact, source_impact, source, drain) = if b.reversed {
            (-current, zero, impact, t.drain, t.source)
        } else {
            (current, impact, zero, t.source, t.drain)
        };
        if ![
            current,
            drain_impact,
            source_impact,
            heat,
            t.mobility,
            source,
            drain,
        ]
        .into_iter()
        .chain(charge)
        .all(D::finite)
        {
            return Err(ModelError::InvalidPhysicalParameter(
                "SOI3 channel evaluation",
            ));
        }
        Ok(Soi3ChannelPoint {
            current: current.into(),
            drain_impact: drain_impact.into(),
            source_impact: source_impact.into(),
            heat: heat.into(),
            mobility: t.mobility.into(),
            charge: Soi3IntrinsicCharge {
                front_gate: charge[0].into(),
                drain: charge[1].into(),
                source: charge[2].into(),
                body: charge[3].into(),
            },
            source_surface: source.into(),
            drain_surface: drain.into(),
        })
    }
}

/// Prepare the native channel coefficients from model and occurrence setup.
///
/// # Errors
/// Invalid or singular physical channel coefficients.
pub fn prepare_soi3_channel(
    model: &PreparedSoi3Model,
    instance: &PreparedSoi3Instance,
) -> Result<PreparedSoi3Channel, ModelError> {
    let p = model.parameters();
    let t = instance.temperature();
    let width = real(instance.parameters(), "w")?;
    let length = instance.effective_length();
    let gamma = real(p, "gamma")?
        * (real(p, "deltaw")? / width + 1.0)
        * (1.0 - real(p, "deltal")? / length);
    let vsat = real(p, "vsat")?;
    let theta2_prefactor = if vsat == 0.0 {
        0.0
    } else {
        t.surface_mobility * 1e-2 / (vsat * length)
    };
    let nominal_tvf = if vsat == 0.0 {
        0.0
    } else {
        0.8 * (real(p, "tnom")? / 600.0).exp()
    };
    let resistance = [instance.source(), instance.drain()]
        .into_iter()
        .map(|s| {
            if s.conductance_s == 0.0 {
                0.0
            } else {
                s.conductance_s.recip()
            }
        })
        .sum();
    if gamma == 0.0
        || !gamma.is_finite()
        || !theta2_prefactor.is_finite()
        || !nominal_tvf.is_finite()
    {
        return Err(ModelError::InvalidPhysicalParameter(
            "SOI3 channel coefficients",
        ));
    }
    Ok(PreparedSoi3Channel {
        electrostatic: ElectrostaticLaw {
            eta: model.electrostatics().eta(),
            gamma,
            sigma: real(p, "sigma")? / length,
            flat_band: t.front_flat_band * polarity_sign(model.polarity()),
            phi: t.phi,
            chi_fb: real(p, "chifb")?,
            chi_phi: real(p, "chiphi")?,
            vt: t.thermal_voltage,
        },
        mobility: MobilityLaw {
            ambient: real(instance.parameters(), "temp")?,
            exponent: real(p, "k")?,
            theta: real(p, "theta")?,
            theta2_prefactor,
            nominal_tvf,
            beta: t.transconductance * width / length,
            mobility: t.transconductance / model.electrostatics().front_oxide,
        },
        modulation: ModulationLaw {
            kind: model.channel_length_modulation(),
            lambda: real(p, "lambda")?,
            lx: real(p, "lx")?,
            vp: real(p, "vp")?,
            mexp: real(p, "mexp")?,
            length,
        },
        impact: ImpactLaw {
            eta: real(p, "eta")?,
            alpha: real(p, "alpha0")?,
            beta: real(p, "beta0")?,
            chi_beta: real(p, "chibeta")?,
            lm: real(p, "lm")?,
            lm1: real(p, "lm1")?,
            lm2: real(p, "lm2")?,
        },
        charge: ChargeLaw {
            width_oxide: width * model.electrostatics().front_oxide,
            length,
            gamma,
            vt: t.thermal_voltage,
            share: real(p, "csf")?,
        },
        resistance,
    })
}
