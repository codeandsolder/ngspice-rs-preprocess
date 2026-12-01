//! Shared bias-dependent electrostatic stage of exact BSIM4 4.5–4.7.
//!
//! The input voltages use the original source as reference and are
//! normalized by channel polarity. Reverse conduction is selected here;
//! neither caller-side limiting nor terminal current scaling belongs in
//! this constitutive stage.

use crate::{
    Bsim4InstanceDefaults, Bsim4ModelDefaults, Bsim4NativeChannel, Bsim4Revision, ModelError,
    MosPolarity, bsim4_material::EPS0,
};
use model_kernel_api::taylor::{GuardPredicate, GuardRecorder, arithmetic::Scalar};

type Result<T> = std::result::Result<T, ModelError>;

const EXP_LIMIT: f64 = 34.;
const EXP_MAX: f64 = 5.834_617_425e14;
const EXP_MIN: f64 = 1.713_908_431e-15;
// The reference rounds this sum before evaluating its logarithm.
const MIN_LOG_ARGUMENT: f64 = 1. + EXP_MIN;
const DEPLETION_CHARGE: f64 = 1.602_19e-19;
const POLY_CHARGE: f64 = 1.602_176_620_8e-19;
const SILICON_PERMITTIVITY: f64 = 1.035_94e-10;

/// Original source-referenced voltages, normalized by MOS polarity.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Bsim4Bias<S> {
    pub gate: S,
    pub drain: S,
    pub bulk: S,
}

/// Mode-selected electrostatic intermediates shared by channel and charge
/// kernels. Original gate-source and gate-drain poly voltages are retained
/// independently of the conduction mode.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Bsim4BiasPoint<S> {
    pub reverse: bool,
    pub drain_v: S,
    pub effective_body_v: S,
    pub surface_potential_v: S,
    pub sqrt_surface_potential: S,
    pub depletion_width_m: S,
    pub short_channel_theta: S,
    pub threshold_v: S,
    pub subthreshold_factor: S,
    pub noise_carrier_density: S,
    pub effective_gate_source_v: S,
    pub effective_gate_drain_v: S,
    pub effective_gate_v: S,
    pub effective_overdrive_v: S,
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct Body {
    phi: f64,
    sqrt_phi: f64,
    limit: f64,
    width_per_root: f64,
    length_factor: f64,
    built_in_delta: f64,
    short: LengthShift,
    narrow: LengthShift,
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct LengthShift {
    amplitude: f64,
    exponent_numerator: f64,
    body_coefficient: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct Threshold {
    zero_bias: f64,
    surface_scale: f64,
    surface_offset: f64,
    body_coefficient: f64,
    width_offset: f64,
    width_body: f64,
    thermal_offset: f64,
    thermal_body: f64,
    dibl: f64,
    dibl_body: f64,
    dibl_scale: f64,
    pocket: Option<Pocket>,
    dits: Option<[f64; 2]>,
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct Pocket {
    length_ratio: f64,
    exponent: f64,
    thermal_voltage: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct Inversion {
    cox: f64,
    depletion_permittivity: f64,
    nfactor: f64,
    coupling: [f64; 3],
    interface_capacitance: f64,
    thermal_voltage: f64,
    smoothing: f64,
    offset: f64,
    depletion_ratio: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Poly {
    onset: f64,
    factor: f64,
}

/// Immutable, exact-release bias coefficients. All model lookup, geometry
/// and temperature arithmetic are completed before evaluation.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PreparedBsim4Bias {
    revision: Bsim4Revision,
    body: Body,
    threshold: Threshold,
    inversion: Inversion,
    poly: Option<Poly>,
}

const fn finite(value: f64, field: &'static str) -> Result<f64> {
    if value.is_finite() {
        Ok(value)
    } else {
        Err(ModelError::InvalidPhysicalParameter(field))
    }
}

fn positive(value: f64, field: &'static str) -> Result<f64> {
    if value.is_finite() && value > 0. {
        Ok(value)
    } else {
        Err(ModelError::InvalidPhysicalParameter(field))
    }
}

impl Bsim4InstanceDefaults<'_> {
    /// Prepare the bias stage of the native occurrence at the supplied
    /// absolute circuit temperature.
    ///
    /// # Errors
    /// Invalid native occurrence or nonrepresentable bias coefficients.
    pub fn prepare_bias(&self, temperature_k: f64) -> Result<PreparedBsim4Bias> {
        let native = self.prepare_native_channel(temperature_k)?;
        PreparedBsim4Bias::new(self.model(), &native)
    }
}

impl PreparedBsim4Bias {
    pub(crate) fn new(model: &Bsim4ModelDefaults, native: &Bsim4NativeChannel) -> Result<Self> {
        let size = &native.size;
        let binned = &size.transport.binned;
        let get = |name| {
            binned
                .get(name)
                .ok_or(ModelError::InvalidPhysicalParameter(name))
        };
        let geometry = binned.size;
        let length = geometry.dc_length_m;
        let width = geometry.dc_width_per_finger_m;
        let depletion = size.depletion;
        let sub = size.material.semiconductor;
        let oxide = size.material.oxide;
        let phi = depletion.surface_potential_v;
        let body = Body {
            phi,
            sqrt_phi: depletion.sqrt_surface_potential,
            limit: native.local.body_bias_limit_v,
            width_per_root: depletion.depletion_width_m / depletion.sqrt_surface_potential,
            length_factor: sub.characteristic_length_factor,
            built_in_delta: depletion.built_in_potential_v - phi,
            short: LengthShift {
                amplitude: get("dvt0")?,
                exponent_numerator: get("dvt1")? * length,
                body_coefficient: get("dvt2")?,
            },
            narrow: LengthShift {
                amplitude: get("dvt0w")?,
                exponent_numerator: get("dvt1w")? * width * length,
                body_coefficient: get("dvt2w")?,
            },
        };
        let ratio = size.transport.temperature_k / model.required("tnom")? - 1.;
        let threshold = Self::threshold(model, native, ratio)?;
        let cox = oxide.electrical_capacitance_f_per_m2;
        let inversion = Inversion {
            cox,
            depletion_permittivity: sub.permittivity_f_per_m,
            nfactor: size.transport.offsets.subthreshold_factor,
            coupling: [get("cdsc")?, get("cdscb")?, get("cdscd")?],
            interface_capacitance: get("cit")?,
            thermal_voltage: sub.operating_thermal_voltage_v,
            smoothing: size.bias.inversion_smoothing,
            offset: size.bias.subthreshold_offset_v,
            depletion_ratio: positive(
                cox / depletion.depletion_capacitance_f_per_m2,
                "COXE/CDEP0",
            )?,
        };
        let gate_doping = get("ngate")?;
        let gate_permittivity = if sub.custom_material {
            model.required("epsrgate")? * EPS0
        } else {
            SILICON_PERMITTIVITY
        };
        let poly = Poly::prepare(
            native.local.flatband_v + phi,
            gate_doping,
            gate_permittivity,
            cox,
        )?;
        Ok(Self {
            revision: model.revision(),
            body,
            threshold,
            inversion,
            poly,
        })
    }

    fn threshold(
        model: &Bsim4ModelDefaults,
        native: &Bsim4NativeChannel,
        ratio: f64,
    ) -> Result<Threshold> {
        let size = &native.size;
        let binned = &size.transport.binned;
        let get = |name| {
            binned
                .get(name)
                .ok_or(ModelError::InvalidPhysicalParameter(name))
        };
        let length = binned.size.dc_length_m;
        let width = binned.size.dc_width_per_finger_m;
        let sign = if model.polarity() == MosPolarity::Nmos {
            1.
        } else {
            -1.
        };
        let phi = size.depletion.surface_potential_v;
        let sqrt_phi = size.depletion.sqrt_surface_potential;
        let pocket_root = positive((1. + get("lpeb")? / length).sqrt(), "LPEB")?;
        let width_scale = finite(
            size.material.oxide.electrical_thickness_m * phi / (width + get("w0")?),
            "narrow width threshold factor",
        )?;
        let thermal_offset = finite(
            (get("kt1")? + get("kt1l")? / length).mul_add(
                ratio,
                size.bias.k1_oxide_scaled * ((1. + get("lpe0")? / length).sqrt() - 1.) * sqrt_phi,
            ),
            "threshold temperature correction",
        )?;
        let dvtp0 = get("dvtp0")?;
        let pocket = if dvtp0 > 0. {
            let sub = size.material.semiconductor;
            Some(Pocket {
                length_ratio: dvtp0 / length,
                exponent: get("dvtp1")?,
                thermal_voltage: if model.required("tempmod")? < 2. {
                    sub.operating_thermal_voltage_v
                } else {
                    sub.nominal_thermal_voltage_v
                },
            })
        } else {
            None
        };
        let dits = if model.revision() == Bsim4Revision::V470 {
            let exponent = -get("dvtp3")? * length.ln();
            let factor = finite(
                get("dvtp2")?.mul_add(
                    extended_exp(exponent, 0, &mut GuardRecorder::disabled()),
                    get("dvtp5")?,
                ),
                "DVTP2 factor",
            )?;
            let slope = get("dvtp4")?;
            (factor != 0. && slope != 0.).then_some([factor, slope])
        } else {
            None
        };
        Ok(Threshold {
            zero_bias: sign * native.local.threshold_v,
            surface_scale: size.bias.k1_oxide_scaled * pocket_root,
            surface_offset: size.body.k1 * sqrt_phi * pocket_root,
            body_coefficient: native.local.k2_oxide_scaled,
            width_offset: get("k3")? * width_scale,
            width_body: get("k3b")? * width_scale,
            thermal_offset,
            thermal_body: get("kt2")? * ratio,
            dibl: native.local.dibl,
            dibl_body: get("etab")?,
            dibl_scale: size.bias.theta0vb0,
            pocket,
            dits,
        })
    }

    pub(crate) fn threshold_overdrive(&self) -> Result<f64> {
        // The size-level MOBMOD=3 reference uses the unsmoothed zero-body
        // depletion width, not an occurrence-local evaluation of Vbseff.
        let mut guards = GuardRecorder::disabled();
        let width = self.body.width_per_root * self.body.sqrt_phi;
        let length = width.sqrt() * self.body.length_factor;
        let theta = theta(
            self.body.short.exponent_numerator / length,
            0,
            false,
            &mut guards,
        );
        let (n, _) = self.inversion.slope(0., 0., width, theta, &mut guards);
        positive(self.inversion.overdrive(0., n, &mut guards), "VgsteffVth")
    }

    /// Exact native release associated with the prepared coefficients.
    #[must_use = "the release identifies the constitutive law"]
    pub const fn revision(&self) -> Bsim4Revision {
        self.revision
    }

    /// Evaluate the shared point/Taylor electrostatic equations. The
    /// family-local guard sites describe the actual executed branches.
    ///
    /// # Errors
    /// Nonfinite input or nonrepresentable constitutive germ.
    pub fn evaluate<S: Scalar>(
        &self,
        bias: Bsim4Bias<S>,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<Bsim4BiasPoint<S>> {
        let Bsim4Bias {
            gate: vgs,
            drain: vds,
            bulk: vbs,
        } = bias;
        let reverse = guards.select(0, GuardPredicate::Less, vds, S::constant(0.), true);
        let (drain, body) = if reverse {
            (-vds, vbs - vds)
        } else {
            (vds, vbs)
        };
        let effective_body = self.body.effective(body, guards);
        let phi = S::constant(self.body.phi) - effective_body;
        let sqrt_phi = phi.sqrt();
        let width = sqrt_phi.scale(self.body.width_per_root);
        let length = width.sqrt().scale(self.body.length_factor);
        let theta = self.body.short.theta(effective_body, length, 2, guards);
        let narrow_theta = self.body.narrow.theta(effective_body, length, 4, guards);
        let (n, noise) = self
            .inversion
            .slope(effective_body, drain, width, theta, guards);
        let threshold = self.threshold.evaluate(
            effective_body,
            drain,
            sqrt_phi,
            n,
            (theta.scale(self.body.short.amplitude)
                + narrow_theta.scale(self.body.narrow.amplitude))
            .scale(self.body.built_in_delta),
            guards,
        );
        let poly = [
            self.poly_voltage(vgs, 11, guards),
            self.poly_voltage(vgs - vds, 12, guards),
        ];
        let effective_gate = poly[usize::from(reverse)];
        let overdrive = self
            .inversion
            .overdrive(effective_gate - threshold, n, guards);
        let point = Bsim4BiasPoint {
            reverse,
            drain_v: drain,
            effective_body_v: effective_body,
            surface_potential_v: phi,
            sqrt_surface_potential: sqrt_phi,
            depletion_width_m: width,
            short_channel_theta: theta,
            threshold_v: threshold,
            subthreshold_factor: n,
            noise_carrier_density: noise,
            effective_gate_source_v: poly[0],
            effective_gate_drain_v: poly[1],
            effective_gate_v: effective_gate,
            effective_overdrive_v: overdrive,
        };
        if ![
            drain,
            effective_body,
            phi,
            sqrt_phi,
            width,
            theta,
            threshold,
            n,
            noise,
            poly[0],
            poly[1],
            effective_gate,
            overdrive,
        ]
        .into_iter()
        .all(Scalar::is_finite)
        {
            return Err(ModelError::InvalidPhysicalParameter("BSIM4 bias germ"));
        }
        Ok(point)
    }

    fn poly_voltage<S: Scalar>(&self, voltage: S, site: u16, guards: &mut GuardRecorder<'_>) -> S {
        self.poly
            .map_or(voltage, |poly| poly.evaluate(voltage, site, guards))
    }
}

impl Poly {
    pub(crate) fn prepare(
        onset: f64,
        doping: f64,
        permittivity: f64,
        cox: f64,
    ) -> Result<Option<Self>> {
        if doping > 1e18 && doping < 1e25 && permittivity != 0. {
            Ok(Some(Self {
                onset: finite(onset, "poly onset")?,
                factor: positive(
                    1e6 * POLY_CHARGE * permittivity * doping / (cox * cox),
                    "poly depletion factor",
                )?,
            }))
        } else {
            Ok(None)
        }
    }

    pub(crate) fn evaluate<S: Scalar>(
        self,
        voltage: S,
        site: u16,
        guards: &mut GuardRecorder<'_>,
    ) -> S {
        if !guards.select(
            site,
            GuardPredicate::Greater,
            voltage,
            S::constant(self.onset),
            true,
        ) {
            return voltage;
        }
        let excess = voltage.offset(-self.onset);
        let root = excess.scale(2. / self.factor).offset(1.).sqrt();
        let surface = excess.scale(2.) / root.offset(1.);
        let potential = (surface * surface).scale(0.5 / self.factor);
        let gap = S::constant(1.12 - 0.05) - potential;
        let smoothed = (gap + (gap * gap).offset(0.224).sqrt()).scale(0.5);
        voltage - (S::constant(1.12) - smoothed)
    }
}

impl Body {
    fn effective<S: Scalar>(self, body: S, guards: &mut GuardRecorder<'_>) -> S {
        let delta = body.offset(-self.limit - 0.001);
        let root = (delta * delta).offset(-0.004 * self.limit).sqrt();
        let limited = if guards.select(1, GuardPredicate::Less, delta, S::constant(0.), true) {
            (S::constant(-0.002) / (root - delta))
                .offset(1.)
                .scale(self.limit)
        } else {
            (delta + root).scale(0.5).offset(self.limit)
        };
        let forward = 0.95 * self.phi;
        let delta = S::constant(forward - 0.001) - limited;
        let root = (delta * delta).offset(0.004 * forward).sqrt();
        S::constant(forward) - (delta + root).scale(0.5)
    }
}

pub fn slope_factor<S: Scalar>(
    value: S,
    site: u16,
    active: bool,
    guards: &mut GuardRecorder<'_>,
) -> S {
    if guards.select(site, GuardPredicate::Less, value, S::constant(-0.5), active) {
        value.scale(3.).offset(1.) / value.scale(8.).offset(3.)
    } else {
        value.offset(1.)
    }
}

impl LengthShift {
    fn theta<S: Scalar>(self, body: S, length: S, site: u16, guards: &mut GuardRecorder<'_>) -> S {
        let slope = slope_factor(
            body.scale(self.body_coefficient),
            site,
            self.body_coefficient != 0.,
            guards,
        );
        let exponent = S::constant(self.exponent_numerator) / (length * slope);
        // The narrow term can be inactive; the short-channel term also
        // controls subthreshold slope even with zero threshold amplitude.
        theta(exponent, site + 1, self.exponent_numerator != 0., guards)
    }
}

pub fn theta<S: Scalar>(exponent: S, site: u16, active: bool, guards: &mut GuardRecorder<'_>) -> S {
    if guards.select(
        site,
        GuardPredicate::Less,
        exponent,
        S::constant(EXP_LIMIT),
        active,
    ) {
        let value = exponent.exp();
        let delta = value.offset(-1.);
        value / delta.mul_add(delta, value.scale(2. * EXP_MIN))
    } else {
        S::constant(1. / (EXP_MAX - 2.))
    }
}

fn extended_exp<S: Scalar>(x: S, site: u16, guards: &mut GuardRecorder<'_>) -> S {
    if guards.select(
        site,
        GuardPredicate::Greater,
        x,
        S::constant(EXP_LIMIT),
        true,
    ) {
        x.offset(1. - EXP_LIMIT).scale(EXP_MAX)
    } else if guards.select(
        site + 1,
        GuardPredicate::Less,
        x,
        S::constant(-EXP_LIMIT),
        true,
    ) {
        S::constant(EXP_MIN)
    } else {
        x.exp()
    }
}

impl Threshold {
    fn evaluate<S: Scalar>(
        self,
        body: S,
        drain: S,
        sqrt_phi: S,
        n: S,
        short_shift: S,
        guards: &mut GuardRecorder<'_>,
    ) -> S {
        let eta = body.scale(self.dibl_body).offset(self.dibl);
        let eta = if guards.select(
            7,
            GuardPredicate::Less,
            eta,
            S::constant(1e-4),
            self.dibl_body != 0.,
        ) {
            (S::constant(2e-4) - eta) / eta.scale(-2e4).offset(3.)
        } else {
            eta
        };
        let mut threshold = sqrt_phi
            .scale(self.surface_scale)
            .offset(self.zero_bias - self.surface_offset)
            + body.scale(self.width_body + self.thermal_body - self.body_coefficient)
            + S::constant(self.width_offset + self.thermal_offset)
            - short_shift
            - (eta * drain).scale(self.dibl_scale);
        if let Some(pocket) = self.pocket {
            let exponent = drain.scale(-pocket.exponent);
            let exponential = if guards.select(
                8,
                GuardPredicate::Less,
                exponent,
                S::constant(-EXP_LIMIT),
                pocket.exponent != 0.,
            ) {
                S::constant(EXP_MIN)
            } else {
                exponent.exp()
            };
            let log = exponential.offset(1.).scale(pocket.length_ratio).ln_1p();
            threshold = threshold + (n * log).scale(pocket.thermal_voltage);
        }
        if let Some([factor, slope]) = self.dits {
            let exponential = extended_exp(drain.scale(2. * slope), 9, guards);
            threshold =
                threshold - (exponential.offset(-1.) / exponential.offset(1.)).scale(factor);
        }
        threshold
    }
}

impl Inversion {
    fn slope<S: Scalar>(
        self,
        body: S,
        drain: S,
        width: S,
        theta: S,
        guards: &mut GuardRecorder<'_>,
    ) -> (S, S) {
        let depletion = S::constant(self.depletion_permittivity) / width;
        let coupling = body.scale(self.coupling[1])
            + drain.scale(self.coupling[2])
            + S::constant(self.coupling[0]);
        let raw = (depletion.scale(self.nfactor)
            + coupling * theta
            + S::constant(self.interface_capacitance))
        .scale(self.cox.recip());
        let n = slope_factor(raw, 6, true, guards);
        let noise = depletion
            .offset(self.cox + self.interface_capacitance)
            .scale(self.thermal_voltage / DEPLETION_CHARGE);
        (n, noise)
    }

    fn overdrive<S: Scalar>(self, voltage: S, n: S, guards: &mut GuardRecorder<'_>) -> S {
        let thermal = n.scale(self.thermal_voltage);
        let scaled = voltage.scale(self.smoothing);
        let argument = scaled / thermal;
        let numerator = if guards.select(
            13,
            GuardPredicate::Greater,
            argument,
            S::constant(EXP_LIMIT),
            true,
        ) {
            scaled
        } else if guards.select(
            14,
            GuardPredicate::Less,
            argument,
            S::constant(-EXP_LIMIT),
            true,
        ) {
            // Reference uses log(1 + MIN_EXP), including its rounding.
            thermal.scale(MIN_LOG_ARGUMENT.ln())
        } else {
            thermal * argument.exp().offset(1.).ln()
        };
        let argument = (S::constant(self.offset) - voltage.scale(1. - self.smoothing)) / thermal;
        let exponential = if guards.select(
            15,
            GuardPredicate::Less,
            argument,
            S::constant(-EXP_LIMIT),
            true,
        ) {
            S::constant(EXP_MIN)
        } else if guards.select(
            16,
            GuardPredicate::Greater,
            argument,
            S::constant(EXP_LIMIT),
            true,
        ) {
            S::constant(EXP_MAX)
        } else {
            argument.exp()
        };
        numerator
            / (n * exponential)
                .scale(self.depletion_ratio)
                .offset(self.smoothing)
    }
}
