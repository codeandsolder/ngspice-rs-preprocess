//! Exact-release intrinsic channel and impact-ionization currents.
//!
//! The operating point is in polarity-normalized, mode-selected coordinates.
//! Finger multiplicity is applied to terminal currents but not intermediate
//! per-finger conductances. Device multiplicity belongs to circuit stamping.

use crate::{
    Bsim4Bias, Bsim4InstanceDefaults, Bsim4ModelDefaults, Bsim4NativeChannel, Bsim4PhysicalOxide,
    Bsim4Revision, Bsim4SaturationPoint, ModelError, PreparedBsim4Saturation, bsim4_eot::Centroid,
};
use model_kernel_api::taylor::{GuardPredicate, GuardRecorder, arithmetic::Scalar};

type Result<T> = std::result::Result<T, ModelError>;

const EXP_LIMIT: f64 = 34.;
const EXP_MAX: f64 = 5.834_617_425e14;
const EXP_MIN: f64 = 1.713_908_431e-15;

/// Intermediate intrinsic current law and resulting mode-selected currents.
/// Source/drain remapping and polarity sign are left to terminal assembly.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Bsim4CurrentPoint<S> {
    pub saturation: Bsim4SaturationPoint<S>,
    pub centroid_m: S,
    pub effective_oxide_capacitance_f_per_m2: S,
    pub beta_a_per_v2: S,
    pub linear_conductance_s: S,
    pub pocket_factor: S,
    pub gate_early_factor: S,
    pub clm_coefficient: S,
    pub clm_early_v: S,
    pub dibl_early_v: S,
    pub dits_early_v: S,
    pub scbe_early_v: S,
    pub channel_conductance_s: S,
    pub noise_conductance_s: S,
    pub source_velocity_factor: S,
    pub drain_current_a: S,
    pub substrate_current_a: S,
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct Channel {
    centroid: Centroid,
    oxide: Bsim4PhysicalOxide,
    permittivity: f64,
    inverse_length: f64,
    flatband: f64,
    twice_thermal_voltage: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct Early {
    length: f64,
    pocket: f64,
    gate: f64,
    clm_scale: Option<f64>,
    dibl: f64,
    dibl_body: f64,
    dits: Option<Dits>,
    scbe: Option<Scbe>,
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct Dits {
    inverse_strength: f64,
    length_factor: f64,
    drain_factor: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct Scbe {
    scale: f64,
    exponent: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct Impact {
    strength: f64,
    beta: f64,
}

/// Immutable prepared intrinsic current evaluator with resolved model-wide oxide.
#[derive(Clone, Debug, PartialEq)]
pub struct PreparedBsim4Current {
    saturation: PreparedBsim4Saturation,
    law: CurrentLaw,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CurrentLaw {
    channel: Channel,
    early: Early,
    impact: Option<Impact>,
    inverse_velocity_limit: Option<f64>,
    fingers: f64,
}

#[derive(Clone, Copy)]
struct LinearPoint<S> {
    centroid: S,
    oxide: S,
    beta: S,
    conductance: S,
    gate: S,
}

#[derive(Clone, Copy)]
struct EarlyPoint<S> {
    pocket: S,
    gate: S,
    clm_coefficient: S,
    clm: S,
    dibl: S,
    dits: S,
    scbe: S,
}

impl Bsim4ModelDefaults {
    /// Prepare all intrinsic current laws in native model-instance traversal order.
    ///
    /// The complete group is needed for custom-material model-wide physical oxide.
    /// Returned evaluators retain their own occurrence-local coefficients.
    ///
    /// # Errors
    /// Invalid or mixed model groups, invalid physical parameters or preparation.
    pub fn prepare_native_currents(
        &self,
        occurrences: &[Bsim4InstanceDefaults<'_>],
        temperature_k: f64,
    ) -> Result<Vec<PreparedBsim4Current>> {
        let group = self.prepare_native_model(occurrences, temperature_k)?;
        group
            .channels
            .iter()
            .map(|native| PreparedBsim4Current::new(self, native, group.physical_oxide))
            .collect()
    }
}

impl PreparedBsim4Current {
    fn new(
        model: &Bsim4ModelDefaults,
        native: &Bsim4NativeChannel,
        oxide: Bsim4PhysicalOxide,
    ) -> Result<Self> {
        Ok(Self {
            saturation: PreparedBsim4Saturation::new(model, native)?,
            law: CurrentLaw::new(model, native, oxide)?,
        })
    }

    /// Evaluate intrinsic channel and impact-ionization currents.
    ///
    /// # Errors
    /// Nonrepresentable bias, saturation, transport or current law.
    pub fn evaluate<S: Scalar>(
        &self,
        bias: Bsim4Bias<S>,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<Bsim4CurrentPoint<S>> {
        let saturation = self.saturation.evaluate(bias, guards)?;
        self.law.evaluate(saturation, guards)
    }
}

impl CurrentLaw {
    pub(crate) fn new(
        model: &Bsim4ModelDefaults,
        native: &Bsim4NativeChannel,
        oxide: Bsim4PhysicalOxide,
    ) -> Result<Self> {
        let size = &native.size;
        let binned = &size.transport.binned;
        let get = |name| {
            binned
                .get(name)
                .ok_or(ModelError::InvalidPhysicalParameter(name))
        };
        let length = binned.size.dc_length_m;
        let strength = get("alpha1")?.mul_add(length, get("alpha0")?) / length;
        let beta = get("beta0")?;
        let impact = (strength > 0. && beta > 0.).then_some(Impact { strength, beta });
        let inverse_velocity_limit = size
            .transport
            .velocity_limit
            .map(|limit| get("vtl").map(|velocity| (velocity * limit.factor).recip()))
            .transpose()?;
        Ok(Self {
            channel: Channel {
                centroid: Centroid::prepare(model)?,
                oxide,
                permittivity: size.material.semiconductor.permittivity_f_per_m,
                inverse_length: length.recip(),
                flatband: native.local.flatband_surface_factors_v[1],
                twice_thermal_voltage: 2. * size.material.semiconductor.operating_thermal_voltage_v,
            },
            early: Early::new(model, native)?,
            impact,
            inverse_velocity_limit,
            fingers: binned.size.fingers,
        })
    }

    pub(crate) fn evaluate<S: Scalar>(
        &self,
        saturation: Bsim4SaturationPoint<S>,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<Bsim4CurrentPoint<S>> {
        let linear = self.channel.linear(saturation);
        let early = self.early.evaluate(saturation, linear, guards);
        let excess = saturation.excess_drain_v;
        let effective = saturation.effective_drain_v;
        let clm = (early.clm / saturation.saturation_early_v).ln_1p() / early.clm_coefficient;
        let pre_scbe = linear.conductance
            * (excess / early.dibl).offset(1.)
            * (excess / early.dits).offset(1.)
            * clm.offset(1.);
        let substrate = self.impact.map_or_else(
            || S::constant(0.),
            |impact| impact.evaluate(excess, pre_scbe * effective, guards),
        );
        let conductance = pre_scbe * (excess / early.scbe).offset(1.);
        let drain = conductance * effective;
        let limit = self.velocity_factor(saturation, linear, drain, guards);
        let noise = if guards.select(
            30,
            GuardPredicate::Greater,
            conductance,
            S::constant(1e-9),
            true,
        ) {
            conductance
        } else {
            S::constant(1e-9)
        };
        let point = Bsim4CurrentPoint {
            saturation,
            centroid_m: linear.centroid,
            effective_oxide_capacitance_f_per_m2: linear.oxide,
            beta_a_per_v2: linear.beta,
            linear_conductance_s: linear.conductance,
            pocket_factor: early.pocket,
            gate_early_factor: early.gate,
            clm_coefficient: early.clm_coefficient,
            clm_early_v: early.clm,
            dibl_early_v: early.dibl,
            dits_early_v: early.dits,
            scbe_early_v: early.scbe,
            channel_conductance_s: conductance,
            noise_conductance_s: noise,
            source_velocity_factor: limit,
            drain_current_a: (drain * limit).scale(self.fingers),
            substrate_current_a: substrate.scale(self.fingers),
        };
        if ![
            linear.centroid,
            linear.oxide,
            linear.beta,
            linear.conductance,
            early.pocket,
            early.gate,
            early.clm_coefficient,
            early.clm,
            early.dibl,
            early.dits,
            early.scbe,
            conductance,
            noise,
            limit,
            point.drain_current_a,
            point.substrate_current_a,
        ]
        .into_iter()
        .all(Scalar::is_finite)
        {
            return Err(ModelError::InvalidPhysicalParameter("BSIM4 current germ"));
        }
        Ok(point)
    }

    fn velocity_factor<S: Scalar>(
        &self,
        sat: Bsim4SaturationPoint<S>,
        linear: LinearPoint<S>,
        drain: S,
        guards: &mut GuardRecorder<'_>,
    ) -> S {
        let Some(inverse_limit) = self.inverse_velocity_limit else {
            return S::constant(1.);
        };
        let width = sat.transport.effective_width_m;
        let overdrive = sat.transport.bias.effective_overdrive_v;
        let ratio = drain.scale(inverse_limit) / (linear.oxide * width * overdrive);
        if guards.select(29, GuardPredicate::Greater, ratio, S::constant(0.), true) {
            let square = ratio * ratio;
            (square * square * square).offset(1.).powf(-1. / 6.)
        } else {
            S::constant(1.)
        }
    }
}

impl Channel {
    fn linear<S: Scalar>(self, sat: Bsim4SaturationPoint<S>) -> LinearPoint<S> {
        let transport = sat.transport;
        let overdrive = transport.bias.effective_overdrive_v;
        let centroid = self
            .centroid
            .evaluate(overdrive.offset(self.flatband), self.oxide.thickness_m);
        let oxide = S::constant(self.oxide.capacitance_f_per_m2)
            / centroid
                .scale(self.oxide.capacitance_f_per_m2 / self.permittivity)
                .offset(1.);
        let beta = (transport.mobility_m2_per_vs * oxide * transport.effective_width_m)
            .scale(self.inverse_length);
        let gate = overdrive.offset(self.twice_thermal_voltage);
        let factor =
            S::constant(1.) - transport.bulk_factor * sat.effective_drain_v.scale(0.5) / gate;
        let gche = beta * overdrive * factor
            / (sat.effective_drain_v / sat.saturation_field_length_v).offset(1.);
        let conductance = gche / (gche * transport.internal_resistance_ohm).offset(1.);
        LinearPoint {
            centroid,
            oxide,
            beta,
            conductance,
            gate,
        }
    }
}

impl Early {
    fn new(model: &Bsim4ModelDefaults, native: &Bsim4NativeChannel) -> Result<Self> {
        let size = &native.size;
        let binned = &size.transport.binned;
        let get = |name| {
            binned
                .get(name)
                .ok_or(ModelError::InvalidPhysicalParameter(name))
        };
        let length = binned.size.dc_length_m;
        let lateral = size.depletion.lateral_length_m;
        let pclm = get("pclm")?;
        let pdits = get("pdits")?;
        let scbe_exponent = get("pscbe1")?;
        let scbe_strength = get("pscbe2")?;
        let scbe = (scbe_strength > 0.
            && (model.revision() == Bsim4Revision::V450 || scbe_exponent >= 0.))
            .then_some(Scbe {
                scale: length / scbe_strength,
                exponent: scbe_exponent * lateral,
            });
        Ok(Self {
            length,
            pocket: get("fprout")?.max(0.) * length.sqrt(),
            gate: get("pvag")?,
            clm_scale: (pclm > EXP_MIN).then_some((pclm * lateral).recip()),
            dibl: size.bias.theta_rout,
            dibl_body: get("pdiblb")?,
            dits: if pdits > EXP_MIN {
                Some(Dits {
                    inverse_strength: pdits.recip(),
                    length_factor: model.required("pditsl")?.mul_add(length, 1.),
                    drain_factor: get("pditsd")?,
                })
            } else {
                None
            },
            scbe,
        })
    }

    fn evaluate<S: Scalar>(
        self,
        sat: Bsim4SaturationPoint<S>,
        linear: LinearPoint<S>,
        guards: &mut GuardRecorder<'_>,
    ) -> EarlyPoint<S> {
        let pocket = (S::constant(self.pocket) / linear.gate).offset(1.).recip();
        let gate_bias = sat.transport.bias.effective_overdrive_v.scale(self.gate)
            / sat.saturation_field_length_v;
        let gate = if guards.select(
            24,
            GuardPredicate::Greater,
            gate_bias,
            S::constant(-0.9),
            self.gate != 0.,
        ) {
            gate_bias.offset(1.)
        } else {
            gate_bias.offset(0.8) / gate_bias.scale(20.).offset(17.)
        };
        let (clm_coefficient, clm) = if let Some(scale) = self.clm_scale
            && guards.select(
                25,
                GuardPredicate::Greater,
                sat.excess_drain_v,
                S::constant(1e-10),
                true,
            ) {
            let coefficient = pocket
                * gate
                * (sat.transport.internal_resistance_ohm * linear.conductance).offset(1.)
                * (sat.saturation_drain_v / sat.saturation_field_v_per_m)
                    .offset(self.length)
                    .scale(scale);
            (coefficient, coefficient * sat.excess_drain_v)
        } else {
            (S::constant(EXP_MAX), S::constant(EXP_MAX))
        };
        let dibl = self.dibl_voltage(sat, linear.gate, gate, guards);
        let dits = self.dits.map_or_else(
            || S::constant(EXP_MAX),
            |dits| dits.evaluate(sat.transport.bias.drain_v, pocket, guards),
        );
        let scbe = self.scbe.map_or_else(
            || S::constant(EXP_MAX),
            |scbe| scbe.evaluate(sat.excess_drain_v, guards),
        );
        EarlyPoint {
            pocket,
            gate,
            clm_coefficient,
            clm,
            dibl,
            dits,
            scbe,
        }
    }

    fn dibl_voltage<S: Scalar>(
        self,
        sat: Bsim4SaturationPoint<S>,
        overdrive: S,
        gate: S,
        guards: &mut GuardRecorder<'_>,
    ) -> S {
        if self.dibl <= EXP_MIN {
            return S::constant(EXP_MAX);
        }
        let body = sat.transport.bias.effective_body_v.scale(self.dibl_body);
        let factor = if guards.select(
            26,
            GuardPredicate::Less,
            body,
            S::constant(-0.9),
            self.dibl_body != 0.,
        ) {
            body.scale(20.).offset(17.) / body.offset(0.8)
        } else {
            body.offset(1.).recip()
        };
        (overdrive * overdrive / (overdrive + sat.transport.bulk_factor * sat.saturation_drain_v))
            .scale(self.dibl.recip())
            * factor
            * gate
    }
}

impl Dits {
    fn evaluate<S: Scalar>(self, drain: S, pocket: S, guards: &mut GuardRecorder<'_>) -> S {
        let exponent = drain.scale(self.drain_factor);
        let exp = if guards.select(
            27,
            GuardPredicate::Greater,
            exponent,
            S::constant(EXP_LIMIT),
            self.drain_factor != 0.,
        ) {
            S::constant(EXP_MAX)
        } else {
            exponent.exp()
        };
        exp.scale(self.length_factor)
            .offset(1.)
            .scale(self.inverse_strength)
            * pocket
    }
}

impl Scbe {
    fn evaluate<S: Scalar>(self, excess: S, guards: &mut GuardRecorder<'_>) -> S {
        if guards.select(
            28,
            GuardPredicate::Greater,
            excess,
            S::constant(self.exponent / EXP_LIMIT),
            true,
        ) {
            (S::constant(self.exponent) / excess)
                .exp()
                .scale(self.scale)
        } else {
            S::constant(EXP_MAX * self.scale)
        }
    }
}

impl Impact {
    fn evaluate<S: Scalar>(self, excess: S, current: S, guards: &mut GuardRecorder<'_>) -> S {
        let exponential = if guards.select(
            31,
            GuardPredicate::Greater,
            excess,
            S::constant(self.beta / EXP_LIMIT),
            true,
        ) {
            (S::constant(-self.beta) / excess).exp()
        } else {
            S::constant(EXP_MIN)
        };
        excess.scale(self.strength) * exponential * current
    }
}
