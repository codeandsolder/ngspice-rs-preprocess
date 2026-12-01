//! Shared bias-dependent transport preceding the native saturation law.
use crate::{
    Bsim4Bias, Bsim4BiasPoint, Bsim4InstanceDefaults, Bsim4ModelDefaults, Bsim4NativeChannel,
    Bsim4Revision, ModelError, MosPolarity, PreparedBsim4Bias,
};
use model_kernel_api::taylor::{GuardPredicate, GuardRecorder, arithmetic::Scalar};

type Result<T> = std::result::Result<T, ModelError>;

/// Mode-selected transport quantities before the saturation-current law.
/// The reference noise calculation retains the bulk factor before KETA
/// scaling separately from the transport bulk factors.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Bsim4ChannelTransportPoint<S> {
    pub bias: Bsim4BiasPoint<S>,
    pub effective_width_m: S,
    pub internal_resistance_ohm: S,
    pub internal_conductance_s: S,
    pub zero_overdrive_bulk_factor: S,
    pub bulk_factor: S,
    pub noise_bulk_factor: S,
    pub mobility_denominator: S,
    pub mobility_m2_per_vs: S,
    pub velocity_oxide_width: S,
    pub saturation_field_length_v: S,
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct Geometry {
    length: f64,
    width: f64,
    sqrt_phi: f64,
    width_gate: f64,
    width_body: f64,
    junction_depth: f64,
    body_coefficient: f64,
    narrow_body: f64,
    bulk_length: f64,
    bulk_width: f64,
    bulk_gate: f64,
    bulk_body: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct InternalResistance {
    minimum: f64,
    half_base: f64,
    gate: f64,
    body: f64,
    conductance_scale: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum MobilityMode {
    Additive,
    Multiplicative,
    Universal,
    HighK {
        reference_overdrive: f64,
        exponent: f64,
    },
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct Mobility {
    mode: MobilityMode,
    legacy: bool,
    inverse_oxide: f64,
    oxide: f64,
    zero_field: f64,
    threshold_shift: f64,
    flatband_surface: f64,
    degradation: [f64; 4],
    field_exponent: f64,
}

/// Immutable native channel preparation, including bias and transport.
#[derive(Clone, Debug, PartialEq)]
pub struct PreparedBsim4ChannelTransport {
    bias: PreparedBsim4Bias,
    geometry: Geometry,
    resistance: Option<InternalResistance>,
    mobility: Mobility,
    saturation_velocity: f64,
    velocity_oxide: f64,
}

const fn coefficient(value: f64, name: &'static str) -> Result<f64> {
    if value.is_finite() {
        Ok(value)
    } else {
        Err(ModelError::InvalidPhysicalParameter(name))
    }
}

impl Bsim4InstanceDefaults<'_> {
    /// Prepare shared bias and transport equations at the native operating
    /// temperature, without repeating size or layout preparation.
    ///
    /// # Errors
    /// Invalid physical parameters or nonrepresentable preparation.
    pub fn prepare_channel_transport(
        &self,
        temperature_k: f64,
    ) -> Result<PreparedBsim4ChannelTransport> {
        let native = self.prepare_native_channel(temperature_k)?;
        PreparedBsim4ChannelTransport::new(self.model(), &native)
    }
}

impl PreparedBsim4ChannelTransport {
    pub(crate) fn new(model: &Bsim4ModelDefaults, native: &Bsim4NativeChannel) -> Result<Self> {
        let bias = PreparedBsim4Bias::new(model, native)?;
        let size = &native.size;
        let binned = &size.transport.binned;
        let get = |name| {
            binned
                .get(name)
                .ok_or(ModelError::InvalidPhysicalParameter(name))
        };
        let geometry = Geometry::new(native)?;
        let resistance = match model.required("rdsmod")? {
            0. => Some(InternalResistance {
                minimum: size.transport.resistance.internal[1],
                half_base: 0.5 * size.transport.resistance.internal[0],
                gate: get("prwg")?,
                body: get("prwb")?,
                conductance_scale: if model.revision() == Bsim4Revision::V450 {
                    1.
                } else {
                    binned.size.fingers
                },
            }),
            1. => None,
            _ => return Err(ModelError::InvalidPhysicalParameter("RDSMOD")),
        };
        let mobility = Mobility::new(model, native, &bias)?;
        Ok(Self {
            bias,
            geometry,
            resistance,
            mobility,
            saturation_velocity: native.local.saturation_velocity_m_per_s,
            velocity_oxide: coefficient(
                native.local.saturation_velocity_m_per_s
                    * size.material.oxide.electrical_capacitance_f_per_m2,
                "velocity oxide coefficient",
            )?,
        })
    }

    /// Evaluate the exact-release transport stage on point or Taylor inputs.
    ///
    /// # Errors
    /// Nonrepresentable bias or transport germ.
    pub fn evaluate<S: Scalar>(
        &self,
        bias: Bsim4Bias<S>,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<Bsim4ChannelTransportPoint<S>> {
        let bias = self.bias.evaluate(bias, guards)?;
        let surface_delta = bias.sqrt_surface_potential.offset(-self.geometry.sqrt_phi);
        let width = self
            .geometry
            .width(bias.effective_overdrive_v, surface_delta, guards);
        let (resistance, conductance) = self.resistance.map_or_else(
            || (S::constant(0.), S::constant(0.)),
            |r| r.evaluate(bias.effective_overdrive_v, surface_delta, guards),
        );
        let [zero_bulk, bulk, noise_bulk] = self.geometry.bulk(bias, guards);
        let denominator = self.mobility.denominator(bias, guards);
        let mobility = S::constant(self.mobility.zero_field) / denominator;
        let velocity_oxide_width = width.scale(self.velocity_oxide);
        let saturation_field_length_v =
            S::constant(2. * self.saturation_velocity * self.geometry.length) / mobility;
        if ![
            width,
            resistance,
            conductance,
            zero_bulk,
            bulk,
            noise_bulk,
            denominator,
            mobility,
            velocity_oxide_width,
            saturation_field_length_v,
        ]
        .into_iter()
        .all(Scalar::is_finite)
        {
            return Err(ModelError::InvalidPhysicalParameter("BSIM4 transport germ"));
        }
        Ok(Bsim4ChannelTransportPoint {
            bias,
            effective_width_m: width,
            internal_resistance_ohm: resistance,
            internal_conductance_s: conductance,
            zero_overdrive_bulk_factor: zero_bulk,
            bulk_factor: bulk,
            noise_bulk_factor: noise_bulk,
            mobility_denominator: denominator,
            mobility_m2_per_vs: mobility,
            velocity_oxide_width,
            saturation_field_length_v,
        })
    }
}

impl Geometry {
    fn new(native: &Bsim4NativeChannel) -> Result<Self> {
        let size = &native.size;
        let binned = &size.transport.binned;
        let get = |name| {
            binned
                .get(name)
                .ok_or(ModelError::InvalidPhysicalParameter(name))
        };
        let length = binned.size.dc_length_m;
        let width = binned.size.dc_width_per_finger_m;
        let narrow = size.material.oxide.electrical_thickness_m
            * size.depletion.surface_potential_v
            / (width + get("w0")?);
        Ok(Self {
            length,
            width,
            sqrt_phi: size.depletion.sqrt_surface_potential,
            width_gate: get("dwg")?,
            width_body: get("dwb")?,
            junction_depth: get("xj")?,
            body_coefficient: coefficient(
                0.5 * size.bias.k1_oxide_scaled * (1. + get("lpeb")? / length).sqrt(),
                "bulk body coefficient",
            )?,
            narrow_body: coefficient(
                get("k3b")?.mul_add(-narrow, native.local.k2_oxide_scaled),
                "bulk narrow width",
            )?,
            bulk_length: get("a0")?,
            bulk_width: coefficient(get("b0")? / (width + get("b1")?), "bulk width coefficient")?,
            bulk_gate: get("ags")? * get("a0")?,
            bulk_body: get("keta")?,
        })
    }

    fn width<S: Scalar>(self, overdrive: S, surface_delta: S, guards: &mut GuardRecorder<'_>) -> S {
        let width = (overdrive.scale(self.width_gate) + surface_delta.scale(self.width_body))
            .scale(-2.)
            .offset(self.width);
        if guards.select(
            17,
            GuardPredicate::Less,
            width,
            S::constant(2e-8),
            self.width_gate != 0. || self.width_body != 0.,
        ) {
            (S::constant(4e-8) - width).scale(2e-8) / width.scale(-2.).offset(6e-8)
        } else {
            width
        }
    }

    fn bulk<S: Scalar>(self, bias: Bsim4BiasPoint<S>, guards: &mut GuardRecorder<'_>) -> [S; 3] {
        let body = (S::constant(self.body_coefficient) / bias.sqrt_surface_potential)
            .offset(self.narrow_body);
        let length_ratio = S::constant(self.length)
            / bias
                .depletion_width_m
                .scale(self.junction_depth)
                .sqrt()
                .scale(2.)
                .offset(self.length);
        let bulk_zero =
            (body * length_ratio.scale(self.bulk_length).offset(self.bulk_width)).offset(1.);
        let bulk = bulk_zero
            - (body * length_ratio * length_ratio * length_ratio * bias.effective_overdrive_v)
                .scale(self.bulk_gate);
        let zero = smooth_bulk(bulk_zero, 19, guards);
        let noise = smooth_bulk(bulk, 20, guards);
        let correction = bias.effective_body_v.scale(self.bulk_body);
        let scale = if guards.select(
            21,
            GuardPredicate::Less,
            correction,
            S::constant(-0.9),
            self.bulk_body != 0.,
        ) {
            correction.scale(20.).offset(17.) / correction.offset(0.8)
        } else {
            correction.offset(1.).recip()
        };
        [zero * scale, noise * scale, noise]
    }
}

fn smooth_bulk<S: Scalar>(value: S, site: u16, guards: &mut GuardRecorder<'_>) -> S {
    if guards.select(site, GuardPredicate::Less, value, S::constant(0.1), true) {
        (S::constant(0.2) - value) / value.scale(-20.).offset(3.)
    } else {
        value
    }
}

impl InternalResistance {
    fn evaluate<S: Scalar>(
        self,
        overdrive: S,
        surface_delta: S,
        guards: &mut GuardRecorder<'_>,
    ) -> (S, S) {
        let raw = overdrive.scale(self.gate).offset(1.).recip() + surface_delta.scale(self.body);
        let resistance = (raw + (raw * raw).offset(0.01).sqrt())
            .scale(self.half_base)
            .offset(self.minimum);
        let conductance = if guards.select(
            18,
            GuardPredicate::Greater,
            resistance,
            S::constant(0.),
            self.half_base != 0.,
        ) {
            S::constant(self.conductance_scale) / resistance
        } else {
            S::constant(0.)
        };
        (resistance, conductance)
    }
}

impl Mobility {
    fn new(
        model: &Bsim4ModelDefaults,
        native: &Bsim4NativeChannel,
        bias: &PreparedBsim4Bias,
    ) -> Result<Self> {
        let size = &native.size;
        let thermal = size.transport.mobility;
        let revision = model.revision();
        let legacy = revision == Bsim4Revision::V450;
        let mode = match model.required("mobmod")? {
            0. => MobilityMode::Additive,
            1. => MobilityMode::Multiplicative,
            2. => MobilityMode::Universal,
            3. if !legacy => MobilityMode::HighK {
                reference_overdrive: bias.threshold_overdrive()?,
                exponent: thermal
                    .coulomb_scattering
                    .ok_or(ModelError::InvalidPhysicalParameter("UCS"))?,
            },
            _ => return Err(ModelError::InvalidPhysicalParameter("MOBMOD")),
        };
        let sub = size.material.semiconductor;
        let shifted = sub.custom_material
            && (revision != Bsim4Revision::V470 || model.required("mtrlcompatmod")? == 0.);
        let threshold_shift = if shifted {
            let sign = if model.polarity() == MosPolarity::Nmos {
                1.
            } else {
                -1.
            };
            2. * sign
                * (0.5_f64.mul_add(
                    -sub.nominal_bandgap_ev,
                    model.required("phig")? - model.required("easub")?,
                ) + 0.45)
        } else {
            0.
        };
        let oxide = size.material.oxide.electrical_thickness_m;
        Ok(Self {
            mode,
            legacy,
            oxide,
            inverse_oxide: oxide.recip(),
            zero_field: native.local.mobility_m2_per_vs,
            threshold_shift,
            flatband_surface: native.local.flatband_surface_factors_v[0],
            degradation: thermal.degradation,
            field_exponent: thermal.field_exponent,
        })
    }

    fn denominator<S: Scalar>(self, bias: Bsim4BiasPoint<S>, guards: &mut GuardRecorder<'_>) -> S {
        let [ua, ub, uc, ud] = self.degradation;
        let overdrive = bias.effective_overdrive_v;
        let threshold = bias.threshold_v;
        let body = bias.effective_body_v;
        let field = threshold.scale(2.).offset(-self.threshold_shift) + overdrive;
        let transverse = field.scale(self.inverse_oxide);
        let universal = overdrive
            .offset(self.flatband_surface)
            .scale(self.inverse_oxide);
        let additive = body.scale(uc).offset(ua);
        let coulomb = |field: S| {
            if self.legacy {
                let ratio = threshold / field;
                ratio * ratio.scale(ud)
            } else {
                let root = (threshold * threshold).offset(0.0001).sqrt();
                let scaled = threshold.scale(self.oxide) / (overdrive + root.scale(2.));
                scaled * scaled.scale(ud)
            }
        };
        let raw = match self.mode {
            MobilityMode::HighK {
                reference_overdrive,
                exponent,
            } => {
                let field = universal.scale(1e-8 / 6.).powf(self.field_exponent);
                let scattering = overdrive
                    .scale(0.5 / reference_overdrive)
                    .offset(0.5)
                    .powf(exponent);
                field * additive + S::constant(ud) / scattering
            }
            MobilityMode::Additive => {
                transverse * (transverse.scale(ub) + additive) + coulomb(transverse)
            }
            MobilityMode::Multiplicative => {
                transverse * transverse.scale(ub).offset(ua) * body.scale(uc).offset(1.)
                    + coulomb(transverse)
            }
            MobilityMode::Universal => {
                universal.powf(self.field_exponent) * additive
                    + coulomb(universal.scale(self.inverse_oxide))
            }
        };
        if guards.select(22, GuardPredicate::Less, raw, S::constant(-0.8), true) {
            raw.offset(0.6) / raw.scale(10.).offset(7.)
        } else {
            raw.offset(1.)
        }
    }
}
