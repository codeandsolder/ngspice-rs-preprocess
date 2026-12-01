//! Exact-release gate tunneling: channel partitions, overlap edges and bulk.

use crate::{
    Bsim4Bias, Bsim4InstanceDefaults, Bsim4ModelDefaults, Bsim4NativeChannel, Bsim4Revision,
    Bsim4SaturationPoint, ModelError, MosPolarity, PreparedBsim4Saturation,
};
use model_kernel_api::taylor::{GuardPredicate, GuardRecorder, arithmetic::Scalar};

type Result<T> = std::result::Result<T, ModelError>;

const EXP_LIMIT: f64 = 34.;
const EXP_MIN: f64 = 1.713_908_431e-15;
const EXP_MAX: f64 = 5.834_617_425e14;
// Native rounded floor, not the mathematical log1p value.
const MIN_LOG_ARGUMENT: f64 = 1. + EXP_MIN;
const FLATBAND_DELTA: f64 = 0.02;
const PARTITION_DELTA: f64 = 1e-4;

/// Gate-current components in original-terminal, polarity-normalized coordinates.
///
/// All currents include finger multiplicity, not instance multiplicity.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Bsim4GateCurrentPoint<S> {
    pub accumulation_oxide_v: S,
    pub depletion_inversion_oxide_v: S,
    pub partition_coefficient: S,
    pub channel_current_a: S,
    pub gate_to_drain_channel_a: S,
    pub gate_to_source_channel_a: S,
    pub gate_to_drain_edge_a: S,
    pub gate_to_source_edge_a: S,
    pub gate_to_bulk_accumulation_a: S,
    pub gate_to_bulk_inversion_a: S,
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct Barrier {
    amplitude: f64,
    constant: f64,
    linear: f64,
    quadratic: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Threshold {
    Local(f64),
    Bias,
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Partition {
    Given(f64),
    Derived(f64),
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct Channel {
    threshold: Threshold,
    thermal: f64,
    barrier: Barrier,
    partition: Partition,
    edges: [Barrier; 2],
    edge_flatband: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct Bulk {
    accumulation: Barrier,
    inversion: Barrier,
    thermal_accumulation: f64,
    thermal_inversion: f64,
    inversion_onset: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct OxideVoltage {
    flatband: f64,
    body_coefficient: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GateLaw {
    oxide: OxideVoltage,
    channel: Option<Channel>,
    bulk: Option<Bulk>,
    fingers: f64,
}

/// Immutable native gate-current preparation sharing the saturation stage.
#[derive(Clone, Debug, PartialEq)]
pub struct PreparedBsim4GateCurrent {
    saturation: PreparedBsim4Saturation,
    law: GateLaw,
}

impl Bsim4InstanceDefaults<'_> {
    /// Prepare gate tunneling at the native operating temperature.
    ///
    /// # Errors
    /// Invalid physical parameters or nonrepresentable preparation.
    pub fn prepare_gate_current(&self, temperature_k: f64) -> Result<PreparedBsim4GateCurrent> {
        let native = self.prepare_native_channel(temperature_k)?;
        Ok(PreparedBsim4GateCurrent {
            saturation: PreparedBsim4Saturation::new(self.model(), &native)?,
            law: GateLaw::new(self.model(), &native)?,
        })
    }
}

impl PreparedBsim4GateCurrent {
    /// Evaluate gate tunneling using the shared point/Taylor physical law.
    ///
    /// # Errors
    /// Nonrepresentable bias, saturation or gate-current germ.
    pub fn evaluate<S: Scalar>(
        &self,
        voltages: Bsim4Bias<S>,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<Bsim4GateCurrentPoint<S>> {
        let saturation = self.saturation.evaluate(voltages, guards)?;
        self.law.evaluate(voltages, saturation, guards)
    }
}

fn positive(value: f64, field: &'static str) -> Result<f64> {
    if value.is_finite() && value > 0. {
        Ok(value)
    } else {
        Err(ModelError::InvalidPhysicalParameter(field))
    }
}

impl Barrier {
    fn new(
        native: &Bsim4NativeChannel,
        names: [&'static str; 3],
        amplitude: f64,
        exponent: f64,
    ) -> Result<Self> {
        let binned = &native.size.transport.binned;
        let get = |name| {
            binned
                .get(name)
                .ok_or(ModelError::InvalidPhysicalParameter(name))
        };
        let [a, b, c] = names;
        let a = get(a)?;
        let b = get(b)?;
        let c = get(c)?;
        Ok(Self {
            amplitude,
            constant: exponent * a,
            linear: exponent * a.mul_add(c, -b),
            quadratic: -exponent * b * c,
        })
    }

    fn evaluate<S: Scalar>(
        self,
        voltage: S,
        drive: S,
        site: u16,
        guards: &mut GuardRecorder<'_>,
    ) -> S {
        let exponent = voltage.mul_add(
            voltage.scale(self.quadratic).offset(self.linear),
            S::constant(self.constant),
        );
        drive.scale(self.amplitude) * bounded_exp(exponent, site, guards)
    }

    fn edge<S: Scalar>(
        self,
        voltage: S,
        flatband: f64,
        site: u16,
        guards: &mut GuardRecorder<'_>,
    ) -> S {
        let shifted = voltage.offset(-flatband);
        let magnitude = shifted
            .mul_add(shifted, S::constant(PARTITION_DELTA))
            .sqrt();
        self.evaluate(magnitude, voltage * magnitude, site, guards)
    }
}

fn bounded_exp<S: Scalar>(argument: S, site: u16, guards: &mut GuardRecorder<'_>) -> S {
    if guards.select(
        site,
        GuardPredicate::Greater,
        argument,
        S::constant(EXP_LIMIT),
        true,
    ) {
        S::constant(EXP_MAX)
    } else if guards.select(
        site + 1,
        GuardPredicate::Less,
        argument,
        S::constant(-EXP_LIMIT),
        true,
    ) {
        S::constant(EXP_MIN)
    } else {
        argument.exp()
    }
}

fn activation<S: Scalar>(voltage: S, thermal: f64, site: u16, guards: &mut GuardRecorder<'_>) -> S {
    let argument = voltage.scale(thermal.recip());
    if guards.select(
        site,
        GuardPredicate::Greater,
        argument,
        S::constant(EXP_LIMIT),
        true,
    ) {
        voltage
    } else if guards.select(
        site + 1,
        GuardPredicate::Less,
        argument,
        S::constant(-EXP_LIMIT),
        true,
    ) {
        S::constant(thermal * MIN_LOG_ARGUMENT.ln())
    } else {
        // Preserve the native rounded log at the center; Taylor arithmetic
        // differentiates the smooth law, not roundoff.
        argument.exp().offset(1.).ln().scale(thermal)
    }
}

impl GateLaw {
    pub(crate) fn new(model: &Bsim4ModelDefaults, native: &Bsim4NativeChannel) -> Result<Self> {
        let size = &native.size;
        let sub = size.material.semiconductor;
        let thermal = if model.required("tempmod")? < 2. {
            sub.operating_thermal_voltage_v
        } else {
            sub.nominal_thermal_voltage_v
        };
        let channel = Channel::new(model, native, thermal)?;
        let bulk = Bulk::new(model, native, thermal)?;
        Ok(Self {
            oxide: OxideVoltage {
                flatband: native.local.zero_bias_flatband_v,
                body_coefficient: size.bias.k1_oxide_scaled,
            },
            channel,
            bulk,
            fingers: size.transport.binned.size.fingers,
        })
    }

    pub(crate) fn evaluate<S: Scalar>(
        self,
        voltages: Bsim4Bias<S>,
        sat: Bsim4SaturationPoint<S>,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<Bsim4GateCurrentPoint<S>> {
        let zero = S::constant(0.);
        let [accumulation, inversion] = if self.channel.is_some() || self.bulk.is_some() {
            self.oxide.evaluate(sat, guards)
        } else {
            [zero; 2]
        };
        let channel = self.channel.map_or([zero; 6], |law| {
            law.evaluate(voltages, sat, inversion, guards)
        });
        let bulk = self.bulk.map_or([zero; 2], |law| {
            law.evaluate(sat, self.oxide.flatband, accumulation, inversion, guards)
        });
        if ![accumulation, inversion]
            .into_iter()
            .chain(channel)
            .chain(bulk)
            .all(Scalar::is_finite)
        {
            return Err(ModelError::InvalidPhysicalParameter(
                "BSIM4 gate-current germ",
            ));
        }
        let [partition, total, drain, source, edge_drain, edge_source] = channel;
        Ok(Bsim4GateCurrentPoint {
            accumulation_oxide_v: accumulation,
            depletion_inversion_oxide_v: inversion,
            partition_coefficient: partition,
            channel_current_a: total.scale(self.fingers),
            gate_to_drain_channel_a: drain.scale(self.fingers),
            gate_to_source_channel_a: source.scale(self.fingers),
            gate_to_drain_edge_a: edge_drain.scale(self.fingers),
            gate_to_source_edge_a: edge_source.scale(self.fingers),
            gate_to_bulk_accumulation_a: bulk[0].scale(self.fingers),
            gate_to_bulk_inversion_a: bulk[1].scale(self.fingers),
        })
    }
}

impl OxideVoltage {
    fn evaluate<S: Scalar>(
        self,
        sat: Bsim4SaturationPoint<S>,
        guards: &mut GuardRecorder<'_>,
    ) -> [S; 2] {
        let bias = sat.transport.bias;
        let gate_body = bias.effective_gate_v - bias.effective_body_v;
        let shifted = S::constant(self.flatband - FLATBAND_DELTA) - gate_body;
        let root = shifted
            .mul_add(
                shifted,
                S::constant(4. * FLATBAND_DELTA * self.flatband.abs()),
            )
            .sqrt();
        let effective_flatband = S::constant(self.flatband) - (shifted + root).scale(0.5);
        let accumulation = S::constant(self.flatband) - effective_flatband;
        let accumulation = if guards.select(
            44,
            GuardPredicate::Less,
            accumulation,
            S::constant(0.),
            true,
        ) {
            S::constant(0.)
        } else {
            accumulation
        };
        let potential = gate_body - effective_flatband - bias.effective_overdrive_v;
        let depletion = if self.body_coefficient == 0. {
            S::constant(0.)
        } else if guards.select(45, GuardPredicate::Less, potential, S::constant(0.), true) {
            -potential
        } else {
            let half = 0.5 * self.body_coefficient;
            (potential.offset(half * half).sqrt().offset(-half)).scale(self.body_coefficient)
        };
        [accumulation, depletion + bias.effective_overdrive_v]
    }
}

impl Channel {
    fn new(
        model: &Bsim4ModelDefaults,
        native: &Bsim4NativeChannel,
        thermal: f64,
    ) -> Result<Option<Self>> {
        let size = &native.size;
        let binned = &size.transport.binned;
        let get = |name| {
            binned
                .get(name)
                .ok_or(ModelError::InvalidPhysicalParameter(name))
        };
        let sign = if model.polarity() == MosPolarity::Nmos {
            1.
        } else {
            -1.
        };
        let threshold = match model.required("igcmod")? {
            0. => return Ok(None),
            1. => Threshold::Local(sign * native.local.threshold_v),
            2. => Threshold::Bias,
            _ => return Err(ModelError::InvalidPhysicalParameter("IGCMOD")),
        };
        let coefficients = size.gate_tunneling;
        let partition = if model.is_given("pigcd") == Some(true) {
            Partition::Given(get("pigcd")?)
        } else {
            Partition::Derived(if model.revision() == Bsim4Revision::V470 {
                -coefficients.channel_exponent
            } else {
                coefficients.channel_exponent * size.material.oxide.electrical_thickness_m
            })
        };
        let edge_names = if model.revision() == Bsim4Revision::V450 {
            [["aigsd", "bigsd", "cigsd"]; 2]
        } else {
            [["aigd", "bigd", "cigd"], ["aigs", "bigs", "cigs"]]
        };
        let edge = |index: usize| {
            Barrier::new(
                native,
                edge_names[index],
                coefficients.edge_prefactors[index],
                coefficients.edge_exponent,
            )
        };
        Ok(Some(Self {
            threshold,
            thermal: positive(thermal * get("nigc")?, "NIGC thermal voltage")?,
            barrier: Barrier::new(
                native,
                ["aigc", "bigc", "cigc"],
                coefficients.channel_prefactor,
                coefficients.channel_exponent,
            )?,
            partition,
            edges: [edge(0)?, edge(1)?],
            edge_flatband: size.depletion.source_drain_flatband_v
                + size.transport.offsets.source_drain_flatband_v,
        }))
    }

    fn evaluate<S: Scalar>(
        self,
        voltages: Bsim4Bias<S>,
        sat: Bsim4SaturationPoint<S>,
        inversion: S,
        guards: &mut GuardRecorder<'_>,
    ) -> [S; 6] {
        let bias = sat.transport.bias;
        let threshold = match self.threshold {
            Threshold::Local(value) => S::constant(value),
            Threshold::Bias => bias.threshold_v,
        };
        let aux = activation(bias.effective_gate_v - threshold, self.thermal, 46, guards);
        let total = self
            .barrier
            .evaluate(inversion, bias.effective_gate_v * aux, 48, guards);
        let partition = match self.partition {
            Partition::Given(value) => S::constant(value),
            Partition::Derived(coefficient) => {
                let overdrive = bias.effective_overdrive_v.offset(1e-20);
                (S::constant(coefficient) / overdrive / overdrive)
                    * (S::constant(1.) - sat.effective_drain_v.scale(0.5) / overdrive)
            }
        };
        let argument = -partition * sat.effective_drain_v;
        let exponential = bounded_exp(argument, 50, guards);
        let denominator = argument.mul_add(argument, S::constant(2. * PARTITION_DELTA));
        let source = total * (exponential.offset(-1. + PARTITION_DELTA) - argument) / denominator;
        let drain = total * (argument * exponential - exponential.offset(-1. - PARTITION_DELTA))
            / denominator;
        let (drain, source) = if bias.reverse {
            (source, drain)
        } else {
            (drain, source)
        };
        let edge_drain = self.edges[0].edge(
            voltages.gate - voltages.drain,
            self.edge_flatband,
            52,
            guards,
        );
        let edge_source = self.edges[1].edge(voltages.gate, self.edge_flatband, 54, guards);
        [partition, total, drain, source, edge_drain, edge_source]
    }
}

impl Bulk {
    fn new(
        model: &Bsim4ModelDefaults,
        native: &Bsim4NativeChannel,
        thermal: f64,
    ) -> Result<Option<Self>> {
        match model.required("igbmod")? {
            0. => return Ok(None),
            1. => (),
            _ => return Err(ModelError::InvalidPhysicalParameter("IGBMOD")),
        }
        let size = &native.size;
        let binned = &size.transport.binned;
        let get = |name| {
            binned
                .get(name)
                .ok_or(ModelError::InvalidPhysicalParameter(name))
        };
        let amplitude = 4.972_32e-7
            * binned.size.dc_width_per_finger_m
            * binned.size.dc_length_m
            * size.gate_tunneling.oxide_ratio;
        let exponent = -7.456_69e11 * size.material.oxide.electrical_thickness_m;
        Ok(Some(Self {
            accumulation: Barrier::new(
                native,
                ["aigbacc", "bigbacc", "cigbacc"],
                amplitude,
                exponent,
            )?,
            inversion: Barrier::new(
                native,
                ["aigbinv", "bigbinv", "cigbinv"],
                amplitude * 0.756_10,
                exponent * 1.317_24,
            )?,
            thermal_accumulation: positive(thermal * get("nigbacc")?, "NIGBACC thermal voltage")?,
            thermal_inversion: positive(thermal * get("nigbinv")?, "NIGBINV thermal voltage")?,
            inversion_onset: get("eigbinv")?,
        }))
    }

    fn evaluate<S: Scalar>(
        self,
        sat: Bsim4SaturationPoint<S>,
        flatband: f64,
        accumulation: S,
        inversion: S,
        guards: &mut GuardRecorder<'_>,
    ) -> [S; 2] {
        let bias = sat.transport.bias;
        let gate_body = bias.effective_gate_v - bias.effective_body_v;
        let acc_aux = activation(
            S::constant(flatband) - gate_body,
            self.thermal_accumulation,
            56,
            guards,
        );
        let inv_aux = activation(
            inversion.offset(-self.inversion_onset),
            self.thermal_inversion,
            58,
            guards,
        );
        [
            self.accumulation
                .evaluate(accumulation, gate_body * acc_aux, 60, guards),
            self.inversion
                .evaluate(inversion, gate_body * inv_aux, 62, guards),
        ]
    }
}
