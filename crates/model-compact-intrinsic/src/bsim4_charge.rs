//! Native intrinsic charge laws, including the charge-thickness model.
//!
//! Charges use original terminal ordering and polarity-normalized voltages.
//! Gate overlap and diffusion junction charges are separate physical laws.

use crate::{
    Bsim4Bias, Bsim4ChannelTransportPoint, Bsim4InstanceDefaults, Bsim4ModelDefaults,
    Bsim4NativeChannel, Bsim4PhysicalOxide, Bsim4Revision, ModelError,
    PreparedBsim4ChannelTransport, bsim4_eot::Centroid,
};
use model_kernel_api::taylor::{GuardPredicate, GuardRecorder, arithmetic::Scalar};

type Result<T> = std::result::Result<T, ModelError>;

const EXP_LIMIT: f64 = 34.;
const EXP_MIN: f64 = 1.713_908_431e-15;
const EXP_MAX: f64 = 5.834_617_425e14;
const MIN_LOG_ARGUMENT: f64 = 1. + EXP_MIN;
const FLATBAND_DELTA: f64 = 0.02;
const DRAIN_DELTA: f64 = 0.02;
const CHARGE_DENOMINATOR_OFFSET: f64 = 1e-20;

/// Intrinsic terminal charges in gate/drain/source/bulk order.
///
/// Includes finger multiplicity, but not parallel instance multiplicity.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Bsim4ChargePoint<S> {
    pub gate: S,
    pub drain: S,
    pub source: S,
    pub bulk: S,
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Partition {
    ZeroDrain,
    FortyDrain,
    Equal,
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum CvOverdrive {
    Offset {
        noff: f64,
        offset: f64,
    },
    Ratio {
        smoothing: f64,
        offset: f64,
        depletion_ratio: f64,
    },
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct Thickness {
    oxide: Bsim4PhysicalOxide,
    permittivity: f64,
    area: f64,
    debye: f64,
    accumulation_exponent: f64,
    centroid: Centroid,
    inversion_offset: f64,
    surface_factor: f64,
    quantum_denominator: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum ChargeMode {
    Disabled,
    Classical {
        flatband: f64,
    },
    Smooth {
        overdrive: CvOverdrive,
    },
    Thickness {
        overdrive: CvOverdrive,
        thickness: Thickness,
    },
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ChargeLaw {
    mode: ChargeMode,
    partition: Partition,
    area_capacitance: f64,
    surface_potential: f64,
    flatband: f64,
    k1: f64,
    bulk_factor: f64,
    thermal: f64,
}

#[derive(Clone, Copy)]
struct Channel<S> {
    overdrive: S,
    drain: S,
    bulk: S,
    capacitance: S,
}

/// Prepared intrinsic CV evaluator, using the native model-wide physical oxide.
#[derive(Clone, Debug, PartialEq)]
pub struct PreparedBsim4Charge {
    transport: PreparedBsim4ChannelTransport,
    law: ChargeLaw,
}

impl Bsim4ModelDefaults {
    /// Prepare all intrinsic CV laws in native model-instance traversal order.
    ///
    /// The ordered group resolves shared physical oxide for custom materials.
    ///
    /// # Errors
    /// Invalid model or instance group, or nonrepresentable preparation.
    pub fn prepare_native_charges(
        &self,
        occurrences: &[Bsim4InstanceDefaults<'_>],
        temperature_k: f64,
    ) -> Result<Vec<PreparedBsim4Charge>> {
        let group = self.prepare_native_model(occurrences, temperature_k)?;
        group
            .channels
            .iter()
            .map(|native| {
                Ok(PreparedBsim4Charge {
                    transport: PreparedBsim4ChannelTransport::new(self, native)?,
                    law: ChargeLaw::new(self, native, group.physical_oxide)?,
                })
            })
            .collect()
    }
}

impl PreparedBsim4Charge {
    /// Evaluate intrinsic charge and directional Taylor coefficients.
    ///
    /// # Errors
    /// Nonrepresentable bias, transport or intrinsic charge.
    pub fn evaluate<S: Scalar>(
        &self,
        voltages: Bsim4Bias<S>,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<Bsim4ChargePoint<S>> {
        let point = self.transport.evaluate(voltages, guards)?;
        self.law.evaluate(voltages, point, guards)
    }
}

impl ChargeLaw {
    pub(crate) fn new(
        model: &Bsim4ModelDefaults,
        native: &Bsim4NativeChannel,
        oxide: Bsim4PhysicalOxide,
    ) -> Result<Self> {
        let size = &native.size;
        let binned = &size.transport.binned;
        let xpart = model.required("xpart")?;
        let area =
            binned.size.cv_width_per_finger_m * binned.size.cv_length_m * binned.size.fingers;
        let mode = if xpart < 0. {
            ChargeMode::Disabled
        } else {
            match model.required("capmod")? {
                0. => ChargeMode::Classical {
                    flatband: binned
                        .get("vfbcv")
                        .ok_or(ModelError::InvalidPhysicalParameter("VFBCV"))?,
                },
                1. => ChargeMode::Smooth {
                    overdrive: CvOverdrive::new(model, native)?,
                },
                2. => ChargeMode::Thickness {
                    overdrive: CvOverdrive::new(model, native)?,
                    thickness: Thickness::new(model, native, oxide, area)?,
                },
                _ => return Err(ModelError::InvalidPhysicalParameter("CAPMOD")),
            }
        };
        Ok(Self {
            mode,
            partition: if xpart > 0.5 {
                Partition::ZeroDrain
            } else if xpart < 0.5 {
                Partition::FortyDrain
            } else {
                Partition::Equal
            },
            area_capacitance: area * size.material.oxide.electrical_capacitance_f_per_m2,
            surface_potential: size.depletion.surface_potential_v,
            flatband: native.local.zero_bias_flatband_v,
            k1: size.bias.k1_oxide_scaled,
            bulk_factor: size.transport.bulk_cv_factor,
            thermal: size.material.semiconductor.operating_thermal_voltage_v,
        })
    }

    pub(crate) fn evaluate<S: Scalar>(
        self,
        input: Bsim4Bias<S>,
        point: Bsim4ChannelTransportPoint<S>,
        guards: &mut GuardRecorder<'_>,
    ) -> Result<Bsim4ChargePoint<S>> {
        let zero = S::constant(0.);
        let [gate, drain, bulk] = match self.mode {
            ChargeMode::Disabled => [zero; 3],
            ChargeMode::Classical { flatband } => self.classical(input, point, flatband, guards),
            ChargeMode::Smooth { overdrive } => self.smooth(point, overdrive, None, guards),
            ChargeMode::Thickness {
                overdrive,
                thickness,
            } => self.smooth(point, overdrive, Some(thickness), guards),
        };
        let source = -(gate + bulk + drain);
        let (drain, source) = if point.bias.reverse {
            (source, drain)
        } else {
            (drain, source)
        };
        if ![gate, drain, source, bulk]
            .into_iter()
            .all(Scalar::is_finite)
        {
            return Err(ModelError::InvalidPhysicalParameter(
                "BSIM4 intrinsic charge germ",
            ));
        }
        Ok(Bsim4ChargePoint {
            gate,
            drain,
            source,
            bulk,
        })
    }

    fn classical<S: Scalar>(
        self,
        input: Bsim4Bias<S>,
        point: Bsim4ChannelTransportPoint<S>,
        flatband: f64,
        guards: &mut GuardRecorder<'_>,
    ) -> [S; 3] {
        let bias = point.bias;
        let raw_body = if bias.reverse {
            input.bulk - input.drain
        } else {
            input.bulk
        };
        // Both monotone body-limit maps fix zero exactly. The sign of
        // their rounded result at zero can nevertheless be a few ulps
        // either side. Use the equivalent original voltage surface so
        // a directional germ selects the physical one-sided CV law.
        let body = if guards.select(64, GuardPredicate::Less, raw_body, S::constant(0.), true) {
            raw_body
        } else {
            S::constant(self.surface_potential) - bias.surface_potential_v
        };
        let accumulation = (bias.effective_gate_v - body).offset(-flatband);
        let overdrive = bias.effective_gate_v
            - bias
                .sqrt_surface_potential
                .scale(self.k1)
                .offset(flatband + self.surface_potential);
        let capacitance = self.area_capacitance;
        if !guards.select(
            65,
            GuardPredicate::Greater,
            accumulation,
            S::constant(0.),
            true,
        ) {
            let gate = accumulation.scale(capacitance);
            return [gate, S::constant(0.), -gate];
        }
        if !guards.select(
            66,
            GuardPredicate::Greater,
            overdrive,
            S::constant(0.),
            true,
        ) {
            let half = 0.5 * self.k1;
            let gate = accumulation
                .offset(half * half)
                .sqrt()
                .offset(-half)
                .scale(capacitance * self.k1);
            return [gate, S::constant(0.), -gate];
        }
        let bulk = point.zero_overdrive_bulk_factor.scale(self.bulk_factor);
        let saturation = overdrive / bulk;
        let gate_base = bias
            .effective_gate_v
            .offset(-flatband - self.surface_potential);
        let vds = bias.drain_v;
        if !guards.select(67, GuardPredicate::Less, vds, saturation, true) {
            let gate = (gate_base - saturation.scale(1. / 3.)).scale(capacitance);
            let channel = overdrive.scale(-2. * capacitance / 3.);
            let drain = channel.scale(self.partition.saturation_fraction());
            return [gate, drain, -(gate + channel)];
        }
        let t1 = saturation.scale(2.) - vds;
        let t2 = vds / t1.scale(3.);
        let t3 = t2 * vds;
        let scale = (overdrive / saturation).scale(0.25 * capacitance);
        let gate = (gate_base - (vds - t3).scale(0.5)).scale(capacitance);
        let channel = -(scale * (t1 + t3)).scale(2.);
        let drain = match self.partition {
            Partition::ZeroDrain => scale * (vds.scale(2.) - t1 - t3.scale(3.)),
            Partition::FortyDrain => {
                let polynomial = saturation
                    .mul_add(saturation.scale(8.) - vds.scale(6.), (vds * vds).scale(1.2));
                scale * (vds - t1 - t2 / t1 * polynomial)
            }
            Partition::Equal => channel.scale(0.5),
        };
        [gate, drain, -(gate + channel)]
    }

    fn smooth<S: Scalar>(
        self,
        point: Bsim4ChannelTransportPoint<S>,
        cv: CvOverdrive,
        thickness: Option<Thickness>,
        guards: &mut GuardRecorder<'_>,
    ) -> [S; 3] {
        let bias = point.bias;
        let body = if guards.select(
            68,
            GuardPredicate::Less,
            bias.effective_body_v,
            S::constant(0.),
            true,
        ) {
            bias.effective_body_v
        } else {
            S::constant(self.surface_potential) - bias.surface_potential_v
        };
        let gate_body = bias.effective_gate_v - body;
        let overdrive = cv.evaluate(
            bias.effective_gate_v - bias.threshold_v,
            bias.subthreshold_factor,
            self.thermal,
            guards,
        );
        let flatband_drive = gate_body.offset(-self.flatband);
        let shifted = -flatband_drive.offset(FLATBAND_DELTA);
        let root = shifted
            .mul_add(
                shifted,
                S::constant(4. * FLATBAND_DELTA * self.flatband.abs()),
            )
            .sqrt();
        let accumulation = -(shifted + root).scale(0.5);
        let depletion =
            depletion_voltage(flatband_drive - accumulation - overdrive, self.k1, guards);
        let (surface_cap, channel_cap, channel_drive) = thickness.map_or_else(
            || {
                (
                    S::constant(self.area_capacitance),
                    S::constant(self.area_capacitance),
                    overdrive,
                )
            },
            |law| {
                (
                    law.accumulation(flatband_drive, guards),
                    law.inversion(overdrive),
                    law.quantum_drive(overdrive, self.thermal),
                )
            },
        );
        let offset_charge = surface_cap * (accumulation + depletion);
        let bulk = point.zero_overdrive_bulk_factor.scale(self.bulk_factor);
        let drain = effective_drain(channel_drive / bulk, bias.drain_v, guards);
        let channel = Channel {
            overdrive: channel_drive,
            drain,
            bulk,
            capacitance: channel_cap,
        };
        channel.charges(self.partition, offset_charge, thickness.is_some())
    }
}

impl Partition {
    const fn saturation_fraction(self) -> f64 {
        match self {
            Self::ZeroDrain => 0.,
            Self::FortyDrain => 0.4,
            Self::Equal => 0.5,
        }
    }
}

impl CvOverdrive {
    fn new(model: &Bsim4ModelDefaults, native: &Bsim4NativeChannel) -> Result<Self> {
        let size = &native.size;
        let mode = if model.revision() == Bsim4Revision::V450 {
            0.
        } else {
            model.required("cvchargemod")?
        };
        match mode {
            0. => Ok(Self::Offset {
                noff: size
                    .transport
                    .binned
                    .get("noff")
                    .ok_or(ModelError::InvalidPhysicalParameter("NOFF"))?,
                offset: size.transport.offsets.capacitance_v,
            }),
            1. => Ok(Self::Ratio {
                smoothing: size
                    .bias
                    .cv_inversion_smoothing
                    .ok_or(ModelError::InvalidPhysicalParameter("MSTARCV"))?,
                offset: size
                    .bias
                    .cv_offset_v
                    .ok_or(ModelError::InvalidPhysicalParameter("VOFFCBNCV"))?,
                depletion_ratio: size.material.oxide.electrical_capacitance_f_per_m2
                    / size.depletion.depletion_capacitance_f_per_m2,
            }),
            _ => Err(ModelError::InvalidPhysicalParameter("CVCHARGEMOD")),
        }
    }

    fn evaluate<S: Scalar>(
        self,
        voltage: S,
        n: S,
        thermal: f64,
        guards: &mut GuardRecorder<'_>,
    ) -> S {
        match self {
            Self::Offset { noff, offset } => {
                activation(voltage.offset(-offset), n.scale(thermal * noff), 69, guards)
            }
            Self::Ratio {
                smoothing,
                offset,
                depletion_ratio,
            } => {
                let temperature = n.scale(thermal);
                let numerator = activation(voltage.scale(smoothing), temperature, 69, guards);
                let exponent = (S::constant(offset) - voltage.scale(1. - smoothing)) / temperature;
                numerator
                    / (n * bounded_exp(exponent, 71, guards))
                        .scale(depletion_ratio)
                        .offset(smoothing)
            }
        }
    }
}

fn activation<S: Scalar>(voltage: S, thermal: S, site: u16, guards: &mut GuardRecorder<'_>) -> S {
    let argument = voltage / thermal;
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
        thermal.scale(MIN_LOG_ARGUMENT.ln())
    } else {
        thermal * argument.exp().offset(1.).ln()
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

fn depletion_voltage<S: Scalar>(potential: S, k1: f64, guards: &mut GuardRecorder<'_>) -> S {
    if k1 == 0. {
        S::constant(0.)
    } else if guards.select(73, GuardPredicate::Less, potential, S::constant(0.), true) {
        potential
    } else {
        let half = 0.5 * k1;
        potential.offset(half * half).sqrt().offset(-half).scale(k1)
    }
}

fn effective_drain<S: Scalar>(saturation: S, drain: S, guards: &mut GuardRecorder<'_>) -> S {
    let shifted = (saturation - drain).offset(-DRAIN_DELTA);
    let root = shifted
        .mul_add(shifted, saturation.scale(4. * DRAIN_DELTA))
        .sqrt();
    // Rationalized native branches avoid subtracting nearly equal voltages.
    // In particular, Vds=0 retains its physical directional derivative.
    if guards.select(
        74,
        GuardPredicate::Greater,
        drain,
        saturation.offset(DRAIN_DELTA),
        false,
    ) {
        saturation * (S::constant(1.) - S::constant(2. * DRAIN_DELTA) / (root - shifted))
    } else {
        drain * saturation.scale(2.) / (saturation + drain + root).offset(DRAIN_DELTA)
    }
}

impl Thickness {
    fn new(
        model: &Bsim4ModelDefaults,
        native: &Bsim4NativeChannel,
        oxide: Bsim4PhysicalOxide,
        area: f64,
    ) -> Result<Self> {
        let size = &native.size;
        let k1 = size.bias.k1_oxide_scaled;
        let moin = size
            .transport
            .binned
            .get("moin")
            .ok_or(ModelError::InvalidPhysicalParameter("MOIN"))?;
        let thermal = size.material.semiconductor.operating_thermal_voltage_v;
        Ok(Self {
            oxide,
            permittivity: size.material.semiconductor.permittivity_f_per_m,
            area,
            debye: size.depletion.debye_length_m,
            accumulation_exponent: size.depletion.accumulation_coefficient
                / (1e8 * oxide.thickness_m),
            centroid: Centroid::prepare(model)?,
            inversion_offset: native.local.flatband_surface_factors_v[1],
            surface_factor: if k1 <= 0. {
                0.5 * size.depletion.sqrt_surface_potential
            } else {
                k1 * size.depletion.sqrt_surface_potential
            },
            quantum_denominator: moin * thermal * if k1 <= 0. { 0.25 } else { k1 * k1 },
        })
    }

    fn capacitance<S: Scalar>(self, centroid: S) -> S {
        S::constant(self.area * self.oxide.capacitance_f_per_m2)
            / centroid
                .scale(self.oxide.capacitance_f_per_m2 / self.permittivity)
                .offset(1.)
    }

    fn accumulation<S: Scalar>(self, voltage: S, guards: &mut GuardRecorder<'_>) -> S {
        let raw =
            bounded_exp(voltage.scale(self.accumulation_exponent), 75, guards).scale(self.debye);
        let link = 1e-3 * self.oxide.thickness_m;
        let shifted = S::constant(self.debye - link) - raw;
        let root = shifted
            .mul_add(shifted, S::constant(4. * link * self.debye))
            .sqrt();
        self.capacitance(S::constant(self.debye) - (shifted + root).scale(0.5))
    }

    fn inversion<S: Scalar>(self, overdrive: S) -> S {
        self.capacitance(self.centroid.evaluate(
            overdrive.offset(self.inversion_offset),
            self.oxide.thickness_m,
        ))
    }

    fn quantum_drive<S: Scalar>(self, overdrive: S, thermal: f64) -> S {
        let delta = (overdrive * overdrive.offset(2. * self.surface_factor))
            .scale(self.quantum_denominator.recip())
            .offset(1.)
            .ln()
            .scale(thermal);
        let shifted = (overdrive - delta).offset(-0.001);
        (shifted + shifted.mul_add(shifted, overdrive.scale(0.004)).sqrt()).scale(0.5)
    }
}

impl<S: Scalar> Channel<S> {
    fn charges(self, partition: Partition, offset: S, thickness: bool) -> [S; 3] {
        let Self {
            overdrive,
            drain,
            bulk: bulk_factor,
            capacitance,
        } = self;
        let drop = bulk_factor * drain;
        let mean = (overdrive - drop.scale(0.5)).offset(CHARGE_DENOMINATOR_OFFSET);
        let correction = drop * drain / mean.scale(12.);
        let bulk = capacitance * (S::constant(1.) - bulk_factor) * (drain.scale(0.5) - correction);
        let gate = if thickness {
            capacitance * (overdrive - drop.scale(0.5) + drop * drop / mean.scale(12.))
        } else {
            capacitance * (overdrive - drain.scale(0.5) + correction)
        };
        let source = match partition {
            Partition::ZeroDrain => {
                -capacitance
                    * (overdrive.scale(0.5) + drop.scale(0.25) - drop * drop / mean.scale(24.))
            }
            Partition::FortyDrain => {
                let polynomial = overdrive
                    * ((drop * drop).scale(2. / 3.)
                        + overdrive * (overdrive - drop.scale(4. / 3.)))
                    - (drop * drop * drop).scale(2. / 15.);
                -capacitance.scale(0.5) * polynomial / (mean * mean)
            }
            Partition::Equal => {
                if thickness {
                    -gate.scale(0.5)
                } else {
                    -(gate + bulk).scale(0.5)
                }
            }
        };
        let gate = if thickness {
            gate + offset - bulk
        } else {
            gate + offset
        };
        let bulk = bulk - offset;
        [gate, -(gate + bulk + source), bulk]
    }
}
