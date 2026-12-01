//! Frequency-independent preparation and spectral evaluation of native
//! BSIM4 intrinsic noise. Extrinsic resistor sources remain topology-owned.

use crate::{
    Bsim4IntrinsicPoint, Bsim4ModelDefaults, Bsim4NativeChannel, Bsim4Revision, ModelError,
};

type Result<T> = std::result::Result<T, ModelError>;

const BOLTZMANN: f64 = 1.380_648_52e-23;
const ELECTRON_CHARGE: f64 = 1.602_176_620_8e-19;
const LOG_FLOOR: f64 = 1e-38;

/// Mode-selected physical channel-current partials including finger count.
/// These exclude gate and junction leakage and parallel multiplicity.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bsim4NoisePartials {
    pub gate: f64,
    pub drain: f64,
    pub body: f64,
}

/// Intrinsic independent and correlated current spectra, in A²/Hz.
///
/// The correlated pair has real drain amplitude and quadrature gate
/// amplitude, both referenced to the mode-selected source. Its two PSDs
/// belong to ONE independent source, not two independent generators.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bsim4NoiseSpectrum {
    pub drain_thermal: f64,
    pub drain_flicker: f64,
    pub gate_drain_shot: f64,
    pub gate_source_shot: f64,
    pub gate_bulk_shot: f64,
    pub correlated_drain: f64,
    pub correlated_gate: f64,
    pub reverse: bool,
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct Partition {
    beta: f64,
    theta: f64,
    beta_length: f64,
    theta_length: f64,
}

impl Partition {
    fn factors(self, ratio: f64) -> [f64; 2] {
        [
            self.beta * ratio.mul_add(self.beta_length, 1.),
            self.theta * ratio.mul_add(self.theta_length, 1.),
        ]
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Thermal {
    Charge {
        coefficient: f64,
        bulk_cv: f64,
    },
    Partition(Partition),
    Correlated {
        partition: Partition,
        correlation: f64,
        correlation_length: f64,
    },
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Flicker {
    Empirical {
        coefficient: f64,
        current_exponent: f64,
    },
    Physical {
        trap: [f64; 3],
        length: f64,
        lateral: f64,
        field: f64,
    },
}

/// Geometry and model-dependent noise coefficients.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PreparedBsim4Noise {
    revision: Bsim4Revision,
    thermal: Thermal,
    flicker: Flicker,
    frequency_exponent: f64,
    temperature: f64,
    thermal_voltage: f64,
    length: f64,
    width: f64,
    cv_area: f64,
    fingers: f64,
    electrical_oxide: f64,
    saturation_velocity: f64,
}

/// Noise state at a physical operating point. Frequency sweeps use this
/// immutable state without re-evaluating the channel.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bsim4NoiseState {
    independent_thermal: f64,
    flicker_at_hz: f64,
    frequency_exponent: f64,
    gate_shot: [f64; 3],
    correlated_drain: f64,
    correlated_scale: f64,
    correlation_time: f64,
    series_partition: Option<f64>,
    revision: Bsim4Revision,
    reverse: bool,
}

fn positive(value: f64, field: &'static str) -> Result<f64> {
    if value.is_finite() && value > 0. {
        Ok(value)
    } else {
        Err(ModelError::InvalidPhysicalParameter(field))
    }
}

fn nonnegative(value: f64, field: &'static str) -> Result<f64> {
    if value.is_finite() && value >= 0. {
        Ok(value)
    } else {
        Err(ModelError::InvalidPhysicalParameter(field))
    }
}

impl PreparedBsim4Noise {
    pub(crate) fn new(model: &Bsim4ModelDefaults, native: &Bsim4NativeChannel) -> Result<Self> {
        let size = &native.size;
        let geometry = size.transport.binned.size;
        let length = geometry.dc_length_m;
        let partition = || -> Result<Partition> {
            Ok(Partition {
                beta: model.required("rnoia")?,
                theta: model.required("rnoib")?,
                beta_length: length * model.required("tnoia")?,
                theta_length: length * model.required("tnoib")?,
            })
        };
        let thermal = match model.required("tnoimod")? {
            0. => Thermal::Charge {
                coefficient: model.required("ntnoi")?,
                bulk_cv: size.transport.bulk_cv_factor,
            },
            1. => Thermal::Partition(partition()?),
            2. if model.revision() == Bsim4Revision::V470 => Thermal::Correlated {
                partition: partition()?,
                correlation: model.required("rnoic")?,
                correlation_length: length * model.required("tnoic")?,
            },
            _ => return Err(ModelError::InvalidPhysicalParameter("TNOIMOD")),
        };
        let oxide = size.material.oxide.electrical_capacitance_f_per_m2;
        let flicker = match model.required("fnoimod")? {
            0. => Flicker::Empirical {
                coefficient: model.required("kf")? / (length * length * oxide),
                current_exponent: model.required("af")?,
            },
            1. => Flicker::Physical {
                trap: [
                    model.required("oxidetrapdensitya")?,
                    model.required("oxidetrapdensityb")?,
                    model.required("oxidetrapdensityc")?,
                ],
                length: positive(
                    2.0_f64.mul_add(-model.required("lintnoi")?, length),
                    "flicker length",
                )?,
                lateral: size.depletion.lateral_length_m,
                field: model.required("em")?,
            },
            _ => return Err(ModelError::InvalidPhysicalParameter("FNOIMOD")),
        };
        Ok(Self {
            revision: model.revision(),
            thermal,
            flicker,
            frequency_exponent: model.required("ef")?,
            temperature: size.transport.temperature_k,
            thermal_voltage: size.material.semiconductor.operating_thermal_voltage_v,
            length,
            width: geometry.dc_width_per_finger_m,
            cv_area: geometry.cv_width_per_finger_m * geometry.cv_length_m * geometry.fingers,
            fingers: geometry.fingers,
            electrical_oxide: oxide,
            saturation_velocity: native.local.saturation_velocity_m_per_s,
        })
    }

    /// Prepare frequency-independent spectra from a qualified intrinsic point
    /// and the channel's physical mode-selected derivatives.
    ///
    /// # Errors
    /// Nonrepresentable or negative source powers, invalid channel geometry.
    pub fn at_bias(
        &self,
        point: &Bsim4IntrinsicPoint<f64>,
        partials: Bsim4NoisePartials,
    ) -> Result<Bsim4NoiseState> {
        let mut state = Bsim4NoiseState {
            independent_thermal: 0.,
            flicker_at_hz: self.flicker_power(point)?,
            frequency_exponent: self.frequency_exponent,
            gate_shot: Self::gate_shot(point)?,
            correlated_drain: 0.,
            correlated_scale: 0.,
            correlation_time: 0.,
            series_partition: None,
            revision: self.revision,
            reverse: point.channel.saturation.transport.bias.reverse,
        };
        self.thermal_power(point, partials, &mut state)?;
        Ok(state)
    }

    fn gate_shot(point: &Bsim4IntrinsicPoint<f64>) -> Result<[f64; 3]> {
        let gate = point.gate_tunneling;
        let current = [
            gate.gate_to_drain_channel_a + gate.gate_to_drain_edge_a,
            gate.gate_to_source_channel_a + gate.gate_to_source_edge_a,
            gate.gate_to_bulk_accumulation_a + gate.gate_to_bulk_inversion_a,
        ];
        let density = current.map(|value| 2. * ELECTRON_CHARGE * value.abs());
        for value in density {
            nonnegative(value, "gate shot noise")?;
        }
        Ok(density)
    }

    fn thermal_power(
        &self,
        point: &Bsim4IntrinsicPoint<f64>,
        partials: Bsim4NoisePartials,
        state: &mut Bsim4NoiseState,
    ) -> Result<()> {
        let channel = &point.channel;
        let sat = &channel.saturation;
        let transport = &sat.transport;
        let overdrive = transport.bias.effective_overdrive_v;
        let ratio = (overdrive / sat.saturation_field_length_v).powi(2);
        let factor = 4. * BOLTZMANN * self.temperature;
        let density = match self.thermal {
            Thermal::Charge {
                coefficient,
                bulk_cv,
            } => {
                let bulk = transport.zero_overdrive_bulk_factor * bulk_cv;
                let saturation = overdrive / bulk;
                let drain = transport.bias.drain_v;
                let shifted = saturation - drain - 0.02;
                let root = shifted.mul_add(shifted, 0.08 * saturation).sqrt();
                let effective = if shifted >= 0. {
                    2. * saturation * drain / (saturation + drain + root + 0.02)
                } else {
                    saturation * (1. - 0.04 / (root - shifted))
                };
                let drop = bulk * effective;
                let mean = 0.5_f64.mul_add(-drop, overdrive);
                let charge = channel.effective_oxide_capacitance_f_per_m2
                    * self.cv_area
                    * (mean + drop * drop / (12. * (mean + 1e-20)));
                let mobility_charge = transport.mobility_m2_per_vs * charge.abs();
                let internal = if transport.internal_conductance_s > 0. {
                    transport.internal_conductance_s.recip()
                } else {
                    0.
                };
                factor * coefficient * mobility_charge
                    / mobility_charge.mul_add(internal, self.length * self.length)
            }
            Thermal::Partition(partition) => {
                let [beta, mut theta] = partition.factors(ratio);
                if self.revision != Bsim4Revision::V450 {
                    theta = theta.min(0.9).min(0.9 * beta);
                }
                let denominator = channel.noise_conductance_s * self.fingers;
                state.series_partition = Some(nonnegative(
                    theta * theta / denominator,
                    "noise series partition",
                )?);
                let gate_body = partials.gate + partials.body;
                let total = gate_body + partials.drain;
                let weighted = beta.mul_add(gate_body, partials.drain);
                factor * ((theta * theta * total).mul_add(-total, weighted * weighted))
                    / denominator
            }
            Thermal::Correlated {
                partition,
                correlation,
                correlation_length,
            } => self.correlated_power(
                point,
                partition,
                correlation * ratio.mul_add(correlation_length, 1.),
                state,
            )?,
        };
        state.independent_thermal = nonnegative(density, "drain thermal noise")?;
        Ok(())
    }

    fn correlated_power(
        &self,
        point: &Bsim4IntrinsicPoint<f64>,
        partition: Partition,
        correlation: f64,
        state: &mut Bsim4NoiseState,
    ) -> Result<f64> {
        let channel = &point.channel;
        let sat = &channel.saturation;
        let transport = &sat.transport;
        let overdrive = transport.bias.effective_overdrive_v;
        let ratio = (overdrive / sat.saturation_field_length_v).powi(2);
        let drop = sat.effective_drain_v * transport.bulk_factor
            / 2.0_f64.mul_add(self.thermal_voltage, overdrive);
        let sum = 2. - drop;
        let shape = sum + 2. * transport.noise_bulk_factor * self.thermal_voltage / overdrive;
        let velocity = (1. + sat.effective_drain_v / sat.saturation_field_length_v).recip();
        let gamma = velocity * 0.5_f64.mul_add(sum, drop * drop / (6. * shape));
        let delta = (sum / shape.powi(2)
            - 5.0_f64.mul_add(sum, shape) * drop * drop / (15. * shape.powi(4))
            + drop.powi(4) / (9. * shape.powi(5)))
            / (6. * velocity.powi(3));
        let normalized = drop / shape;
        let epsilon = (normalized - normalized.powi(3) / 3.) / (6. * velocity);
        let correlation_squared = (2.5316 * correlation * epsilon / (gamma * delta).sqrt()).powi(2);
        let [beta, theta] = partition.factors(ratio);
        let gamma = gamma * 3. * beta * beta;
        let delta = delta * 3.75 * theta * theta;
        // gche is the channel conductance before the internal series
        // resistance correction. The linear stage is gche/(1+gche*Rds).
        let gche = channel.beta_a_per_v2 * overdrive * 0.5_f64.mul_add(-drop, 1.) * velocity;
        let conductance = self.fingers * channel.beta_a_per_v2 * overdrive
            / gche.mul_add(transport.internal_resistance_ohm, 1.);
        let density = 4. * BOLTZMANN * self.temperature * gamma * conductance;
        state.correlated_drain =
            nonnegative(density * correlation_squared, "correlated drain noise")?;
        state.correlated_scale = nonnegative(density, "correlated noise scale")?;
        state.correlation_time = nonnegative(
            channel.effective_oxide_capacitance_f_per_m2 * self.cv_area / conductance
                * (delta / gamma).sqrt(),
            "noise correlation time",
        )?;
        Ok(density * (1. - correlation_squared))
    }

    fn flicker_power(&self, point: &Bsim4IntrinsicPoint<f64>) -> Result<f64> {
        let channel = &point.channel;
        let current = channel.drain_current_a.abs();
        let value = match self.flicker {
            Flicker::Empirical {
                coefficient,
                current_exponent,
            } => coefficient * current.max(LOG_FLOOR).powf(current_exponent),
            Flicker::Physical {
                trap,
                length,
                lateral,
                field,
            } => self.physical_flicker(point, trap, length, lateral, field),
        };
        nonnegative(value, "flicker noise")
    }

    fn physical_flicker(
        &self,
        point: &Bsim4IntrinsicPoint<f64>,
        trap: [f64; 3],
        length: f64,
        lateral: f64,
        field: f64,
    ) -> f64 {
        let channel = &point.channel;
        let sat = &channel.saturation;
        let transport = &sat.transport;
        let bias = &transport.bias;
        let current = channel.drain_current_a.abs();
        let mobility = transport.mobility_m2_per_vs;
        let thermal = BOLTZMANN * self.temperature;
        let modulation = if field > 0. {
            lateral
                * (((sat.excess_drain_v / lateral + field) * mobility
                    / (2. * self.saturation_velocity))
                    .max(LOG_FLOOR)
                    .ln())
                .max(0.)
        } else {
            0.
        };
        let source = self.electrical_oxide * bias.effective_overdrive_v / ELECTRON_CHARGE;
        let difference = source * transport.bulk_factor * sat.effective_drain_v
            / 2.0_f64.mul_add(self.thermal_voltage, bias.effective_overdrive_v);
        let drain = source - difference;
        let carrier = bias.noise_carrier_density;
        let [a, b, c] = trap;
        let integral = (0.5 * c * difference).mul_add(
            source + drain,
            b.mul_add(difference, a * (difference / (drain + carrier)).ln_1p()),
        );
        let length_squared = length * length;
        let width = self.width * self.fingers;
        let common = thermal * current * current / 1e10;
        let strong = (ELECTRON_CHARGE * ELECTRON_CHARGE * thermal * current * mobility
            / (1e10 * transport.noise_bulk_factor * self.electrical_oxide * length_squared))
            .mul_add(
                integral,
                common / (length_squared * width)
                    * modulation
                    * drain.mul_add(c.mul_add(drain, b), a)
                    / (drain + carrier).powi(2),
            );
        let weak = a * common / (width * self.length * carrier * carrier);
        let total = strong + weak;
        if total > 0. {
            strong * weak / total
        } else {
            0.
        }
    }
}

impl Bsim4NoiseState {
    /// Evaluate intrinsic spectra at positive frequency, excluding instance M.
    /// # Errors
    /// Invalid frequency or nonrepresentable spectral density.
    pub fn spectrum(&self, frequency_hz: f64) -> Result<Bsim4NoiseSpectrum> {
        positive(frequency_hz, "noise frequency")?;
        let flicker = nonnegative(
            self.flicker_at_hz / frequency_hz.powf(self.frequency_exponent),
            "flicker spectrum",
        )?;
        let omega_time = (frequency_hz * self.correlation_time) * std::f64::consts::TAU;
        let correlation = if omega_time <= 1. {
            omega_time * omega_time / omega_time.mul_add(omega_time, 1.)
        } else {
            omega_time.recip().mul_add(omega_time.recip(), 1.).recip()
        };
        Ok(Bsim4NoiseSpectrum {
            drain_thermal: self.independent_thermal,
            drain_flicker: flicker,
            gate_drain_shot: self.gate_shot[0],
            gate_source_shot: self.gate_shot[1],
            gate_bulk_shot: self.gate_shot[2],
            correlated_drain: self.correlated_drain,
            correlated_gate: nonnegative(
                self.correlated_scale * correlation,
                "correlated gate noise",
            )?,
            reverse: self.reverse,
        })
    }

    /// Noise-only correction to original drain/source series conductances.
    /// Applies to the mode-selected injecting source, never the DC stamp.
    /// # Errors
    /// Nonfinite or negative conductance.
    pub fn series_conductances(&self, mut conductances: [f64; 2]) -> Result<[f64; 2]> {
        if let Some(partition) = self.series_partition {
            let source = usize::from(!self.reverse);
            let conductance = conductances[source];
            let factor = partition.mul_add(conductance, 1.);
            conductances[source] = if self.revision == Bsim4Revision::V450 {
                conductance / factor
            } else {
                conductance * factor
            };
        }
        for conductance in conductances {
            nonnegative(conductance, "series noise conductance")?;
        }
        Ok(conductances)
    }
}
