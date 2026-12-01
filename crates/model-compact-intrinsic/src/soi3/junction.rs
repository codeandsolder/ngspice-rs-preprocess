//! STAG two-component PN junctions and bipolar transfer/storage.
//! Source: ngspice 47 soi3load.c. See the package's DERA license.

use super::{
    BOLTZMANN, CHARGE, MAX_EXPONENT, PreparedSoi3Instance, PreparedSoi3Model, Soi3CircuitDefaults,
    Soi3JunctionCapacitance, Soi3JunctionTemperature, integer, prepare_soi3_instance, real, slot,
};
use crate::{BoundParameters, ModelError};

const K_OVER_Q: f64 = BOLTZMANN / CHARGE;

/// One polarity-normalized scalar contribution and its physical derivatives.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Soi3JunctionDifferential {
    /// Current in A or charge in C, as designated by the containing field.
    pub value: f64,
    /// Partial derivative with respect to normalized junction voltage.
    pub voltage: f64,
    /// Partial derivative with respect to temperature rise in K.
    pub temperature: f64,
}

impl Soi3JunctionDifferential {
    fn scaled(self, scale: f64) -> Self {
        Self {
            value: self.value * scale,
            voltage: self.voltage * scale,
            temperature: self.temperature * scale,
        }
    }

    fn plus(self, other: Self) -> Self {
        Self {
            value: self.value + other.value,
            voltage: self.voltage + other.voltage,
            temperature: self.temperature + other.temperature,
        }
    }

    fn finite(self) -> bool {
        [self.value, self.voltage, self.temperature]
            .into_iter()
            .all(f64::is_finite)
    }
}

/// Individual junction contributions before terminal-sign conversion or M scaling.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Soi3JunctionPoint {
    /// Total body-to-terminal diode current, including gmin.
    pub diode: Soi3JunctionDifferential,
    /// Primary diode's parasitic BJT transfer to the opposite terminal.
    pub bipolar: Soi3JunctionDifferential,
    /// Depletion charge of the junction.
    pub depletion: Soi3JunctionDifferential,
    /// Bipolar transit-time storage charge.
    pub bipolar_storage: Soi3JunctionDifferential,
}

/// Junction voltage is normalized by device polarity, as in soi3load.c.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Soi3JunctionBias {
    /// Body minus terminal voltage, multiplied by +1 (N) or -1 (P).
    pub voltage: f64,
    /// Nonnegative junction temperature rise above ambient.
    pub temperature_rise: f64,
    /// Circuit minimum junction conductance in siemens.
    pub gmin: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct DiodeComponent {
    saturation: f64,
    ideality: f64,
    activation_kelvin: f64,
}

#[derive(Clone, Copy)]
struct ThermalBias {
    ambient: f64,
    actual: f64,
    voltage_temperature: f64,
    dvt: f64,
    bias: Soi3JunctionBias,
}

// Evaluate the bounded exponential and its derivative as a physical
// function, not the nonzero slope used by native Newton stamps after clipping.
fn exponential(argument: f64) -> (f64, f64, f64) {
    let clamped = argument.min(MAX_EXPONENT);
    let exp = clamped.exp();
    (
        exp,
        clamped.exp_m1(),
        if argument > MAX_EXPONENT { 0.0 } else { exp },
    )
}

impl DiodeComponent {
    fn evaluate(self, point: ThermalBias) -> Soi3JunctionDifferential {
        let exponent =
            self.activation_kelvin * point.bias.temperature_rise / (point.ambient * point.actual);
        let (scale, _, scale_slope) = exponential(exponent);
        let thermal_voltage = self.ideality * K_OVER_Q * point.voltage_temperature;
        let argument = point.bias.voltage / thermal_voltage;
        let (_, minus_one, voltage_slope) = exponential(argument);
        let saturation = self.saturation * scale;
        let activation_slope =
            self.saturation * scale_slope * self.activation_kelvin / (point.actual * point.actual);
        Soi3JunctionDifferential {
            value: saturation * minus_one,
            voltage: saturation * voltage_slope / thermal_voltage,
            temperature: activation_slope.mul_add(
                minus_one,
                -saturation * voltage_slope * argument * point.dvt / point.voltage_temperature,
            ),
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct Depletion {
    coefficients: Soi3JunctionCapacitance,
    potential: f64,
    knee: f64,
    grading: f64,
}

impl Depletion {
    fn evaluate(self, voltage: f64) -> Soi3JunctionDifferential {
        let c = self.coefficients;
        if c.zero_bias_f == 0.0 {
            return Soi3JunctionDifferential::default();
        }
        let (charge, slope) = if voltage < self.knee {
            let log_arg = (-voltage / self.potential).ln_1p();
            let integral_exponent = (1.0 - self.grading) * log_arg;
            (
                -self.potential * c.zero_bias_f * integral_exponent.exp_m1() / (1.0 - self.grading),
                c.zero_bias_f * (-self.grading * log_arg).exp(),
            )
        } else {
            (
                voltage.mul_add((0.5 * c.f3).mul_add(voltage, c.f2), c.f4),
                c.f3.mul_add(voltage, c.f2),
            )
        };
        Soi3JunctionDifferential {
            value: charge,
            voltage: slope,
            temperature: 0.0,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct JunctionLaw {
    components: [DiodeComponent; 2],
    ambient: f64,
    dvt: f64,
    alpha: f64,
    transit: [f64; 2],
    depletion: [Depletion; 2],
}

impl JunctionLaw {
    fn evaluate(
        self,
        index: usize,
        bias: Soi3JunctionBias,
    ) -> Result<Soi3JunctionPoint, ModelError> {
        let actual = self.ambient + bias.temperature_rise;
        let voltage_temperature = self.dvt.mul_add(bias.temperature_rise, self.ambient);
        if ![
            bias.voltage,
            bias.temperature_rise,
            bias.gmin,
            actual,
            voltage_temperature,
        ]
        .into_iter()
        .all(f64::is_finite)
            || bias.temperature_rise < 0.0
            || bias.gmin < 0.0
            || voltage_temperature <= 0.0
        {
            return Err(ModelError::InvalidPhysicalParameter("SOI3 junction bias"));
        }
        let point = ThermalBias {
            ambient: self.ambient,
            actual,
            voltage_temperature,
            dvt: self.dvt,
            bias,
        };
        let primary = self.components[0].evaluate(point);
        let secondary = self.components[1].evaluate(point);
        let bipolar = primary.scaled(self.alpha);
        let result = Soi3JunctionPoint {
            diode: primary.plus(secondary).plus(Soi3JunctionDifferential {
                value: bias.gmin * bias.voltage,
                voltage: bias.gmin,
                temperature: 0.0,
            }),
            bipolar,
            depletion: self.depletion[index].evaluate(bias.voltage),
            bipolar_storage: bipolar.scaled(self.transit[index]),
        };
        if ![
            result.diode,
            result.bipolar,
            result.depletion,
            result.bipolar_storage,
        ]
        .into_iter()
        .all(Soi3JunctionDifferential::finite)
        {
            return Err(ModelError::InvalidPhysicalParameter(
                "SOI3 junction evaluation",
            ));
        }
        Ok(result)
    }
}

/// A batch-prepared occurrence with the model-wide activation defaults resolved.
#[derive(Clone, Debug, PartialEq)]
pub struct PreparedSoi3JunctionInstance {
    instance: PreparedSoi3Instance,
    law: JunctionLaw,
}

impl PreparedSoi3JunctionInstance {
    /// Occurrence preparation and topology.
    #[must_use = "the occurrence supplies physical geometry and topology"]
    pub const fn instance(&self) -> &PreparedSoi3Instance {
        &self.instance
    }

    /// Shared CHID and CHID1 activation coefficients in kelvin.
    #[must_use = "the activation coefficients determine junction transport"]
    pub const fn activation_kelvin(&self) -> [f64; 2] {
        [
            self.law.components[0].activation_kelvin,
            self.law.components[1].activation_kelvin,
        ]
    }

    /// Source-side junction, including forward bipolar transfer and storage.
    ///
    /// # Errors
    /// Invalid or nonfinite physical bias/evaluation.
    pub fn source_junction(&self, bias: Soi3JunctionBias) -> Result<Soi3JunctionPoint, ModelError> {
        self.law.evaluate(0, bias)
    }

    /// Drain-side junction, including reverse bipolar transfer and storage.
    ///
    /// # Errors
    /// Invalid or nonfinite physical bias/evaluation.
    pub fn drain_junction(&self, bias: Soi3JunctionBias) -> Result<Soi3JunctionPoint, ModelError> {
        self.law.evaluate(1, bias)
    }
}

fn selected_saturation(absolute: f64, density: f64, width: f64) -> f64 {
    if density == 0.0 {
        absolute
    } else {
        density * width
    }
}

fn components(
    card: &BoundParameters,
    ambient: &Soi3JunctionTemperature,
    width: f64,
    activation: [f64; 2],
) -> Result<[DiodeComponent; 2], ModelError> {
    let result = [
        DiodeComponent {
            saturation: selected_saturation(
                ambient.saturation_current,
                ambient.saturation_density,
                width,
            ),
            ideality: real(card, "etad")?,
            activation_kelvin: activation[0],
        },
        DiodeComponent {
            saturation: selected_saturation(
                ambient.secondary_saturation_current,
                ambient.secondary_saturation_density,
                width,
            ),
            ideality: real(card, "etad1")?,
            activation_kelvin: activation[1],
        },
    ];
    if result
        .iter()
        .any(|c| c.ideality <= 0.0 || c.saturation < 0.0 || !c.saturation.is_finite())
    {
        return Err(ModelError::InvalidPhysicalParameter(
            "SOI3 diode coefficients",
        ));
    }
    Ok(result)
}

fn prepare_law(
    model: &PreparedSoi3Model,
    instance: &PreparedSoi3Instance,
    activation: [f64; 2],
) -> Result<JunctionLaw, ModelError> {
    let card = model.parameters();
    let length = instance.effective_length();
    let beta = real(card, "betabjt")? / length.powf(real(card, "betaexp")?);
    let transit_scale = length.powf(real(card, "tauexp")?);
    let transit = [
        real(card, "tauf")? * transit_scale,
        real(card, "taur")? * transit_scale,
    ];
    let alpha = beta / (1.0 + beta);
    if beta < 0.0 || !alpha.is_finite() || transit.iter().any(|t| *t < 0.0 || !t.is_finite()) {
        return Err(ModelError::InvalidPhysicalParameter(
            "SOI3 bipolar coefficients",
        ));
    }
    let j = &instance.temperature().junction;
    let grading = real(card, "mj")?;
    let depletion = [j.source, j.drain].map(|coefficients| Depletion {
        coefficients,
        potential: j.bulk_potential,
        knee: j.depletion_knee,
        grading,
    });
    Ok(JunctionLaw {
        components: components(card, j, real(instance.parameters(), "w")?, activation)?,
        ambient: real(instance.parameters(), "temp")?,
        dvt: f64::from(integer(card, "dvt")?),
        alpha,
        transit,
        depletion,
    })
}

/// Prepare every occurrence in one model's native instance traversal order.
///
/// The last occurrence in that order supplies the default shared CHID/CHID1.
/// In ngspice's linked list, ordinary deck insertion prepends occurrences:
/// reverse deck order is the native traversal order. Returned order matches
/// the input order. Explicit activation values are never overwritten.
///
/// # Errors
/// Invalid model or occurrence setup, or nonfinite physical coefficients.
pub fn prepare_soi3_junction_batch<'a>(
    model: &PreparedSoi3Model,
    native_order: impl IntoIterator<Item = &'a BoundParameters>,
    circuit: Soi3CircuitDefaults,
) -> Result<Vec<PreparedSoi3JunctionInstance>, ModelError> {
    let instances = native_order
        .into_iter()
        .map(|source| prepare_soi3_instance(model, source, circuit))
        .collect::<Result<Vec<_>, _>>()?;
    let Some(last) = instances.last() else {
        return Ok(Vec::new());
    };
    let default_activation = last.temperature().bandgap_ev / K_OVER_Q;
    let card = model.parameters();
    let activation = ["chid", "chid1"].map(|name| -> Result<f64, ModelError> {
        if model.explicitly_given(slot(card, name)?) {
            real(card, name)
        } else {
            Ok(default_activation)
        }
    });
    let [primary, secondary] = activation;
    let activation = [primary?, secondary?];
    instances
        .into_iter()
        .map(|instance| {
            let law = prepare_law(model, &instance, activation)?;
            Ok(PreparedSoi3JunctionInstance { instance, law })
        })
        .collect()
}
