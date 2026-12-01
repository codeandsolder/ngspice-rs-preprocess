//! STAG occurrence-temperature preprocessing (ngspice 47 soi3temp.c).

use super::{
    BOLTZMANN, CHARGE, EPSILON_0, PreparedSoi3Model, bandgap, integer, polarity_sign, real, slot,
};
use crate::{BoundParameters, ModelError};

const REFERENCE_TEMPERATURE: f64 = 300.15;
const THERMAL_VOLTAGE_PER_K: f64 = BOLTZMANN / CHARGE;
const REFERENCE_BANDGAP: f64 = 1.115_087_7;

/// Forward depletion continuation for a single junction, before M scaling.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Soi3JunctionCapacitance {
    /// Zero-bias capacitance in farads.
    pub zero_bias_f: f64,
    /// Linear capacitance term beyond the forward depletion knee.
    pub f2: f64,
    /// Voltage slope of capacitance beyond the knee.
    pub f3: f64,
    /// Charge integration constant beyond the knee.
    pub f4: f64,
}

/// Temperature-adjusted diode preparation at the occurrence ambient temperature.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Soi3JunctionTemperature {
    /// Primary absolute saturation current in amperes.
    pub saturation_current: f64,
    /// Secondary absolute saturation current in amperes.
    pub secondary_saturation_current: f64,
    /// Primary width-scaled saturation current density in A/m.
    pub saturation_density: f64,
    /// Secondary width-scaled saturation current density in A/m.
    pub secondary_saturation_density: f64,
    /// Temperature-adjusted built-in potential in volts.
    pub bulk_potential: f64,
    /// Forward depletion knee voltage.
    pub depletion_knee: f64,
    /// Shared source/drain junction limiting voltage.
    pub critical_voltage: f64,
    /// Drain depletion continuation.
    pub drain: Soi3JunctionCapacitance,
    /// Source depletion continuation.
    pub source: Soi3JunctionCapacitance,
}

/// Temperature-adjusted transport and electrostatics for one occurrence.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Soi3Temperature {
    /// Thermal voltage in volts.
    pub thermal_voltage: f64,
    /// Silicon bandgap in eV.
    pub bandgap_ev: f64,
    /// Transconductance coefficient in A/V².
    pub transconductance: f64,
    /// Surface mobility in cm²/(V s).
    pub surface_mobility: f64,
    /// Surface potential in volts.
    pub phi: f64,
    /// Front flat-band voltage.
    pub front_flat_band: f64,
    /// Back flat-band voltage.
    pub back_flat_band: f64,
    /// Threshold voltage.
    pub threshold: f64,
    /// Ambient junction coefficients.
    pub junction: Soi3JunctionTemperature,
}

#[derive(Clone, Copy)]
struct ThermalPoint {
    temperature: f64,
    voltage: f64,
    gap: f64,
    potential_shift: f64,
}

impl ThermalPoint {
    fn new(temperature: f64) -> Self {
        let voltage = temperature * THERMAL_VOLTAGE_PER_K;
        let gap = bandgap(temperature);
        let shift = REFERENCE_BANDGAP / (2.0 * REFERENCE_TEMPERATURE * THERMAL_VOLTAGE_PER_K)
            - gap / (2.0 * voltage);
        Self {
            temperature,
            voltage,
            gap,
            potential_shift: -2.0
                * voltage
                * 1.5_f64.mul_add((temperature / REFERENCE_TEMPERATURE).ln(), shift),
        }
    }

    fn translate_potential(self, nominal: Self, potential: f64) -> f64 {
        (self.temperature / nominal.temperature)
            .mul_add(potential - nominal.potential_shift, self.potential_shift)
    }
}

const fn finite(value: f64, name: &'static str) -> Result<f64, ModelError> {
    if value.is_finite() {
        Ok(value)
    } else {
        Err(ModelError::InvalidPhysicalParameter(name))
    }
}

impl Soi3JunctionCapacitance {
    fn new(c0: f64, potential: f64, fc: f64, mj: f64) -> Result<Self, ModelError> {
        let arg = 1.0 - fc;
        let sarg = arg.powf(-mj);
        let knee = fc * potential;
        let f2 = c0 * fc.mul_add(-(1.0 + mj), 1.0) * sarg / arg;
        let f3 = c0 * mj * sarg / arg / potential;
        let integrated = c0 * potential * arg.mul_add(-sarg, 1.0) / (1.0 - mj);
        let f4 = (-0.5 * f3).mul_add(knee * knee, (-f2).mul_add(knee, integrated));
        Ok(Self {
            zero_bias_f: finite(c0, "junction capacitance")?,
            f2: finite(f2, "junction f2")?,
            f3: finite(f3, "junction f3")?,
            f4: finite(f4, "junction f4")?,
        })
    }
}

#[derive(Clone, Copy)]
struct JunctionGeometry {
    width: f64,
    body: f64,
    potential: f64,
    cap_factor: f64,
    fc: f64,
    mj: f64,
}

impl JunctionGeometry {
    fn new(
        model: &BoundParameters,
        instance: &BoundParameters,
        nominal: ThermalPoint,
        actual: ThermalPoint,
    ) -> Result<Self, ModelError> {
        let pb = real(model, "pb")?;
        let pbo = (pb - nominal.potential_shift) / (nominal.temperature / REFERENCE_TEMPERATURE);
        let potential = actual.translate_potential(nominal, pb);
        let mj = real(model, "mj")?;
        let fc = real(model, "fc")?;
        if potential <= 0.0 || pbo == 0.0 || fc >= 1.0 || (1.0 - mj) == 0.0 {
            return Err(ModelError::InvalidPhysicalParameter("junction depletion"));
        }
        let old_shift = 4e-4_f64.mul_add(
            nominal.temperature - REFERENCE_TEMPERATURE,
            -(pb - pbo) / pbo,
        );
        let new_shift = 4e-4_f64.mul_add(
            actual.temperature - REFERENCE_TEMPERATURE,
            -(potential - pbo) / pbo,
        );
        let cap_factor = mj.mul_add(new_shift, 1.0) / mj.mul_add(old_shift, 1.0);
        Ok(Self {
            width: real(instance, "w")?,
            body: real(model, "tb")?,
            potential,
            cap_factor: finite(cap_factor, "junction temperature factor")?,
            fc,
            mj,
        })
    }

    fn capacitance(
        self,
        model: &PreparedSoi3Model,
        direct: &str,
    ) -> Result<Soi3JunctionCapacitance, ModelError> {
        let card = model.parameters();
        let zero = if model.explicitly_given(slot(card, direct)?) {
            real(card, direct)? * self.cap_factor
        } else {
            let density = if model.explicitly_given(slot(card, "cj")?) {
                real(card, "cj")?
            } else {
                let nplus = real(card, "nplus")?;
                let nsub = real(card, "nsub")?;
                let nratio = 1e6 * nplus * nsub / (nplus + nsub);
                (nratio * 11.7 * EPSILON_0 * CHARGE / (2.0 * self.potential)).sqrt()
            };
            density * self.cap_factor * self.width * self.body
        };
        Soi3JunctionCapacitance::new(zero, self.potential, self.fc, self.mj)
    }
}

fn junction_temperature(
    model: &PreparedSoi3Model,
    instance: &BoundParameters,
    nominal: ThermalPoint,
    actual: ThermalPoint,
) -> Result<Soi3JunctionTemperature, ModelError> {
    let card = model.parameters();
    let scale = (nominal.gap / nominal.voltage - actual.gap / actual.voltage).exp();
    let saturation = |name| -> Result<f64, ModelError> {
        finite(real(card, name)? * scale, "junction saturation")
    };
    let saturation_current = saturation("is")?;
    let saturation_density = saturation("js")?;
    let geometry = JunctionGeometry::new(card, instance, nominal, actual)?;
    let limiting_current = if saturation_density != 0.0 {
        saturation_density * geometry.width
    } else if saturation_current != 0.0 {
        saturation_current
    } else {
        1e-15
    };
    let critical =
        actual.voltage * (actual.voltage / (std::f64::consts::SQRT_2 * limiting_current)).ln();
    Ok(Soi3JunctionTemperature {
        saturation_current,
        secondary_saturation_current: saturation("is1")?,
        saturation_density,
        secondary_saturation_density: saturation("js1")?,
        bulk_potential: geometry.potential,
        depletion_knee: finite(geometry.fc * geometry.potential, "junction depletion knee")?,
        critical_voltage: finite(critical, "junction limiting voltage")?,
        drain: geometry.capacitance(model, "cbd")?,
        source: geometry.capacitance(model, "cbs")?,
    })
}

pub(super) fn prepare_temperature(
    model: &PreparedSoi3Model,
    instance: &BoundParameters,
) -> Result<Soi3Temperature, ModelError> {
    let card = model.parameters();
    let nominal = ThermalPoint::new(real(card, "tnom")?);
    let actual = ThermalPoint::new(real(instance, "temp")?);
    let mobility_scale = (actual.temperature / nominal.temperature).powf(real(card, "k")?);
    let original_phi = real(card, "phi")?;
    let phi = actual.translate_potential(nominal, original_phi);
    let sign = polarity_sign(model.polarity());
    let front = (sign * 0.5).mul_add(
        original_phi - phi,
        (sign * f64::from(integer(card, "tpg")?) * 0.5)
            .mul_add(nominal.gap - actual.gap, real(card, "vfbf")?),
    );
    let back = ((1.0 - sign) * 0.5).mul_add(phi - original_phi, real(card, "vfbb")?);
    let threshold = sign.mul_add(
        real(card, "gamma")?.mul_add(phi.sqrt(), model.electrostatics().eta() * phi),
        front,
    );
    Ok(Soi3Temperature {
        thermal_voltage: finite(actual.voltage, "thermal voltage")?,
        bandgap_ev: finite(actual.gap, "bandgap")?,
        transconductance: finite(real(card, "kp")? / mobility_scale, "kp temperature")?,
        surface_mobility: finite(real(card, "u0")? / mobility_scale, "u0 temperature")?,
        phi: finite(phi, "phi temperature")?,
        front_flat_band: finite(front, "front flat band temperature")?,
        back_flat_band: finite(back, "back flat band temperature")?,
        threshold: finite(threshold, "threshold temperature")?,
        junction: junction_temperature(model, instance, nominal, actual)?,
    })
}
