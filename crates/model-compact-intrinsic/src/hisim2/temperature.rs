//! Source-specific `HiSIM2` material and junction temperature coefficients.
//! Copyright (C) 2014 Hiroshima University & STARC; see package LICENSE.

use super::{
    HiSim2Geometry,
    instance::{occurrence_real, positive},
    real, slot,
};
use crate::{BoundParameters, ModelError};

// Preserve the reference model's material constants, rather than substituting
// newer CODATA values.
pub(super) const ELECTRON_CHARGE: f64 = 1.602_191_8e-19;
const BOLTZMANN: f64 = 1.380_622_6e-23;
pub(super) const INTRINSIC_CARRIER_REFERENCE: f64 = 1.04e16;
const JUNCTION_DENOMINATOR_FLOOR: f64 = 1e-50;

/// Temperature-scaled source or drain junction coefficients.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2JunctionTemperature {
    /// Main reverse saturation current, before instance multiplication, in amperes.
    pub saturation_a: f64,
    /// Secondary saturation current, before instance multiplication, in amperes.
    pub secondary_saturation_a: f64,
    /// Forward exponential-to-linear transition potential.
    pub forward_knee_v: f64,
    /// Exponential at the forward transition.
    pub forward_knee_exp: f64,
}

/// Prepared temperature-dependent material and junction coefficients.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2Temperature {
    /// Absolute occurrence temperature.
    pub kelvin: f64,
    /// Absolute nominal model-card temperature.
    pub nominal_kelvin: f64,
    /// Thermal voltage in volts.
    pub thermal_voltage_v: f64,
    /// Nominal thermal voltage in volts.
    pub nominal_thermal_voltage_v: f64,
    /// Nominal energy gap in electron-volts.
    pub nominal_bandgap_ev: f64,
    /// Temperature-dependent energy gap in electron-volts.
    pub bandgap_ev: f64,
    /// Square root of the temperature-dependent bandgap.
    pub sqrt_bandgap: f64,
    /// Gate tunneling energy to the one-half and three-halves powers.
    pub gate_tunneling_energy_powers: [f64; 2],
    /// Intrinsic carrier density in inverse cubic meters.
    pub intrinsic_carrier_density_m3: f64,
    /// Saturation velocity in meters per second.
    pub saturation_velocity_m_s: f64,
    /// Drain and source temperature-scaled junctions, respectively.
    pub junctions: [HiSim2JunctionTemperature; 2],
    /// Inverse ideality-scaled junction thermal voltage.
    pub junction_inverse_thermal_voltage: f64,
    /// Source CTEMP exponential multiplier.
    pub junction_temperature_factor: f64,
}

pub(super) fn binned(values: &[Option<f64>], name: &str) -> Result<f64, ModelError> {
    let index = slot(name)?;
    values
        .get(usize::from(index))
        .copied()
        .flatten()
        .ok_or(ModelError::MissingDefaultDependency(index))
}

struct Material {
    kelvin: f64,
    nominal: f64,
    beta: f64,
    nominal_beta: f64,
    nominal_gap: f64,
    gap: f64,
    tunneling: [f64; 2],
    carrier_density: f64,
}

impl Material {
    fn prepare(
        model: &BoundParameters,
        values: &[Option<f64>],
        kelvin: f64,
    ) -> Result<Self, ModelError> {
        let nominal = positive(real(model, "tnom")? + 273.15, "nominal temperature")?;
        let nominal_gap =
            nominal.mul_add(-1e-7_f64.mul_add(nominal, 90.25e-6), binned(values, "eg0")?);
        let gap = positive(
            (-binned(values, "bgtmp2")?).mul_add(
                kelvin.mul_add(kelvin, -(nominal * nominal)),
                (-binned(values, "bgtmp1")?).mul_add(kelvin - nominal, nominal_gap),
            ),
            "bandgap",
        )?;
        let inv = kelvin.recip();
        let nominal_inv = nominal.recip();
        let tunneling_gap = positive(
            real(model, "igtemp3")?.mul_add(
                inv.mul_add(inv, -(nominal_inv * nominal_inv)),
                real(model, "igtemp2")?
                    .mul_add(inv - nominal_inv, nominal_gap + real(model, "egig")?),
            ),
            "gate tunneling bandgap",
        )?;
        let beta = ELECTRON_CHARGE / (BOLTZMANN * kelvin);
        let nominal_beta = ELECTRON_CHARGE / (BOLTZMANN * nominal);
        let carrier_density = INTRINSIC_CARRIER_REFERENCE
            * (kelvin / nominal).powf(1.5)
            * (0.5 * nominal_gap)
                .mul_add(nominal_beta, -0.5 * gap * beta)
                .exp();
        let result = Self {
            kelvin,
            nominal,
            beta,
            nominal_beta,
            nominal_gap,
            gap,
            tunneling: [tunneling_gap.sqrt(), tunneling_gap * tunneling_gap.sqrt()],
            carrier_density,
        };
        positive(result.carrier_density, "intrinsic carrier density")?;
        Ok(result)
    }

    fn saturation_velocity(
        &self,
        model: &BoundParameters,
        values: &[Option<f64>],
        geometry: HiSim2Geometry,
    ) -> Result<f64, ModelError> {
        let length_um = geometry.gate_length_m * 1e6;
        let width_um = geometry.gate_width_per_finger_m * 1e6;
        let size_factor = (1. + real(model, "vover")? / length_um.powf(real(model, "voverp")?))
            * (1. + real(model, "vovers")? / (length_um * width_um).powf(real(model, "voversp")?));
        let ratio = self.kelvin / self.nominal;
        let denominator = binned(values, "vtmp")?.mul_add(
            ratio - 1.,
            (0.1 * ratio).mul_add(ratio, 0.4_f64.mul_add(ratio, 1.8)),
        );
        positive(
            size_factor * binned(values, "vmax")? / denominator,
            "saturation velocity",
        )
    }
}

fn junctions(
    model: &BoundParameters,
    occurrence: &BoundParameters,
    values: &[Option<f64>],
    material: &Material,
) -> Result<[HiSim2JunctionTemperature; 2], ModelError> {
    let ratio = material.kelvin / material.nominal;
    let activation = material
        .nominal_gap
        .mul_add(material.nominal_beta, -material.gap * material.beta);
    let ideality = positive(binned(values, "nj")?, "nj")?;
    let sidewall_ideality = positive(real(model, "njsw")?, "njsw")?;
    let density = binned(values, "js0")?;
    let sidewall_density = binned(values, "js0sw")?;
    let currents = |exponent: f64| {
        let common = exponent.mul_add(ratio.ln(), activation);
        [
            density * (common / ideality).exp(),
            sidewall_density * (common / sidewall_ideality).exp(),
        ]
    };
    let primary = currents(real(model, "xti")?);
    let secondary = currents(real(model, "xti2")?);
    let forward_scale = binned(values, "vdiffj")? * ratio * ratio;
    let thermal_voltage = ideality / material.beta;
    let terminal = |area_name, perimeter_name| -> Result<HiSim2JunctionTemperature, ModelError> {
        let area = occurrence_real(occurrence, area_name)?;
        let perimeter = occurrence_real(occurrence, perimeter_name)?;
        let saturation_a = area.mul_add(primary[0], perimeter * primary[1]);
        let secondary_saturation_a = area.mul_add(secondary[0], perimeter * secondary[1]);
        let forward_knee_v =
            thermal_voltage * (forward_scale / (saturation_a + JUNCTION_DENOMINATOR_FLOOR)).ln_1p();
        let forward_knee_exp = (forward_knee_v / thermal_voltage).exp();
        if [
            saturation_a,
            secondary_saturation_a,
            forward_knee_v,
            forward_knee_exp,
        ]
        .iter()
        .any(|value| !value.is_finite())
        {
            return Err(ModelError::InvalidPhysicalParameter(
                "junction temperature coefficients",
            ));
        }
        Ok(HiSim2JunctionTemperature {
            saturation_a,
            secondary_saturation_a,
            forward_knee_v,
            forward_knee_exp,
        })
    };
    Ok([terminal("ad", "pd")?, terminal("as", "ps")?])
}

pub(super) fn prepare_temperature(
    model: &BoundParameters,
    occurrence: &BoundParameters,
    geometry: HiSim2Geometry,
    values: &[Option<f64>],
    kelvin: f64,
) -> Result<HiSim2Temperature, ModelError> {
    let material = Material::prepare(model, values, kelvin)?;
    let junctions = junctions(model, occurrence, values, &material)?;
    let junction_temperature_factor =
        ((kelvin / material.nominal - 1.) * real(model, "ctemp")?).exp();
    positive(junction_temperature_factor, "junction temperature factor")?;
    Ok(HiSim2Temperature {
        kelvin,
        nominal_kelvin: material.nominal,
        thermal_voltage_v: material.beta.recip(),
        nominal_thermal_voltage_v: material.nominal_beta.recip(),
        nominal_bandgap_ev: material.nominal_gap,
        bandgap_ev: material.gap,
        sqrt_bandgap: material.gap.sqrt(),
        gate_tunneling_energy_powers: material.tunneling,
        intrinsic_carrier_density_m3: material.carrier_density,
        saturation_velocity_m_s: material.saturation_velocity(model, values, geometry)?,
        junctions,
        junction_inverse_thermal_voltage: material.beta / binned(values, "nj")?,
        junction_temperature_factor,
    })
}
