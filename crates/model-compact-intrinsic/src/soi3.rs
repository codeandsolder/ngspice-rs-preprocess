//! SOI3 (STAG v2.7) setup and nominal electrostatic preparation.
//! Derived from ngspice 47 soi3set.c and soi3temp.c, under the DERA terms
//! retained in the package LICENSE. This is not a complete physical kernel.

mod channel;
pub use channel::{
    PreparedSoi3Channel, Soi3ChannelBias, Soi3ChannelDifferential, Soi3ChannelPoint,
    Soi3IntrinsicCharge, prepare_soi3_channel,
};
mod device;
pub use device::{Soi3Artifact, Soi3DeviceInstance, Soi3DeviceKernel, soi3_artifacts};
mod instance;
mod junction;
pub use junction::{
    PreparedSoi3JunctionInstance, Soi3JunctionBias, Soi3JunctionDifferential, Soi3JunctionPoint,
    prepare_soi3_junction_batch,
};
mod temperature;
pub use instance::{
    PreparedSoi3Instance, Soi3CircuitDefaults, Soi3OverlapCapacitances, Soi3SeriesTerminal,
    Soi3ThermalStage, bind_soi3_instance, prepare_soi3_instance,
};
pub use temperature::{Soi3JunctionCapacitance, Soi3JunctionTemperature, Soi3Temperature};

use crate::{
    BoundParameters, ModelError, ModelVariant, MosPolarity, ParameterScope, ParameterType,
    ParameterValue,
};

const EPSILON_0: f64 = 8.854_214_871e-12;
const CHARGE: f64 = 1.602_176_620_8e-19;
const BOLTZMANN: f64 = 1.380_648_52e-23;
const INTRINSIC_SILICON_DENSITY: f64 = 1.45e16;
const MAX_EXPONENT: f64 = 709.0;
const CELSIUS_ZERO: f64 = 273.15;

/// Channel-length modulation law selected by the original given bits.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Soi3ChannelLengthModulation {
    /// Conventional lambda law.
    Lambda,
    /// Alternative LX/VP law with MEXP smoothing.
    LxVp,
}

/// Nominal oxide, film and interface capacitance densities in F/m².
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Soi3Electrostatics {
    /// Front oxide capacitance per area.
    pub front_oxide: f64,
    /// Back oxide capacitance per area.
    pub back_oxide: f64,
    /// Silicon film capacitance per area.
    pub body: f64,
    /// Front interface-state capacitance per area.
    pub front_interface: f64,
    /// Back interface-state capacitance per area.
    pub back_interface: f64,
}

impl Soi3Electrostatics {
    fn new(card: &BoundParameters) -> Result<Self, ModelError> {
        let oxide = 3.9 * EPSILON_0;
        let result = Self {
            front_oxide: oxide / positive(card, "tof")?,
            back_oxide: oxide / positive(card, "tob")?,
            body: 11.7 * EPSILON_0 / positive(card, "tb")?,
            front_interface: CHARGE * real(card, "nssf")? * 1.0e4,
            back_interface: CHARGE * real(card, "nssb")? * 1.0e4,
        };
        if ![
            result.front_oxide,
            result.back_oxide,
            result.body,
            result.front_interface,
            result.back_interface,
            result.eta(),
        ]
        .into_iter()
        .all(f64::is_finite)
        {
            return Err(ModelError::InvalidPhysicalParameter("electrostatics"));
        }
        Ok(result)
    }

    fn eta(self) -> f64 {
        1.0 + self.front_interface / self.front_oxide
    }
}

/// Immutable SOI3 nominal-model setup. Instance-temperature and physical
/// constitutive equations are separate stages.
#[derive(Clone, Debug, PartialEq)]
pub struct PreparedSoi3Model {
    parameters: BoundParameters,
    source_given: Box<[bool]>,
    polarity: MosPolarity,
    electrostatics: Soi3Electrostatics,
    modulation: Soi3ChannelLengthModulation,
}

impl PreparedSoi3Model {
    /// Resolved device polarity.
    #[must_use = "polarity selects the physical equations"]
    pub const fn polarity(&self) -> MosPolarity {
        self.polarity
    }

    /// Source-derived model values after nominal temperature preprocessing.
    #[must_use = "the prepared model supplies the numerical parameters"]
    pub const fn parameters(&self) -> &BoundParameters {
        &self.parameters
    }

    /// Whether a model input was explicitly provided before defaulting.
    #[must_use = "the original given bit affects instance preparation"]
    pub fn explicitly_given(&self, slot: u16) -> bool {
        self.source_given
            .get(usize::from(slot))
            .is_some_and(|given| *given)
    }

    /// Oxide, body and interface-state capacitance densities.
    #[must_use = "the electrostatic coefficients are physical model inputs"]
    pub const fn electrostatics(&self) -> Soi3Electrostatics {
        self.electrostatics
    }

    /// Selected channel-length modulation law.
    #[must_use = "the law selects the physical equations"]
    pub const fn channel_length_modulation(&self) -> Soi3ChannelLengthModulation {
        self.modulation
    }
}

fn slot(card: &BoundParameters, name: &str) -> Result<u16, ModelError> {
    ModelVariant::Soi3
        .parameter(card.scope(), name)
        .map(|spec| spec.slot)
        .ok_or_else(|| ModelError::UnknownParameter(name.to_owned()))
}

fn real(card: &BoundParameters, name: &str) -> Result<f64, ModelError> {
    let index = slot(card, name)?;
    match card.get_slot(index) {
        Some(ParameterValue::Real(value)) => Ok(*value),
        _ => Err(ModelError::MissingDefaultDependency(index)),
    }
}

fn positive(card: &BoundParameters, name: &'static str) -> Result<f64, ModelError> {
    let value = real(card, name)?;
    if value > 0.0 && value.is_finite() {
        Ok(value)
    } else {
        Err(ModelError::InvalidPhysicalParameter(name))
    }
}

fn integer(card: &BoundParameters, name: &str) -> Result<i32, ModelError> {
    let index = slot(card, name)?;
    match card.get_slot(index) {
        Some(ParameterValue::Integer(value)) => Ok(*value),
        _ => Err(ModelError::MissingDefaultDependency(index)),
    }
}

fn given(card: &BoundParameters, name: &str) -> Result<bool, ModelError> {
    Ok(card.get_slot(slot(card, name)?).is_some())
}

fn flag(card: &BoundParameters, name: &str) -> Result<bool, ModelError> {
    Ok(matches!(
        card.get_slot(slot(card, name)?),
        Some(ParameterValue::Flag(true))
    ))
}

fn set(card: &mut BoundParameters, name: &str, value: ParameterValue) -> Result<(), ModelError> {
    let index = slot(card, name)?;
    if !value.finite() {
        return Err(ModelError::NonFinite(name.to_owned()));
    }
    card.values[usize::from(index)] = Some(value);
    Ok(())
}

fn set_real(card: &mut BoundParameters, name: &str, value: f64) -> Result<(), ModelError> {
    set(card, name, ParameterValue::Real(value))
}

// Source defaults, followed by the remaining zero-initialized C fields.
// Leave occurrence-temperature CHID/CHID1 unbound here.
fn fill_setup_defaults(card: &mut BoundParameters) -> Result<(), ModelError> {
    for (name, value) in [
        ("af", 1.0),
        ("beta0", 1.92e6),
        ("betaexp", 2.0),
        ("csf", 0.5),
        ("dsi", 2330.0),
        ("eta", 1.0),
        ("etad", 1.0),
        ("etad1", 1.0),
        ("fc", 0.5),
        ("js", 1.0e-10),
        ("k", 1.5),
        ("kox", 1.4),
        ("kp", 2.0e-5),
        ("mj", 0.5),
        ("nplus", 1.0e20),
        ("pb", 0.8),
        ("shsi", 700.0),
    ] {
        if !given(card, name)? {
            set_real(card, name, value)?;
        }
    }
    if !given(card, "dvt")? {
        set(card, "dvt", ParameterValue::Integer(1))?;
    }
    for spec in ModelVariant::Soi3.parameters(ParameterScope::Model) {
        if card.get_slot(spec.slot).is_some() || matches!(spec.name, "chid" | "chid1") {
            continue;
        }
        let value = match spec.kind {
            ParameterType::Real => ParameterValue::Real(0.0),
            ParameterType::Integer => ParameterValue::Integer(0),
            _ => continue,
        };
        card.values[usize::from(spec.slot)] = Some(value);
    }
    // Explicit zero ideality factors have the same default as absent inputs.
    for name in ["etad", "etad1"] {
        if real(card, name)? == 0.0 {
            set_real(card, name, 1.0)?;
        }
    }
    Ok(())
}

const fn polarity_sign(polarity: MosPolarity) -> f64 {
    match polarity {
        MosPolarity::Nmos => 1.0,
        MosPolarity::Pmos => -1.0,
    }
}

fn bandgap(temperature: f64) -> f64 {
    1.16 - 7.02e-4 * temperature * temperature / (temperature + 1108.0)
}

fn modulation(
    source: &BoundParameters,
    card: &BoundParameters,
) -> Result<Soi3ChannelLengthModulation, ModelError> {
    if given(source, "lx")?
        && real(card, "lx")? != 0.0
        && !given(source, "lambda")?
        && real(card, "vp")? != 0.0
        && real(card, "mexp")? > 0.0
    {
        Ok(Soi3ChannelLengthModulation::LxVp)
    } else {
        Ok(Soi3ChannelLengthModulation::Lambda)
    }
}

fn extracted_threshold(
    card: &mut BoundParameters,
    sign: f64,
    eta: f64,
    thermal_voltage: f64,
) -> Result<(), ModelError> {
    let delta = real(card, "delta0")?.max(0.0);
    let drain = real(card, "vdex")?.abs();
    set_real(card, "delta0", delta)?;
    set_real(card, "vdex", drain)?;
    let phi = real(card, "phi")?;
    let exponential = (delta * phi / (2.0 * thermal_voltage))
        .min(MAX_EXPONENT)
        .exp();
    let surface = (2.0 + delta) * phi / 2.0 + drain / 2.0;
    let body = real(card, "gamma")?.mul_add(
        thermal_voltage.mul_add(exponential, surface).sqrt(),
        eta * surface,
    );
    let flat_band = sign.mul_add(-body, real(card, "vtex")?);
    set_real(card, "vfbf", flat_band)
}

fn standard_threshold(card: &mut BoundParameters, sign: f64, eta: f64) -> Result<(), ModelError> {
    let phi = real(card, "phi")?;
    let body = real(card, "gamma")?.mul_add(phi.sqrt(), eta * phi);
    let flat_band = sign.mul_add(-body, real(card, "vto")?);
    set_real(card, "vfbf", flat_band)
}

fn front_flat_band(
    source: &BoundParameters,
    card: &mut BoundParameters,
    capacitance: f64,
    sign: f64,
    temperature: f64,
) -> Result<(), ModelError> {
    if given(source, "vfbf")? {
        return Ok(());
    }
    if !given(source, "tpg")? {
        set(card, "tpg", ParameterValue::Integer(1))?;
    }
    let gap = bandgap(temperature);
    let phi = real(card, "phi")?;
    let gate_type = f64::from(integer(card, "tpg")?);
    let midgap_work_function = 0.5_f64.mul_add(gap, 3.25);
    let silicon_work_function = (sign * 0.5).mul_add(phi, midgap_work_function);
    let gate_work_function = if gate_type == 0.0 {
        3.2
    } else {
        (sign * gate_type * 0.5).mul_add(-gap, midgap_work_function)
    };
    let flat_band = gate_work_function
        - silicon_work_function
        - real(card, "nqff")? * 1.0e4 * CHARGE / capacitance;
    set_real(card, "vfbf", flat_band)
}

fn doping_defaults(
    source: &BoundParameters,
    card: &mut BoundParameters,
    electrostatics: Soi3Electrostatics,
    sign: f64,
    temperature: f64,
) -> Result<(), ModelError> {
    let concentration = real(card, "nsub")? * 1.0e6;
    if !concentration.is_finite() || concentration <= INTRINSIC_SILICON_DENSITY {
        return Err(ModelError::InvalidPhysicalParameter("nsub"));
    }
    if !given(source, "phi")? {
        let phi = 2.0
            * (BOLTZMANN / CHARGE)
            * temperature
            * (concentration / INTRINSIC_SILICON_DENSITY).ln();
        set_real(card, "phi", phi.max(0.1))?;
    }
    front_flat_band(source, card, electrostatics.front_oxide, sign, temperature)?;
    if !given(source, "vfbb")? {
        let fixed_charge = real(card, "nqfb")? * 1.0e4 * CHARGE / electrostatics.back_oxide;
        let back = ((1.0 - sign) * 0.5).mul_add(real(card, "phi")?, -fixed_charge);
        set_real(card, "vfbb", back)?;
    }
    let body_factor = (2.0 * 11.7 * EPSILON_0 * CHARGE * concentration).sqrt();
    for (name, capacitance) in [
        ("gamma", electrostatics.front_oxide),
        ("gammab", electrostatics.back_oxide),
    ] {
        if !given(source, name)? {
            set_real(card, name, body_factor / capacitance)?;
        }
    }
    Ok(())
}

fn prepare_electrostatics(
    source: &BoundParameters,
    card: &mut BoundParameters,
    electrostatics: Soi3Electrostatics,
    sign: f64,
    temperature: f64,
) -> Result<(), ModelError> {
    if !given(source, "kp")? {
        if !given(source, "u0")? {
            set_real(card, "u0", 600.0)?;
        }
        let kp = real(card, "u0")? * electrostatics.front_oxide * 1.0e-4;
        set_real(card, "kp", kp)?;
    }
    let doping_given = given(source, "nsub")?;
    if doping_given {
        doping_defaults(source, card, electrostatics, sign, temperature)?;
    }
    if real(card, "phi")? < 0.0 {
        return Err(ModelError::InvalidPhysicalParameter("phi"));
    }
    let threshold_given = given(source, "vto")?;
    if !threshold_given && given(source, "vtex")? {
        extracted_threshold(
            card,
            sign,
            electrostatics.eta(),
            temperature * (BOLTZMANN / CHARGE),
        )?;
    } else if threshold_given || !doping_given {
        standard_threshold(card, sign, electrostatics.eta())?;
    }
    Ok(())
}

/// Prepare a level-60 SOI3 model using STAG's source-order defaults and
/// nominal electrostatic laws.
///
/// Model-card TNOM is Celsius, the caller's
/// nominal temperature is Kelvin. CHID/CHID1 are left unbound when absent
/// because their C defaults depend on the occurrence's ambient temperature.
///
/// # Errors
/// Returns an error for wrong scope, conflicting polarity, invalid film
/// thickness, nominal temperature, substrate concentration or derived values.
pub fn prepare_soi3_model(
    source: &BoundParameters,
    nominal_temperature_kelvin: f64,
) -> Result<PreparedSoi3Model, ModelError> {
    if source.variant() != ModelVariant::Soi3 || source.scope() != ParameterScope::Model {
        return Err(ModelError::WrongModelScope);
    }
    if flag(source, "nsoi")? && flag(source, "psoi")? {
        return Err(ModelError::ConflictingPolarity);
    }
    let polarity = if flag(source, "psoi")? {
        MosPolarity::Pmos
    } else {
        MosPolarity::Nmos
    };
    let temperature = if given(source, "tnom")? {
        real(source, "tnom")? + CELSIUS_ZERO
    } else {
        nominal_temperature_kelvin
    };
    if !temperature.is_finite() || temperature <= 0.0 {
        return Err(ModelError::InvalidNominalTemperature);
    }
    let mut parameters = source.clone();
    fill_setup_defaults(&mut parameters)?;
    set_real(&mut parameters, "tnom", temperature)?;
    let electrostatics = Soi3Electrostatics::new(&parameters)?;
    prepare_electrostatics(
        source,
        &mut parameters,
        electrostatics,
        polarity_sign(polarity),
        temperature,
    )?;
    Ok(PreparedSoi3Model {
        modulation: modulation(source, &parameters)?,
        source_given: source.values.iter().map(Option::is_some).collect(),
        parameters,
        polarity,
        electrostatics,
    })
}
