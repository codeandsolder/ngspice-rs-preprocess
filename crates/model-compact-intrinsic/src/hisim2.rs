//! `HiSIM` 2.8.0 model-card setup, distinct from HiSIM-HV.
//! Copyright (C) 2014 Hiroshima University & STARC; see package LICENSE.

mod additional_charge;
mod bias;
mod nqs;
mod overlap;
pub use bias::{
    HiSim2BiasPreparation, HiSim2BodyBiasRegion, HiSim2ConfinedBodyBias, HiSim2SymmetryAddition,
};
pub use nqs::{HISIM2_NQS_STATE_SCALE, HiSim2NqsPoint, HiSim2NqsSample};
mod channel;
pub use channel::{
    HiSim2ChannelPreparation, HiSim2DepletionMode, HiSim2Doping, HiSim2Electrostatics,
    HiSim2Mobility,
};
mod channel_charge;
pub use channel_charge::{HiSim2ChannelCharge, HiSim2ChannelChargeInput, HiSim2ChannelChargePoint};
mod channel_solution;
pub use channel_solution::{
    HiSim2ChannelInput, HiSim2ChannelSolution, HiSim2EnhancementChannel,
    HiSim2IntrinsicChannelPoint, HiSim2Orientation, HiSim2SeriesMode,
};
mod conduction;
pub use conduction::{HiSim2Conduction, HiSim2ConductionInput, HiSim2ConductionPoint};
mod coupled;
pub use coupled::{HiSim2Enhancement, HiSim2EnhancementInput, HiSim2EnhancementPoint};
mod electrostatic;
pub use electrostatic::{HiSim2BiasDifferential, HiSim2GateElectrostatics, HiSim2GatePoint};
mod impact;
pub use impact::{HiSim2ImpactInput, HiSim2ImpactIonization, HiSim2ImpactPoint};
mod instance;
mod junction;
pub use junction::{HiSim2Junction, HiSim2JunctionDifferential, HiSim2JunctionPoint};
mod leakage;
pub use leakage::{HiSim2Leakage, HiSim2LeakageInput, HiSim2LeakagePoint};
mod poisson;
pub use poisson::{
    HiSim2ChannelPoisson, HiSim2PoissonInput, HiSim2SurfacePoint, HiSim2SurfaceZone,
};
mod post_gate;
pub use post_gate::{
    HiSim2DrainInput, HiSim2DrainPoint, HiSim2EffectiveDrain, HiSim2PolyDepletion,
};
mod rules;
mod sti;
pub use sti::{HiSim2Sti, HiSim2StiInput, HiSim2StiPoint};
mod temperature;
mod terminal_core;
pub use terminal_core::{HiSim2CorePoint, HiSim2EnhancementCore};
mod terminal_charge;
pub use terminal_charge::HiSim2IntrinsicChargePoint;
mod threshold;
mod transport;
pub use instance::{
    HiSim2Geometry, HiSim2Resistance, PreparedHiSim2Instance, prepare_hisim2_instance,
};
pub use temperature::{HiSim2JunctionTemperature, HiSim2Temperature};
pub use threshold::{HiSim2Threshold, HiSim2ThresholdInput, HiSim2ThresholdPoint};
pub use transport::HiSim2TransportPreparation;

use crate::{
    BoundParameters, ModelError, ModelVariant, MosPolarity, ParameterScope, ParameterValue,
};

/// Constitutive value and independent-coordinate partial derivatives.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSim2CoordinateDifferential<const N: usize> {
    /// Physical value in the units of the containing field.
    pub value: f64,
    /// Partial derivatives in the coordinate order of the associated law.
    pub partials: [f64; N],
}

impl<const N: usize> From<crate::differential::Jet<f64, N>> for HiSim2CoordinateDifferential<N> {
    fn from(value: crate::differential::Jet<f64, N>) -> Self {
        Self {
            value: value.value,
            partials: value.gradient,
        }
    }
}

/// Prepared source-unit `HiSIM2` model-card parameters, before size binning.
#[derive(Clone, Debug, PartialEq)]
pub struct PreparedHiSim2Model {
    parameters: BoundParameters,
    polarity: MosPolarity,
    given: Box<[bool]>,
}

impl PreparedHiSim2Model {
    /// Resolved MOSFET polarity.
    #[must_use = "polarity determines the device equations"]
    pub const fn polarity(&self) -> MosPolarity {
        self.polarity
    }

    /// Model parameters in native card units, including TNOM in Celsius.
    #[must_use = "the parameter block supplies later physical preparation"]
    pub const fn parameters(&self) -> &BoundParameters {
        &self.parameters
    }

    /// Whether a canonical parameter was explicitly present on the model card.
    #[must_use = "given bits control later source-dependent preparation"]
    pub fn explicitly_given(&self, slot: u16) -> bool {
        self.given.get(usize::from(slot)).copied().unwrap_or(false)
    }
}

fn slot(name: &str) -> Result<u16, ModelError> {
    ModelVariant::HiSim2
        .parameter(ParameterScope::Model, name)
        .map(|spec| spec.slot)
        .ok_or_else(|| ModelError::UnknownParameter(name.to_owned()))
}

fn integer(parameters: &BoundParameters, name: &str) -> Result<i32, ModelError> {
    let index = slot(name)?;
    match parameters.get_slot(index) {
        Some(ParameterValue::Integer(value)) => Ok(*value),
        _ => Err(ModelError::MissingDefaultDependency(index)),
    }
}

fn real(parameters: &BoundParameters, name: &str) -> Result<f64, ModelError> {
    let index = slot(name)?;
    match parameters.get_slot(index) {
        Some(ParameterValue::Real(value)) => Ok(*value),
        _ => Err(ModelError::MissingDefaultDependency(index)),
    }
}

fn flag(parameters: &BoundParameters, name: &str) -> Result<bool, ModelError> {
    let index = slot(name)?;
    match parameters.get_slot(index) {
        Some(ParameterValue::Flag(value)) => Ok(*value),
        None => Ok(false),
        _ => Err(ModelError::MissingDefaultDependency(index)),
    }
}

fn assign(
    parameters: &mut BoundParameters,
    name: &str,
    value: ParameterValue,
) -> Result<(), ModelError> {
    parameters.values[usize::from(slot(name)?)] = Some(value);
    Ok(())
}

fn default(
    source: &BoundParameters,
    parameters: &mut BoundParameters,
    name: &str,
    value: ParameterValue,
) -> Result<(), ModelError> {
    let index = slot(name)?;
    if source.get_slot(index).is_none() {
        parameters.values[usize::from(index)] = Some(value);
    }
    Ok(())
}

fn apply_depletion(
    source: &BoundParameters,
    parameters: &mut BoundParameters,
) -> Result<(), ModelError> {
    for name in ["corecip", "copprv", "coisti", "cothrml", "coign"] {
        assign(parameters, name, ParameterValue::Integer(0))?;
    }
    if integer(parameters, "corsrd")? == 1 {
        assign(parameters, "corsrd", ParameterValue::Integer(-1))?;
    }
    for (name, value) in [
        ("vfbc", 0.2),
        ("nsubc", 5e16),
        ("lp", 0.0),
        ("nsubp", 1e17),
        ("muesr1", 5e15),
    ] {
        default(source, parameters, name, ParameterValue::Real(value))?;
    }
    clamp(parameters, "ndepm", 5e15, 2e17)?;
    clamp(parameters, "tndep", 1e-7, 1e-6)?;
    Ok(())
}

fn clamp(
    parameters: &mut BoundParameters,
    name: &str,
    min: f64,
    max: f64,
) -> Result<(), ModelError> {
    let value = real(parameters, name)?.clamp(min, max);
    assign(parameters, name, ParameterValue::Real(value))
}

fn apply_setup(
    source: &BoundParameters,
    parameters: &mut BoundParameters,
    polarity: MosPolarity,
) -> Result<(), ModelError> {
    for name in ["codep", "coddlt", "corbnet"] {
        let value = integer(parameters, name)?;
        if !(0..=1).contains(&value) {
            return Err(ModelError::InvalidSelector {
                name: name.to_owned(),
                value,
            });
        }
    }
    let (bb, mobility, vgsmin) = match polarity {
        MosPolarity::Nmos => (2.0, 25e3, -5.0),
        MosPolarity::Pmos => (1.0, 9e3, 5.0),
    };
    let (slope, intercept) = if integer(parameters, "coddlt")? == 0 {
        (0.0, 10.0)
    } else {
        (10.0, 0.0)
    };
    for (name, value) in [
        ("bb", bb),
        ("mueph1", mobility),
        ("vgsmin", vgsmin),
        ("ddltslp", slope),
        ("ddltict", intercept),
    ] {
        default(source, parameters, name, ParameterValue::Real(value))?;
    }
    if integer(parameters, "codep")? != 0 {
        apply_depletion(source, parameters)?;
    }
    if integer(parameters, "corecip")? != 0 {
        for name in [
            "sc2", "lsc2", "wsc2", "psc2", "scp2", "lscp2", "wscp2", "pscp2", "sc4", "lsc4",
            "wsc4", "psc4",
        ] {
            assign(parameters, name, ParameterValue::Real(0.0))?;
        }
        assign(parameters, "coqy", ParameterValue::Integer(0))?;
    }
    // HSM2setup checks the two pocket profile parameters after binning.
    // Neither parameter participates in the size-binning pass.
    clamp(parameters, "nsubpfac", 0.2, 1.0)?;
    clamp(parameters, "nsubpdlt", 1e-50, 0.1)?;
    if real(parameters, "tox")? <= 0.0 {
        return Err(ModelError::InvalidPhysicalParameter("tox"));
    }
    if real(parameters, "tnom")? <= -273.15 {
        return Err(ModelError::InvalidNominalTemperature);
    }
    Ok(())
}

/// Prepare level-68 model-card defaults using the `HiSIM` 2.8.0 setup rules.
///
/// Explicit model values take precedence except for source-defined resets,
/// including depletion-mode restrictions, reciprocal-model coefficients and
/// clamped pocket profile parameters. Unlike the native executable's warning
/// and reset for unsupported versions and invalid selectors, this typed API
/// rejects them rather than silently selecting a different model.
///
/// # Errors
/// Wrong source family/scope, conflicting polarity, unsupported version/level,
/// invalid selectors, or physically invalid oxide/nominal temperature.
pub fn prepare_hisim2_model(source: &BoundParameters) -> Result<PreparedHiSim2Model, ModelError> {
    if source.variant() != ModelVariant::HiSim2 || source.scope() != ParameterScope::Model {
        return Err(ModelError::WrongModelScope);
    }
    let pmos = flag(source, "pmos")?;
    if pmos && flag(source, "nmos")? {
        return Err(ModelError::ConflictingPolarity);
    }
    let polarity = if pmos {
        MosPolarity::Pmos
    } else {
        MosPolarity::Nmos
    };
    if let Some(ParameterValue::Integer(level)) = source.get_slot(slot("level")?)
        && *level != 68
    {
        return Err(ModelError::UnknownLevel(*level));
    }
    if let Some(ParameterValue::Integer(version)) = source.get_slot(slot("version")?)
        && *version != 280
    {
        return Err(ModelError::UnknownHiSim2Version(*version));
    }
    let mut parameters = source.clone();
    for (index, value) in rules::DEFAULTS {
        let target = &mut parameters.values[usize::from(*index)];
        if target.is_none() {
            *target = Some(value.clone());
        }
    }
    default(
        source,
        &mut parameters,
        "level",
        ParameterValue::Integer(68),
    )?;
    default(source, &mut parameters, "show", ParameterValue::Integer(0))?;
    default(
        source,
        &mut parameters,
        "version",
        ParameterValue::Integer(280),
    )?;
    assign(&mut parameters, "noise", ParameterValue::Integer(1))?;
    apply_setup(source, &mut parameters, polarity)?;
    Ok(PreparedHiSim2Model {
        parameters,
        polarity,
        given: source.values.iter().map(Option::is_some).collect(),
    })
}
