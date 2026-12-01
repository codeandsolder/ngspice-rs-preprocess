//! Native HiSIM-HV setup-stage node allocation, before size binning.
use super::{
    PreparedHiSimHvInstance, PreparedHiSimHvModel,
    instance::{instance_real, model_real},
    lookup_slot,
};
use crate::{ModelError, ModelVariant, ParameterScope, ParameterValue};

/// Whether a positional optional terminal was supplied and is electrically ground.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum HiSimHvOptionalTerminal {
    Absent,
    Ground,
    Connected,
}

/// A positional external terminal or an independent internal unknown.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum HiSimHvNode {
    Ground,
    External(u8),
    DrainPrime,
    SourcePrime,
    GatePrime,
    BodyPrime,
    DrainBody,
    SourceBody,
    Temperature,
    InversionCharge,
    BulkCharge,
}

/// Resolved native node aliases and hidden unknowns.
///
/// Required external
/// terminals are numbered D/G/S/B (0–3); optional terminals retain their
/// original positions even when the fifth terminal is the thermal contact.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct HiSimHvTopology {
    pub drain_prime: HiSimHvNode,
    pub source_prime: HiSimHvNode,
    pub gate_prime: HiSimHvNode,
    pub body_prime: HiSimHvNode,
    pub drain_body: HiSimHvNode,
    pub source_body: HiSimHvNode,
    pub substrate: Option<HiSimHvNode>,
    pub temperature: Option<HiSimHvNode>,
    pub nqs: Option<[HiSimHvNode; 2]>,
}

pub(super) fn model_integer(model: &PreparedHiSimHvModel, name: &str) -> Result<i32, ModelError> {
    let slot = lookup_slot(model.variant(), name)?;
    match model.get_slot(slot) {
        Some(ParameterValue::Integer(value)) => Ok(*value),
        _ => Err(ModelError::MissingDefaultDependency(slot)),
    }
}

pub(super) fn local_slot(
    instance: &PreparedHiSimHvInstance,
    name: &str,
) -> Result<u16, ModelError> {
    instance
        .variant()
        .parameter(ParameterScope::Instance, name)
        .map(|entry| entry.slot)
        .ok_or_else(|| ModelError::UnknownParameter(name.to_owned()))
}

fn local_integer(instance: &PreparedHiSimHvInstance, name: &str) -> Result<i32, ModelError> {
    let slot = local_slot(instance, name)?;
    match instance.parameters().get_slot(slot) {
        Some(ParameterValue::Integer(value)) => Ok(*value),
        _ => Err(ModelError::MissingDefaultDependency(slot)),
    }
}

/// Native setup uses unbinned model coefficients and occurrence geometry.
/// HV2 CORDRIFT unconditionally allocates a drain prime, but its source
/// prime uses sheet resistance only when conventional CORSRD is disabled.
pub(super) fn setup_series_prime_nodes(
    model: &PreparedHiSimHvModel,
    values: &[Option<ParameterValue>],
    drain_base: f64,
) -> Result<[bool; 2], ModelError> {
    let conventional = matches!(model_integer(model, "corsrd")?, 1 | 3);
    let hv2 = model.variant() == ModelVariant::HiSimHv2;
    let drift = hv2 && model_integer(model, "cordrift")? == 1;
    let real = |name| model_real(model, name);
    let local = |name| instance_real(values, model.variant(), name);
    let geometry = |first, second| -> Result<f64, ModelError> {
        Ok(
            (local(first)? * real("rdslp1")?).mul_add(1e6, real("rdict1")?)
                * (local(second)? * real("rdslp2")?).mul_add(1e6, real("rdict2")?),
        )
    };
    let sheet = real("rsh")?;
    let fingers = local("nf")?;
    let drain = (sheet * local("nrd")?).mul_add(
        fingers,
        (drain_base + real("rdvd")?) * geometry("ldrift1", "ldrift2")?,
    );
    let source_geometry = if !hv2 || conventional {
        geometry("ldrift1s", "ldrift2s")?
    } else {
        0.
    };
    let source = (sheet * local("nrs")?).mul_add(fingers, real("rs")? * source_geometry);
    if !drain.is_finite() || !source.is_finite() {
        return Err(ModelError::InvalidPhysicalParameter(
            "HiSIM-HV setup series resistance",
        ));
    }
    Ok([
        drift || (conventional && drain > 0.),
        (conventional || drift) && source > 0.,
    ])
}

const fn optional_node(terminal: HiSimHvOptionalTerminal, index: u8) -> Option<HiSimHvNode> {
    match terminal {
        HiSimHvOptionalTerminal::Absent => None,
        HiSimHvOptionalTerminal::Ground => Some(HiSimHvNode::Ground),
        HiSimHvOptionalTerminal::Connected => Some(HiSimHvNode::External(index)),
    }
}

pub(super) fn gate_body_nodes(
    model: &PreparedHiSimHvModel,
    instance: &PreparedHiSimHvInstance,
) -> Result<[bool; 2], ModelError> {
    Ok([
        local_integer(instance, "corg")? == 1 && model_real(model, "rshg")? > 0.,
        local_integer(instance, "corbnet")? == 1,
    ])
}

/// Resolve native setup topology using actual optional-terminal presence,
/// including a supplied ground terminal (which differs from an omitted one).
/// # Errors
/// Invalid model context, unsupported positional terminal combination, or
/// nonfinite setup geometry.
pub fn prepare_hisim_hv_topology(
    model: &PreparedHiSimHvModel,
    instance: &PreparedHiSimHvInstance,
    fifth: HiSimHvOptionalTerminal,
    sixth: HiSimHvOptionalTerminal,
) -> Result<HiSimHvTopology, ModelError> {
    model.validate_instance(instance)?;
    let [drain, source] = instance.material.series_prime_nodes;
    let [gate, body] = gate_body_nodes(model, instance)?;
    let mut substrate = optional_node(fifth, 4);
    let mut temperature = optional_node(sixth, 5);
    if substrate.is_none() && temperature.is_some() {
        return Err(ModelError::InvalidPhysicalParameter(
            "HiSIM-HV sixth terminal without fifth",
        ));
    }
    if local_integer(instance, "cosubnode")? == 0 && substrate.is_some() {
        if temperature.is_some() {
            return Err(ModelError::InvalidPhysicalParameter(
                "HiSIM-HV sixth terminal with COSUBNODE=0",
            ));
        }
        // HV1 keeps an explicitly grounded fifth substrate; HV2 reassigns it.
        if model.variant() == ModelVariant::HiSimHv2 || substrate != Some(HiSimHvNode::Ground) {
            temperature = substrate.take();
        }
    }
    if local_integer(instance, "coselfheat")? > 0 {
        if temperature.is_none() || temperature == Some(HiSimHvNode::Ground) {
            temperature = Some(HiSimHvNode::Temperature);
        }
    } else {
        temperature = None;
    }
    let body_node = HiSimHvNode::External(3);
    let nqs = (model_integer(model, "conqs")? != 0)
        .then_some([HiSimHvNode::InversionCharge, HiSimHvNode::BulkCharge]);
    Ok(HiSimHvTopology {
        drain_prime: if drain {
            HiSimHvNode::DrainPrime
        } else {
            HiSimHvNode::External(0)
        },
        source_prime: if source {
            HiSimHvNode::SourcePrime
        } else {
            HiSimHvNode::External(2)
        },
        gate_prime: if gate {
            HiSimHvNode::GatePrime
        } else {
            HiSimHvNode::External(1)
        },
        body_prime: if body {
            HiSimHvNode::BodyPrime
        } else {
            body_node
        },
        drain_body: if body {
            HiSimHvNode::DrainBody
        } else {
            body_node
        },
        source_body: if body {
            HiSimHvNode::SourceBody
        } else {
            body_node
        },
        substrate,
        temperature,
        nqs,
    })
}
