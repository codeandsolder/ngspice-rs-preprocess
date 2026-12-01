//! Native constant gate and body-network conductances.
use super::{
    PreparedHiSimHvInstance, PreparedHiSimHvModel,
    instance::model_real,
    instance_real_at,
    topology::{gate_body_nodes, local_slot, model_integer},
};
use crate::ModelError;

/// Body-prime conductances to the external body and the two junction bodies.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSimHvBodyConductances {
    pub contact_siemens: f64,
    pub drain_siemens: f64,
    pub source_siemens: f64,
}

/// Conductances for allocated gate and body-network branches.
///
/// Absent branches are node aliases. A present zero conductance preserves
/// native load gating of an allocated but disconnected branch. The native
/// HiSIM-HV noise routines contain no separate gate/body resistor sources.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HiSimHvGateBodyConductances {
    pub gate_siemens: Option<f64>,
    pub body: Option<HiSimHvBodyConductances>,
}

const fn finite(value: f64) -> Result<f64, ModelError> {
    if value.is_finite() {
        Ok(value)
    } else {
        Err(ModelError::InvalidPhysicalParameter(
            "HiSIM-HV gate/body conductance",
        ))
    }
}

fn gate_conductance(
    model: &PreparedHiSimHvModel,
    instance: &PreparedHiSimHvInstance,
    multiplicity: f64,
) -> Result<f64, ModelError> {
    if model_integer(model, "corg")? <= 0 {
        return Ok(0.);
    }
    let local = |name| instance_real_at(instance, local_slot(instance, name)?);
    let contacts = local("ngcon")?;
    let width = instance.effective_geometry().channel_width_per_finger_m;
    let length = instance.geometry().gate_length_m - local("xgl")?;
    let resistance = finite(
        model_real(model, "rshg")? * (local("xgw")? + width / (3. * contacts))
            / (contacts * length * local("nf")?),
    )?;
    finite(if resistance > 1e-3 {
        multiplicity / resistance
    } else {
        multiplicity * 1e3
    })
}

fn body_conductance(
    resistance: f64,
    floor: f64,
    multiplicity: f64,
    enabled: bool,
) -> Result<f64, ModelError> {
    // The setup allocates the three nodes from the instance flag, while the
    // load routine uses the model flag and excludes nonpositive resistance.
    finite(if !enabled || resistance <= 0. {
        0.
    } else if resistance < 1e-3 {
        multiplicity * 1e3
    } else {
        multiplicity * (floor + resistance.recip())
    })
}

/// Prepare the native linear gate and three body-resistance branches.
/// # Errors
/// Invalid context or unrepresentable physical conductance.
pub fn prepare_hisim_hv_gate_body(
    model: &PreparedHiSimHvModel,
    instance: &PreparedHiSimHvInstance,
) -> Result<HiSimHvGateBodyConductances, ModelError> {
    model.validate_instance(instance)?;
    let [gate, body] = gate_body_nodes(model, instance)?;
    let local = |name| instance_real_at(instance, local_slot(instance, name)?);
    let multiplicity = local("m")?;
    let gate_siemens = if gate {
        Some(gate_conductance(model, instance, multiplicity)?)
    } else {
        None
    };
    let body = if body {
        let enabled = model_integer(model, "corbnet")? == 1;
        let floor = model_real(model, "gbmin")?;
        let conductance = |name| body_conductance(local(name)?, floor, multiplicity, enabled);
        Some(HiSimHvBodyConductances {
            contact_siemens: conductance("rbpb")?,
            drain_siemens: conductance("rbpd")?,
            source_siemens: conductance("rbps")?,
        })
    } else {
        None
    };
    Ok(HiSimHvGateBodyConductances { gate_siemens, body })
}
