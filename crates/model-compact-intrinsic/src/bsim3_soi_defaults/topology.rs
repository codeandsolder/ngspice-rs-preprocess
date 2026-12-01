//! Topology selected by native BSIM3SOI setup and source positional binding.
//! Copyright 1990, 1999 Regents of the University of California; see package LICENSE.
use super::{
    Bsim3SoiOccurrenceGeometry, PreparedBsim3SoiModel,
    geometry::{real, slot},
};
use crate::{BoundParameters, ModelError, ModelVariant, ParameterValue};

/// An internal physical coordinate allocated by BSIM3SOI setup.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Bsim3SoiInternalNode {
    /// Drain after its external series resistance.
    DrainPrime,
    /// Source after its external series resistance.
    SourcePrime,
    /// Internal silicon body.
    Body,
    /// Temperature rise.
    Thermal,
}

/// Binding of a physical coordinate to the source occurrence or an internal node.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Bsim3SoiNode {
    /// Circuit reference (not an omitted external node).
    Ground,
    /// Zero-based position in the original MOS terminal list.
    External(usize),
    /// A unique occurrence-local physical coordinate.
    Internal(Bsim3SoiInternalNode),
}

/// Native body connectivity, distinct between FD and DD/PD.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Bsim3SoiBodyMode {
    /// FD has no explicit body equation when its body terminal is omitted.
    Absent,
    /// DD/PD solve an internal floating body equation.
    Floating,
    /// Body directly tied to an external terminal.
    IdealTie,
    /// Body-contact resistance connects body and contact coordinates.
    ResistiveTie,
}

/// Fully resolved source-order physical topology, prior to terminal stamping.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct Bsim3SoiTopology {
    /// Number of source-card terminals (four through seven).
    pub terminal_count: usize,
    /// Drain prime coordinate.
    pub drain_prime: Bsim3SoiNode,
    /// Source prime coordinate.
    pub source_prime: Bsim3SoiNode,
    /// Body coordinate.
    pub body: Bsim3SoiNode,
    /// Body mode, including whether the body equation exists.
    pub body_mode: Bsim3SoiBodyMode,
    /// Active contact node, only present for a resistive body tie.
    pub body_contact: Option<Bsim3SoiNode>,
    /// Active thermal coordinate; absent if self-heating is disabled.
    pub thermal: Option<Bsim3SoiNode>,
    /// Native PD setup assigns RBODY=1 for explicit body/contact and zero
    /// model body/sheet resistance. The override is local to the occurrence.
    pub body_resistance_defaulted: bool,
    debug_outputs: &'static [&'static str],
}

impl Bsim3SoiTopology {
    /// Physical internal nodes in native allocation order.
    pub fn internal_nodes(self) -> impl Iterator<Item = Bsim3SoiInternalNode> {
        [
            Some(self.drain_prime),
            Some(self.source_prime),
            Some(self.body),
            self.thermal,
        ]
        .into_iter()
        .flatten()
        .filter_map(|node| match node {
            Bsim3SoiNode::Internal(role) => Some(role),
            _ => None,
        })
    }

    /// Native diagnostic coordinates in allocation order, distinct from physical nodes.
    #[must_use = "debug outputs require separate observation bindings"]
    pub const fn debug_outputs(&self) -> &'static [&'static str] {
        self.debug_outputs
    }
}

// Native C setup suffixes, not physical coordinates. DD and FD allocate
// identical debug lists, independently of their body topology.
const FD_DD_DEBUG: &[&str] = &[
    "Vbs", "Ids", "Ic", "Ibs", "Ibd", "Iii", "Igidl", "Itun", "Ibp", "Abeff", "Vbs0eff", "Vbseff",
    "Xc", "Cbb", "Cbd", "Cbg", "Qbody", "Qbf", "Qjs", "Qjd", "Gm", "Gmbs", "Gds", "Gme",
    "Vbs0teff", "Vth", "Vgsteff", "Xcsat", "Qac0", "Qsub0", "Qsubs1", "Qsubs2", "Qsub", "Qdrn",
    "Qgate", "Vdscv", "Vcscv", "Cbe", "Dum1", "Dum2", "Dum3", "Dum4", "Dum5",
];
const PD_DEBUG: &[&str] = &[
    "Vbs", "Ids", "Ic", "Ibs", "Ibd", "Iii", "Ig", "Gigg", "Gigd", "Gigb", "Igidl", "Itun", "Ibp",
    "Cbb", "Cbd", "Cbg", "Qbf", "Qjs", "Qjd",
];

fn integer(p: &BoundParameters, name: &str) -> Result<i32, ModelError> {
    let index = slot(p, name)?;
    match p.get_slot(index) {
        Some(ParameterValue::Integer(value)) => Ok(*value),
        _ => Err(ModelError::MissingDefaultDependency(index)),
    }
}

struct Body {
    mode: Bsim3SoiBodyMode,
    node: Bsim3SoiNode,
    contact: Option<Bsim3SoiNode>,
    defaulted: bool,
}

const fn body(variant: ModelVariant, count: usize, resistive: bool) -> Body {
    // INP2M and CKTbindNode write the original struct's contiguous node
    // positions D/G/S/E/Bext/Text/Pext. PD setup tests Pext for floating
    // body, despite comments describing a different positional convention.
    let internal = Bsim3SoiNode::Internal(Bsim3SoiInternalNode::Body);
    let ext_body = Bsim3SoiNode::External(4);
    let ext_contact = Bsim3SoiNode::External(6);
    match variant {
        ModelVariant::Bsim3SoiPd if count == 7 => Body {
            mode: Bsim3SoiBodyMode::ResistiveTie,
            node: ext_body,
            contact: Some(ext_contact),
            defaulted: !resistive,
        },
        ModelVariant::Bsim3SoiPd => Body {
            mode: Bsim3SoiBodyMode::Floating,
            node: internal,
            contact: None,
            defaulted: false,
        },
        ModelVariant::Bsim3SoiFd if count == 4 => Body {
            mode: Bsim3SoiBodyMode::Absent,
            node: Bsim3SoiNode::Ground,
            contact: None,
            defaulted: false,
        },
        _ if count == 4 => Body {
            mode: Bsim3SoiBodyMode::Floating,
            node: internal,
            contact: None,
            defaulted: false,
        },
        _ if resistive => Body {
            mode: Bsim3SoiBodyMode::ResistiveTie,
            node: internal,
            contact: Some(ext_body),
            defaulted: false,
        },
        _ => Body {
            mode: Bsim3SoiBodyMode::IdealTie,
            node: ext_body,
            contact: None,
            defaulted: false,
        },
    }
}

pub(super) fn prepare(
    source: &PreparedBsim3SoiModel,
    geometry: &Bsim3SoiOccurrenceGeometry,
    count: usize,
) -> Result<Bsim3SoiTopology, ModelError> {
    if !(4..=7).contains(&count) {
        return Err(ModelError::InvalidTerminalCount(count));
    }
    let model = source.parameters();
    let instance = geometry.parameters();
    let variant = model.variant();
    let pd = variant == ModelVariant::Bsim3SoiPd;
    let series = real(model, "rsh")? > 0.0;
    let drain_prime = if series && real(instance, "nrd")? > 0.0 {
        Bsim3SoiNode::Internal(Bsim3SoiInternalNode::DrainPrime)
    } else {
        Bsim3SoiNode::External(0)
    };
    let source_prime = if series && real(instance, "nrs")? > 0.0 {
        Bsim3SoiNode::Internal(Bsim3SoiInternalNode::SourcePrime)
    } else {
        Bsim3SoiNode::External(2)
    };
    let resistive = real(model, "rbody")? != 0.0 || real(model, "rbsh")? != 0.0;
    let body = body(variant, count, resistive);
    let thermal = if integer(model, "shmod")? == 1 && real(instance, "rth0")? != 0.0 {
        Some(if pd && count >= 6 {
            Bsim3SoiNode::External(5)
        } else {
            Bsim3SoiNode::Internal(Bsim3SoiInternalNode::Thermal)
        })
    } else {
        None
    };
    let debug = integer(instance, "debug")?;
    let debug_outputs = if pd && debug != 0 {
        PD_DEBUG
    } else if !pd && (debug > 1 || debug == -1) {
        FD_DD_DEBUG
    } else {
        &[]
    };
    Ok(Bsim3SoiTopology {
        terminal_count: count,
        drain_prime,
        source_prime,
        body: body.node,
        body_mode: body.mode,
        body_contact: body.contact,
        thermal,
        body_resistance_defaulted: body.defaulted,
        debug_outputs,
    })
}
