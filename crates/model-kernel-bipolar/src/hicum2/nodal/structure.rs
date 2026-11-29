//! Source-family derivative support reduced through the nominal topology.
//! The table describes physical dependencies, not numerical nonzeros at a
//! sampled bias. All modes (including inactive and active NQS) are covered.

use model_kernel_api::{
    Error, Result,
    layout::{JacobianStructure, MatrixStructure, OutputShape},
};

use super::super::topology::{Branch, Node};
use super::{Kind, Layout, MAX_UNKNOWN, Matrices, stamps};
use crate::EvaluationError;
use Node::{B, Bi, Bp, C, Ci, E, Ei, S, Si};

const MISSING: u8 = u8::MAX;
type Slots = [[u8; MAX_UNKNOWN]; MAX_UNKNOWN];

#[derive(Clone, Copy)]
struct Support {
    nodes: &'static [Node],
    states: u8,
    thermal: bool,
}

const ZERO: Support = Support {
    nodes: &[],
    states: 0,
    thermal: false,
};

const fn electrical(nodes: &'static [Node]) -> Support {
    Support {
        nodes,
        states: 0,
        thermal: true,
    }
}

const fn isolation(nodes: &'static [Node]) -> Support {
    Support {
        nodes,
        states: 0,
        thermal: false,
    }
}

const fn delayed(nodes: &'static [Node], state: usize) -> Support {
    Support {
        nodes,
        states: 1 << state,
        thermal: true,
    }
}

/// Physical dependencies of the source stamp output's current and charge branches.
/// Intrinsic/peripheral tunneling supports both injection locations; the
/// NQS forward current and diffusion charge may be intrinsic or state driven.
const fn support(branch: Branch) -> [Support; 2] {
    match branch {
        Branch::Rbx => [electrical(&[B, Bp]), ZERO],
        Branch::Rbi => [electrical(&[Bp, Bi, Ei, Ci]), electrical(&[Bp, Bi, Ei, Ci])],
        Branch::Rcx => [electrical(&[C, Ci]), ZERO],
        Branch::Re => [electrical(&[E, Ei]), ZERO],
        Branch::Rsu => [electrical(&[S, Si]), isolation(&[S, Si])],
        Branch::IntrinsicEmitter => [electrical(&[Bi, Bp, Ei, Ci]), delayed(&[Bi, Ei, Ci], 2)],
        Branch::PeripheralEmitter => [electrical(&[Bi, Bp, Ei]), electrical(&[Bp, Ei])],
        Branch::IntrinsicCollector => [electrical(&[Bi, Ci]), electrical(&[Bi, Ei, Ci])],
        Branch::ExternalEmitterIsolation => [ZERO, isolation(&[B, E])],
        Branch::PeripheralEmitterIsolation => [ZERO, isolation(&[Bp, E])],
        Branch::ExternalCollectorJunction => [ZERO, electrical(&[B, Ci])],
        Branch::PeripheralCollector => [electrical(&[Bp, Ci]), electrical(&[Bp, Ci, Si])],
        Branch::TransferForward => [delayed(&[Bi, Ei, Ci], 1), ZERO],
        Branch::TransferReverse | Branch::Avalanche => [electrical(&[Bi, Ei, Ci]), ZERO],
        Branch::SubstrateJunction => [electrical(&[Si, Ci]), electrical(&[Si, Ci])],
        Branch::PeripheralSubstrateJunction => [ZERO, electrical(&[S, C])],
        Branch::SubstrateTransfer => [electrical(&[Bp, Ci, Si]), ZERO],
    }
}

fn mark(layout: Layout, matrix: &mut Slots, row: usize, support: Support) {
    for &node in support.nodes {
        matrix[row][layout.node(node)] = 0;
    }
    for state in 0..3 {
        if support.states & (1 << state) != 0
            && let Some(column) = layout.nqs_slot(state)
        {
            matrix[row][column] = 0;
        }
    }
    if support.thermal
        && let Some(column) = layout.thermal_slot()
    {
        matrix[row][column] = 0;
    }
}

fn bind(width: usize, matrix: &mut Slots) -> Result<MatrixStructure> {
    let mut entries = Vec::new();
    for (row, columns) in matrix[..width].iter_mut().enumerate() {
        for (column, slot) in columns[..width].iter_mut().enumerate() {
            if *slot != MISSING {
                *slot = u8::try_from(entries.len())
                    .map_err(|_| Error::Shape("HICUM Jacobian slots"))?;
                entries.push([row, column]);
            }
        }
    }
    Ok(if entries.len() == width * width {
        MatrixStructure::Dense
    } else {
        MatrixStructure::Packed(entries)
    })
}

#[derive(Debug)]
struct MatrixBinding {
    slots: Slots,
    named: [[u8; Node::COUNT]; MAX_UNKNOWN],
    states: [[u8; 3]; MAX_UNKNOWN],
}

impl MatrixBinding {
    fn new(layout: Layout, slots: Slots) -> Self {
        let named = std::array::from_fn(|row| Node::ALL.map(|node| slots[row][layout.node(node)]));
        let states = std::array::from_fn(|row| {
            std::array::from_fn(|state| {
                layout
                    .nqs_slot(state)
                    .map_or(MISSING, |column| slots[row][column])
            })
        });
        Self {
            slots,
            named,
            states,
        }
    }
}

/// All named physical gradient axes have a prebound output slot, including
/// duplicate slots for ideal-short aliases. Unmapped nonzero terms are errors.
fn accumulate<const N: usize>(
    slots: &[u8; N],
    gradient: &[f64; N],
    values: &mut [f64],
    scale: f64,
) -> std::result::Result<(), EvaluationError> {
    for (&slot, &slope) in slots.iter().zip(gradient) {
        if let Some(value) = values.get_mut(usize::from(slot)) {
            *value = scale.mul_add(slope, *value);
        } else if scale * slope != 0. {
            return Err(EvaluationError::InvalidPhysicalDomain);
        }
    }
    Ok(())
}

/// Shared immutable reduced pattern for one source artifact.
#[derive(Debug)]
pub struct Plan {
    pub(super) layout: Layout,
    pub(in super::super) shape: OutputShape,
    pub(in super::super) structure: JacobianStructure,
    conductance: MatrixBinding,
    capacitance: MatrixBinding,
}

impl Plan {
    pub(in super::super) fn compile(layout: Layout) -> Result<Self> {
        let mut conductance = [[MISSING; MAX_UNKNOWN]; MAX_UNKNOWN];
        let mut capacitance = [[MISSING; MAX_UNKNOWN]; MAX_UNKNOWN];
        for branch in Branch::ALL {
            let (from, to) = layout.topology().ends(branch);
            if from == to {
                continue;
            }
            let [g, c] = support(branch);
            for row in [usize::from(from), usize::from(to)] {
                mark(layout, &mut conductance, row, g);
                mark(layout, &mut capacitance, row, c);
            }
        }
        for state in 0..3 {
            if let Some(row) = layout.nqs_slot(state) {
                // All active auxiliary current equations depend on Tf,
                // hence the intrinsic BE/BC coordinates after completion.
                // Inactive states are exact diagonal constraints.
                let states = if state == 2 { 4 } else { 3 };
                mark(
                    layout,
                    &mut conductance,
                    row,
                    Support {
                        nodes: &[Bi, Ei, Ci],
                        states,
                        thermal: true,
                    },
                );
                mark(
                    layout,
                    &mut capacitance,
                    row,
                    Support {
                        nodes: &[],
                        states: 1 << state,
                        thermal: true,
                    },
                );
            }
        }
        if let Some(row) = layout.thermal_slot() {
            // Power gradient includes transport, avalanche, the five
            // heated junctions, and internal/external resistance power.
            mark(
                layout,
                &mut conductance,
                row,
                electrical(&[B, Bp, Bi, C, Ci, E, Ei, Si]),
            );
            capacitance[row][row] = 0;
        }
        let width = layout.count();
        let structure = JacobianStructure {
            conductance: bind(width, &mut conductance)?,
            capacitance: bind(width, &mut capacitance)?,
        };
        let shape = structure.shape(width)?;
        Ok(Self {
            layout,
            shape,
            structure,
            conductance: MatrixBinding::new(layout, conductance),
            capacitance: MatrixBinding::new(layout, capacitance),
        })
    }

    pub(in super::super) const fn target<'a>(
        &'a self,
        conductance: &'a mut [f64],
        capacitance: &'a mut [f64],
    ) -> Packed<'a> {
        Packed {
            plan: self,
            conductance,
            capacitance,
        }
    }
}

/// Direct physical assembly into caller-owned structural slots.
pub struct Packed<'a> {
    plan: &'a Plan,
    conductance: &'a mut [f64],
    capacitance: &'a mut [f64],
}

impl Matrices for Packed<'_> {
    fn clear(&mut self, width: usize) -> std::result::Result<(), EvaluationError> {
        if self.plan.layout.count() != width
            || self.conductance.len() != self.plan.shape.conductance_entries()
            || self.capacitance.len() != self.plan.shape.capacitance_entries()
        {
            return Err(EvaluationError::LengthMismatch);
        }
        self.conductance.fill(0.);
        self.capacitance.fill(0.);
        Ok(())
    }

    fn update(
        &mut self,
        kind: Kind,
        row: usize,
        column: usize,
        op: impl FnOnce(f64) -> f64,
    ) -> std::result::Result<(), EvaluationError> {
        let (slots, values) = match kind {
            Kind::Static => (&self.plan.conductance, &mut self.conductance),
            Kind::Storage => (&self.plan.capacitance, &mut self.capacitance),
        };
        if let Some(value) = values.get_mut(usize::from(slots.slots[row][column])) {
            *value = op(*value);
        } else if op(0.) != 0. {
            return Err(EvaluationError::InvalidPhysicalDomain);
        }
        Ok(())
    }

    fn add_named(
        &mut self,
        _: Layout,
        kind: Kind,
        row: usize,
        gradient: &[f64; Node::COUNT],
        scale: f64,
    ) -> std::result::Result<(), EvaluationError> {
        let (binding, values) = match kind {
            Kind::Static => (&self.plan.conductance, &mut self.conductance),
            Kind::Storage => (&self.plan.capacitance, &mut self.capacitance),
        };
        accumulate(&binding.named[row], gradient, values, scale)
    }

    fn add_gradient(
        &mut self,
        _: Layout,
        kind: Kind,
        row: usize,
        gradient: stamps::Gradient,
        scale: f64,
    ) -> std::result::Result<(), EvaluationError> {
        let (binding, values) = match kind {
            Kind::Static => (&self.plan.conductance, &mut self.conductance),
            Kind::Storage => (&self.plan.capacitance, &mut self.capacitance),
        };
        accumulate(&binding.named[row], &gradient.nodes, values, scale)?;
        accumulate(
            &binding.states[row],
            &[
                gradient.states.current_first,
                gradient.states.current_second,
                gradient.states.stored_charge,
            ],
            values,
            scale,
        )
    }

    fn is_finite(&self, _: usize) -> bool {
        self.conductance
            .iter()
            .chain(self.capacitance.iter())
            .all(|v| v.is_finite())
    }
}
