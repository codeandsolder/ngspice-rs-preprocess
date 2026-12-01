//! Source dependency union after exact topology reduction. The fixed
//! capacity is derived from the unshorted, thermal, NQS source topology;
//! smaller instances use only their actual contiguous slots.

use super::{Branch, MAX_UNKNOWN, Node};
use crate::EvaluationError;
use model_kernel_api::derivative::{Pattern, Patterns};

use Node::{B, Bi, Bp, C, Ci, E, Ei, S, Si};

const INTRINSIC: &[Node] = &[Bi, Ei, Ci];

struct Dependencies {
    current: &'static [Node],
    charge: &'static [Node],
    current_temperature: bool,
    charge_temperature: bool,
}

// Union of every admitted operating region, including both tunneling
// locations and temporarily inactive NQS branches. Independent of bias.
const fn dependencies(branch: Branch) -> Dependencies {
    let (current, charge, current_temperature, charge_temperature): (
        &'static [Node],
        &'static [Node],
        bool,
        bool,
    ) = match branch {
        Branch::Rbx => (&[B, Bp], &[], true, false),
        Branch::Rbi => (&[Bp, Bi, Ei, Ci], &[Bp, Bi, Ei, Ci], true, true),
        Branch::Rcx => (&[Ci, C], &[], true, false),
        Branch::Re => (&[Ei, E], &[], true, false),
        Branch::Rsu => (&[Si, S], &[Si, S], true, false),
        Branch::IntrinsicEmitter => (&[Bi, Ei, Ci, Bp], INTRINSIC, true, true),
        Branch::IntrinsicCollector => (&[Bi, Ci], INTRINSIC, true, true),
        Branch::PeripheralEmitter => (&[Bp, Ei, Bi], &[Bp, Ei], true, true),
        Branch::ExternalEmitterIsolation => (&[], &[B, E], false, false),
        Branch::PeripheralEmitterIsolation => (&[], &[Bp, E], false, false),
        Branch::ExternalCollectorJunction => (&[], &[B, Ci], false, true),
        Branch::PeripheralCollector => (&[Bp, Ci], &[Bp, Ci, Si], true, true),
        Branch::TransferForward | Branch::TransferReverse | Branch::Avalanche => {
            (INTRINSIC, &[], true, false)
        }
        Branch::SubstrateJunction => (&[Si, Ci], &[Si, Ci], true, true),
        Branch::PeripheralSubstrateJunction => (&[], &[S, C], false, true),
        Branch::SubstrateTransfer => (&[Bp, Si, Ci], &[], true, false),
    };
    Dependencies {
        current,
        charge,
        current_temperature,
        charge_temperature,
    }
}

const fn mask(mapping: &[usize; Node::COUNT], nodes: &[Node]) -> u16 {
    let mut bits = 0;
    let mut i = 0;
    while i < nodes.len() {
        bits |= 1 << mapping[nodes[i].index()];
        i += 1;
    }
    bits
}

const fn optional_bit(index: Option<usize>) -> u16 {
    match index {
        Some(index) => 1 << index,
        None => 0,
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(super) struct Support {
    pub(super) conductance: Slots,
    pub(super) capacitance: Slots,
}

impl Support {
    pub(super) const fn new(
        mapping: [usize; Node::COUNT],
        nqs_start: Option<usize>,
        thermal: Option<usize>,
        width: usize,
    ) -> Self {
        let mut current = [0; MAX_UNKNOWN];
        let mut charge = [0; MAX_UNKNOWN];
        let mut i = 0;
        while i < Branch::ALL.len() {
            let branch = Branch::ALL[i];
            let (from, to) = branch.nodes();
            let from = mapping[from.index()];
            let to = mapping[to.index()];
            if from != to {
                let deps = dependencies(branch);
                let mut g = mask(&mapping, deps.current);
                let mut c = mask(&mapping, deps.charge);
                if deps.current_temperature {
                    g |= optional_bit(thermal);
                }
                if deps.charge_temperature {
                    c |= optional_bit(thermal);
                }
                if let Some(first) = nqs_start {
                    match branch {
                        Branch::TransferForward => g |= 1 << (first + 1),
                        Branch::IntrinsicEmitter => c |= 1 << (first + 2),
                        _ => {}
                    }
                }
                current[from] |= g;
                current[to] |= g;
                charge[from] |= c;
                charge[to] |= c;
            }
            i += 1;
        }
        if let Some(first) = nqs_start {
            // Tf depends on intrinsic BE and BC, including for the second
            // residual through its explicit rank-one chain rule. If Tf=0,
            // the inactive first residual uses its own state instead.
            let common = mask(&mapping, INTRINSIC) | optional_bit(thermal);
            current[first] |= common | (1 << first) | (1 << (first + 1));
            current[first + 1] |= common | (1 << first) | (1 << (first + 1));
            current[first + 2] |= common | (1 << (first + 2));
            let mut j = first;
            while j < first + 3 {
                charge[j] |= (1 << j) | optional_bit(thermal);
                j += 1;
            }
        }
        if let Some(row) = thermal {
            // Source power omits the substrate series resistor and does
            // not use delayed NQS states. All other electrical endpoints
            // can contribute through the source power laws.
            current[row] |= mask(&mapping, &[C, B, E, Ci, Ei, Bp, Bi, Si]) | (1 << row);
            charge[row] |= 1 << row;
        }
        Self {
            conductance: Slots::new(current, width),
            capacitance: Slots::new(charge, width),
        }
    }

    pub(super) fn patterns(self) -> model_kernel_api::Result<Patterns> {
        Ok(Patterns {
            conductance: self.conductance.pattern()?,
            capacitance: self.capacitance.pattern()?,
            admittance: None,
        })
    }
}

const FULL: Support = Support::new([0, 1, 2, 3, 4, 5, 6, 7, 8], Some(9), Some(12), MAX_UNKNOWN);
pub const MAX_CONDUCTANCE: usize = FULL.conductance.len();
pub const MAX_CAPACITANCE: usize = FULL.capacitance.len();

/// Compact row support and prebound row starts. Slot ordinals are a single
/// population count, not a search, and match the shared ABI row-major order.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(super) struct Slots {
    rows: [u16; MAX_UNKNOWN],
    starts: [u8; MAX_UNKNOWN + 1],
    width: usize,
}

impl Slots {
    const fn new(rows: [u16; MAX_UNKNOWN], width: usize) -> Self {
        let mut starts = [0; MAX_UNKNOWN + 1];
        let mut row = 0;
        while row < MAX_UNKNOWN {
            starts[row + 1] = starts[row] + rows[row].count_ones() as u8;
            row += 1;
        }
        Self {
            rows,
            starts,
            width,
        }
    }

    pub(super) const fn len(self) -> usize {
        self.starts[MAX_UNKNOWN] as usize
    }

    const fn slot(self, row: usize, column: usize) -> Option<usize> {
        if row >= self.width || column >= self.width {
            return None;
        }
        let bit = 1 << column;
        let mask = self.rows[row];
        if mask & bit == 0 {
            return None;
        }
        Some(self.starts[row] as usize + (mask & (bit - 1)).count_ones() as usize)
    }

    fn pattern(self) -> model_kernel_api::Result<Pattern> {
        Pattern::sparse(
            self.width,
            (0..self.width).flat_map(|row| {
                (0..self.width)
                    .filter(move |&col| self.slot(row, col).is_some())
                    .map(move |col| (row, col))
            }),
        )
    }
}

/// Native local derivative values in the same canonical slot order as the
/// shared descriptor, with no dense numerical matrix or per-trial allocation.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Matrix<const CAPACITY: usize> {
    slots: Slots,
    values: [f64; CAPACITY],
}

impl<const CAPACITY: usize> Matrix<CAPACITY> {
    pub(super) const fn new(slots: Slots) -> Self {
        Self {
            slots,
            values: [0.; CAPACITY],
        }
    }

    #[must_use = "the values are in canonical derivative slot order"]
    pub fn values(&self) -> &[f64] {
        &self.values[..self.slots.len()]
    }

    /// Return the physical-coordinate derivative, including exact structural zeros.
    ///
    /// # Errors
    /// The coordinate is outside the bound physical layout.
    pub fn value(&self, row: usize, column: usize) -> Result<f64, EvaluationError> {
        if row >= self.slots.width || column >= self.slots.width {
            return Err(EvaluationError::LengthMismatch);
        }
        Ok(self
            .slots
            .slot(row, column)
            .map_or(0., |slot| self.values[slot]))
    }

    pub(super) fn accumulate(
        &mut self,
        row: usize,
        column: usize,
        scale: f64,
        value: f64,
    ) -> Result<(), EvaluationError> {
        if let Some(slot) = self.slots.slot(row, column) {
            self.values[slot] = scale.mul_add(value, self.values[slot]);
        } else if !(scale == 0. && value.is_finite() || value == 0. && scale.is_finite()) {
            return Err(EvaluationError::InvalidPhysicalDomain);
        }
        Ok(())
    }

    pub(super) fn add(
        &mut self,
        row: usize,
        column: usize,
        value: f64,
    ) -> Result<(), EvaluationError> {
        self.accumulate(row, column, 1., value)
    }
}
