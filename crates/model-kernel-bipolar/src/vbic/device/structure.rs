//! Compile the exact reduced VBIC branch incidence with the same assembly
//! program used by physical evaluation. No operating-point sparsity inference.

use model_kernel_api::{
    Error, Result,
    layout::{JacobianStructure, MatrixStructure, OutputShape},
};

use super::{Electrical, Layout, Stamps, charge};

pub(super) const MAX_ROWS: usize = 14;
const MISSING: u8 = u8::MAX;
type Slots = [[u8; MAX_ROWS]; MAX_ROWS];

#[derive(Clone, Copy)]
pub(super) enum Matrix {
    Static,
    Storage,
}

/// Record or evaluate an ordered contribution to a physical matrix entry.
/// A generic closure preserves the original arithmetic, including FMA.
pub(super) trait Target {
    fn update(&mut self, matrix: Matrix, row: usize, col: usize, op: impl FnOnce(f64) -> f64);
}

struct Pattern {
    static_rows: Slots,
    storage_rows: Slots,
}

impl Target for Pattern {
    fn update(&mut self, matrix: Matrix, row: usize, col: usize, _: impl FnOnce(f64) -> f64) {
        let slots = match matrix {
            Matrix::Static => &mut self.static_rows,
            Matrix::Storage => &mut self.storage_rows,
        };
        slots[row][col] = 0;
    }
}

fn bind(width: usize, rows: &mut Slots) -> Result<MatrixStructure> {
    let mut entries = Vec::new();
    for (row, columns) in rows[..width].iter_mut().enumerate() {
        for (col, slot) in columns[..width].iter_mut().enumerate() {
            if *slot != MISSING {
                // MAX_ROWS^2 fits the slot representation.
                *slot = u8::try_from(entries.len())
                    .map_err(|_| Error::Shape("VBIC Jacobian slot count"))?;
                entries.push([row, col]);
            }
        }
    }
    if entries.len() == width * width {
        Ok(MatrixStructure::Dense)
    } else {
        Ok(MatrixStructure::Packed(entries))
    }
}

/// Immutable layout shared by every numeric candidate of one artifact.
#[derive(Debug)]
pub struct Plan {
    pub(in super::super) layout: Layout,
    pub(in super::super) shape: OutputShape,
    pub(in super::super) structure: JacobianStructure,
    static_rows: Slots,
    storage_rows: Slots,
}

impl Plan {
    pub(in super::super) fn compile(layout: Layout) -> Result<Self> {
        let mut pattern = Pattern {
            static_rows: [[MISSING; MAX_ROWS]; MAX_ROWS],
            storage_rows: [[MISSING; MAX_ROWS]; MAX_ROWS],
        };
        // The branch program's execution structure depends only on Layout.
        // Values are deliberately irrelevant: even zero contributions mark
        // their slots, and the recording target never executes arithmetic.
        let source = Electrical {
            phys: charge::Physics {
                charge: charge::Output::default(),
                transport: super::super::transport::Output::default(),
                parasitic: super::super::parasitic::Output::default(),
            },
            diode: super::super::Currents::default(),
            avalanche: super::super::avalanche::Output::default(),
            resistive: super::super::resistance::Output::default(),
        };
        let mut current = [0.; MAX_ROWS];
        let mut stored = [0.; MAX_ROWS];
        let coordinates = [1.; MAX_ROWS];
        let mut stamps = Stamps {
            layout,
            scale: 1.,
            sign: 1.,
            current: &mut current,
            charge: &mut stored,
            matrix: &mut pattern,
            coordinates: &coordinates,
        };
        stamps.electrical(&source, &coordinates, 1.);
        stamps.storage(source.phys.charge);
        stamps.thermal_storage(1., 1., 1.);
        let width = layout.count();
        let structure = JacobianStructure {
            conductance: bind(width, &mut pattern.static_rows)?,
            capacitance: bind(width, &mut pattern.storage_rows)?,
        };
        let shape = structure.shape(width)?;
        Ok(Self {
            layout,
            shape,
            structure,
            static_rows: pattern.static_rows,
            storage_rows: pattern.storage_rows,
        })
    }

    pub(super) fn slot(&self, matrix: Matrix, row: usize, col: usize) -> Option<usize> {
        let rows = match matrix {
            Matrix::Static => &self.static_rows,
            Matrix::Storage => &self.storage_rows,
        };
        let slot = rows.get(row)?.get(col).copied()?;
        (slot != MISSING).then_some(usize::from(slot))
    }

    pub(super) const fn target<'a>(
        &'a self,
        conductance: &'a mut [f64],
        capacitance: &'a mut [f64],
    ) -> Packed<'a> {
        Packed {
            plan: self,
            conductance,
            capacitance,
            missing: false,
        }
    }
}

pub(super) struct Packed<'a> {
    plan: &'a Plan,
    conductance: &'a mut [f64],
    capacitance: &'a mut [f64],
    missing: bool,
}

impl Packed<'_> {
    pub(super) const fn finish(self) -> Result<()> {
        if self.missing {
            Err(Error::Schema("undeclared VBIC branch derivative"))
        } else {
            Ok(())
        }
    }
}

impl Target for Packed<'_> {
    fn update(&mut self, matrix: Matrix, row: usize, col: usize, op: impl FnOnce(f64) -> f64) {
        let (slots, values) = match matrix {
            Matrix::Static => (&self.plan.static_rows, &mut self.conductance),
            Matrix::Storage => (&self.plan.storage_rows, &mut self.capacitance),
        };
        if let Some(value) = values.get_mut(usize::from(slots[row][col])) {
            *value = op(*value);
        } else {
            self.missing = true;
        }
    }
}
