//! Topology-bound derivative addresses for Berkeley physical kernels.
//! The numerical storage is the shared ABI's canonical row-major slots,
//! not a dense local matrix. The tiny lookup table is immutable metadata.

use super::Layout;
use model_kernel_api::{
    Error, Result,
    derivative::{Builder, Pattern, Patterns},
};

const MAX_WIDTH: usize = 7;

#[derive(Debug)]
pub struct Slots {
    map: [[u8; MAX_WIDTH]; MAX_WIDTH],
}

impl Slots {
    pub(super) fn bind(pattern: &Pattern) -> Result<Self> {
        if pattern.width() > MAX_WIDTH {
            return Err(Error::Shape("BSIM derivative width"));
        }
        let mut map = [[u8::MAX; MAX_WIDTH]; MAX_WIDTH];
        for (slot, (row, column)) in pattern.coordinates().enumerate() {
            map[row][column] =
                u8::try_from(slot).map_err(|_| Error::Shape("BSIM derivative slot"))?;
        }
        Ok(Self { map })
    }

    pub(super) fn row(&self, row: usize) -> impl Iterator<Item = (usize, usize)> + '_ {
        self.map[row]
            .iter()
            .copied()
            .enumerate()
            .filter_map(|(column, slot)| (slot != u8::MAX).then_some((column, usize::from(slot))))
    }

    fn index(&self, row: usize, column: usize) -> Result<usize> {
        let slot = self.map[row][column];
        if slot == u8::MAX {
            return Err(Error::Schema("undeclared BSIM derivative"));
        }
        Ok(usize::from(slot))
    }

    pub(super) fn add(
        &self,
        matrix: &mut [f64],
        row: usize,
        column: usize,
        value: f64,
    ) -> Result<()> {
        matrix[self.index(row, column)?] += value;
        Ok(())
    }

    pub(super) fn subtract(
        &self,
        matrix: &mut [f64],
        row: usize,
        column: usize,
        value: f64,
    ) -> Result<()> {
        matrix[self.index(row, column)?] -= value;
        Ok(())
    }

    pub(super) fn branch(
        &self,
        rows: &mut [f64],
        jacobian: &mut [f64],
        a: usize,
        b: usize,
        value: f64,
        derivative: f64,
    ) -> Result<()> {
        if a != b {
            rows[a] += value;
            rows[b] -= value;
            self.add(jacobian, a, a, derivative)?;
            self.add(jacobian, b, b, derivative)?;
            self.subtract(jacobian, a, b, derivative)?;
            self.subtract(jacobian, b, a, derivative)?;
        }
        Ok(())
    }
}

pub fn legacy_patterns(layout: Layout) -> Result<Patterns> {
    let rows = [layout.drain, 1, layout.source, 3];
    let mut g = Builder::new(layout.width)?;
    let mut c = Builder::new(layout.width)?;
    // Both channel orientations have the same union of controls.
    // No static gate law; bulk current contains only the two junctions.
    g.branch(layout.drain, layout.source, rows)?;
    for inner in [layout.drain, layout.source] {
        g.branch(3, inner, [3, inner])?;
    }
    for (outer, inner) in [(0, layout.drain), (2, layout.source)] {
        g.branch(outer, inner, [outer, inner])?;
    }
    for row in rows {
        c.row(row, rows)?;
    }
    Ok(Patterns {
        conductance: g.finish(),
        capacitance: c.finish(),
        admittance: None,
    })
}
