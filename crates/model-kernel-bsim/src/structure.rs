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
    count: usize,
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
        Ok(Self {
            map,
            count: pattern.slots(),
        })
    }

    pub(super) fn row(&self, row: usize) -> impl Iterator<Item = (usize, usize)> + '_ {
        self.map[row]
            .iter()
            .copied()
            .enumerate()
            .filter_map(|(column, slot)| (slot != u8::MAX).then_some((column, usize::from(slot))))
    }

    pub(super) fn index(&self, row: usize, column: usize) -> Result<usize> {
        let slot = self.map[row][column];
        if slot == u8::MAX {
            return Err(Error::Schema("undeclared BSIM derivative"));
        }
        Ok(usize::from(slot))
    }

    pub(super) const fn len(&self) -> usize {
        self.count
    }

    pub(super) fn get(&self, matrix: &[f64], row: usize, column: usize) -> f64 {
        let slot = self.map[row][column];
        if slot == u8::MAX {
            0.
        } else {
            matrix[usize::from(slot)]
        }
    }

    pub(super) fn set(
        &self,
        matrix: &mut [f64],
        row: usize,
        column: usize,
        value: f64,
    ) -> Result<()> {
        let slot = self.map[row][column];
        if slot == u8::MAX {
            if value != 0. {
                return Err(Error::Schema("undeclared BSIM derivative"));
            }
        } else {
            matrix[usize::from(slot)] = value;
        }
        Ok(())
    }

    pub(super) fn scatter<const N: usize>(
        &self,
        residual: &mut [f64],
        matrix: &mut [f64],
        rows: [usize; N],
        values: [f64; N],
        derivatives: [[f64; N]; N],
    ) -> Result<()> {
        for (i, row) in rows.into_iter().enumerate() {
            residual[row] = values[i];
            for (j, column) in rows.into_iter().enumerate() {
                self.set(matrix, row, column, derivatives[i][j])?;
            }
        }
        Ok(())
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

/// Frozen BSIM3 scalar, germ and frequency-domain layouts. The current
/// equations are D/S/B; NQS adds gate relaxation and an owned state.
/// Terminal storage never depends on the deficit coordinate.
#[derive(Debug)]
pub struct DynamicSlots {
    pub conductance: Slots,
    pub capacitance: Slots,
    pub admittance: Option<Slots>,
}

impl DynamicSlots {
    pub fn bind(layout: &model_kernel_api::residual::Layout) -> Result<Self> {
        Ok(Self {
            conductance: Slots::bind(layout.conductance())?,
            capacitance: Slots::bind(layout.capacitance())?,
            admittance: layout.admittance().map(Slots::bind).transpose()?,
        })
    }

    pub fn ac(&self) -> Result<&Slots> {
        self.admittance
            .as_ref()
            .ok_or(Error::Unsupported("BSIM3 AC"))
    }
}

pub fn bsim3_patterns(
    layout: Layout,
    nqs: bool,
    storage: bool,
    eliminate_ac: bool,
) -> Result<Patterns> {
    let width = layout.width + usize::from(nqs);
    let rows = [layout.drain, 1, layout.source, 3];
    let mut g = Builder::new(width)?;
    let mut c = Builder::new(width)?;
    for row in [layout.drain, layout.source, 3] {
        g.row(row, rows)?;
    }
    for (outer, inner) in [(0, layout.drain), (2, layout.source)] {
        g.branch(outer, inner, [outer, inner])?;
    }
    if storage {
        for row in rows {
            c.row(row, rows)?;
        }
    }
    if nqs {
        let state = layout.width;
        for row in [layout.drain, 1, layout.source] {
            g.row(row, [state])?;
        }
        // Gate relaxation is bias-dependent even with fixed partition,
        // because the rate depends on intrinsic mobile charge.
        g.row(1, rows)?;
        g.row(state, rows.into_iter().chain([state]))?;
        c.row(state, rows.into_iter().chain([state]))?;
    }
    let conductance = g.finish();
    let capacitance = c.finish();
    let admittance = if storage {
        let mut y = Builder::new(width)?;
        for (row, col) in conductance.coordinates().chain(capacitance.coordinates()) {
            if !(nqs && eliminate_ac && (row == layout.width || col == layout.width)) {
                y.insert(row, col)?;
            }
        }
        if nqs && eliminate_ac {
            y.insert(layout.width, layout.width)?;
        }
        Some(y.finish())
    } else {
        None
    };
    Ok(Patterns {
        conductance,
        capacitance,
        admittance,
    })
}
