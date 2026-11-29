//! Compile the intrinsic terminal block and optional physical branch stamps.

use model_kernel_api::{
    Error, Result,
    layout::{JacobianStructure, MatrixStructure, OutputShape},
};

use super::Layout;

#[derive(Clone, Copy, Debug)]
pub struct Branch {
    terminals: [usize; 2],
    slots: [usize; 4],
}

impl Branch {
    fn bind(matrix: &MatrixStructure, width: usize, [a, b]: [usize; 2]) -> Result<Self> {
        Ok(Self {
            terminals: [a, b],
            slots: slots(matrix, width, [[a, a], [b, b], [a, b], [b, a]])?,
        })
    }

    pub(super) fn stamp(self, rows: &mut [f64], jacobian: &mut [f64], value: f64, derivative: f64) {
        let [a, b] = self.terminals;
        let [aa, bb, ab, ba] = self.slots;
        rows[a] += value;
        rows[b] -= value;
        jacobian[aa] += derivative;
        jacobian[bb] += derivative;
        jacobian[ab] -= derivative;
        jacobian[ba] -= derivative;
    }
}

fn slots<const N: usize>(
    matrix: &MatrixStructure,
    width: usize,
    coordinates: [[usize; 2]; N],
) -> Result<[usize; N]> {
    let mut result = [0; N];
    for (slot, coordinate) in result.iter_mut().zip(coordinates) {
        *slot = match matrix {
            MatrixStructure::Dense => coordinate[0] * width + coordinate[1],
            MatrixStructure::Packed(entries) => entries
                .binary_search(&coordinate)
                .map_err(|_| Error::Schema("missing BSIM Jacobian slot"))?,
        };
    }
    Ok(result)
}

fn block<const N: usize>(
    matrix: &MatrixStructure,
    width: usize,
    rows: [usize; N],
    columns: [usize; 4],
) -> Result<[[usize; 4]; N]> {
    let mut result = [[0; 4]; N];
    for (slots_out, row) in result.iter_mut().zip(rows) {
        *slots_out = slots(matrix, width, columns.map(|column| [row, column]))?;
    }
    Ok(result)
}

const fn pairs([a, b]: [usize; 2]) -> [[usize; 2]; 4] {
    [[a, a], [a, b], [b, a], [b, b]]
}

fn structure(width: usize, mut coordinates: Vec<[usize; 2]>) -> MatrixStructure {
    coordinates.sort_unstable();
    coordinates.dedup();
    if coordinates.len() == width * width {
        MatrixStructure::Dense
    } else {
        MatrixStructure::Packed(coordinates)
    }
}

impl Layout {
    pub(super) const fn terminals(self) -> [usize; 4] {
        [self.drain, 1, self.source, 3]
    }

    fn series_pairs(self) -> impl Iterator<Item = [usize; 2]> {
        [[0, self.drain], [2, self.source]]
            .into_iter()
            .filter(|[a, b]| a != b)
    }

    fn storage_structure(self) -> MatrixStructure {
        let rows = self.terminals();
        structure(
            self.width,
            rows.into_iter()
                .flat_map(|row| rows.map(|column| [row, column]))
                .collect(),
        )
    }

    fn series(self, matrix: &MatrixStructure) -> Result<[Option<Branch>; 2]> {
        let mut branches = [None; 2];
        for (index, [a, b]) in [[0, self.drain], [2, self.source]].into_iter().enumerate() {
            if a != b {
                branches[index] = Some(Branch::bind(matrix, self.width, [a, b])?);
            }
        }
        Ok(branches)
    }
}

/// All slots for the legacy channel's two current rows and four charge rows,
/// in the physical high/gate/low/bulk orientation selected by the kernel.
#[derive(Debug)]
pub struct Oriented {
    pub(super) current: [[usize; 4]; 2],
    pub(super) charge: [[usize; 4]; 4],
}

impl Oriented {
    fn bind(layout: Layout, structure: &JacobianStructure, reverse: bool) -> Result<Self> {
        let mut rows = layout.terminals();
        if reverse {
            rows.swap(0, 2);
        }
        Ok(Self {
            current: block(
                &structure.conductance,
                layout.width,
                [rows[0], rows[2]],
                rows,
            )?,
            charge: block(&structure.capacitance, layout.width, rows, rows)?,
        })
    }
}

/// Immutable binding for legacy BSIM1/2.
#[derive(Debug)]
pub struct LegacyAssembly {
    pub(super) shape: OutputShape,
    pub(super) forward: Oriented,
    pub(super) reverse: Oriented,
    pub(super) junction_current: [Branch; 2],
    pub(super) junction_charge: [Branch; 2],
    pub(super) series: [Option<Branch>; 2],
    pub(super) overlap: [Branch; 3],
    pub(super) convergence: [Vec<(usize, usize)>; 3],
}

impl LegacyAssembly {
    pub(super) fn bind(layout: Layout) -> Result<(JacobianStructure, Self)> {
        let rows = layout.terminals();
        let junctions = [[3, layout.drain], [3, layout.source]];
        // Both drain/source orientations share the same static support.
        // Gate has no static equation and bulk has only junction currents.
        let mut coordinates: Vec<_> = [layout.drain, layout.source]
            .into_iter()
            .flat_map(|row| rows.map(|column| [row, column]))
            .chain(junctions.into_iter().flat_map(pairs))
            .chain(layout.series_pairs().flat_map(pairs))
            .collect();
        coordinates.sort_unstable();
        coordinates.dedup();
        let mut convergence: [Vec<(usize, usize)>; 3] = Default::default();
        for (index, row) in [layout.drain, layout.source, 3].into_iter().enumerate() {
            convergence[index].extend(
                coordinates
                    .iter()
                    .enumerate()
                    .filter_map(|(slot, &[r, c])| (r == row).then_some((c, slot))),
            );
        }
        let jacobians = JacobianStructure {
            conductance: structure(layout.width, coordinates),
            capacitance: layout.storage_structure(),
        };
        let g = &jacobians.conductance;
        let c = &jacobians.capacitance;
        let result = Self {
            shape: jacobians.shape(layout.width)?,
            forward: Oriented::bind(layout, &jacobians, false)?,
            reverse: Oriented::bind(layout, &jacobians, true)?,
            junction_current: [
                Branch::bind(g, layout.width, junctions[0])?,
                Branch::bind(g, layout.width, junctions[1])?,
            ],
            junction_charge: [
                Branch::bind(c, layout.width, junctions[0])?,
                Branch::bind(c, layout.width, junctions[1])?,
            ],
            series: layout.series(g)?,
            overlap: [
                Branch::bind(c, layout.width, [1, layout.drain])?,
                Branch::bind(c, layout.width, [1, layout.source])?,
                Branch::bind(c, layout.width, [1, 3])?,
            ],
            convergence,
        };
        Ok((jacobians, result))
    }
}

/// The general quasi-static terminal point owns a full intrinsic block.
#[derive(Debug)]
pub struct QuasiStaticAssembly {
    pub(super) shape: OutputShape,
    pub(super) current: [[usize; 4]; 3],
    pub(super) charge: Option<[[usize; 4]; 4]>,
    pub(super) series: [Option<Branch>; 2],
}

impl QuasiStaticAssembly {
    pub(super) fn bind(
        layout: Layout,
        storage_available: bool,
    ) -> Result<(JacobianStructure, Self)> {
        let rows = layout.terminals();
        let current_rows = [rows[0], rows[2], rows[3]];
        let jacobians = JacobianStructure {
            conductance: structure(
                layout.width,
                current_rows
                    .into_iter()
                    .flat_map(|row| rows.map(|column| [row, column]))
                    .chain(layout.series_pairs().flat_map(pairs))
                    .collect(),
            ),
            capacitance: if storage_available {
                layout.storage_structure()
            } else {
                MatrixStructure::Packed(Vec::new())
            },
        };
        let result = Self {
            shape: jacobians.shape(layout.width)?,
            current: block(&jacobians.conductance, layout.width, current_rows, rows)?,
            charge: storage_available
                .then(|| block(&jacobians.capacitance, layout.width, rows, rows))
                .transpose()?,
            series: layout.series(&jacobians.conductance)?,
        };
        Ok((jacobians, result))
    }
}
