//! Immutable physical incidence of the EKV channel and series branches.

use model_kernel_api::{
    Error, Result,
    layout::{JacobianStructure, MatrixStructure, OutputShape},
};

pub const CURRENT_ROWS: [usize; 3] = [0, 2, 3];

fn channel_current(inner: [usize; 4]) -> Vec<[usize; 2]> {
    CURRENT_ROWS
        .into_iter()
        .flat_map(|r| inner.map(|c| [inner[r], c]))
        .collect()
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

pub fn intrinsic() -> JacobianStructure {
    JacobianStructure {
        conductance: structure(4, channel_current([0, 1, 2, 3])),
        capacitance: MatrixStructure::Dense,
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
                .map_err(|_| Error::Schema("missing EKV Jacobian slot"))?,
        };
    }
    Ok(result)
}

const fn pairs([p, n]: [usize; 2]) -> [[usize; 2]; 4] {
    [[p, p], [p, n], [n, p], [n, n]]
}

#[derive(Clone, Copy, Debug)]
pub struct Branch {
    ends: [usize; 2],
    slots: [usize; 4],
}

impl Branch {
    fn bind(matrix: &MatrixStructure, width: usize, ends: [usize; 2]) -> Result<Self> {
        Ok(Self {
            ends,
            slots: slots(matrix, width, pairs(ends))?,
        })
    }

    pub(crate) fn stamp(self, values: &mut [f64], matrix: &mut [f64], value: f64, slope: f64) {
        let [p, n] = self.ends;
        let [pp, pn, np, nn] = self.slots;
        values[p] += value;
        values[n] -= value;
        matrix[pp] += slope;
        matrix[pn] -= slope;
        matrix[np] -= slope;
        matrix[nn] += slope;
    }
}

#[derive(Debug)]
pub struct Plan {
    pub(crate) shape: OutputShape,
    pub(crate) current: [[usize; 4]; 3],
    pub(crate) charge: [[usize; 4]; 4],
    pub(crate) junction_current: [Branch; 2],
    pub(crate) junction_charge: [Branch; 2],
    pub(crate) overlap: [Branch; 3],
    pub(crate) series: [Option<Branch>; 4],
    pub(crate) shunt: Branch,
}

impl Plan {
    pub(crate) fn bind(inner: [usize; 4], width: usize) -> Result<(JacobianStructure, Self)> {
        let [d, g, s, b] = inner;
        let mut static_coords = channel_current(inner);
        let mut series = [None; 4];
        for (outer, &node) in inner.iter().enumerate() {
            if outer != node {
                static_coords.extend(pairs([outer, node]));
            }
        }
        let jacobians = JacobianStructure {
            conductance: structure(width, static_coords),
            capacitance: structure(
                width,
                inner
                    .into_iter()
                    .flat_map(|r| inner.map(|c| [r, c]))
                    .collect(),
            ),
        };
        let static_matrix = &jacobians.conductance;
        let storage_matrix = &jacobians.capacitance;
        let mut current = [[0; 4]; 3];
        for (output, r) in current.iter_mut().zip(CURRENT_ROWS) {
            *output = slots(static_matrix, width, inner.map(|c| [inner[r], c]))?;
        }
        let mut charge = [[0; 4]; 4];
        for (output, r) in charge.iter_mut().zip(inner) {
            *output = slots(storage_matrix, width, inner.map(|c| [r, c]))?;
        }
        for (outer, &node) in inner.iter().enumerate() {
            if outer != node {
                series[outer] = Some(Branch::bind(static_matrix, width, [outer, node])?);
            }
        }
        let plan = Self {
            shape: jacobians.shape(width)?,
            current,
            charge,
            junction_current: [
                Branch::bind(static_matrix, width, [b, d])?,
                Branch::bind(static_matrix, width, [b, s])?,
            ],
            junction_charge: [
                Branch::bind(storage_matrix, width, [b, d])?,
                Branch::bind(storage_matrix, width, [b, s])?,
            ],
            overlap: [
                Branch::bind(storage_matrix, width, [g, d])?,
                Branch::bind(storage_matrix, width, [g, s])?,
                Branch::bind(storage_matrix, width, [g, b])?,
            ],
            series,
            shunt: Branch::bind(static_matrix, width, [d, s])?,
        };
        Ok((jacobians, plan))
    }
}
