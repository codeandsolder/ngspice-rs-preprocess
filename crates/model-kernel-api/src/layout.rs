//! Immutable physical Jacobian structure and compiled numerical validation.
//!
//! Row/column coordinates are in descriptor order. Packed values use exactly
//! the declared row-major slots; there is no dense shadow matrix.
use crate::{Capability, Descriptor, EquationKind, Error, Result};

/// Every derivative that may be nonzero over the artifact's entire domain.
/// Dense is an explicit choice, not a fallback for an invalid sparse pattern.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum MatrixStructure {
    Dense,
    /// Strictly increasing row-major coordinate pairs.
    Packed(Vec<[usize; 2]>),
}

/// Static and storage Jacobians have independent physical structures.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct JacobianStructure {
    pub conductance: MatrixStructure,
    pub capacitance: MatrixStructure,
}

impl JacobianStructure {
    /// Explicit dense structure for a family that writes full derivative blocks.
    pub const DENSE: Self = Self {
        conductance: MatrixStructure::Dense,
        capacitance: MatrixStructure::Dense,
    };
    /// Validate declared coordinates and determine packed output dimensions.
    /// # Errors
    /// Invalid width, duplicate or out-of-range coordinates.
    pub fn shape(&self, width: usize) -> Result<OutputShape> {
        let dense = OutputShape::dense(width)?;
        let entries = |structure: &MatrixStructure| match structure {
            MatrixStructure::Dense => Ok(dense.conductance),
            MatrixStructure::Packed(coordinates) => {
                if coordinates
                    .iter()
                    .any(|&[row, col]| row >= width || col >= width)
                    || coordinates.windows(2).any(|pair| pair[0] >= pair[1])
                {
                    Err(Error::Schema("invalid or duplicate Jacobian coordinate"))
                } else {
                    Ok(coordinates.len())
                }
            }
        };
        Ok(OutputShape {
            width,
            conductance: entries(&self.conductance)?,
            capacitance: entries(&self.capacitance)?,
        })
    }
}

/// Validated dimensions for all numerical output storage.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct OutputShape {
    pub(crate) width: usize,
    pub(crate) conductance: usize,
    pub(crate) capacitance: usize,
}

impl OutputShape {
    /// Allocate a deliberately dense standalone native output.
    /// # Errors
    /// Invalid or overflowing coordinate count.
    pub fn dense(width: usize) -> Result<Self> {
        if width == 0 {
            return Err(Error::Shape("zero coordinate width"));
        }
        let square = width
            .checked_mul(width)
            .ok_or(Error::Shape("point dimensions"))?;
        Ok(Self {
            width,
            conductance: square,
            capacitance: square,
        })
    }

    #[must_use = "the coordinate count determines residual storage"]
    pub const fn width(self) -> usize {
        self.width
    }

    #[must_use = "the structural entry count determines static Jacobian storage"]
    pub const fn conductance_entries(self) -> usize {
        self.conductance
    }

    #[must_use = "the structural entry count determines storage Jacobian storage"]
    pub const fn capacitance_entries(self) -> usize {
        self.capacitance
    }
}

#[derive(Debug)]
enum Electrical {
    All,
    Selected(Box<[usize]>),
}

impl Electrical {
    fn new(descriptor: &Descriptor) -> Self {
        if descriptor
            .equations
            .iter()
            .all(|equation| equation.kind == EquationKind::Electrical)
        {
            Self::All
        } else {
            Self::Selected(
                descriptor
                    .equations
                    .iter()
                    .enumerate()
                    .filter(|(_, equation)| equation.kind == EquationKind::Electrical)
                    .map(|(index, _)| index)
                    .collect(),
            )
        }
    }

    fn contains(&self, ordinal: usize) -> bool {
        match self {
            Self::All => true,
            Self::Selected(indices) => indices.binary_search(&ordinal).is_ok(),
        }
    }

    fn conserved(&self, values: &[f64]) -> bool {
        match self {
            Self::All => balanced(values.iter().copied()),
            Self::Selected(indices) => balanced(indices.iter().map(|&index| values[index])),
        }
    }
}

/// Compressed conservation groups, in the same order as the physical rows or
/// columns. Their slots are built once and do not depend on trial values.
#[derive(Debug)]
struct Groups {
    offsets: Box<[usize]>,
    slots: Box<[usize]>,
}

impl Groups {
    fn new(width: usize, coordinates: &[[usize; 2]], electrical: &Electrical, axis: usize) -> Self {
        let mut offsets = vec![0; width + 1];
        for position in coordinates {
            if electrical.contains(position[1 - axis]) {
                offsets[position[axis] + 1] += 1;
            }
        }
        for index in 1..offsets.len() {
            offsets[index] += offsets[index - 1];
        }
        let mut next = offsets[..width].to_vec();
        let mut slots = vec![0; offsets[width]];
        for (slot, position) in coordinates.iter().enumerate() {
            if electrical.contains(position[1 - axis]) {
                let index = &mut next[position[axis]];
                slots[*index] = slot;
                *index += 1;
            }
        }
        Self {
            offsets: offsets.into_boxed_slice(),
            slots: slots.into_boxed_slice(),
        }
    }

    fn conserved(&self, values: &[f64]) -> bool {
        self.offsets
            .windows(2)
            .filter(|bounds| bounds[0] != bounds[1])
            .all(|bounds| {
                balanced(
                    self.slots[bounds[0]..bounds[1]]
                        .iter()
                        .map(|&slot| values[slot]),
                )
            })
    }
}

#[derive(Debug)]
enum MatrixStorage {
    Dense,
    Packed {
        coordinates: Box<[[usize; 2]]>,
        rows: Groups,
        columns: Groups,
    },
}

/// A validated matrix pattern, including prebound conservation groups.
/// Slot order is identical for scalar, batch and every Taylor coefficient.
#[derive(Debug)]
pub struct MatrixLayout {
    width: usize,
    storage: MatrixStorage,
}

impl MatrixLayout {
    fn new(width: usize, structure: &MatrixStructure, electrical: &Electrical) -> Self {
        let storage = match structure {
            MatrixStructure::Dense => MatrixStorage::Dense,
            MatrixStructure::Packed(coordinates) => MatrixStorage::Packed {
                coordinates: coordinates.clone().into_boxed_slice(),
                rows: Groups::new(width, coordinates, electrical, 0),
                columns: Groups::new(width, coordinates, electrical, 1),
            },
        };
        Self { width, storage }
    }

    #[must_use = "the layout determines the number of numerical slots"]
    pub fn len(&self) -> usize {
        match &self.storage {
            MatrixStorage::Dense => self.width * self.width,
            MatrixStorage::Packed { coordinates, .. } => coordinates.len(),
        }
    }

    #[must_use = "an empty pattern has no derivative slots"]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    #[must_use = "the coordinate order determines the bound matrix slot"]
    pub fn slot(&self, row: usize, column: usize) -> Option<usize> {
        if row >= self.width || column >= self.width {
            return None;
        }
        match &self.storage {
            MatrixStorage::Dense => Some(row * self.width + column),
            MatrixStorage::Packed { coordinates, .. } => {
                coordinates.binary_search(&[row, column]).ok()
            }
        }
    }

    /// Iterate physical coordinates in the exact numerical slot order.
    /// Dense patterns need no coordinate table or sparse indirection.
    pub fn entries(&self) -> impl ExactSizeIterator<Item = [usize; 2]> + '_ {
        (0..self.len()).map(|slot| match &self.storage {
            MatrixStorage::Dense => [slot / self.width, slot % self.width],
            MatrixStorage::Packed { coordinates, .. } => coordinates[slot],
        })
    }

    fn conserved(&self, electrical: &Electrical, values: &[f64]) -> bool {
        let width = self.width;
        match (&self.storage, electrical) {
            (MatrixStorage::Packed { rows, columns, .. }, _) => {
                columns.conserved(values) && rows.conserved(values)
            }
            (MatrixStorage::Dense, Electrical::All) => {
                (0..width).all(|column| balanced(values[column..].iter().step_by(width).copied()))
                    && values
                        .chunks_exact(width)
                        .all(|row| balanced(row.iter().copied()))
            }
            (MatrixStorage::Dense, Electrical::Selected(indices)) => {
                (0..width)
                    .all(|column| balanced(indices.iter().map(|&row| values[row * width + column])))
                    && values
                        .chunks_exact(width)
                        .all(|row| balanced(indices.iter().map(|&column| row[column])))
            }
        }
    }
}

/// One physical coordinate in the union of the static and storage Jacobians.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct JacobianEntry {
    /// Local row and column in descriptor order.
    pub position: [usize; 2],
    /// Slot in the static Jacobian, absent for a structural zero.
    pub conductance: Option<usize>,
    /// Slot in the storage Jacobian, absent for a structural zero.
    pub capacitance: Option<usize>,
}

/// All physical coordinate roles and output layout, bound once per artifact.
#[derive(Debug)]
pub struct OutputLayout {
    electrical: Electrical,
    charge: Capability,
    conductance: MatrixLayout,
    capacitance: MatrixLayout,
}

impl OutputLayout {
    pub(crate) fn new(descriptor: &Descriptor) -> Self {
        let electrical = Electrical::new(descriptor);
        let width = descriptor.equations.len();
        let conductance = MatrixLayout::new(width, &descriptor.jacobians.conductance, &electrical);
        let capacitance = MatrixLayout::new(width, &descriptor.jacobians.capacitance, &electrical);
        Self {
            electrical,
            charge: descriptor.charge,
            conductance,
            capacitance,
        }
    }

    #[must_use = "the layout determines the required output storage"]
    pub fn shape(&self) -> OutputShape {
        OutputShape {
            width: self.conductance.width,
            conductance: self.conductance.len(),
            capacitance: self.capacitance.len(),
        }
    }

    #[must_use = "the static layout maps physical coordinates to slots"]
    pub const fn conductance(&self) -> &MatrixLayout {
        &self.conductance
    }

    #[must_use = "the storage layout maps physical coordinates to slots"]
    pub const fn capacitance(&self) -> &MatrixLayout {
        &self.capacitance
    }

    /// Iterate the ordered union without building a dense shadow or a
    /// duplicate coordinate map. Consumers bind one stamp per coordinate
    /// and retain the independent numerical slots for both Jacobians.
    pub fn entries(&self) -> impl Iterator<Item = JacobianEntry> + '_ {
        let mut conductance = self.conductance.entries().enumerate().peekable();
        let mut capacitance = self.capacitance.entries().enumerate().peekable();
        std::iter::from_fn(move || {
            let position = match (conductance.peek(), capacitance.peek()) {
                (Some((_, g)), Some((_, c))) => *g.min(c),
                (Some((_, entry)), None) | (None, Some((_, entry))) => *entry,
                (None, None) => return None,
            };
            Some(JacobianEntry {
                position,
                conductance: conductance
                    .next_if(|(_, entry)| *entry == position)
                    .map(|(slot, _)| slot),
                capacitance: capacitance
                    .next_if(|(_, entry)| *entry == position)
                    .map(|(slot, _)| slot),
            })
        })
    }

    pub(crate) const fn charge(&self) -> Capability {
        self.charge
    }

    pub(crate) fn conserved(&self, residual: &[f64], matrix: &[f64], storage: bool) -> bool {
        let layout = if storage {
            &self.capacitance
        } else {
            &self.conductance
        };
        self.electrical.conserved(residual) && layout.conserved(&self.electrical, matrix)
    }
}

pub(crate) fn balanced(values: impl Iterator<Item = f64> + Clone) -> bool {
    // All values have already been checked finite. Scale BEFORE summation
    // even for subnormals, avoiding overflow or a vanished relative tolerance.
    let max = values
        .clone()
        .fold(0_f64, |max, value| max.max(value.abs()));
    if max == 0. {
        return true;
    }
    let (sum, norm) = values.fold((0_f64, 0_f64), |(sum, norm), value| {
        let normalized = value / max;
        (sum + normalized, norm + normalized.abs())
    });
    sum.abs() <= 1e-12 * norm
}
