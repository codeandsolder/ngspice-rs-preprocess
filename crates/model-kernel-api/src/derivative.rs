//! Immutable derivative slots in physical coordinate order.
//!
//! The producer declares every structurally possible entry, not the entries
//! observed at one bias. The dense encoding has no index allocation. Sparse
//! values are stored directly in sorted row-major slot order.

use crate::{EquationKind, Error, Result};

mod slots;
pub use slots::SmallSlots;

#[derive(Clone, Debug, Eq, PartialEq)]
enum Storage {
    Dense,
    Sparse(Vec<usize>),
}

/// A square local derivative pattern. Construction validates every coordinate.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct Pattern {
    width: usize,
    storage: Storage,
}

impl Pattern {
    /// Every possible row/column pair, without an ordinal array.
    ///
    /// # Errors
    /// The square size overflows.
    pub fn dense(width: usize) -> Result<Self> {
        width
            .checked_mul(width)
            .ok_or(Error::Shape("derivative dimensions"))?;
        Ok(Self {
            width,
            storage: Storage::Dense,
        })
    }

    /// Build a canonical pattern from the union of structural contributions.
    /// Coincident coordinates are combined at construction; a fully occupied
    /// square uses the dense encoding.
    ///
    /// # Errors
    /// Invalid coordinate, dimension overflow or allocation failure.
    pub fn sparse(
        width: usize,
        coordinates: impl IntoIterator<Item = (usize, usize)>,
    ) -> Result<Self> {
        let mut builder = Builder::new(width)?;
        for (row, column) in coordinates {
            builder.insert(row, column)?;
        }
        Ok(builder.finish())
    }

    /// Number of physical coordinates (including internal and thermal rows).
    #[must_use = "the derivative layout determines numerical storage and binding"]
    pub const fn width(&self) -> usize {
        self.width
    }

    /// Number of stored derivative values in one coefficient or lane.
    #[must_use = "the derivative layout determines numerical storage and binding"]
    pub const fn slots(&self) -> usize {
        match &self.storage {
            Storage::Dense => self.width * self.width,
            Storage::Sparse(positions) => positions.len(),
        }
    }

    #[must_use = "the derivative layout determines numerical storage and binding"]
    pub const fn is_dense(&self) -> bool {
        matches!(self.storage, Storage::Dense)
    }

    /// Resolve a structural coordinate once during producer or solver binding.
    /// None denotes an absent structural entry, not an observed numerical zero.
    #[must_use = "the derivative layout determines numerical storage and binding"]
    pub fn slot(&self, row: usize, column: usize) -> Option<usize> {
        if row >= self.width || column >= self.width {
            return None;
        }
        let position = row * self.width + column;
        match &self.storage {
            Storage::Dense => Some(position),
            Storage::Sparse(positions) => positions.binary_search(&position).ok(),
        }
    }

    /// Ordered physical coordinates, with iterator index equal to value slot.
    pub fn coordinates(&self) -> impl ExactSizeIterator<Item = (usize, usize)> + Clone + '_ {
        (0..self.slots()).map(|slot| {
            let position = match &self.storage {
                Storage::Dense => slot,
                Storage::Sparse(positions) => positions[slot],
            };
            (position / self.width, position % self.width)
        })
    }

    /// Read a value in physical coordinates. An absent in-range coordinate
    /// is the declared structural zero. The caller must supply this pattern's
    /// complete value array.
    ///
    /// # Errors
    /// Mismatched value shape or an out-of-range coordinate.
    pub fn value(&self, values: &[f64], row: usize, column: usize) -> Result<f64> {
        if values.len() != self.slots() || row >= self.width || column >= self.width {
            return Err(Error::Shape("derivative value"));
        }
        Ok(self.slot(row, column).map_or(0., |slot| values[slot]))
    }
}

/// Construction-only union of physical derivative dependencies. The final
/// immutable representation retains only unique, sorted structural slots.
#[derive(Debug)]
pub struct Builder {
    width: usize,
    positions: Vec<usize>,
}

impl Builder {
    /// # Errors
    /// The square dimension overflows.
    pub fn new(width: usize) -> Result<Self> {
        width
            .checked_mul(width)
            .ok_or(Error::Shape("derivative dimensions"))?;
        Ok(Self {
            width,
            positions: Vec::new(),
        })
    }

    /// # Errors
    /// A coordinate is out of range or allocation fails.
    pub fn insert(&mut self, row: usize, column: usize) -> Result<()> {
        if row >= self.width || column >= self.width {
            return Err(Error::Shape("derivative coordinate"));
        }
        self.positions
            .try_reserve(1)
            .map_err(|_| Error::Allocation)?;
        self.positions.push(row * self.width + column);
        Ok(())
    }

    /// Include the dependencies of one residual row.
    ///
    /// # Errors
    /// An invalid coordinate or allocation failure.
    pub fn row(&mut self, row: usize, columns: impl IntoIterator<Item = usize>) -> Result<()> {
        if row >= self.width {
            return Err(Error::Shape("derivative row"));
        }
        for column in columns {
            self.insert(row, column)?;
        }
        Ok(())
    }

    /// Include both signs of an oriented physical branch, after exact
    /// topology reduction. A collapsed branch contributes no derivatives.
    ///
    /// # Errors
    /// An invalid coordinate or allocation failure.
    pub fn branch(
        &mut self,
        positive: usize,
        negative: usize,
        columns: impl IntoIterator<Item = usize>,
    ) -> Result<()> {
        if positive >= self.width || negative >= self.width {
            return Err(Error::Shape("derivative branch"));
        }
        for column in columns {
            if column >= self.width {
                return Err(Error::Shape("derivative coordinate"));
            }
            if positive != negative {
                self.insert(positive, column)?;
                self.insert(negative, column)?;
            }
        }
        Ok(())
    }

    /// Finalize the canonical pattern without another allocation.
    #[must_use = "the finished pattern defines numerical derivative slots"]
    pub fn finish(mut self) -> Pattern {
        self.positions.sort_unstable();
        self.positions.dedup();
        let storage = if self.positions.len() == self.width * self.width {
            Storage::Dense
        } else {
            Storage::Sparse(self.positions)
        };
        Pattern {
            width: self.width,
            storage,
        }
    }
}

/// Independent structural patterns for F, Q and an optional explicit
/// frequency-domain response. F and Q need not have the same slots.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct Patterns {
    pub conductance: Pattern,
    pub capacitance: Pattern,
    pub admittance: Option<Pattern>,
}

impl Patterns {
    /// Explicit dense physical Jacobians, with an explicit optional AC law.
    ///
    /// # Errors
    /// Dimension overflow.
    pub fn dense(width: usize, explicit_ac: bool) -> Result<Self> {
        let dense = Pattern::dense(width)?;
        Ok(Self {
            conductance: dense.clone(),
            capacitance: dense.clone(),
            admittance: explicit_ac.then_some(dense),
        })
    }
}

/// Ordered sparse conservation groups, in the same row/column traversal
/// order as the dense validator. Empty groups are valid zero sums.
#[derive(Clone, Debug, Eq, PartialEq)]
struct Groups {
    offsets: Vec<usize>,
    slots: Vec<usize>,
}

fn zero_indices(count: usize) -> Result<Vec<usize>> {
    let mut values = Vec::new();
    values
        .try_reserve_exact(count)
        .map_err(|_| Error::Allocation)?;
    values.resize(count, 0);
    Ok(values)
}

impl Groups {
    fn new(width: usize, entries: impl Iterator<Item = (usize, usize)> + Clone) -> Result<Self> {
        let mut offsets = zero_indices(
            width
                .checked_add(1)
                .ok_or(Error::Shape("derivative groups"))?,
        )?;
        for (_, group) in entries.clone() {
            offsets[group + 1] += 1;
        }
        for i in 1..offsets.len() {
            offsets[i] += offsets[i - 1];
        }
        let mut next = zero_indices(width)?;
        next.copy_from_slice(&offsets[..width]);
        let mut slots = zero_indices(offsets[width])?;
        for (slot, group) in entries {
            slots[next[group]] = slot;
            next[group] += 1;
        }
        Ok(Self { offsets, slots })
    }

    fn balanced(&self, values: &[f64]) -> bool {
        self.offsets.windows(2).all(|bounds| {
            crate::balanced(
                self.slots[bounds[0]..bounds[1]]
                    .iter()
                    .map(|&slot| values[slot]),
            )
        })
    }
}

#[derive(Clone, Debug, Eq, PartialEq)]
struct Conservation {
    electrical_columns: Groups,
    electrical_rows: Groups,
}

/// A derivative pattern bound to the immutable equation roles. The dense
/// representation uses the existing contiguous/subset validation traversal.
#[derive(Clone, Debug, Eq, PartialEq)]
pub(crate) struct BoundPattern {
    pattern: Pattern,
    conservation: Option<Conservation>,
}

impl BoundPattern {
    pub(crate) fn new(pattern: Pattern, kinds: &[EquationKind]) -> Result<Self> {
        if pattern.width() != kinds.len() {
            return Err(Error::Schema("derivative layout width"));
        }
        let conservation = if pattern.is_dense() {
            None
        } else {
            let entries = || pattern.coordinates().enumerate();
            let electrical_columns = Groups::new(
                kinds.len(),
                entries().filter_map(|(slot, (row, column))| {
                    (kinds[column] == EquationKind::Electrical).then_some((slot, row))
                }),
            )?;
            let electrical_rows = Groups::new(
                kinds.len(),
                entries().filter_map(|(slot, (row, column))| {
                    (kinds[row] == EquationKind::Electrical).then_some((slot, column))
                }),
            )?;
            Some(Conservation {
                electrical_columns,
                electrical_rows,
            })
        };
        Ok(Self {
            pattern,
            conservation,
        })
    }

    pub(crate) const fn pattern(&self) -> &Pattern {
        &self.pattern
    }

    pub(crate) fn balanced(&self, values: &[f64], dense: impl FnOnce(&[f64]) -> bool) -> bool {
        self.conservation.as_ref().map_or_else(
            || dense(values),
            |conservation| {
                conservation.electrical_rows.balanced(values)
                    && conservation.electrical_columns.balanced(values)
            },
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn canonical_slots_and_structural_zeros() -> Result<()> {
        let pattern = Pattern::sparse(3, [(2, 1), (0, 0), (2, 1), (1, 2)])?;
        assert_eq!(
            pattern.coordinates().collect::<Vec<_>>(),
            [(0, 0), (1, 2), (2, 1)]
        );
        assert_eq!(pattern.slot(2, 1), Some(2));
        assert_eq!(pattern.slot(1, 1), None);
        assert_eq!(pattern.value(&[1., 2., 3.], 2, 1)?, 3.);
        assert_eq!(pattern.value(&[1., 2., 3.], 1, 1)?, 0.);
        assert!(pattern.value(&[1.], 1, 1).is_err());
        assert!(pattern.value(&[1., 2., 3.], 3, 0).is_err());
        assert!(Pattern::sparse(2, [(2, 0)]).is_err());
        assert!(Pattern::dense(usize::MAX).is_err());
        assert!(Pattern::sparse(2, [(0, 0), (0, 1), (1, 0), (1, 1)])?.is_dense());
        Ok(())
    }

    #[test]
    fn sparse_mixed_domain_conservation_matches_dense_reference() -> Result<()> {
        use EquationKind::{Electrical, Internal, Thermal};
        let kinds = [Electrical, Thermal, Electrical, Internal, Electrical];
        let pattern = Pattern::sparse(
            5,
            [
                (0, 0),
                (0, 1),
                (0, 2),
                (1, 0),
                (1, 1),
                (1, 2),
                (2, 0),
                (2, 1),
                (2, 2),
                (3, 3),
                (4, 4),
            ],
        )?;
        let bound = BoundPattern::new(pattern.clone(), &kinds)?;
        let mut values = vec![0.; pattern.slots()];
        let electrical = || {
            kinds
                .iter()
                .enumerate()
                .filter(|(_, kind)| **kind == Electrical)
                .map(|(i, _)| i)
        };
        let reference = |values: &[f64]| {
            let mut dense = [0.; 25];
            for ((row, column), &value) in pattern.coordinates().zip(values) {
                dense[row * 5 + column] = value;
            }
            (0..5).all(|c| crate::balanced(electrical().map(|r| dense[r * 5 + c])))
                && (0..5).all(|r| crate::balanced(electrical().map(|c| dense[r * 5 + c])))
        };
        for magnitude in [f64::from_bits(1), 1e-100, 1., 1e100, f64::MAX] {
            for ((r, c), value) in pattern.coordinates().zip(&mut values) {
                *value = match (r, c) {
                    (0 | 1, 0 | 1) | (2, 2) | (3, 3) => magnitude,
                    (0 | 1, 2) | (2, 0 | 1) => -magnitude,
                    _ => 0.,
                };
            }
            assert!(reference(&values));
            assert!(bound.balanced(&values, |_| false));
            for slot in 0..values.len() {
                let original = values[slot];
                values[slot] = if original == 0. { magnitude } else { 0. };
                assert_eq!(bound.balanced(&values, |_| false), reference(&values));
                values[slot] = original;
            }
        }
        Ok(())
    }
}
