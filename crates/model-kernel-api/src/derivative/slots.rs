//! Compact direct addresses for small fixed-width physical device layouts.
use super::Pattern;
use crate::{Error, Result};

/// Prebound physical coordinates to canonical value slots.
///
/// This is metadata,
/// not a dense numerical matrix. A single byte per coordinate is sufficient
/// for small device kernels; larger patterns use their regular indexed form.
#[derive(Clone, Debug)]
pub struct SmallSlots<const N: usize> {
    map: [[u8; N]; N],
    width: usize,
    count: usize,
}

impl<const N: usize> SmallSlots<N> {
    /// Bind an immutable pattern to a compact direct address table.
    ///
    /// # Errors
    /// Pattern width exceeds N or its number of entries exceeds the
    /// representable slot count (255, reserving one byte value for absence).
    pub fn bind(pattern: &Pattern) -> Result<Self> {
        if pattern.width() > N || pattern.slots() > usize::from(u8::MAX) {
            return Err(Error::Shape("small derivative map capacity"));
        }
        let mut map = [[u8::MAX; N]; N];
        for (index, (row, column)) in pattern.coordinates().enumerate() {
            map[row][column] =
                u8::try_from(index).map_err(|_| Error::Shape("small derivative slot"))?;
        }
        Ok(Self {
            map,
            width: pattern.width(),
            count: pattern.slots(),
        })
    }

    /// The number of stored numerical entries.
    #[must_use = "the number of stored coefficients determines buffer size"]
    pub const fn slots(&self) -> usize {
        self.count
    }

    /// The physical coordinate count.
    #[must_use = "the physical coordinate count determines layout compatibility"]
    pub const fn width(&self) -> usize {
        self.width
    }

    /// None denotes an absent structural entry or out-of-range coordinate.
    #[must_use = "a missing structural entry must be handled by the caller"]
    pub fn slot(&self, row: usize, column: usize) -> Option<usize> {
        let slot = *self.map.get(row)?.get(column)?;
        (slot != u8::MAX).then_some(usize::from(slot))
    }

    /// Resolve a required structural coordinate.
    ///
    /// # Errors
    /// The coordinate has no declared entry.
    pub fn index(&self, row: usize, column: usize) -> Result<usize> {
        self.slot(row, column)
            .ok_or(Error::Schema("undeclared physical derivative"))
    }

    /// Column and slot pairs in canonical order for the requested row.
    pub fn row(&self, row: usize) -> impl Iterator<Item = (usize, usize)> + '_ {
        self.map
            .get(row)
            .into_iter()
            .flatten()
            .copied()
            .enumerate()
            .filter_map(|(column, slot)| (slot != u8::MAX).then_some((column, usize::from(slot))))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn small_map_preserves_canonical_slots_and_capacity() -> Result<()> {
        let pattern = Pattern::sparse(4, [(3, 1), (0, 0), (3, 0), (3, 1)])?;
        let slots = SmallSlots::<6>::bind(&pattern)?;
        assert_eq!(slots.width(), 4);
        assert_eq!(slots.slots(), 3);
        for row in 0..7 {
            for column in 0..7 {
                assert_eq!(slots.slot(row, column), pattern.slot(row, column));
            }
        }
        assert_eq!(slots.row(3).collect::<Vec<_>>(), [(0, 1), (1, 2)]);
        assert!(slots.row(6).next().is_none());
        assert!(slots.index(1, 1).is_err());
        assert!(SmallSlots::<3>::bind(&pattern).is_err());
        let dense = Pattern::dense(15)?;
        assert_eq!(SmallSlots::<16>::bind(&dense)?.index(14, 14)?, 224);
        assert!(SmallSlots::<16>::bind(&Pattern::dense(16)?).is_err());
        let empty = Pattern::sparse(0, [])?;
        assert_eq!(SmallSlots::<0>::bind(&empty)?.slots(), 0);
        Ok(())
    }
}
