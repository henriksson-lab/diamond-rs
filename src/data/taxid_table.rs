//! Table indexed by taxonomy id.
//!
//! The source indexes plain vectors by taxid, so that one row with a large
//! taxid makes them that long (upstream bug DIAMOND-B168).

use crate::basic::value::TaxId;
use std::collections::BTreeMap;

/// Taxids below this are kept in a vector, as in the source; the others in a
/// map. NCBI taxids are below 4 million, so that ordinary taxonomies only use
/// the vector, and its size stays bounded for all others.
const DENSE_TAXIDS: usize = 1 << 23;

/// Behaves like a vector with one element for each taxid up to the largest
/// one. Taxids that were not set have the value `fill`, and take no memory
/// from `DENSE_TAXIDS` on.
#[derive(Debug, Clone)]
pub struct TaxidTable<T> {
    fill: T,
    len: usize,
    dense: Vec<T>,
    sparse: BTreeMap<usize, T>,
}

impl<T> TaxidTable<T> {
    pub const fn new(fill: T) -> Self {
        Self {
            fill,
            len: 0,
            dense: Vec::new(),
            sparse: BTreeMap::new(),
        }
    }

    /// The largest taxid plus one.
    pub fn len(&self) -> usize {
        self.len
    }

    pub fn is_empty(&self) -> bool {
        self.len == 0
    }

    /// `None` for taxids above the largest one.
    #[inline]
    pub fn get(&self, index: usize) -> Option<&T> {
        if index < self.dense.len() {
            Some(&self.dense[index])
        } else if index < self.len {
            Some(self.sparse.get(&index).unwrap_or(&self.fill))
        } else {
            None
        }
    }

    /// Extend the table to `len` elements, without using memory for them.
    pub fn grow(&mut self, len: usize) {
        self.len = self.len.max(len);
    }

    /// Visit the elements in order; runs of unset taxids are passed to `gap`
    /// as their number.
    pub fn try_for_each<E>(
        &self,
        mut value: impl FnMut(&T) -> Result<(), E>,
        mut gap: impl FnMut(usize) -> Result<(), E>,
    ) -> Result<(), E> {
        for element in &self.dense {
            value(element)?;
        }
        let mut next = self.dense.len();
        for (&index, element) in &self.sparse {
            if index > next {
                gap(index - next)?;
            }
            value(element)?;
            next = index + 1;
        }
        if self.len > next {
            gap(self.len - next)?;
        }
        Ok(())
    }
}

impl<T: Clone + PartialEq> TaxidTable<T> {
    /// Set the value of a taxid, which must not be negative.
    pub fn set(&mut self, taxid: TaxId, value: T) {
        let index = usize::try_from(taxid).expect("negative taxon id");
        if index < DENSE_TAXIDS {
            if index >= self.dense.len() {
                self.dense.resize(index + 1, self.fill.clone());
            }
            self.dense[index] = value;
        } else {
            self.sparse.insert(index, value);
        }
        self.grow(index + 1);
    }

    /// Append the value of the next taxid.
    pub fn push(&mut self, value: T) {
        if self.len < DENSE_TAXIDS {
            if self.dense.len() < self.len {
                self.dense.resize(self.len, self.fill.clone());
            }
            self.dense.push(value);
        } else if value != self.fill {
            self.sparse.insert(self.len, value);
        }
        self.len += 1;
    }
}

impl<T: Default> Default for TaxidTable<T> {
    fn default() -> Self {
        Self::new(T::default())
    }
}

impl<T: Clone + Default + PartialEq> From<Vec<T>> for TaxidTable<T> {
    fn from(values: Vec<T>) -> Self {
        let mut table = Self::default();
        for value in values {
            table.push(value);
        }
        table
    }
}

impl<T> std::ops::Index<usize> for TaxidTable<T> {
    type Output = T;
    fn index(&self, index: usize) -> &T {
        self.get(index).expect("taxon id out of range")
    }
}

/// Equal if all elements are, however they are stored.
impl<T: PartialEq> PartialEq for TaxidTable<T> {
    fn eq(&self, other: &Self) -> bool {
        let covers = |a: &Self, b: &Self| {
            a.dense
                .iter()
                .enumerate()
                .chain(a.sparse.iter().map(|(&index, value)| (index, value)))
                .all(|(index, value)| b.get(index) == Some(value))
        };
        self.len == other.len
            && self.fill == other.fill
            && covers(self, other)
            && covers(other, self)
    }
}
impl<T: Eq> Eq for TaxidTable<T> {}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn large_taxids_use_no_memory_for_the_gap() {
        let mut table = TaxidTable::new(0);
        assert!(table.is_empty());
        for (taxid, value) in [(TaxId::MAX, 5), (3, 1), (DENSE_TAXIDS as TaxId, 2)] {
            table.set(taxid, value);
        }
        assert_eq!(table.len(), TaxId::MAX as usize + 1);
        assert_eq!(table.dense.len(), 4);
        assert_eq!(table.sparse.len(), 2);
        assert_eq!((table[0], table[3], table[4]), (0, 1, 0));
        assert_eq!(table[DENSE_TAXIDS], 2);
        assert_eq!(table[DENSE_TAXIDS + 1], 0);
        assert_eq!(table[TaxId::MAX as usize], 5);
        assert_eq!(table.get(table.len()), None);
    }

    #[test]
    fn elements_are_visited_in_order_and_compared_by_value() {
        let mut set = TaxidTable::new(0u8);
        set.set(DENSE_TAXIDS as TaxId + 2, 7);
        set.set(1, 9);
        set.grow(DENSE_TAXIDS + 5);
        let mut pushed = TaxidTable::new(0u8);
        let (mut values, mut gaps) = (Vec::new(), Vec::new());
        set.try_for_each(
            |&value| {
                values.push(value);
                Ok::<_, ()>(())
            },
            |n| {
                gaps.push(n);
                Ok(())
            },
        )
        .unwrap();
        assert_eq!(values, [0, 9, 7]);
        assert_eq!(gaps, [DENSE_TAXIDS, 2]);
        for index in 0..set.len() {
            pushed.push(set[index]);
        }
        assert_eq!(pushed.sparse.len(), 1);
        assert_eq!(pushed, set);
        pushed.push(0);
        assert_ne!(pushed, set);
    }
}
