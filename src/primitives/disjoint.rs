//! Dense disjoint sets for topology binding, with no vertex hashing.
use super::{SpiceResult, filled_vec};

#[expect(
    clippy::redundant_pub_crate,
    reason = "crate-scoped re-export is necessary while unreachable_pub prohibits public visibility"
)]
pub(crate) struct DenseSets {
    parent: Vec<usize>,
    rank: Vec<u8>,
}

impl DenseSets {
    pub(crate) fn new(count: usize) -> SpiceResult<Self> {
        let mut parent = filled_vec(count, 0, "topology component parents")?;
        for (index, slot) in parent.iter_mut().enumerate() {
            *slot = index;
        }
        Ok(Self {
            parent,
            rank: filled_vec(count, 0, "topology component ranks")?,
        })
    }

    pub(crate) fn find(&self, mut index: usize) -> usize {
        while self.parent[index] != index {
            index = self.parent[index];
        }
        index
    }

    fn compress(&mut self, mut index: usize) -> usize {
        let root = self.find(index);
        while self.parent[index] != index {
            let next = self.parent[index];
            self.parent[index] = root;
            index = next;
        }
        root
    }

    pub(crate) fn equiv(&self, a: usize, b: usize) -> bool {
        self.find(a) == self.find(b)
    }

    /// Equal-rank joins retain the first representative. Mutual-inductance
    /// group validation retains the established representative ordering.
    pub(crate) fn union(&mut self, a: usize, b: usize) {
        let mut a = self.compress(a);
        let mut b = self.compress(b);
        if a == b {
            return;
        }
        if self.rank[a] < self.rank[b] {
            std::mem::swap(&mut a, &mut b);
        }
        self.parent[b] = a;
        if self.rank[a] == self.rank[b] {
            self.rank[a] += 1;
        }
    }

    pub(crate) fn into_labels(mut self) -> Vec<usize> {
        for index in 0..self.parent.len() {
            self.compress(index);
        }
        self.parent
    }

    /// Contiguous component labels ordered by the first member, independent
    /// of join direction. In particular isolated vertices receive a label.
    pub(crate) fn into_partition(self) -> SpiceResult<Vec<usize>> {
        let mut labels = self.into_labels();
        let mut by_root = filled_vec(labels.len(), usize::MAX, "topology component labels")?;
        let mut next = 0;
        for label in &mut labels {
            let id = &mut by_root[*label];
            if *id == usize::MAX {
                *id = next;
                next += 1;
            }
            *label = *id;
        }
        Ok(labels)
    }
}

#[cfg(test)]
mod tests {
    use super::DenseSets;

    #[test]
    fn representative_and_canonical_partition_have_distinct_ordering() {
        let mut sets = DenseSets::new(8).unwrap();
        sets.union(5, 0);
        sets.union(4, 3);
        sets.union(4, 5);
        sets.union(3, 5);
        sets.union(7, 2);
        sets.union(2, 2);
        assert!(sets.equiv(0, 3));
        assert_eq!(sets.find(0), 4);
        assert!(!sets.equiv(0, 2));
        assert_eq!(sets.into_partition().unwrap(), [0, 1, 2, 0, 0, 0, 3, 2]);
        assert!(
            DenseSets::new(0)
                .unwrap()
                .into_partition()
                .unwrap()
                .is_empty()
        );
    }
}
