//! A set of indices with constant-depth toggle and maximum: the working
//! column of the reductions over Z/2.
//!
//! A 64-ary tree of bit masks (the structure of PHAT's `bit_tree_column`,
//! Bauer, Kerber, Reininghaus and Wagner, "PHAT: Persistent Homology
//! Algorithms Toolbox", J. Symbolic Comput. 78, 2017, section 3): level 0
//! holds one bit per index, and a bit of level `l + 1` says whether a word of
//! level `l` is non-zero. Adding a column toggles its indices; the pivot is
//! the largest index, found by one leading-zero count per level.

/// A subset of `0..n` under symmetric difference.
#[derive(Clone, Debug)]
pub(super) struct BitTree {
    /// `levels[0]` is the set; the last level is one word.
    levels: Vec<Vec<u64>>,
}

impl BitTree {
    /// The empty subset of `0..n`.
    pub(super) fn new(n: usize) -> BitTree {
        let mut levels = Vec::new();
        let mut len = n.max(1);
        loop {
            let words = len.div_ceil(64);
            levels.push(vec![0u64; words]);
            if words == 1 {
                break;
            }
            len = words;
        }
        BitTree { levels }
    }

    /// Adds `i` if absent, removes it if present.
    #[inline]
    pub(super) fn toggle(&mut self, i: u32) {
        let mut idx = i as usize;
        for level in &mut self.levels {
            let w = idx >> 6;
            let before = level[w];
            let after = before ^ (1u64 << (idx & 63));
            level[w] = after;
            // The parent bit changes only when the word becomes zero or
            // stops being zero.
            if (before == 0) == (after == 0) {
                return;
            }
            idx = w;
        }
    }

    /// Symmetric difference with a list of distinct indices.
    #[inline]
    pub(super) fn add(&mut self, column: &[u32]) {
        for &i in column {
            self.toggle(i);
        }
    }

    /// The largest index, if any.
    #[inline]
    pub(super) fn max(&self) -> Option<u32> {
        let top = self.levels.len() - 1;
        if self.levels[top][0] == 0 {
            return None;
        }
        let mut w = 0usize;
        for level in self.levels.iter().rev() {
            let word = level[w];
            w = (w << 6) | (63 - word.leading_zeros() as usize);
        }
        Some(w as u32)
    }

    /// Removes and returns the largest index.
    #[inline]
    pub(super) fn pop_max(&mut self) -> Option<u32> {
        let m = self.max()?;
        self.toggle(m);
        Some(m)
    }

    /// Empties the set into `out` (cleared first), indices increasing.
    pub(super) fn drain_into(&mut self, out: &mut Vec<u32>) {
        out.clear();
        while let Some(m) = self.pop_max() {
            out.push(m);
        }
        out.reverse();
    }
}

#[cfg(test)]
mod tests {
    use super::BitTree;
    use std::collections::BTreeSet;

    #[test]
    fn agrees_with_a_sorted_set() {
        for n in [1usize, 2, 63, 64, 65, 4095, 4096, 4097, 300_000] {
            let mut tree = BitTree::new(n);
            let mut set = BTreeSet::new();
            let mut state = 0x9e37_79b9_7f4a_7c15u64 ^ n as u64;
            for _ in 0..2000 {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                let i = (state % n as u64) as u32;
                tree.toggle(i);
                if !set.remove(&i) {
                    set.insert(i);
                }
                assert_eq!(tree.max(), set.iter().next_back().copied());
            }
            let mut out = Vec::new();
            tree.drain_into(&mut out);
            assert_eq!(out, set.into_iter().collect::<Vec<_>>());
            assert_eq!(tree.max(), None);
        }
    }
}
