//! Working column of the reduction: a binary min-heap of (key, coefficient)
//! entries in which equal keys are summed lazily when they reach the top.

use crate::field::Field;

/// A matrix entry: simplex key and coefficient (`()` over Z/2).
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Entry<E> {
    pub key: u64,
    pub c: E,
}

pub(crate) struct MinHeap<E> {
    v: Vec<Entry<E>>,
}

impl<E: Copy> MinHeap<E> {
    pub fn new() -> Self {
        MinHeap { v: Vec::new() }
    }

    #[inline]
    pub fn clear(&mut self) {
        self.v.clear();
    }

    #[inline]
    pub fn push(&mut self, e: Entry<E>) {
        let mut i = self.v.len();
        self.v.push(e);
        while i > 0 {
            let p = (i - 1) / 2;
            if self.v[p].key <= e.key {
                break;
            }
            self.v[i] = self.v[p];
            i = p;
        }
        self.v[i] = e;
    }

    #[inline]
    fn pop(&mut self) -> Option<Entry<E>> {
        let last = self.v.pop()?;
        let n = self.v.len();
        if n == 0 {
            return Some(last);
        }
        let top = self.v[0];
        // Sift the hole at the root down, then drop `last` into it.
        let mut i = 0;
        loop {
            let l = 2 * i + 1;
            if l >= n {
                break;
            }
            let r = l + 1;
            let c = if r < n && self.v[r].key < self.v[l].key {
                r
            } else {
                l
            };
            if self.v[c].key >= last.key {
                break;
            }
            self.v[i] = self.v[c];
            i = c;
        }
        self.v[i] = last;
        Some(top)
    }

    #[inline]
    fn peek_key(&self) -> Option<u64> {
        self.v.first().map(|e| e.key)
    }

    /// Removes and returns the smallest key with a nonzero total
    /// coefficient; entries with that key are consumed.
    #[inline]
    pub fn pop_pivot<F: Field<E = E>>(&mut self, f: &F) -> Option<Entry<E>> {
        while let Some(top) = self.pop() {
            if F::IS_Z2 {
                let mut odd = true;
                while self.peek_key() == Some(top.key) {
                    self.pop();
                    odd = !odd;
                }
                if odd {
                    return Some(top);
                }
            } else {
                let mut c = top.c;
                while self.peek_key() == Some(top.key) {
                    let e = self.pop().expect("peeked");
                    c = f.add(c, e.c);
                }
                if !f.is_zero(c) {
                    return Some(Entry { key: top.key, c });
                }
            }
        }
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field::{Zp, Z2};

    #[test]
    fn z2_cancels_pairs() {
        let mut h = MinHeap::new();
        for k in [5u64, 3, 5, 9, 3, 3, 1, 1] {
            h.push(Entry { key: k, c: () });
        }
        // 1 x2 (cancels), 3 x3 (odd), 5 x2, 9 x1.
        assert_eq!(h.pop_pivot(&Z2).map(|e| e.key), Some(3));
        assert_eq!(h.pop_pivot(&Z2).map(|e| e.key), Some(9));
        assert_eq!(h.pop_pivot(&Z2), None);
    }

    #[test]
    fn zp_sums() {
        let f = Zp::new(5);
        let mut h = MinHeap::new();
        for (k, c) in [(2u64, 2u32), (2, 3), (4, 1), (4, 1), (7, 4)] {
            h.push(Entry { key: k, c });
        }
        assert_eq!(h.pop_pivot(&f), Some(Entry { key: 4, c: 2 }));
        assert_eq!(h.pop_pivot(&f), Some(Entry { key: 7, c: 4 }));
        assert_eq!(h.pop_pivot(&f), None);
    }

    #[test]
    fn sorts() {
        let mut h = MinHeap::new();
        let mut s = 1u64;
        let mut keys = Vec::new();
        for _ in 0..500 {
            s = s.wrapping_mul(6364136223846793005).wrapping_add(1);
            let k = s >> 40;
            keys.push(k);
            h.push(Entry { key: k, c: 1u32 });
        }
        keys.sort_unstable();
        let mut got = Vec::new();
        while let Some(e) = h.pop() {
            got.push(e.key);
        }
        assert_eq!(got, keys);
    }
}
