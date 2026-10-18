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

    #[allow(dead_code)]
    pub fn len(&self) -> usize {
        self.v.len()
    }

    #[inline]
    pub fn clear(&mut self) {
        self.v.clear();
    }

    #[cfg(test)]
    #[inline]
    pub fn push(&mut self, e: Entry<E>) {
        self.try_push(e).expect("heap allocation");
    }

    #[inline]
    pub fn try_push(&mut self, e: Entry<E>) -> Result<(), crate::Error> {
        let mut i = self.v.len();
        crate::memory::push(&mut self.v, e)?;
        while i > 0 {
            let p = (i - 1) / 2;
            if self.v[p].key <= e.key {
                break;
            }
            self.v[i] = self.v[p];
            i = p;
        }
        self.v[i] = e;
        Ok(())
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

/// Monotone min-queue (radix heap): every pushed key must be `>=` the last
/// popped key, which holds in the reductions because only entries above the
/// current pivot are ever added. Bucket `i` holds keys whose highest bit
/// differing from the last popped key is bit `i - 1`; bucket 0 holds keys
/// equal to it. Each entry moves to a strictly lower bucket when its bucket
/// is redistributed, so the amortized cost is small and independent of the
/// queue length.
pub(crate) struct RadixHeap<E> {
    last: u64,
    buckets: [Vec<Entry<E>>; 65],
    len: usize,
}

impl<E: Copy> RadixHeap<E> {
    pub fn new() -> Self {
        RadixHeap {
            last: 0,
            buckets: core::array::from_fn(|_| Vec::new()),
            len: 0,
        }
    }

    #[allow(dead_code)]
    pub fn len(&self) -> usize {
        self.len
    }

    #[inline]
    pub fn clear(&mut self) {
        if self.len > 0 {
            for b in &mut self.buckets {
                b.clear();
            }
        }
        self.len = 0;
        self.last = 0;
    }

    #[inline(always)]
    fn bucket(last: u64, k: u64) -> usize {
        (64 - (k ^ last).leading_zeros()) as usize
    }

    #[inline(always)]
    pub fn push(&mut self, e: Entry<E>) {
        self.try_push(e).expect("radix heap allocation");
    }
    #[inline(always)]
    pub fn try_push(&mut self, e: Entry<E>) -> Result<(), crate::Error> {
        debug_assert!(e.key >= self.last);
        crate::memory::push(&mut self.buckets[Self::bucket(self.last, e.key)], e)?;
        self.len += 1;
        Ok(())
    }

    /// Makes bucket 0 non-empty (holding the minimum), if the queue is.
    #[inline]
    fn try_settle(&mut self) -> Result<bool, crate::Error> {
        Ok({
            if !self.buckets[0].is_empty() {
                return Ok(true);
            }
            if self.len == 0 {
                return Ok(false);
            }
            let i = (1..65)
                .find(|&i| !self.buckets[i].is_empty())
                .expect("len > 0");
            let mut b = core::mem::take(&mut self.buckets[i]);
            let m = b.iter().map(|e| e.key).min().expect("non-empty");
            self.last = m;
            for e in b.drain(..) {
                crate::memory::push(&mut self.buckets[Self::bucket(m, e.key)], e)?;
            }
            // Keep the allocation for reuse.
            self.buckets[i] = b;
            true
        })
    }

    /// Sums the entries of equal keys and drops the keys whose total is
    /// zero. The queue's contents (each key with its total coefficient) do
    /// not change; its length does, which bounds the memory a working column
    /// takes when most of its entries cancel. `scratch` is reused.
    pub fn compact<F: Field<E = E>>(&mut self, f: &F, scratch: &mut Vec<Entry<E>>) {
        self.try_compact(f, scratch)
            .expect("radix heap compaction allocation");
    }
    pub fn try_compact<F: Field<E = E>>(
        &mut self,
        f: &F,
        scratch: &mut Vec<Entry<E>>,
    ) -> Result<(), crate::Error> {
        scratch.clear();
        scratch
            .try_reserve_exact(self.len)
            .map_err(|_| crate::memory::failure::<Entry<E>>(self.len))?;
        for b in &mut self.buckets {
            scratch.append(b);
        }
        scratch.sort_unstable_by_key(|e| e.key);
        self.len = 0;
        let mut i = 0;
        while i < scratch.len() {
            let key = scratch[i].key;
            let mut c = scratch[i].c;
            let mut j = i + 1;
            while j < scratch.len() && scratch[j].key == key {
                c = f.add(c, scratch[j].c);
                j += 1;
            }
            let keep = if F::IS_Z2 {
                (j - i) % 2 == 1
            } else {
                !f.is_zero(c)
            };
            if keep {
                crate::memory::push(
                    &mut self.buckets[Self::bucket(self.last, key)],
                    Entry { key, c },
                )?;
                self.len += 1;
            }
            i = j;
        }
        scratch.clear();
        Ok(())
    }

    /// Removes and returns the smallest key with a nonzero total
    /// coefficient; entries with that key are consumed.
    #[inline]
    pub fn pop_pivot<F: Field<E = E>>(&mut self, f: &F) -> Option<Entry<E>> {
        self.try_pop_pivot(f)
            .expect("radix heap redistribution allocation")
    }
    pub fn try_pop_pivot<F: Field<E = E>>(
        &mut self,
        f: &F,
    ) -> Result<Option<Entry<E>>, crate::Error> {
        while self.try_settle()? {
            let b = &mut self.buckets[0];
            let key = self.last;
            let n = b.len();
            self.len -= n;
            if F::IS_Z2 {
                let first = b[0];
                b.clear();
                if n % 2 == 1 {
                    return Ok(Some(first));
                }
            } else {
                let mut c = b[0].c;
                for e in &b[1..] {
                    c = f.add(c, e.c);
                }
                b.clear();
                if !f.is_zero(c) {
                    return Ok(Some(Entry { key, c }));
                }
            }
        }
        Ok(None)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field::{Zp, Z2};

    #[test]
    fn radix_matches_binary() {
        let mut s = 3u64;
        let mut next = || {
            s = s
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            s >> 20
        };
        let f = Zp::new(3);
        let mut a: MinHeap<u32> = MinHeap::new();
        let mut b: RadixHeap<u32> = RadixHeap::new();
        let mut last = 0u64;
        for round in 0..2000 {
            for _ in 0..(round % 7) {
                let k = last + 1 + next() % 1000;
                let c = (next() % 3) as u32;
                let e = Entry {
                    key: k,
                    c: if c == 0 { 1 } else { c },
                };
                a.push(e);
                b.push(e);
                if next() % 3 == 0 {
                    a.push(e);
                    b.push(e);
                }
            }
            let (x, y) = (a.pop_pivot(&f), b.pop_pivot(&f));
            assert_eq!(x, y);
            if let Some(e) = x {
                last = e.key;
            }
        }
        let mut z: RadixHeap<()> = RadixHeap::new();
        for k in [5u64, 3, 5, 9, 3, 3, 1, 1] {
            z.push(Entry { key: k, c: () });
        }
        assert_eq!(z.pop_pivot(&Z2).map(|e| e.key), Some(3));
        assert_eq!(z.pop_pivot(&Z2).map(|e| e.key), Some(9));
        assert_eq!(z.pop_pivot(&Z2), None);
    }

    /// Compacting between pops changes nothing a pop can see.
    fn compact_case<F: Field>(f: &F, coef: impl Fn(u64) -> F::E) {
        let mut s = 11u64;
        let mut next = || {
            s = s
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            s >> 24
        };
        let mut a: RadixHeap<F::E> = RadixHeap::new();
        let mut b: RadixHeap<F::E> = RadixHeap::new();
        let mut scratch = Vec::new();
        let mut last = 0u64;
        for round in 0..3000 {
            for _ in 0..(round % 11) {
                let k = last + 1 + next() % 300;
                let c = coef(next());
                for _ in 0..1 + next() % 3 {
                    a.push(Entry { key: k, c });
                    b.push(Entry { key: k, c });
                }
            }
            if round % 7 == 0 {
                b.compact(f, &mut scratch);
                assert!(b.len() <= a.len());
            }
            let (x, y) = (a.pop_pivot(f), b.pop_pivot(f));
            assert_eq!(x, y, "round {round}");
            if let Some(e) = x {
                last = e.key;
            }
        }
    }

    #[test]
    fn compact_keeps_the_contents() {
        compact_case(&Zp::new(5), |r| 1 + (r % 4) as u32);
        compact_case(&Z2, |_| ());
    }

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
