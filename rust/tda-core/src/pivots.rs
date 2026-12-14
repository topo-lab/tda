//! Open-addressing hash map from simplex key to column slot.

const EMPTY: u64 = u64::MAX;

/// `u64 -> u32` map with linear probing. Keys never equal `u64::MAX`
/// (a rank of `u32::MAX` is never assigned).
#[derive(Clone, Debug)]
pub(crate) struct PivotMap {
    keys: Vec<u64>,
    vals: Vec<u32>,
    shift: u32,
    len: usize,
}

#[inline(always)]
fn hash(k: u64, shift: u32) -> usize {
    (k.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> shift) as usize
}

impl PivotMap {
    pub fn with_capacity(cap: usize) -> Self {
        let mut bits = 4u32;
        while (1usize << bits) < cap.saturating_mul(2) {
            bits += 1;
        }
        PivotMap {
            keys: memory_phase::capacity_repeat!(EMPTY, 1 << bits, (1u64) << ((bits) as u64)),
            vals: memory_phase::capacity_repeat!(0, 1 << bits, (1u64) << ((bits) as u64)),
            shift: 64 - bits,
            len: 0,
        }
    }

    #[inline]
    pub fn get(&self, k: u64) -> Option<u32> {
        let mask = self.keys.len() - 1;
        let mut i = hash(k, self.shift);
        loop {
            let s = self.keys[i];
            if s == k {
                return Some(self.vals[i]);
            }
            if s == EMPTY {
                return None;
            }
            i = (i + 1) & mask;
        }
    }

    #[inline]
    pub fn contains(&self, k: u64) -> bool {
        self.get(k).is_some()
    }

    pub fn insert(&mut self, k: u64, v: u32) {
        debug_assert_ne!(k, EMPTY);
        if (self.len + 1) * 2 > self.keys.len() {
            self.grow();
        }
        let mask = self.keys.len() - 1;
        let mut i = hash(k, self.shift);
        loop {
            let s = self.keys[i];
            if s == EMPTY {
                self.keys[i] = k;
                self.vals[i] = v;
                self.len += 1;
                return;
            }
            if s == k {
                self.vals[i] = v;
                return;
            }
            i = (i + 1) & mask;
        }
    }

    fn grow(&mut self) {
        let old_keys = core::mem::take(&mut self.keys);
        let old_vals = core::mem::take(&mut self.vals);
        let bits = 64 - self.shift + 1;
        self.keys = memory_phase::capacity_repeat!(EMPTY, 1 << bits, (1u64) << ((bits) as u64));
        self.vals = memory_phase::capacity_repeat!(0, 1 << bits, (1u64) << ((bits) as u64));
        self.shift = 64 - bits;
        self.len = 0;
        for (k, v) in old_keys.into_iter().zip(old_vals) {
            if k != EMPTY {
                self.insert(k, v);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn roundtrip() {
        let mut m = PivotMap::with_capacity(1);
        for i in 0..10_000u64 {
            m.insert(i * 0x1_0000_0001, i as u32);
        }
        assert_eq!(m.len, 10_000);
        for i in 0..10_000u64 {
            assert_eq!(m.get(i * 0x1_0000_0001), Some(i as u32));
        }
        assert_eq!(m.get(3), None);
        assert!(m.contains(0));
        m.insert(0, 17);
        assert_eq!(m.get(0), Some(17));
        assert_eq!(m.len, 10_000);
    }
}
