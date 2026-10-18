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
        Self::try_with_capacity(cap).expect("pivot map allocation")
    }

    pub fn try_with_capacity(cap: usize) -> Result<Self, crate::Error> {
        let mut bits = 4u32;
        while (1usize << bits) < cap.saturating_mul(2) {
            bits += 1;
            if bits >= usize::BITS {
                return Err(crate::memory::failure::<u64>(usize::MAX));
            }
        }
        Ok(PivotMap {
            keys: crate::memory::filled(1 << bits, EMPTY)?,
            vals: crate::memory::filled(1 << bits, 0)?,
            shift: 64 - bits,
            len: 0,
        })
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
        self.try_insert(k, v).expect("pivot map allocation");
    }

    pub fn try_insert(&mut self, k: u64, v: u32) -> Result<(), crate::Error> {
        debug_assert_ne!(k, EMPTY);
        if (self.len + 1) * 2 > self.keys.len() {
            self.try_grow()?;
        }
        let mask = self.keys.len() - 1;
        let mut i = hash(k, self.shift);
        loop {
            let s = self.keys[i];
            if s == EMPTY {
                self.keys[i] = k;
                self.vals[i] = v;
                self.len += 1;
                return Ok(());
            }
            if s == k {
                self.vals[i] = v;
                return Ok(());
            }
            i = (i + 1) & mask;
        }
    }

    fn try_grow(&mut self) -> Result<(), crate::Error> {
        let cap = self
            .keys
            .len()
            .checked_mul(2)
            .ok_or_else(|| crate::memory::failure::<u64>(usize::MAX))?;
        let keys = crate::memory::filled(cap, EMPTY)?;
        let vals = crate::memory::filled(cap, 0)?;
        let old_keys = core::mem::replace(&mut self.keys, keys);
        let old_vals = core::mem::replace(&mut self.vals, vals);
        self.shift -= 1;
        self.len = 0;
        for (k, v) in old_keys.into_iter().zip(old_vals) {
            if k != EMPTY {
                self.try_insert(k, v)?;
            }
        }
        Ok(())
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
    }
}
