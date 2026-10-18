//! Pairing the new faces of a Bowyer-Watson cavity.
//!
//! The new cells of an insertion are glued to each other along the faces
//! they share: in 3D the faces through the new site and an edge of the
//! cavity's boundary, keyed by that edge, in 2D the edges through the new
//! site, keyed by the other vertex. The boundary of a cavity is a closed
//! manifold, so every key occurs exactly twice, and the pairing (hence the
//! adjacency) is the same however it is found. Sorting the keys found it in
//! O(m log m); this open-addressing table finds it in O(m) expected, with a
//! load factor of at most 1/4. Entries are stamped with the cavity they
//! belong to, so the table is never cleared between cavities.

/// One entry: a face waiting for its twin.
#[derive(Clone, Copy, Default)]
struct Slot {
    key: u64,
    stamp: u32,
    cell: u32,
    face: u8,
}

/// The pairing table, reused across the insertions of one triangulation.
#[derive(Default)]
pub(crate) struct FacePairs {
    slots: Vec<Slot>,
    stamp: u32,
    mask: usize,
}

impl FacePairs {
    /// Starts a cavity of `faces` new faces (each key twice).
    #[cfg(test)]
    pub(crate) fn begin(&mut self, faces: usize) {
        self.try_begin(faces).unwrap();
    }

    /// Starts a cavity, returning an allocation error before changing the table.
    pub(crate) fn try_begin(&mut self, faces: usize) -> Result<(), crate::Error> {
        let size = faces
            .checked_mul(2)
            .and_then(usize::checked_next_power_of_two)
            .ok_or_else(|| crate::memory::failure::<Slot>(usize::MAX))?
            .max(16);
        if self.slots.len() < size {
            self.slots
                .try_reserve_exact(size - self.slots.len())
                .map_err(|_| crate::memory::failure::<Slot>(size))?;
            self.slots.resize(size, Slot::default());
        }
        self.mask = size - 1;
        self.stamp = self.stamp.wrapping_add(1);
        if self.stamp == 0 {
            // Wrapped: forget every entry once every 2^32 cavities.
            self.slots.iter_mut().for_each(|s| s.stamp = 0);
            self.stamp = 1;
        }
        Ok(())
    }

    /// Adds face `face` of cell `cell` under `key`. Returns the cell and face
    /// added earlier under the same key in this cavity, if any.
    #[inline]
    pub(crate) fn add(&mut self, key: u64, cell: u32, face: u8) -> Option<(u32, u8)> {
        let mut i = (key.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 32) as usize & self.mask;
        loop {
            let s = &mut self.slots[i];
            if s.stamp != self.stamp {
                *s = Slot {
                    key,
                    stamp: self.stamp,
                    cell,
                    face,
                };
                return None;
            }
            if s.key == key {
                debug_assert_ne!(s.face, u8::MAX, "a key occurs at most twice in a cavity");
                let twin = (s.cell, s.face);
                if cfg!(debug_assertions) {
                    s.face = u8::MAX;
                }
                return Some(twin);
            }
            i = (i + 1) & self.mask;
        }
    }

    #[cfg(test)]
    fn force_stamp(&mut self, stamp: u32) {
        self.stamp = stamp;
    }
}

#[cfg(test)]
mod tests {
    use super::FacePairs;

    fn xorshift(seed: u64) -> impl FnMut() -> u64 {
        let mut s = seed;
        move || {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            s
        }
    }

    /// Each key twice, in a shuffled order: every face is paired with the
    /// other face of its key, once, as sorting by key and taking pairs did.
    #[test]
    fn every_key_pairs_its_two_faces() {
        let mut r = xorshift(5);
        let mut pairs = FacePairs::default();
        for round in 0..2_000 {
            // Sizes that grow and shrink, so the table is reused at every size.
            let keys = 1 + (r() % [3, 40, 400][round % 3]) as usize;
            let mut faces: Vec<(u64, u32, u8)> = Vec::new();
            for k in 0..keys {
                // Edge keys as the triangulations make them, lo < hi, the
                // vertex at infinity (u32::MAX) included.
                let lo = (r() % 1_000) as u32 + 1_000 * k as u32;
                let hi = if r() % 5 == 0 {
                    u32::MAX
                } else {
                    lo + 1 + (r() % 7) as u32
                };
                let key = (u64::from(lo) << 32) | u64::from(hi);
                faces.push((key, (2 * k) as u32, (r() % 4) as u8));
                faces.push((key, (2 * k + 1) as u32, (r() % 4) as u8));
            }
            for i in (1..faces.len()).rev() {
                let j = (r() % (i as u64 + 1)) as usize;
                faces.swap(i, j);
            }
            pairs.begin(faces.len());
            let mut got: Vec<((u32, u8), (u32, u8))> = Vec::new();
            for &(key, cell, face) in &faces {
                if let Some(twin) = pairs.add(key, cell, face) {
                    got.push((twin, (cell, face)));
                }
            }
            let mut want: Vec<((u32, u8), (u32, u8))> = Vec::new();
            for &(key, cell, face) in &faces {
                let twin = faces
                    .iter()
                    .find(|&&(k2, c2, _)| k2 == key && c2 != cell)
                    .map(|&(_, c2, f2)| (c2, f2))
                    .unwrap();
                if faces.iter().position(|f| f.1 == cell).unwrap()
                    > faces.iter().position(|f| f.1 == twin.0).unwrap()
                {
                    want.push((twin, (cell, face)));
                }
            }
            assert_eq!(got, want, "round {round}");
        }
    }

    /// The stamp that tells this cavity's entries from older ones wraps
    /// around without pairing a face with a stale entry.
    #[test]
    fn the_stamp_wraps_around() {
        let mut pairs = FacePairs::default();
        pairs.begin(4);
        assert_eq!(pairs.add(7, 1, 0), None);
        pairs.force_stamp(u32::MAX - 1);
        for _ in 0..4 {
            pairs.begin(4);
            assert_eq!(pairs.add(7, 2, 1), None);
            assert_eq!(pairs.add(9, 3, 2), None);
            assert_eq!(pairs.add(7, 4, 3), Some((2, 1)));
            assert_eq!(pairs.add(9, 5, 0), Some((3, 2)));
        }
    }
}
