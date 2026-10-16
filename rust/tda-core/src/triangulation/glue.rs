//! Pairing the new faces of a Bowyer-Watson cavity.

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
