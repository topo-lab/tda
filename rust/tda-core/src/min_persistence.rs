//! The `minPersistence` filter of every function that returns a persistence
//! diagram (GUDHI's `min_persistence`): a finite pair is kept when `death -
//! birth > min_persistence`, an essential pair (`death = +inf`) always. Until
//! 2026-10-15 the TypeScript wrapper applied it (`isLong`, `longPairs`,
//! `keepRows`, `keepEntries` in src/diagram_of.ts); the same test in the same
//! order keeps the same pairs, in the same order.

use crate::rips::{Representatives, RipsRepresentatives};

/// Whether the pair `(birth, death)` is kept at `min_persistence`.
#[inline]
pub fn is_long(birth: f64, death: f64, min_persistence: f64) -> bool {
    death == f64::INFINITY || death - birth > min_persistence
}

/// The pairs `[dim, birth, death, ...]` that [`is_long`] keeps, in order.
pub fn long_pairs(flat: &[f64], min_persistence: f64) -> Vec<f64> {
    memory_phase::capacity_collect!(flat
        .chunks_exact(3)
        .filter(|p| is_long(p[1], p[2], min_persistence))
        .flatten()
        .copied())
}

/// A Rips diagram with representatives without the pairs [`is_long`]
/// leaves out and their representatives; the kept representatives point at
/// their pairs' new indices. Orders are kept.
pub fn long_representatives(r: RipsRepresentatives, min_persistence: f64) -> RipsRepresentatives {
    let mut kept = memory_phase::capacity_repeat!(u32::MAX, r.pairs.len(), (r.pairs.len()) as u64);
    let mut pairs = memory_phase::capacity_vec!(r.pairs.len(), (r.pairs.len()) as u64);
    for (p, pair) in r.pairs.iter().enumerate() {
        if is_long(pair.birth, pair.death, min_persistence) {
            kept[p] = pairs.len() as u32;
            pairs.push(*pair);
        }
    }
    let reps = r.representatives;
    let mut out = Representatives {
        pair: Vec::new(),
        simplex_start: vec![0],
        vertex_start: vec![0],
        vertices: Vec::new(),
        coefficients: Vec::new(),
    };
    for (i, &p) in reps.pair.iter().enumerate() {
        if kept[p as usize] == u32::MAX {
            continue;
        }
        out.pair.push(kept[p as usize]);
        let (s0, s1) = (
            reps.simplex_start[i] as usize,
            reps.simplex_start[i + 1] as usize,
        );
        let (v0, v1) = (
            reps.vertex_start[i] as usize,
            reps.vertex_start[i + 1] as usize,
        );
        out.coefficients
            .extend_from_slice(&reps.coefficients[s0..s1]);
        out.vertices.extend_from_slice(&reps.vertices[v0..v1]);
        out.simplex_start.push(out.coefficients.len() as u32);
        out.vertex_start.push(out.vertices.len() as u32);
    }
    RipsRepresentatives {
        pairs,
        representatives: out,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Pair;

    #[test]
    fn keeps_long_and_essential_pairs_in_order() {
        let inf = f64::INFINITY;
        let flat = [
            0.0,
            0.0,
            inf,
            1.0,
            0.5,
            0.75,
            1.0,
            0.25,
            0.75,
            2.0,
            1.0,
            1.0 + 1e-12,
            0.0,
            -inf,
            inf,
        ];
        assert_eq!(
            long_pairs(&flat, 0.25),
            vec![0.0, 0.0, inf, 1.0, 0.25, 0.75, 0.0, -inf, inf]
        );
        assert_eq!(long_pairs(&flat, 0.0), flat.to_vec());
        // at exactly the cut a pair goes: death - birth > cut is strict
        assert_eq!(long_pairs(&flat, 0.5), vec![0.0, 0.0, inf, 0.0, -inf, inf]);
        assert!(long_pairs(&[], 1.0).is_empty());
        // an essential class born at +inf: death - birth is NaN, and it is kept
        assert_eq!(long_pairs(&[0.0, inf, inf], 1.0), vec![0.0, inf, inf]);
    }

    #[test]
    fn drops_the_representatives_of_dropped_pairs() {
        let pair = |dim, birth, death| Pair { dim, birth, death };
        let r = RipsRepresentatives {
            pairs: vec![
                pair(0, 0.0, 1.0),
                pair(1, 0.5, 0.6),
                pair(1, 0.2, 2.0),
                pair(0, 0.0, f64::INFINITY),
            ],
            representatives: Representatives {
                pair: vec![0, 1, 2, 3],
                simplex_start: vec![0, 1, 4, 8, 9],
                vertex_start: vec![0, 2, 8, 16, 17],
                vertices: (0..17).collect(),
                coefficients: (0..9).collect(),
            },
        };
        let long = long_representatives(r.clone(), 0.5);
        assert_eq!(long.pairs, vec![r.pairs[0], r.pairs[2], r.pairs[3]]);
        let reps = long.representatives;
        assert_eq!(reps.pair, vec![0, 1, 2]);
        assert_eq!(reps.simplex_start, vec![0, 1, 5, 6]);
        assert_eq!(reps.vertex_start, vec![0, 2, 10, 11]);
        assert_eq!(reps.coefficients, vec![0, 4, 5, 6, 7, 8]);
        let mut v: Vec<u32> = (0..2).collect();
        v.extend(8..17);
        assert_eq!(reps.vertices, v);
        assert_eq!(long_representatives(r.clone(), 0.0), r);
    }
}
