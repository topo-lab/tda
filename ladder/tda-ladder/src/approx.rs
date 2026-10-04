//! The source-sink interval approximation of a CL(n) module and its connected
//! persistence diagram ([HNOX] = arXiv:2310.03649, §3.2 and §4.2).
//!
//! 1. ξss-compressed multiplicities (Definition 3.16 with the source-sink
//!    essential assignment of Example 3.14 / Remark 4.9):
//!    `c(I) = d_{tour_ξ(I)(M)}(tour_ξ(I)(V_I))`, the multiplicity of the
//!    longest interval in the tour along the course `ξss(I)`.
//! 2. The interval approximation `δ` (Definition 3.25, (3.1)):
//!    `c(I) = Σ_{J ≥ I} δ(J)`, inverted by the Möbius formula of Remark 3.26,
//!    `δ(I) = Σ_{S ⊆ Cov I} (−1)^{#S} c(⋁S)`.
//! 3. `δ̃` (Definition 4.5): on a one-row interval, `δ` plus the `δ` of every
//!    two-row interval with that row part; on a two-row interval, `δ`.
//!    Proposition 4.6: `δ̃` on a row is the persistence diagram of that row.
//! 4. The connected persistence diagram (Definition 4.7): `T_2 ∋ (b, d) ↦
//!    δ̃([b, d−1]_2)`, `T_1 ∋ (d, b) ↦ δ̃([b, d−1]_1)`, and a segment
//!    `((b2, d2), (d1, b1)) ↦ δ̃([b2, d2−1]_2 ⊔ [b1, d1−1]_1)` — death
//!    exclusive.
//!
//! From data, step 1 needs no representation: the course `ξss(I)` of every
//! two-row interval `[b2,d2]_2 ⊔ [b1,d1]_1` is a sub-walk of the single walk
//!
//! ```text
//! (1,2) → (2,2) → … → (d2,2) ← (b1,1) → (b1+1,1) → … → (n,1)
//! ```
//!
//! that depends only on `(b1, d2)`: the course visits `(b2,2)` (if
//! `b2 < b1`), `(d2,2)`, `(b1,1)`, and `(d1,1)` (if `d1 > d2`), in walk
//! order, and every step between consecutive course vertices runs one way
//! along the walk. So one zigzag persistence computation per pair
//! `b1 ≤ d2` — `n(n+1)/2` in all — gives every `c`; the walk for
//! `(b1, d2) = (1, n)` also covers both rows, i.e. the one-row intervals.

use crate::complex::LadderFiltration;
use crate::courses::{walk_ops, Buckets};
use crate::error::LadderError;
use crate::field::Field;
use crate::ladder::{cover, intervals, join, Interval, IntervalIndex, Vertex};
use crate::repr::Module;
use crate::zigzag::{barcode, checkpoint_ranges, cover_counts};

/// `c^ξss_M(I)` for every interval of CL(n), in the order of
/// [`crate::ladder::intervals`], for `M = H_q(X)`, by zigzag persistence.
pub fn ss_compressed_multiplicities(
    lf: &LadderFiltration,
    q: u8,
    field: Field,
) -> Result<Vec<u64>, LadderError> {
    let n = lf.n();
    let lf = lf.truncated(q + 1);
    let buckets = Buckets::new(&lf);
    let idx = IntervalIndex::new(n);
    let mut c = vec![0u64; idx.len()];
    let mut path = Vec::with_capacity(2 * n as usize);
    for b1 in 1..=n {
        for d2 in b1..=n {
            path.clear();
            path.extend((1..=d2).map(|col| Vertex::new(col, 2)));
            path.extend((b1..=n).map(|col| Vertex::new(col, 1)));
            let (ops, checkpoints) = walk_ops(&lf, &buckets, &path)?;
            let bars = barcode(&lf, &ops, field, q)?;
            let k = path.len();
            let cnt = cover_counts(&checkpoint_ranges(&bars, &checkpoints), k);
            let at = |x: usize, y: usize| cnt[x * k + y];
            let up = |col: u32| (col - 1) as usize;
            let lo = |col: u32| d2 as usize + (col - b1) as usize;
            for b2 in 1..=b1 {
                for d1 in d2..=n {
                    let x = if b2 < b1 { up(b2) } else { up(d2) };
                    let y = if d1 > d2 { lo(d1) } else { lo(b1) };
                    c[idx.index(&Interval::two_row(b2, d2, b1, d1))] = at(x, y);
                }
            }
            if b1 == 1 && d2 == n {
                for b in 1..=n {
                    for d in b..=n {
                        c[idx.index(&Interval::upper_row(b, d))] = at(up(b), up(d));
                        c[idx.index(&Interval::lower_row(b, d))] = at(lo(b), lo(d));
                    }
                }
            }
        }
    }
    Ok(c)
}

/// The same numbers from an explicit module, by dense linear algebra (the
/// oracle).
pub fn ss_compressed_from_module(m: &Module, field: Field) -> Vec<u64> {
    intervals(m.n())
        .iter()
        .map(|iv| m.tour_rank(field, &iv.ss_course()) as u64)
        .collect()
}

/// `δ` from `c` by the Möbius formula of Remark 3.26:
/// `δ(I) = Σ_{S ⊆ Cov I} (−1)^{#S} c(⋁S)`.
pub fn mobius(n: u32, c: &[u64]) -> Vec<i64> {
    let idx = IntervalIndex::new(n);
    assert_eq!(c.len(), idx.len(), "one value per interval of CL({n})");
    intervals(n)
        .iter()
        .map(|iv| {
            let cov = cover(n, iv);
            let mut total = 0i64;
            for mask in 0u32..(1 << cov.len()) {
                let s: Vec<Interval> = (0..cov.len())
                    .filter(|k| mask >> k & 1 == 1)
                    .map(|k| cov[k])
                    .collect();
                let j = if s.is_empty() {
                    *iv
                } else {
                    join(n, &s).expect("subsets of a cover have a join in CL(n)")
                };
                let v = c[idx.index(&j)] as i64;
                total += if mask.count_ones() % 2 == 0 { v } else { -v };
            }
            total
        })
        .collect()
}

/// `δ` from `c` by the defining recursion of Remark 3.26 (top down:
/// `δ(J) = c(J) − Σ_{I > J} δ(I)`). Quadratic in the number of intervals; the
/// tests compare it with [`mobius`].
pub fn mobius_recursive(n: u32, c: &[u64]) -> Vec<i64> {
    let all = intervals(n);
    let mut order: Vec<usize> = (0..all.len()).collect();
    order.sort_by_key(|&i| std::cmp::Reverse(all[i].size()));
    let mut delta = vec![0i64; all.len()];
    for &j in &order {
        let above: i64 = (0..all.len())
            .filter(|&i| i != j && all[j].leq(&all[i]))
            .map(|i| delta[i])
            .sum();
        delta[j] = c[j] as i64 - above;
    }
    delta
}

/// `δ̃` of Definition 4.5, from `δ`, in interval order.
pub fn delta_tilde(n: u32, delta: &[i64]) -> Vec<i64> {
    let idx = IntervalIndex::new(n);
    let all = intervals(n);
    let mut out = delta.to_vec();
    for (i, iv) in all.iter().enumerate() {
        if let (Some((b2, d2)), Some((b1, d1))) = (iv.upper, iv.lower) {
            out[idx.index(&Interval::upper_row(b2, d2))] += delta[i];
            out[idx.index(&Interval::lower_row(b1, d1))] += delta[i];
        }
    }
    out
}

/// One point of a persistence diagram, interval ends inclusive.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct RowPoint {
    pub birth: u32,
    /// Inclusive: the class is alive at `birth..=last`.
    pub last: u32,
    pub multiplicity: i64,
}

/// One coupling `[b2,d2]_2 ⊔ [b1,d1]_1` (ends inclusive) with its `δ`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Coupling {
    pub upper: (u32, u32),
    pub lower: (u32, u32),
    pub multiplicity: i64,
}

/// The connected persistence diagram (Definition 4.7), non-zero elements only,
/// interval ends inclusive (add 1 to a `last` for the exclusive death).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ConnectedDiagram {
    pub n: u32,
    pub upper: Vec<RowPoint>,
    pub lower: Vec<RowPoint>,
    pub couplings: Vec<Coupling>,
}

/// Everything the approximation produces, in interval order.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Approximation {
    pub n: u32,
    pub compressed: Vec<u64>,
    pub delta: Vec<i64>,
    pub delta_tilde: Vec<i64>,
}

impl Approximation {
    pub fn from_compressed(n: u32, compressed: Vec<u64>) -> Self {
        let delta = mobius(n, &compressed);
        let delta_tilde = delta_tilde(n, &delta);
        Approximation {
            n,
            compressed,
            delta,
            delta_tilde,
        }
    }

    /// Proposition 6.2: a negative `δ` witnesses a non-interval summand.
    pub fn has_negative(&self) -> bool {
        self.delta.iter().any(|&d| d < 0)
    }

    pub fn diagram(&self) -> ConnectedDiagram {
        let mut d = ConnectedDiagram {
            n: self.n,
            upper: Vec::new(),
            lower: Vec::new(),
            couplings: Vec::new(),
        };
        for (i, iv) in intervals(self.n).iter().enumerate() {
            let m = self.delta_tilde[i];
            if m == 0 {
                continue;
            }
            match (iv.upper, iv.lower) {
                (Some((b, l)), None) => d.upper.push(RowPoint {
                    birth: b,
                    last: l,
                    multiplicity: m,
                }),
                (None, Some((b, l))) => d.lower.push(RowPoint {
                    birth: b,
                    last: l,
                    multiplicity: m,
                }),
                (Some(u), Some(l)) => d.couplings.push(Coupling {
                    upper: u,
                    lower: l,
                    multiplicity: m,
                }),
                (None, None) => unreachable!(),
            }
        }
        d
    }
}

/// The source-sink interval approximation of `H_q(X)`, from data.
pub fn approximate(
    lf: &LadderFiltration,
    q: u8,
    field: Field,
) -> Result<Approximation, LadderError> {
    let c = ss_compressed_multiplicities(lf, q, field)?;
    Ok(Approximation::from_compressed(lf.n(), c))
}

/// The source-sink interval approximation of an explicit module (dense).
pub fn approximate_module(m: &Module, field: Field) -> Approximation {
    Approximation::from_compressed(m.n(), ss_compressed_from_module(m, field))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::homology::homology_module;
    use crate::models::{clique_ladder, random_ladder};
    use crate::rng::SplitMix64;

    #[test]
    fn mobius_formula_equals_recursion() {
        let mut rng = SplitMix64::new(11);
        for n in 1..=7 {
            for _ in 0..5 {
                let c: Vec<u64> = (0..crate::ladder::interval_count(n))
                    .map(|_| rng.below(9))
                    .collect();
                assert_eq!(mobius(n, &c), mobius_recursive(n, &c), "n = {n}");
            }
        }
    }

    #[test]
    fn zigzag_family_matches_dense_oracle() {
        let mut rng = SplitMix64::new(5);
        for trial in 0..80 {
            let n = rng.range(1, 6) as u32;
            let lf = if trial % 2 == 0 {
                random_ladder(&mut rng, n, 7, 0.6, 0.4)
            } else {
                clique_ladder(&mut rng, 6, n, 2)
            };
            for p in [2u32, 3, 7] {
                let f = Field::new(p).unwrap();
                for q in 0..=1u8 {
                    let m = homology_module(&lf, q, f).unwrap();
                    let dense = ss_compressed_from_module(&m, f);
                    let zz = ss_compressed_multiplicities(&lf, q, f).unwrap();
                    assert_eq!(zz, dense, "trial {trial} n={n} p={p} q={q}");
                }
            }
        }
    }
}
