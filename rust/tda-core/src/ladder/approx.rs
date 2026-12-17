//! The source-sink interval approximation of a CL(n) module and its connected
//! persistence diagram ([26](https://topolab.ai/tda/docs/references/#hiraoka-nakashima-obayashi-and-xu-2023), §3.2 and §4.2).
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

use crate::ladder::complex::LadderFiltration;
use crate::ladder::courses::{walk_barcode, Buckets};
use crate::ladder::error::LadderError;
use crate::ladder::field::Field;
use crate::ladder::quiver::{
    cover, interval_count, intervals, join, Interval, IntervalIndex, Vertex,
};
#[cfg(test)]
use crate::ladder::repr::Module;
use crate::ladder::zigzag::{checkpoint_ranges, cover_counts};

/// `c^ξss_M(I)` for every interval of CL(n), in the order of
/// [`crate::ladder::quiver::intervals`], for `M = H_q(X)`, by zigzag persistence.
pub fn ss_compressed_multiplicities(
    lf: &LadderFiltration,
    q: u8,
    field: Field,
) -> Result<Vec<u64>, LadderError> {
    let n = lf.n();
    // The one value per interval of CL(n) is allocated first, its count
    // checked wide: on wasm32 a ladder too long for the module's memory is
    // refused (TOO_LARGE) before any index into it is computed.
    let mut c = memory_phase::capacity_repeat!(
        0u64,
        interval_count(n),
        crate::ladder::quiver::interval_count_wide(n)
    );
    let lf = lf.truncated(q + 1);
    let buckets = Buckets::new(&lf);
    let idx = IntervalIndex::new(n);
    let mut path = Vec::with_capacity(2 * n as usize);
    for b1 in 1..=n {
        for d2 in b1..=n {
            path.clear();
            path.extend((1..=d2).map(|col| Vertex::new(col, 2)));
            path.extend((b1..=n).map(|col| Vertex::new(col, 1)));
            let (bars, checkpoints) = walk_barcode(&lf, &buckets, &path, q, field)?;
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
#[cfg(test)]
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
#[cfg(test)]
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
    /// The first column of the interval.
    pub birth: u32,
    /// The last column, inclusive: the classes are present at `birth..=last`.
    pub last: u32,
    /// `δ̃` of the one-row interval: its multiplicity in that row's diagram.
    pub multiplicity: i64,
}

/// One line segment `[b2,d2]_2 ⊔ [b1,d1]_1` (ends inclusive) with its `δ`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct LineSegment {
    /// `(b2, d2)`, the columns in the upper row.
    pub upper: (u32, u32),
    /// `(b1, d1)`, the columns in the lower row.
    pub lower: (u32, u32),
    /// `δ` of the two-row interval; negative only when the module has a
    /// summand that is not an interval (Proposition 6.2).
    pub multiplicity: i64,
}

/// The connected persistence diagram (Definition 4.7), non-zero elements only,
/// interval ends inclusive (add 1 to a `last` for the exclusive death).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ConnectedDiagram {
    /// The ladder length.
    pub n: u32,
    /// The points of the upper row (row 2), in interval order.
    pub upper: Vec<RowPoint>,
    /// The points of the lower row (row 1), in interval order.
    pub lower: Vec<RowPoint>,
    /// The line segments of the two rows, in interval order.
    pub line_segments: Vec<LineSegment>,
}

/// Everything the approximation produces, in interval order.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Approximation {
    /// The ladder length.
    pub n: u32,
    /// `c^ξss(I)`, the ξss-compressed multiplicity (Definition 3.16).
    pub compressed: Vec<u64>,
    /// `δ(I)`, the interval approximation (Definition 3.25).
    pub delta: Vec<i64>,
    /// `δ̃(I)` (Definition 4.5).
    pub delta_tilde: Vec<i64>,
}

impl Approximation {
    /// `δ` and `δ̃` from the compressed multiplicities, by the Möbius
    /// inversion of Remark 3.26.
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

    /// The connected persistence diagram (Definition 4.7): the non-zero
    /// `δ̃` of the one-row intervals as points of their row and of the
    /// two-row intervals as line segments.
    pub fn diagram(&self) -> ConnectedDiagram {
        let mut d = ConnectedDiagram {
            n: self.n,
            upper: Vec::new(),
            lower: Vec::new(),
            line_segments: Vec::new(),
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
                (None, lower) => {
                    let (b, l) = lower.expect("intervals always have a nonempty row");
                    d.lower.push(RowPoint {
                        birth: b,
                        last: l,
                        multiplicity: m,
                    });
                }
                (Some(u), Some(l)) => d.line_segments.push(LineSegment {
                    upper: u,
                    lower: l,
                    multiplicity: m,
                }),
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
#[cfg(test)]
pub fn approximate_module(m: &Module, field: Field) -> Approximation {
    #[cfg(target_arch = "wasm32")]
    memory_phase::set(21);
    Approximation::from_compressed(m.n(), ss_compressed_from_module(m, field))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ladder::complex::LadderFiltration;
    use crate::ladder::homology::homology_module;
    use crate::ladder::models::{clique_ladder, random_ladder};
    use crate::ladder::rng::SplitMix64;

    #[test]
    fn mobius_formula_equals_recursion() {
        let mut rng = SplitMix64::new(11);
        for n in 1..=7 {
            for _ in 0..5 {
                let c: Vec<u64> = (0..crate::ladder::quiver::interval_count(n))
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

    use crate::ladder::cl4;

    fn row_diagram(m: &Module, f: Field, row: u8) -> Vec<((u32, u32), i64)> {
        let n = m.n();
        let rk = |b: u32, d: u32| -> i64 {
            if b < 1 || d > n {
                0
            } else {
                m.path_map(f, Vertex::new(b, row), Vertex::new(d, row))
                    .rank(f) as i64
            }
        };
        let mut out = Vec::new();
        for b in 1..=n {
            for d in b..=n {
                let v = rk(b, d) - rk(b - 1, d) - rk(b, d + 1) + rk(b - 1, d + 1);
                out.push(((b, d), v));
            }
        }
        out
    }

    fn check_properties(m: &Module, f: Field, what: &str) -> Approximation {
        let n = m.n();
        let a = approximate_module(m, f);
        let idx = IntervalIndex::new(n);
        let all = intervals(n);
        // Theorem 3.29: rank M(u → v) = Σ_I δ(I) [u, v ∈ I].
        // The rank depends on (u,v), not on which intervals we used
        // to enumerate either endpoint. Check the enumeration too.
        let mut observed: Vec<_> = all.iter().flat_map(|iv| iv.vertices()).collect();
        observed.sort_unstable();
        observed.dedup();
        let vertices: Vec<_> = (1..=n)
            .flat_map(|col| [Vertex::new(col, 1), Vertex::new(col, 2)])
            .collect();
        assert_eq!(observed, vertices);
        for &u in &vertices {
            for &v in &vertices {
                if !u.leq(v) {
                    continue;
                }
                let want = m.path_map(f, u, v).rank(f) as i64;
                let got: i64 = all
                    .iter()
                    .enumerate()
                    .filter(|(_, iv)| iv.contains_vertex(u) && iv.contains_vertex(v))
                    .map(|(i, _)| a.delta[i])
                    .sum();
                assert_eq!(got, want, "{what}: rank invariance at {u}→{v}");
            }
        }
        // Proposition 4.6: δ̃ on each row is that row's persistence diagram.
        for row in [1u8, 2] {
            for ((b, d), mult) in row_diagram(m, f, row) {
                let iv = if row == 1 {
                    Interval::lower_row(b, d)
                } else {
                    Interval::upper_row(b, d)
                };
                assert_eq!(
                    a.delta_tilde[idx.index(&iv)],
                    mult,
                    "{what}: Prop 4.6 at {iv}"
                );
            }
        }
        a
    }

    /// Theorem 3.24: for interval-decomposable modules the approximation is
    /// the multiplicity function; in particular an interval module
    /// approximates to itself.
    #[test]
    fn interval_decomposable_modules_are_recovered() {
        let mut rng = SplitMix64::new(31);
        for p in [2u32, 3, 7] {
            let f = Field::new(p).unwrap();
            for n in 1..=5u32 {
                let all = intervals(n);
                for (k, iv) in all.iter().enumerate() {
                    let a = check_properties(&Module::interval(n, iv), f, "interval");
                    let want: Vec<i64> = (0..all.len()).map(|i| i64::from(i == k)).collect();
                    assert_eq!(a.delta, want, "V_{iv} approximates to itself");
                }
                for _ in 0..10 {
                    let mut mult = vec![0i64; all.len()];
                    let mut m = Module::zero(n);
                    for _ in 0..rng.range(1, 5) {
                        let k = rng.below(all.len() as u64) as usize;
                        mult[k] += 1;
                        m = m.direct_sum(&Module::interval(n, &all[k]));
                    }
                    let m =
                        m.change_basis(f, &cl4::tests_support::random_bases(&mut rng, f, m.dims()));
                    let a = check_properties(&m, f, "interval sum");
                    assert_eq!(a.delta, mult);
                    assert!(!a.has_negative());
                }
            }
        }
    }

    /// Random homology modules: rank invariance and Proposition 4.6 hold,
    /// whatever the summands.
    #[test]
    fn properties_on_random_filtrations() {
        let mut rng = SplitMix64::new(77);
        for trial in 0..40 {
            let n = rng.range(2, 6) as u32;
            let lf = clique_ladder(&mut rng, 7, n, 2);
            for p in [2u32, 3] {
                let f = Field::new(p).unwrap();
                for q in 0..=1u8 {
                    let m = homology_module(&lf, q, f).unwrap();
                    let a = check_properties(&m, f, &format!("trial {trial}"));
                    let b = approximate(&lf, q, f).unwrap();
                    assert_eq!(a, b, "zigzag vs dense approximation, trial {trial}");
                }
            }
        }
    }

    /// CL(4): δ is additive, so δ_M = Σ_L d_M(L) δ_L over the exact
    /// decomposition; and (Proposition 6.2) a negative δ only ever occurs
    /// when a non-interval summand is present, while an interval-decomposable
    /// module has δ = d (Theorem 3.24).
    #[test]
    fn cl4_approximation_is_consistent_with_decomposition() {
        let mut rng = SplitMix64::new(4242);
        let f = Field::new(3).unwrap();
        let ind: Vec<Approximation> = cl4::indecomposables(f)
            .iter()
            .map(|l| approximate_module(l, f))
            .collect();
        let (mut negatives, mut non_interval) = (0, 0);
        let bricks = cl4::indecomposables(f);
        let cliques = (0..150).map(|_| clique_ladder(&mut rng, 8, 4, 2));
        let nonintervals = bricks[cl4::INTERVALS..]
            .iter()
            .map(|m| crate::ladder::models::realize_module(m).unwrap());
        for lf in cliques.chain(nonintervals) {
            let a = approximate(&lf, 1, f).unwrap();
            let d = cl4::decompose(&lf, 1, f).unwrap();
            let mut sum = vec![0i64; a.delta.len()];
            for (k, &x) in d.multiplicities.iter().enumerate() {
                for (s, &y) in sum.iter_mut().zip(&ind[k].delta) {
                    *s += x as i64 * y;
                }
            }
            assert_eq!(a.delta, sum);
            if a.has_negative() {
                negatives += 1;
                assert!(!d.is_interval_decomposable(), "Proposition 6.2");
            }
            if d.is_interval_decomposable() {
                let want: Vec<i64> = d.multiplicities[..cl4::INTERVALS]
                    .iter()
                    .map(|&x| x as i64)
                    .collect();
                assert_eq!(a.delta, want, "Theorem 3.24");
            } else {
                non_interval += 1;
            }
        }
        assert!(non_interval >= bricks.len() - cl4::INTERVALS);
        assert!(negatives > 0);
        eprintln!("CL(4) cliques and bricks: {non_interval} non-interval-decomposable, {negatives} with a negative δ");
    }

    /// CL(n) modules with non-interval summands (CL(4) bricks placed at
    /// random columns, plus random interval modules), realized as
    /// filtrations: the zigzag approximation equals the dense approximation
    /// of the module, which is additive over the summands.
    #[test]
    fn realized_cln_modules_with_non_interval_summands() {
        use crate::ladder::models::realize_module;
        let mut rng = SplitMix64::new(555);
        let mut negative_seen = 0;
        for p in [2u32, 3] {
            let f = Field::new(p).unwrap();
            let bricks = cl4::indecomposables(f);
            for _ in 0..12 {
                let n = rng.range(4, 7) as u32;
                let ivs = intervals(n);
                let mut parts: Vec<Module> = Vec::new();
                for _ in 0..rng.range(1, 3) {
                    let b =
                        &bricks[rng.range(cl4::INTERVALS as u64, cl4::COUNT as u64 - 1) as usize];
                    parts.push(b.embed(n, rng.range(0, (n - 4) as u64) as u32));
                }
                for _ in 0..rng.range(0, 3) {
                    parts.push(Module::interval(
                        n,
                        &ivs[rng.below(ivs.len() as u64) as usize],
                    ));
                }
                let mut m = Module::zero(n);
                for part in &parts {
                    m = m.direct_sum(part);
                }
                let lf = realize_module(&m).unwrap();
                let zz = approximate(&lf, 1, f).unwrap();
                assert_eq!(zz, approximate_module(&m, f));
                let mut sum = vec![0i64; zz.delta.len()];
                for part in &parts {
                    for (s, d) in sum.iter_mut().zip(approximate_module(part, f).delta) {
                        *s += d;
                    }
                }
                assert_eq!(zz.delta, sum);
                assert_eq!(zz.has_negative(), sum.iter().any(|&x| x < 0));
                negative_seen += usize::from(zz.has_negative());
            }
        }
        assert!(
            negative_seen > 0,
            "some non-interval summand should show a line segment with negative multiplicity"
        );
    }

    /// The order in which simplices are listed changes nothing: a shuffled
    /// list (faces after cofaces, other orders inside each column) gives the
    /// same results as the original.
    #[test]
    fn simplex_order_is_irrelevant() {
        let mut rng = SplitMix64::new(909);
        for _ in 0..30 {
            let n = rng.range(2, 6) as u32;
            let lf = random_ladder(&mut rng, n, 8, 0.6, 0.4);
            let mut perm: Vec<usize> = (0..lf.len()).collect();
            for i in (1..perm.len()).rev() {
                perm.swap(i, rng.below(i as u64 + 1) as usize);
            }
            let simplices: Vec<Vec<u32>> = perm.iter().map(|&s| lf.vertices(s).to_vec()).collect();
            let lower: Vec<u32> = perm.iter().map(|&s| lf.entry(s, 1)).collect();
            let upper: Vec<u32> = perm.iter().map(|&s| lf.entry(s, 2)).collect();
            let shuffled = LadderFiltration::from_simplices(n, &simplices, &lower, &upper).unwrap();
            for p in [2u32, 3] {
                let f = Field::new(p).unwrap();
                for q in 0..=1u8 {
                    assert_eq!(
                        approximate(&lf, q, f).unwrap(),
                        approximate(&shuffled, q, f).unwrap()
                    );
                }
            }
        }
    }

    /// The two filtrations of [26](https://topolab.ai/tda/docs/references/#hiraoka-nakashima-obayashi-and-xu-2023) Example 4.10 (Figure 14), columns
    /// r = 0, 1, √3, 2. In X_a the lower cycle ABC is the upper row's only
    /// H_1 class; in X_b it bounds the subdivided triangle ABC upstairs, and
    /// the upper class is the cycle ACE.
    #[test]
    fn example_4_10() {
        // X_a: A B C E F = 0 1 2 3 4; F subdivides the triangle ECA.
        let s: Vec<Vec<u32>> = vec![
            vec![0],
            vec![1],
            vec![2],
            vec![3],
            vec![4],
            vec![3, 4],
            vec![2, 4],
            vec![0, 4],
            vec![2, 3],
            vec![0, 2],
            vec![1, 2],
            vec![0, 1],
            vec![0, 3],
            vec![2, 3, 4],
            vec![0, 2, 4],
            vec![0, 3, 4],
            vec![0, 1, 2],
        ];
        let upper = vec![1, 1, 1, 1, 1, 2, 2, 2, 3, 3, 3, 3, 3, 3, 3, 3, 4];
        let lower = vec![1, 1, 1, 0, 0, 0, 0, 0, 0, 3, 3, 3, 0, 0, 0, 0, 4];
        let xa = LadderFiltration::from_simplices(4, &s, &lower, &upper).unwrap();
        // X_b: A B C D E = 0 1 2 3 4; D subdivides ABC; ACE fills at r = 2.
        let s: Vec<Vec<u32>> = vec![
            vec![0],
            vec![1],
            vec![2],
            vec![3],
            vec![4],
            vec![2, 3],
            vec![0, 3],
            vec![1, 3],
            vec![1, 2],
            vec![0, 2],
            vec![2, 4],
            vec![0, 4],
            vec![0, 1],
            vec![0, 1, 3],
            vec![1, 2, 3],
            vec![0, 2, 3],
            vec![0, 2, 4],
            vec![0, 1, 2],
        ];
        let upper = vec![1, 1, 1, 1, 1, 2, 2, 2, 3, 3, 3, 3, 3, 3, 3, 3, 4, 4];
        let lower = vec![1, 1, 1, 0, 0, 0, 0, 0, 3, 3, 0, 0, 3, 0, 0, 0, 0, 4];
        let xb = LadderFiltration::from_simplices(4, &s, &lower, &upper).unwrap();
        for p in [2u32, 3, 32749] {
            let f = Field::new(p).unwrap();
            let da = approximate(&xa, 1, f).unwrap().diagram();
            let db = approximate(&xb, 1, f).unwrap().diagram();
            let point = RowPoint {
                birth: 3,
                last: 3,
                multiplicity: 1,
            };
            for d in [&da, &db] {
                assert_eq!(d.upper, vec![point]);
                assert_eq!(d.lower, vec![point]);
            }
            assert_eq!(
                da.line_segments,
                vec![LineSegment {
                    upper: (3, 3),
                    lower: (3, 3),
                    multiplicity: 1
                }]
            );
            assert!(db.line_segments.is_empty());
        }
    }
}
