//! Exact indecomposable decomposition of CL(4) modules.
//!
//! CL(4) is representation-finite (Escolar and Hiraoka, arXiv:1404.7588,
//! Theorem 3; [HNOX] Theorem 2.22): its indecomposables are the 55 interval
//! modules and 21 non-interval ones, N1 … N21 of [HNOX] Figure 15 (after
//! Escolar–Hiraoka Figure 17). By Krull–Schmidt (2.1) a module is the direct
//! sum `⊕_L L^{d(L)}`, and every course function (4.1) is additive, so for the
//! 76 courses `c` kept by Algorithm 3 ([HNOX] Appendix A.3)
//!
//! ```text
//! f_c(M) = Σ_L f_c(L) · d(L),   i.e.   r = A d
//! ```
//!
//! with `A` the 76 × 76 integer matrix of course functions on the
//! indecomposables. `A` is invertible, so `d = A⁻¹ r` ([HNOX] §4.1). The
//! course ranks `r` of `H_q(X)` come from 76 zigzag persistence computations
//! and never need the representation `M` itself.
//!
//! The 76 courses are the ones of the Explorer record `cl4_courses.json`
//! (embedded via `cl4_data.rs`), so the courses this engine evaluates are the
//! courses the Explorer draws. The record's 21 bricks were found over
//! GF(32749) and 19 of them split over GF(2) (7 over GF(3)); the engine uses
//! instead the representatives of `cl4_universal.rs`, which are bricks over
//! every field (see [`crate::brick_search`]), and the tests check that over
//! GF(32749) both sets give the same course matrix. `A` is computed over the
//! working field and checked invertible before use. The column order of `A`
//! — and of every multiplicity vector here — is the 55 intervals in
//! [`crate::ladder::intervals`] order, then N1 … N21.

use std::collections::HashMap;
use std::sync::{Arc, Mutex, OnceLock};

use crate::cl4_data::{BrickData, BRICKS, COURSES, RANK_BY_TYPE};
use crate::cl4_universal::UNIVERSAL_BRICKS;
use crate::complex::LadderFiltration;
use crate::courses::{course_rank_prepared, Buckets};
use crate::error::LadderError;
use crate::exact::{det_mod_p61, solve_integer_system, SolveError};
use crate::field::Field;
use crate::ladder::{intervals, Interval, Vertex};
use crate::linalg::Mat;
use crate::repr::{end_dim, hom_dim, Module};

/// Number of indecomposables of CL(4).
pub const COUNT: usize = 76;
/// Number of interval indecomposables of CL(4).
pub const INTERVALS: usize = 55;

/// The ladder length this module is about.
pub const N: u32 = 4;

/// Name of indecomposable `k` (column `k` of `A`): an interval written as in
/// the Explorer (`[b,d]_1`, `[b,d]_2`, `[b2,d2]_2 ⊔ [b1,d1]_1`) or `N1`…`N21`.
pub fn names() -> Vec<String> {
    let mut v: Vec<String> = intervals(N).iter().map(|iv| iv.to_string()).collect();
    v.extend(UNIVERSAL_BRICKS.iter().map(|b| b.name.to_string()));
    v
}

/// Dimension vector of indecomposable `k`, index `(row−1)·4 + col−1`.
pub fn dimension_vector(k: usize) -> [usize; 8] {
    if k < INTERVALS {
        let iv = intervals(N)[k];
        let mut d = [0usize; 8];
        for v in iv.vertices() {
            d[v.index(N)] = 1;
        }
        d
    } else {
        UNIVERSAL_BRICKS[k - INTERVALS].dims
    }
}

fn brick_module(field: Field, b: &BrickData) -> Module {
    let d = &b.dims;
    let vi = |c: u32, r: u8| Vertex::new(c, r).index(N);
    let mat = |data: &[u8], rows: usize, cols: usize| {
        Mat::from_data(
            rows,
            cols,
            data.iter().map(|&x| x as u32 % field.p()).collect(),
        )
    };
    let horizontal = [1u8, 2].map(|r| {
        (1..N)
            .map(|c| {
                mat(
                    b.h[r as usize - 1][c as usize - 1],
                    d[vi(c + 1, r)],
                    d[vi(c, r)],
                )
            })
            .collect::<Vec<_>>()
    });
    let vertical = (1..=N)
        .map(|c| mat(b.v[c as usize - 1], d[vi(c, 2)], d[vi(c, 1)]))
        .collect();
    Module::new(N, d.to_vec(), horizontal, vertical).expect("embedded brick has consistent shapes")
}

/// The 76 indecomposables over GF(p), in column order: the interval modules,
/// then the universal representatives of N1 … N21.
pub fn indecomposables(field: Field) -> Vec<Module> {
    let mut v: Vec<Module> = intervals(N)
        .iter()
        .map(|iv| Module::interval(N, iv))
        .collect();
    v.extend(UNIVERSAL_BRICKS.iter().map(|b| brick_module(field, b)));
    v
}

/// The same with the record's representatives of N1 … N21 (bricks over
/// GF(p) for p ≥ 5 but not over GF(2) or GF(3)); kept for verification.
pub fn record_indecomposables(field: Field) -> Vec<Module> {
    let mut v: Vec<Module> = intervals(N)
        .iter()
        .map(|iv| Module::interval(N, iv))
        .collect();
    v.extend(BRICKS.iter().map(|b| brick_module(field, b)));
    v
}

/// The 76 courses of the record, as vertex lists.
pub fn courses() -> Vec<Vec<Vertex>> {
    COURSES
        .iter()
        .map(|c| {
            c.labels
                .iter()
                .map(|&(col, row)| Vertex::new(col, row))
                .collect()
        })
        .collect()
}

/// `(id, remark)` of each course, as in the record.
pub fn course_meta() -> Vec<(&'static str, &'static str)> {
    COURSES.iter().map(|c| (c.id, c.remark)).collect()
}

/// Rank the record reports for courses up to A1 … A6.
pub fn recorded_rank_by_type() -> [usize; 6] {
    RANK_BY_TYPE
}

/// The course function on an interval module: 1 iff every label lies in the
/// interval (the tour is then the full interval module; otherwise a label has
/// a zero space).
fn course_on_interval(labels: &[Vertex], iv: &Interval) -> i64 {
    i64::from(labels.iter().all(|&v| iv.contains_vertex(v)))
}

type MatrixCache = Mutex<HashMap<u32, Arc<Vec<Vec<i64>>>>>;

/// The course-function matrix `A` over GF(p): `A[c][L] = f_c(L)` for the 76
/// courses `c` and the 76 indecomposables `L`, after checking that every
/// embedded brick is indecomposable over GF(p) (`dim End = 1`) and commutes.
pub fn course_matrix(field: Field) -> Result<Arc<Vec<Vec<i64>>>, LadderError> {
    static CACHE: OnceLock<MatrixCache> = OnceLock::new();
    let cache = CACHE.get_or_init(|| Mutex::new(HashMap::new()));
    if let Some(a) = cache
        .lock()
        .map_err(|_| LadderError::inconsistent("cache poisoned"))?
        .get(&field.p())
    {
        return Ok(a.clone());
    }
    let mods = indecomposables(field);
    for (k, m) in mods.iter().enumerate().skip(INTERVALS) {
        if !m.is_commutative(field) || end_dim(field, m) != 1 {
            return Err(LadderError::inconsistent(format!(
                "the embedded representative of {} is not a brick over GF({})",
                UNIVERSAL_BRICKS[k - INTERVALS].name,
                field.p()
            )));
        }
    }
    let ivs = intervals(N);
    let a: Vec<Vec<i64>> = courses()
        .iter()
        .map(|labels| {
            (0..COUNT)
                .map(|k| {
                    if k < INTERVALS {
                        course_on_interval(labels, &ivs[k])
                    } else {
                        mods[k].tour_rank(field, labels) as i64
                    }
                })
                .collect()
        })
        .collect();
    if det_mod_p61(&a) == 0 {
        return Err(LadderError::inconsistent(format!(
            "the course matrix over GF({}) is singular",
            field.p()
        )));
    }
    let a = Arc::new(a);
    cache
        .lock()
        .map_err(|_| LadderError::inconsistent("cache poisoned"))?
        .insert(field.p(), a.clone());
    Ok(a)
}

/// The decomposition of a CL(4) module.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Decomposition {
    /// The 76 course ranks `f_c(M)`, in record order.
    pub course_ranks: Vec<u64>,
    /// The multiplicity of each indecomposable, in column order.
    pub multiplicities: Vec<u64>,
}

impl Decomposition {
    /// Whether `M` is interval-decomposable (no N_k summand).
    pub fn is_interval_decomposable(&self) -> bool {
        self.multiplicities[INTERVALS..].iter().all(|&m| m == 0)
    }

    /// The dimension vector `Σ d(L) dimv(L)`.
    pub fn dimension_vector(&self) -> [usize; 8] {
        let mut d = [0usize; 8];
        for (k, &m) in self.multiplicities.iter().enumerate() {
            for (x, y) in d.iter_mut().zip(dimension_vector(k)) {
                *x += m as usize * y;
            }
        }
        d
    }
}

/// `d = A⁻¹ r`, exactly; refuses anything but a non-negative integer vector.
pub fn solve_course_ranks(field: Field, ranks: &[u64]) -> Result<Vec<u64>, LadderError> {
    if ranks.len() != COUNT {
        return Err(LadderError::invalid(format!(
            "expected {COUNT} course ranks, got {}",
            ranks.len()
        )));
    }
    let a = course_matrix(field)?;
    let r: Vec<i64> = ranks.iter().map(|&x| x as i64).collect();
    let d = solve_integer_system(&a, &r).map_err(|e| match e {
        SolveError::Singular => LadderError::inconsistent("the course matrix is singular"),
        SolveError::NotIntegral => LadderError::inconsistent(
            "the course ranks are not those of any CL(4) module: A⁻¹r is not an integer vector",
        ),
    })?;
    if let Some(k) = d.iter().position(|&x| x < 0) {
        return Err(LadderError::inconsistent(format!(
            "the course ranks are not those of any CL(4) module: the multiplicity of {} would be {}",
            names()[k],
            d[k]
        )));
    }
    Ok(d.into_iter().map(|x| x as u64).collect())
}

/// The decomposition of `H_q(X)` for a CL(4) ladder filtration, from 76
/// zigzag persistence computations.
pub fn decompose(lf: &LadderFiltration, q: u8, field: Field) -> Result<Decomposition, LadderError> {
    if lf.n() != N {
        return Err(LadderError::invalid(format!(
            "the exact decomposition is for CL(4); this filtration has length {}",
            lf.n()
        )));
    }
    let lf = lf.truncated(q + 1);
    let buckets = Buckets::new(&lf);
    let mut ranks = Vec::with_capacity(COUNT);
    for labels in courses() {
        ranks.push(course_rank_prepared(&lf, &buckets, &labels, q, field)?);
    }
    let multiplicities = solve_course_ranks(field, &ranks)?;
    Ok(Decomposition {
        course_ranks: ranks,
        multiplicities,
    })
}

/// The decomposition of an explicit CL(4) module, with course ranks by dense
/// linear algebra.
pub fn decompose_module(m: &Module, field: Field) -> Result<Decomposition, LadderError> {
    if m.n() != N {
        return Err(LadderError::invalid("the exact decomposition is for CL(4)"));
    }
    let ranks: Vec<u64> = courses()
        .iter()
        .map(|labels| m.tour_rank(field, labels) as u64)
        .collect();
    let multiplicities = solve_course_ranks(field, &ranks)?;
    Ok(Decomposition {
        course_ranks: ranks,
        multiplicities,
    })
}

/// An independent decomposition that uses no course at all: by Auslander's
/// theorem a module over a representation-finite algebra is determined by the
/// numbers `dim Hom(L, M)` over the indecomposables `L`, and the matrix
/// `H = (dim Hom(L, L'))` is invertible (its inverse is given by the
/// Auslander–Reiten sequences). So `d = H⁻¹ (dim Hom(L, M))_L`. Dense and slow;
/// the tests use it as an oracle for [`decompose`].
pub fn decompose_module_by_hom(m: &Module, field: Field) -> Result<Vec<u64>, LadderError> {
    let mods = indecomposables(field);
    let h: Vec<Vec<i64>> = mods
        .iter()
        .map(|l| mods.iter().map(|l2| hom_dim(field, l, l2) as i64).collect())
        .collect();
    let v: Vec<i64> = mods.iter().map(|l| hom_dim(field, l, m) as i64).collect();
    // dim Hom(L, M) = Σ_{L'} dim Hom(L, L') d(L'): rows of H are L, columns L'.
    let d = solve_integer_system(&h, &v)
        .map_err(|e| LadderError::inconsistent(format!("Hom-dimension system failed: {e:?}")))?;
    if d.iter().any(|&x| x < 0) {
        return Err(LadderError::inconsistent(
            "negative multiplicity from Hom dimensions",
        ));
    }
    Ok(d.into_iter().map(|x| x as u64).collect())
}

/// The direct sum `⊕_k L_k^{mult[k]}` of indecomposables, in column order.
pub fn module_from_multiplicities(field: Field, mult: &[u64]) -> Module {
    assert_eq!(mult.len(), COUNT);
    let mods = indecomposables(field);
    let mut m = Module::zero(N);
    for (k, &x) in mult.iter().enumerate() {
        if x > 0 {
            m = m.direct_sum(&mods[k].power(x as usize));
        }
    }
    m
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::courses::enumerate_courses;
    use crate::homology::homology_module;
    use crate::models::{clique_ladder, random_ladder};
    use crate::rng::SplitMix64;

    /// The record's bricks are what the Explorer's search finds over
    /// GF(32749), and over GF(32749) they give the same course matrix as the
    /// universal representatives (so they are isomorphic to them).
    #[test]
    fn record_bricks_agree_with_universal_ones() {
        let f = Field::new(32749).unwrap();
        let rec = record_indecomposables(f);
        let uni = indecomposables(f);
        for k in INTERVALS..COUNT {
            assert_eq!(end_dim(f, &rec[k]), 1, "{}", names()[k]);
            let found = crate::brick_search::find_brick(f, dimension_vector(k)).unwrap();
            assert_eq!(
                found,
                rec[k],
                "the search reproduces the record's {}",
                names()[k]
            );
            // Isomorphic bricks: Hom both ways is one-dimensional.
            assert_eq!(hom_dim(f, &rec[k], &uni[k]), 1, "{}", names()[k]);
            assert_eq!(hom_dim(f, &uni[k], &rec[k]), 1, "{}", names()[k]);
        }
        for labels in courses() {
            for k in INTERVALS..COUNT {
                assert_eq!(rec[k].tour_rank(f, &labels), uni[k].tour_rank(f, &labels));
            }
        }
    }

    /// The embedded universal bricks are what the universal search finds, and
    /// carry their certificate (all invariant factors of the End system 1).
    #[test]
    fn universal_bricks_are_certified_and_reproducible() {
        for (k, b) in UNIVERSAL_BRICKS.iter().enumerate() {
            let order: [&[u8]; 10] = [
                b.v[0], b.h[0][0], b.h[1][0], b.v[1], b.h[0][1], b.h[1][1], b.v[2], b.h[0][2],
                b.h[1][2], b.v[3],
            ];
            let maps: Vec<Vec<i64>> = order
                .iter()
                .map(|m| m.iter().map(|&x| x as i64).collect())
                .collect();
            assert!(
                crate::brick_search::is_universal_brick(b.dims, &maps),
                "{}",
                b.name
            );
            let found = crate::brick_search::find_universal_brick(b.dims).unwrap();
            assert_eq!(found, maps, "{}", b.name);
            assert_eq!(b.dims, BRICKS[k].dims);
            assert_eq!(b.name, BRICKS[k].name);
        }
    }

    #[test]
    fn bricks_are_bricks_over_many_fields() {
        for p in [2u32, 3, 5, 7, 11, 13, 101, 32749, 2_147_483_647] {
            let f = Field::new(p).unwrap();
            for (k, m) in indecomposables(f).iter().enumerate() {
                assert!(m.is_commutative(f), "p={p} k={k}");
                assert_eq!(end_dim(f, m), 1, "p={p} {}", names()[k]);
            }
        }
    }

    #[test]
    fn dimension_vectors_match_figure_15_and_duality() {
        // N(11−i) is dual to N(11+i): flip the ladder and swap rows.
        for i in 0..=10usize {
            let a = BRICKS[10 - i].dims;
            let b = BRICKS[10 + i].dims;
            for c in 1..=4u32 {
                for r in 1..=2u8 {
                    let flipped = Vertex::new(5 - c, 3 - r);
                    assert_eq!(
                        a[Vertex::new(c, r).index(N)],
                        b[flipped.index(N)],
                        "N{} vs N{}",
                        11 - i,
                        11 + i
                    );
                }
            }
        }
    }

    #[test]
    fn course_matrix_is_field_independent_and_invertible() {
        let base = course_matrix(Field::new(32749).unwrap()).unwrap();
        assert_ne!(det_mod_p61(&base), 0);
        for p in [2u32, 3, 5, 7, 2_147_483_647] {
            let a = course_matrix(Field::new(p).unwrap()).unwrap();
            assert_eq!(*a, *base, "p = {p}");
        }
    }

    /// Algorithm 3 over the Explorer's candidate order reproduces the 76
    /// courses of the record and its rank-by-type line.
    #[test]
    fn algorithm_3_reproduces_the_record() {
        let f = Field::new(32749).unwrap();
        let mods = indecomposables(f);
        let ivs = intervals(N);
        let row = |labels: &[Vertex]| -> Vec<u32> {
            (0..COUNT)
                .map(|k| {
                    if k < INTERVALS {
                        course_on_interval(labels, &ivs[k]) as u32
                    } else {
                        mods[k].tour_rank(f, labels) as u32
                    }
                })
                .collect()
        };
        let ss: Vec<Vec<Vertex>> = ivs.iter().map(|iv| iv.ss_course()).collect();
        let by_type = enumerate_courses(N, 6);
        let mut candidates: Vec<Vec<Vertex>> = ss.clone();
        for list in &by_type {
            for c in list {
                if !ss.contains(c) {
                    candidates.push(c.clone());
                }
            }
        }
        let select = |cands: &[Vec<Vertex>]| -> Vec<Vec<Vertex>> {
            let mut basis = Mat::zeros(0, COUNT);
            let mut kept = Vec::new();
            let mut r = 0;
            for c in cands {
                if r == COUNT {
                    break;
                }
                let v = row(c);
                let trial = basis.vcat(&Mat::from_data(1, COUNT, v));
                let rn = trial.rank(f);
                if rn > r {
                    basis = trial;
                    r = rn;
                    kept.push(c.clone());
                }
            }
            kept
        };
        let kept = select(&candidates);
        assert_eq!(kept, courses());
        for k in 1..=6 {
            let upto: Vec<Vec<Vertex>> = by_type[..k].iter().flatten().cloned().collect();
            assert_eq!(select(&upto).len(), RANK_BY_TYPE[k - 1], "A{k}");
        }
    }

    #[test]
    fn source_sink_courses_are_the_records() {
        let ss: Vec<Vec<Vertex>> = intervals(N).iter().map(|iv| iv.ss_course()).collect();
        let rec = courses();
        let meta = course_meta();
        let mut n_ss = 0;
        for (c, (_, remark)) in rec.iter().zip(&meta) {
            if *remark == "source-sink" {
                assert!(ss.contains(c), "{c:?} is tagged source-sink");
                n_ss += 1;
            }
        }
        assert_eq!(n_ss, 55);
    }

    /// Modules built as direct sums of known indecomposables, in a scrambled
    /// basis, decompose back to the multiplicities they were built from.
    #[test]
    fn direct_sums_decompose_exactly() {
        let mut rng = SplitMix64::new(2024);
        for p in [2u32, 3, 5, 32749] {
            let f = Field::new(p).unwrap();
            for _ in 0..12 {
                let mut mult = vec![0u64; COUNT];
                for _ in 0..rng.range(1, 6) {
                    mult[rng.below(COUNT as u64) as usize] += rng.range(1, 2);
                }
                let m = module_from_multiplicities(f, &mult);
                let scrambled = m.change_basis(f, &random_bases(&mut rng, f, m.dims()));
                let d = decompose_module(&scrambled, f).unwrap();
                assert_eq!(d.multiplicities, mult, "p = {p}");
            }
        }
    }

    fn random_bases(rng: &mut SplitMix64, f: Field, dims: &[usize]) -> Vec<Mat> {
        tests_support::random_bases(rng, f, dims)
    }

    /// End to end from data: a filtration realizing a known direct sum of
    /// indecomposables (`models::realize_module`) decomposes, by 76 zigzag
    /// computations, back to exactly that sum — every one of the 76 alone,
    /// and random sums, over several fields.
    #[test]
    fn realized_filtrations_decompose_exactly() {
        use crate::models::realize_module;
        let mut rng = SplitMix64::new(76);
        for p in [2u32, 3, 5, 32749] {
            let f = Field::new(p).unwrap();
            for k in 0..COUNT {
                let mut mult = vec![0u64; COUNT];
                mult[k] = 1;
                let lf = realize_module(&module_from_multiplicities(f, &mult)).unwrap();
                let d = decompose(&lf, 1, f).unwrap();
                assert_eq!(d.multiplicities, mult, "p={p} {}", names()[k]);
            }
            for _ in 0..6 {
                let mut mult = vec![0u64; COUNT];
                for _ in 0..rng.range(2, 6) {
                    mult[rng.below(COUNT as u64) as usize] += 1;
                }
                let lf = realize_module(&module_from_multiplicities(f, &mult)).unwrap();
                let d = decompose(&lf, 1, f).unwrap();
                assert_eq!(d.multiplicities, mult, "p={p}");
                // H_0 of the realization is the base vertex's class at every
                // vertex: the full interval [1,4]_2 ⊔ [1,4]_1.
                let d0 = decompose(&lf, 0, f).unwrap();
                let mut want0 = vec![0u64; COUNT];
                want0[crate::ladder::IntervalIndex::new(N).index(&Interval::two_row(1, 4, 1, 4))] =
                    1;
                assert_eq!(d0.multiplicities, want0);
            }
        }
    }

    /// [HNOX] Example 4.1 on CL(3) (29 indecomposables; the two non-intervals
    /// are N13 and N21 of CL(4) with column 4 dropped, Remark 6.1): adding
    /// all A3 courses (`f_{x,y,z}`: `x → y ← z`, and `g_{x,y,z}`:
    /// `x ← y → z`, in alternating form `y → x ← y → z`, Example 4.3) brings
    /// the rank to 26, and the three A4 courses of the paper's footnote bring
    /// it to 29 — both as stated. For A1 and A2 alone the paper states 16; we
    /// get 18, which is forced: the 18 functions `f_x`, `f_{x,y}` are
    /// `J ↦ [B ≤ J]` on interval modules for the 18 distinct rectangles
    /// `B = Conv{x, y}`, and evaluated on `V_B` they form a unitriangular
    /// matrix. (The CL(4) record has the analogous 8 + 22 = 30 at full rank.)
    #[test]
    fn example_4_1_cl3_ranks() {
        let f = Field::new(32749).unwrap();
        let ind4 = indecomposables(f);
        let names4 = names();
        let drop_col4 = |m: &Module| -> Module {
            assert!((1..=2u8).all(|r| m.dim(Vertex::new(4, r)) == 0));
            let dims: Vec<usize> = (1..=2u8)
                .flat_map(|r| (1..=3u32).map(move |c| (c, r)))
                .map(|(c, r)| m.dim(Vertex::new(c, r)))
                .collect();
            let horizontal = [1u8, 2].map(|r| {
                (1..3)
                    .map(|c| m.horizontal(r, c).clone())
                    .collect::<Vec<_>>()
            });
            let vertical = (1..=3).map(|c| m.vertical(c).clone()).collect();
            Module::new(3, dims, horizontal, vertical).unwrap()
        };
        let mut mods: Vec<Module> = intervals(3)
            .iter()
            .map(|iv| Module::interval(3, iv))
            .collect();
        for name in ["N13", "N21"] {
            let k = names4.iter().position(|x| x == name).unwrap();
            mods.push(drop_col4(&ind4[k]));
        }
        assert_eq!(mods.len(), 29);
        for m in &mods {
            assert_eq!(end_dim(f, m), 1);
        }
        let by_type = enumerate_courses(3, 4);
        let rank_of = |courses: &[&Vec<Vertex>]| -> usize {
            let rows: Vec<u32> = courses
                .iter()
                .flat_map(|c| mods.iter().map(|m| m.tour_rank(f, c) as u32))
                .collect();
            Mat::from_data(courses.len(), mods.len(), rows).rank(f)
        };
        let a12: Vec<&Vec<Vertex>> = by_type[0].iter().chain(&by_type[1]).collect();
        assert_eq!((a12.len(), rank_of(&a12)), (18, 18));
        // g_{x,y,z} = the A4 courses y → x ← y → z (first label repeated third).
        let g: Vec<&Vec<Vertex>> = by_type[3].iter().filter(|c| c[0] == c[2]).collect();
        let a3: Vec<&Vec<Vertex>> = a12.iter().copied().chain(&by_type[2]).chain(g).collect();
        assert_eq!(rank_of(&a3), 26);
        // Footnote 2: (12,22,21,31), (11,31,21,22), (21,22,12,32), vertices
        // written column then row.
        let v = |c: u32, r: u8| Vertex::new(c, r);
        let footnote = [
            vec![v(1, 2), v(2, 2), v(2, 1), v(3, 1)],
            vec![v(1, 1), v(3, 1), v(2, 1), v(2, 2)],
            vec![v(2, 1), v(2, 2), v(1, 2), v(3, 2)],
        ];
        let a3_plus: Vec<&Vec<Vertex>> = a3.iter().copied().chain(&footnote).collect();
        assert_eq!(rank_of(&a3_plus), 29);
        let a4: Vec<&Vec<Vertex>> = a12
            .iter()
            .copied()
            .chain(&by_type[2])
            .chain(&by_type[3])
            .collect();
        assert_eq!(rank_of(&a4), 29);
    }

    #[test]
    fn hom_matrix_is_invertible() {
        let f = Field::new(3).unwrap();
        let mods = indecomposables(f);
        let h: Vec<Vec<i64>> = mods
            .iter()
            .map(|l| mods.iter().map(|l2| hom_dim(f, l, l2) as i64).collect())
            .collect();
        assert_ne!(det_mod_p61(&h), 0);
        // dim Hom(L, L) = 1 on the diagonal.
        for (k, row) in h.iter().enumerate() {
            assert_eq!(row[k], 1);
        }
    }

    /// The zigzag decomposition of random CL(4) filtrations equals the
    /// decomposition of the explicit homology module by Hom dimensions.
    #[test]
    fn zigzag_decomposition_matches_hom_oracle() {
        let mut rng = SplitMix64::new(99);
        let mut non_interval_seen = 0;
        for trial in 0..60 {
            let lf = if trial % 3 == 0 {
                random_ladder(&mut rng, N, 7, 0.6, 0.4)
            } else {
                clique_ladder(&mut rng, 7, N, 2)
            };
            for p in [2u32, 3] {
                let f = Field::new(p).unwrap();
                for q in 0..=1u8 {
                    let zz = decompose(&lf, q, f).unwrap();
                    let m = homology_module(&lf, q, f).unwrap();
                    let dense = decompose_module(&m, f).unwrap();
                    assert_eq!(zz, dense, "trial {trial} p={p} q={q}");
                    let hom = decompose_module_by_hom(&m, f).unwrap();
                    assert_eq!(zz.multiplicities, hom, "trial {trial} p={p} q={q}");
                    let dims: Vec<usize> = m.dims().to_vec();
                    assert_eq!(zz.dimension_vector().to_vec(), dims);
                    if !zz.is_interval_decomposable() {
                        non_interval_seen += 1;
                    }
                }
            }
        }
        eprintln!("non-interval-decomposable cases seen: {non_interval_seen}");
    }
}

/// Helpers shared by the tests of several modules.
#[cfg(test)]
pub(crate) mod tests_support {
    use crate::field::Field;
    use crate::linalg::Mat;
    use crate::rng::SplitMix64;

    /// A uniformly random invertible matrix of each size.
    pub(crate) fn random_bases(rng: &mut SplitMix64, f: Field, dims: &[usize]) -> Vec<Mat> {
        dims.iter()
            .map(|&d| loop {
                let data: Vec<u32> = (0..d * d).map(|_| rng.below(f.p() as u64) as u32).collect();
                let m = Mat::from_data(d, d, data);
                if m.rank(f) == d {
                    break m;
                }
            })
            .collect()
    }
}
