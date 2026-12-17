//! Exact indecomposable decomposition of CL(4) modules — and of CL(1), CL(2),
//! CL(3) modules through their extension by zero into CL(4).
//!
//! CL(4) is representation-finite ([18](https://topolab.ai/tda/docs/references/#escolar-and-hiraoka-2016),
//! Theorem 3; [26](https://topolab.ai/tda/docs/references/#hiraoka-nakashima-obayashi-and-xu-2023) Theorem 2.22): its indecomposables are the 55 interval
//! modules and 21 non-interval ones, N1 … N21 of [26](https://topolab.ai/tda/docs/references/#hiraoka-nakashima-obayashi-and-xu-2023) Figure 15 (after
//! [18](https://topolab.ai/tda/docs/references/#escolar-and-hiraoka-2016), Figure 17). By Krull–Schmidt (2.1) a module is the direct
//! sum `⊕_L L^{d(L)}`, and every course function (4.1) is additive, so for the
//! 76 courses `c` kept by Algorithm 3 ([26](https://topolab.ai/tda/docs/references/#hiraoka-nakashima-obayashi-and-xu-2023) Appendix A.3)
//!
//! ```text
//! f_c(M) = Σ_L f_c(L) · d(L),   i.e.   r = A d
//! ```
//!
//! with `A` the 76 × 76 integer matrix of course functions on the
//! indecomposables. `A` is invertible, so `d = A⁻¹ r` ([26](https://topolab.ai/tda/docs/references/#hiraoka-nakashima-obayashi-and-xu-2023) §4.1). The
//! course ranks `r` of `H_q(X)` come from 76 zigzag persistence computations
//! and never need the representation `M` itself.
//!
//! The 76 courses are the ones of the Explorer record `cl4_courses.json`
//! (embedded via `cl4_data.rs`), so the courses this engine evaluates are the
//! courses the Explorer draws. The record's 21 bricks were found over
//! GF(32749) and 19 of them split over GF(2) (7 over GF(3)); the engine uses
//! instead the representatives of `cl4_bricks.rs`, which are bricks over
//! every field (see [`crate::ladder::brick_search`]), and the tests check that over
//! GF(32749) both sets give the same course matrix. `A` is computed over the
//! working field and checked invertible before use. The column order of `A`
//! — and of every multiplicity vector here — is the 55 intervals in
//! [`crate::ladder::quiver::intervals`] order, then N1 … N21.
//!
//! CL(1), CL(2) and CL(3) need no algorithm of their own: they embed in CL(4)
//! by extension by zero (see [`padding`] for why this is exact), so
//! [`decompose`] and [`decompose_module`] accept any `n ≤ 4` and report the
//! summands on CL(n) ([`Decomposition::summands`], [`cln_catalogue`]).

use std::collections::HashMap;
use std::sync::{Arc, Mutex, OnceLock};

use crate::ladder::cl4_bricks::BRICKS_OVER_EVERY_FIELD;
use crate::ladder::cl4_data::{BrickData, COURSES};
#[cfg(test)]
use crate::ladder::cl4_data::{BRICKS, RANK_BY_TYPE};
use crate::ladder::complex::LadderFiltration;
use crate::ladder::courses::{course_rank_prepared, Buckets};
use crate::ladder::error::LadderError;
use crate::ladder::exact::{det_mod_p61, solve_integer_system, SolveError};
use crate::ladder::field::Field;
use crate::ladder::linalg::Mat;
use crate::ladder::quiver::{intervals, Interval, Vertex};
#[cfg(test)]
use crate::ladder::repr::hom_dim;
use crate::ladder::repr::{end_dim, Module};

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
    v.extend(BRICKS_OVER_EVERY_FIELD.iter().map(|b| b.name.to_string()));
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
        BRICKS_OVER_EVERY_FIELD[k - INTERVALS].dims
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
/// then the representatives over every field of N1 … N21.
pub fn indecomposables(field: Field) -> Vec<Module> {
    let mut v: Vec<Module> = intervals(N)
        .iter()
        .map(|iv| Module::interval(N, iv))
        .collect();
    v.extend(
        BRICKS_OVER_EVERY_FIELD
            .iter()
            .map(|b| brick_module(field, b)),
    );
    v
}

/// The same with the record's representatives of N1 … N21 (bricks over
/// GF(p) for p ≥ 5 but not over GF(2) or GF(3)); kept for verification.
#[cfg(test)]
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

/// The course function on an interval module: 1 iff every label lies in the
/// interval (the tour is then the full interval module; otherwise a label has
/// a zero space).
fn course_on_interval(labels: &[Vertex], iv: &Interval) -> i64 {
    i64::from(labels.iter().all(|&v| iv.contains_vertex(v)))
}

type MatrixCache = Mutex<HashMap<u32, Arc<Vec<Vec<i64>>>>>;

static COURSE_CACHE: OnceLock<MatrixCache> = OnceLock::new();

/// The course-function matrix `A` over GF(p): `A[c][L] = f_c(L)` for the 76
/// courses `c` and the 76 indecomposables `L`, after checking that every
/// embedded brick is indecomposable over GF(p) (`dim End = 1`) and commutes.
pub fn course_matrix(field: Field) -> Result<Arc<Vec<Vec<i64>>>, LadderError> {
    let cache = COURSE_CACHE.get_or_init(|| Mutex::new(HashMap::new()));
    cached_courses(cache, field, || {
        let mods = indecomposables(field);
        validated_courses(field, &mods, &courses())
    })
}

// Never hold the cache lock while constructing and checking a basis.
fn cached_courses(
    cache: &MatrixCache,
    field: Field,
    compute: impl FnOnce() -> Result<Vec<Vec<i64>>, LadderError>,
) -> Result<Arc<Vec<Vec<i64>>>, LadderError> {
    if let Some(a) = cache
        .lock()
        .map_err(|_| LadderError::inconsistent("cache poisoned"))?
        .get(&field.p())
    {
        return Ok(a.clone());
    }
    let a = Arc::new(compute()?);
    cache
        .lock()
        .map_err(|_| LadderError::inconsistent("cache poisoned"))?
        .insert(field.p(), a.clone());
    Ok(a)
}

fn validated_courses(
    field: Field,
    mods: &[Module],
    labels: &[Vec<Vertex>],
) -> Result<Vec<Vec<i64>>, LadderError> {
    for (k, m) in mods.iter().enumerate().skip(INTERVALS) {
        if !m.is_commutative(field) || end_dim(field, m) != 1 {
            return Err(LadderError::inconsistent(format!(
                "the embedded representative of {} is not a brick over GF({})",
                BRICKS_OVER_EVERY_FIELD[k - INTERVALS].name,
                field.p()
            )));
        }
    }
    let ivs = intervals(N);
    let a: Vec<Vec<i64>> = labels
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
    Ok(a)
}

// ---------------------------------------------------------------------------
// CL(1) … CL(3) inside CL(4)
// ---------------------------------------------------------------------------

/// The number of padded columns when CL(n) is placed in CL(4): `4 − n`.
///
/// CL(n), `n ≤ 4`, is the full subquiver of CL(4) on the columns
/// `4 − n + 1 ..= 4`, and it is convex: every path of CL(4) between two of its
/// vertices stays inside. Extension by zero `E` sends a CL(n) module `M` to
/// the CL(4) module that is `M` on those columns and `0` on columns
/// `1 ..= 4 − n`, with the maps of `M` inside and zero maps out of the zero
/// spaces; every square that meets column `4 − n` has a zero corner, so `E(M)`
/// satisfies the commutativity relations. `E` is exact and **fully
/// faithful**: a morphism `E(M) → E(N)` is zero on the padded columns, and on
/// the others it is exactly a morphism `M → N`, because the arrows leaving
/// the padded columns start at zero spaces and impose no condition. So
/// `End E(M) ≅ End M` — `E` preserves indecomposability and isomorphism
/// classes — and `E(⊕ L^{d(L)}) = ⊕ E(L)^{d(L)}`. By Krull–Schmidt (2.1) the
/// CL(4) decomposition of `E(M)` is therefore made of the `E(L)` alone: every
/// CL(4) indecomposable whose support meets the padded columns has
/// multiplicity 0 (checked: [`check_extension_by_zero`]), and the others,
/// restricted to the last `n` columns, are the indecomposables of CL(n) with
/// the same multiplicities. On a filtration `E` is a shift of every entry
/// column by `4 − n` ([`LadderFiltration::extended_by_zero`]): the padded
/// columns hold the empty complex, whose homology is 0. Under this embedding
/// CL(3)'s two non-intervals are N1 and N9 ([26](https://topolab.ai/tda/docs/references/#hiraoka-nakashima-obayashi-and-xu-2023) Remark 6.1).
pub fn padding(n: u32) -> u32 {
    assert!((1..=N).contains(&n), "CL({n}) is not a ladder inside CL(4)");
    N - n
}

/// An indecomposable of CL(n), `n ≤ 4`, seen through its extension by zero.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ClnIndecomposable {
    /// Index of the extension among the 76 CL(4) indecomposables.
    pub cl4_index: usize,
    /// The CL(4) name of the extension (`[b,d]_r`, … or `N1` … `N21`).
    pub cl4_name: String,
    /// The name on CL(n): an interval in CL(n) columns; a non-interval keeps
    /// its CL(4) name when `n = 4` and is otherwise named by its CL(n)
    /// dimension vector as `N[upper row/lower row]`, e.g. `N[121/011]` (the
    /// papers give the non-intervals of CL(3) no names).
    pub name: String,
    /// The interval in CL(n) coordinates, or `None` for a non-interval.
    pub interval: Option<Interval>,
    /// Dimension vector on CL(n), index `(row − 1)·n + column − 1`.
    pub dims: Vec<usize>,
}

/// The CL(n) indecomposable whose extension by zero is CL(4) indecomposable
/// `k`, or `None` when the support of `k` meets the padded columns.
pub fn cln_indecomposable(k: usize, n: u32) -> Option<ClnIndecomposable> {
    let off = padding(n);
    let d4 = dimension_vector(k);
    let padded = (1..=off).any(|c| (1..=2u8).any(|r| d4[Vertex::new(c, r).index(N)] != 0));
    if padded {
        return None;
    }
    let dims: Vec<usize> = (1..=2u8)
        .flat_map(|r| (off + 1..=N).map(move |c| Vertex::new(c, r)))
        .map(|v| d4[v.index(N)])
        .collect();
    let cl4_name = names()[k].clone();
    if k < INTERVALS {
        let iv = intervals(N)[k];
        let shift = |span: Option<(u32, u32)>| span.map(|(b, d)| (b - off, d - off));
        let interval = Interval {
            upper: shift(iv.upper),
            lower: shift(iv.lower),
        };
        Some(ClnIndecomposable {
            cl4_index: k,
            cl4_name,
            name: interval.to_string(),
            interval: Some(interval),
            dims,
        })
    } else {
        let name = if n == N {
            cl4_name.clone()
        } else {
            let row = |r: u8| -> String {
                (1..=n)
                    .map(|c| dims[Vertex::new(c, r).index(n)].to_string())
                    .collect()
            };
            format!("N[{}/{}]", row(2), row(1))
        };
        Some(ClnIndecomposable {
            cl4_index: k,
            cl4_name,
            name,
            interval: None,
            dims,
        })
    }
}

/// The indecomposables of CL(n), `n ≤ 4`, in CL(4) column order: 3, 11, 29
/// and 76 of them for n = 1, 2, 3, 4.
pub fn cln_catalogue(n: u32) -> Vec<ClnIndecomposable> {
    (0..COUNT)
        .filter_map(|k| cln_indecomposable(k, n))
        .collect()
}

/// Refuse a CL(4) multiplicity vector that puts a summand on the padded
/// columns of an extension by zero from CL(n). By [`padding`] this cannot
/// happen; if it does, the engine has a bug, and it says so.
pub fn check_extension_by_zero(n: u32, multiplicities: &[u64]) -> Result<(), LadderError> {
    let off = padding(n);
    for (k, &m) in multiplicities.iter().enumerate() {
        if m > 0 && cln_indecomposable(k, n).is_none() {
            return Err(LadderError::inconsistent(format!(
                "CL({n}) embedded in CL(4) by extension by zero: the decomposition gives {} \
                 multiplicity {m}, but its support meets the padded columns 1..={off}, which hold \
                 zero spaces; extension by zero is fully faithful, so this cannot happen and \
                 indicates a bug in the engine",
                names()[k]
            )));
        }
    }
    Ok(())
}

/// The decomposition of a CL(n) module, `n ≤ 4`, computed on CL(4).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Decomposition {
    /// The length of the ladder the input lives on (1 ..= 4).
    pub n: u32,
    /// The 76 course ranks `f_c` of the module (extended by zero to CL(4)
    /// when `n < 4`), in record order.
    pub course_ranks: Vec<u64>,
    /// The multiplicity of each CL(4) indecomposable, in column order. When
    /// `n < 4` only those of [`cln_catalogue`] can be non-zero.
    pub multiplicities: Vec<u64>,
}

impl Decomposition {
    fn new(n: u32, course_ranks: Vec<u64>, multiplicities: Vec<u64>) -> Result<Self, LadderError> {
        check_extension_by_zero(n, &multiplicities)?;
        Ok(Decomposition {
            n,
            course_ranks,
            multiplicities,
        })
    }

    /// Whether `M` is interval-decomposable (no non-interval summand).
    pub fn is_interval_decomposable(&self) -> bool {
        self.multiplicities[INTERVALS..].iter().all(|&m| m == 0)
    }

    /// The summands with non-zero multiplicity, on CL(n).
    pub fn summands(&self) -> Vec<(ClnIndecomposable, u64)> {
        self.multiplicities
            .iter()
            .enumerate()
            .filter(|&(_, &m)| m > 0)
            .map(|(k, &m)| {
                let ind = cln_indecomposable(k, self.n)
                    .expect("checked when the decomposition was built");
                (ind, m)
            })
            .collect()
    }

    /// The multiplicities in [`cln_catalogue`]`(n)` order.
    pub fn cln_multiplicities(&self) -> Vec<u64> {
        cln_catalogue(self.n)
            .iter()
            .map(|ind| self.multiplicities[ind.cl4_index])
            .collect()
    }

    /// The dimension vector `Σ d(L) dimv(L)` on CL(n), index
    /// `(row − 1)·n + column − 1`.
    pub fn dimension_vector(&self) -> Vec<usize> {
        let mut d = vec![0usize; 2 * self.n as usize];
        for (ind, m) in self.summands() {
            for (x, y) in d.iter_mut().zip(&ind.dims) {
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
    solve_multiplicities(&a, &r)
}

fn solve_multiplicities(a: &[Vec<i64>], r: &[i64]) -> Result<Vec<u64>, LadderError> {
    let d = solve_integer_system(a, r).map_err(|e| match e {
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

/// The decomposition of `H_q(X)` for a ladder filtration on CL(n), `n ≤ 4`,
/// from 76 zigzag persistence computations. For `n < 4` the filtration is
/// first extended by zero to CL(4) (an exact embedding, see [`padding`]).
pub fn decompose(lf: &LadderFiltration, q: u8, field: Field) -> Result<Decomposition, LadderError> {
    let n = lf.n();
    if n > N {
        return Err(LadderError::invalid(format!(
            "the exact decomposition is for CL(n) with n ≤ 4 (CL(1)…CL(3) embed in CL(4)); \
             this filtration has length {n}"
        )));
    }
    let extended;
    let lf4 = if n < N {
        extended = lf.extended_by_zero(N);
        &extended
    } else {
        lf
    };
    let lf4 = lf4.truncated(q + 1);
    let buckets = Buckets::new(&lf4);
    let mut ranks = Vec::with_capacity(COUNT);
    for labels in courses() {
        ranks.push(course_rank_prepared(&lf4, &buckets, &labels, q, field)?);
    }
    let multiplicities = solve_course_ranks(field, &ranks)?;
    Decomposition::new(n, ranks, multiplicities)
}

/// The decomposition of an explicit CL(n) module, `n ≤ 4`, with course ranks
/// by dense linear algebra (on its extension by zero when `n < 4`).
#[cfg(test)]
pub fn decompose_module(m: &Module, field: Field) -> Result<Decomposition, LadderError> {
    #[cfg(target_arch = "wasm32")]
    memory_phase::set(21);
    let n = m.n();
    if n > N {
        return Err(LadderError::invalid(
            "the exact decomposition is for CL(n) with n ≤ 4",
        ));
    }
    let extended;
    let m4 = if n < N {
        extended = m.embed(N, padding(n));
        &extended
    } else {
        m
    };
    let ranks: Vec<u64> = courses()
        .iter()
        .map(|labels| m4.tour_rank(field, labels) as u64)
        .collect();
    let multiplicities = solve_course_ranks(field, &ranks)?;
    Decomposition::new(n, ranks, multiplicities)
}

/// An independent decomposition that uses no course at all: by Auslander's
/// theorem a module over a representation-finite algebra is determined by the
/// numbers `dim Hom(L, M)` over the indecomposables `L`, and the matrix
/// `H = (dim Hom(L, L'))` is invertible (its inverse is given by the
/// Auslander–Reiten sequences). So `d = H⁻¹ (dim Hom(L, M))_L`. Dense and slow;
/// the tests use it as an oracle for [`decompose`].
#[cfg(test)]
pub fn decompose_module_by_hom(m: &Module, field: Field) -> Result<Vec<u64>, LadderError> {
    let mods = indecomposables(field);
    let h: Vec<Vec<i64>> = mods
        .iter()
        .map(|l| mods.iter().map(|l2| hom_dim(field, l, l2) as i64).collect())
        .collect();
    let v: Vec<i64> = mods.iter().map(|l| hom_dim(field, l, m) as i64).collect();
    // dim Hom(L, M) = Σ_{L'} dim Hom(L, L') d(L'): rows of H are L, columns L'.
    solve_hom(&h, &v)
}

#[cfg(test)]
fn solve_hom(h: &[Vec<i64>], v: &[i64]) -> Result<Vec<u64>, LadderError> {
    let d = solve_integer_system(h, v)
        .map_err(|e| LadderError::inconsistent(format!("Hom-dimension system failed: {e:?}")))?;
    if d.iter().any(|&x| x < 0) {
        return Err(LadderError::inconsistent(
            "negative multiplicity from Hom dimensions",
        ));
    }
    Ok(d.into_iter().map(|x| x as u64).collect())
}

/// The direct sum `⊕_k L_k^{mult[k]}` of indecomposables, in column order.
#[cfg(test)]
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
    use crate::ladder::courses::enumerate_courses;
    use crate::ladder::homology::homology_module;
    use crate::ladder::models::{clique_ladder, random_ladder};
    use crate::ladder::rng::SplitMix64;

    /// The record's bricks are what the Explorer's search finds over
    /// GF(32749), and over GF(32749) they give the same course matrix as the
    /// representatives that are bricks over every field (so they are isomorphic to them).
    #[test]
    fn record_bricks_agree_with_bricks_over_every_field_at_32749() {
        let labels = names();
        assert_eq!(labels.len(), COUNT);
        let f = Field::new(32749).unwrap();
        let rec = record_indecomposables(f);
        let uni = indecomposables(f);
        for k in INTERVALS..COUNT {
            let name = &labels[k];
            assert_eq!(end_dim(f, &rec[k]), 1, "{}", name);
            let found = crate::ladder::brick_search::find_brick(f, dimension_vector(k)).unwrap();
            assert_eq!(found, rec[k], "the search reproduces the record's {}", name);
            // Isomorphic bricks: Hom both ways is one-dimensional.
            assert_eq!(hom_dim(f, &rec[k], &uni[k]), 1, "{}", name);
            assert_eq!(hom_dim(f, &uni[k], &rec[k]), 1, "{}", name);
        }
        for labels in courses() {
            for k in INTERVALS..COUNT {
                assert_eq!(rec[k].tour_rank(f, &labels), uni[k].tour_rank(f, &labels));
            }
        }
    }

    /// The embedded bricks over every field are what the search over every field finds, and
    /// carry their certificate (all invariant factors of the End system 1).
    #[test]
    fn bricks_over_every_field_are_certified_and_reproducible() {
        for (k, b) in BRICKS_OVER_EVERY_FIELD.iter().enumerate() {
            let order: [&[u8]; 10] = [
                b.v[0], b.h[0][0], b.h[1][0], b.v[1], b.h[0][1], b.h[1][1], b.v[2], b.h[0][2],
                b.h[1][2], b.v[3],
            ];
            let maps: Vec<Vec<i64>> = order
                .iter()
                .map(|m| m.iter().map(|&x| x as i64).collect())
                .collect();
            assert!(
                crate::ladder::brick_search::is_brick_over_every_field(b.dims, &maps),
                "{}",
                b.name
            );
            let found = crate::ladder::brick_search::find_brick_over_every_field(b.dims).unwrap();
            assert_eq!(found, maps, "{}", b.name);
            assert_eq!(b.dims, BRICKS[k].dims);
            assert_eq!(b.name, BRICKS[k].name);
        }
    }

    #[test]
    fn bricks_are_bricks_over_many_fields() {
        let labels = names();
        assert_eq!(labels.len(), COUNT);
        for p in [2u32, 3, 5, 7, 11, 13, 101, 32749, 2_147_483_647] {
            let f = Field::new(p).unwrap();
            for (k, m) in indecomposables(f).iter().enumerate() {
                let name = &labels[k];
                assert!(m.is_commutative(f), "p={p} k={k}");
                assert_eq!(end_dim(f, m), 1, "p={p} {}", name);
            }
        }
    }

    #[test]
    fn dimension_vectors_match_figure_15_and_duality() {
        // N(11−i) is dual to N(11+i): flip the ladder and swap rows.
        for i in 0..=10usize {
            let (left, right) = (11 - i, 11 + i);
            let a = BRICKS[left - 1].dims;
            let b = BRICKS[right - 1].dims;
            for c in 1..=4u32 {
                for r in 1..=2u8 {
                    let flipped = Vertex::new(5 - c, 3 - r);
                    assert_eq!(
                        a[Vertex::new(c, r).index(N)],
                        b[flipped.index(N)],
                        "N{left} vs N{right}"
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
        let labels = names();
        assert_eq!(labels.len(), COUNT);
        use crate::ladder::models::realize_module;
        let mut rng = SplitMix64::new(76);
        for p in [2u32, 3, 5, 32749] {
            let f = Field::new(p).unwrap();
            for (k, name) in labels.iter().enumerate() {
                let mut mult = vec![0u64; COUNT];
                mult[k] = 1;
                let lf = realize_module(&module_from_multiplicities(f, &mult)).unwrap();
                let d = decompose(&lf, 1, f).unwrap();
                assert_eq!(d.multiplicities, mult, "p={p} {}", name);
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
                want0[crate::ladder::quiver::IntervalIndex::new(N)
                    .index(&Interval::two_row(1, 4, 1, 4))] = 1;
                assert_eq!(d0.multiplicities, want0);
            }
        }
    }

    /// [26](https://topolab.ai/tda/docs/references/#hiraoka-nakashima-obayashi-and-xu-2023) Example 4.1 on CL(3) (29 indecomposables; the two non-intervals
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

    /// The CL(n) modules of the catalogue: CL(4) indecomposables supported
    /// on the last n columns, restricted to them.
    fn cln_modules(field: Field, n: u32) -> Vec<(ClnIndecomposable, Module)> {
        let mods = indecomposables(field);
        cln_catalogue(n)
            .into_iter()
            .map(|ind| {
                let m = mods[ind.cl4_index].columns(padding(n) + 1, N);
                (ind, m)
            })
            .collect()
    }

    /// CL(n) as `n` grows: 3, 11, 29 and 76 indecomposables; the intervals of
    /// CL(n) are exactly the shifted CL(4) intervals on the last n columns;
    /// CL(1) and CL(2) have no non-interval, CL(3) has two — N1 and N9 under
    /// this embedding, with the dimension vectors of [26](https://topolab.ai/tda/docs/references/#hiraoka-nakashima-obayashi-and-xu-2023) Remark 6.1 — and
    /// every restriction is a brick (fully faithful embedding).
    #[test]
    fn cln_catalogue_counts_and_remark_6_1() {
        for (n, count) in [(1u32, 3usize), (2, 11), (3, 29), (4, 76)] {
            let cat = cln_catalogue(n);
            assert_eq!(cat.len(), count, "CL({n})");
            let mut ivs: Vec<Interval> = cat.iter().filter_map(|x| x.interval).collect();
            ivs.sort();
            let mut want = intervals(n);
            want.sort();
            assert_eq!(ivs, want, "CL({n}) intervals");
            for x in cat.iter().filter(|x| x.interval.is_some()) {
                assert_eq!(x.name, x.interval.unwrap().to_string());
            }
            for p in [2u32, 3, 32749] {
                let f = Field::new(p).unwrap();
                for (ind, m) in cln_modules(f, n) {
                    assert_eq!(m.dims(), &ind.dims[..]);
                    assert!(m.is_commutative(f));
                    assert_eq!(end_dim(f, &m), 1, "CL({n}) {} over GF({p})", ind.name);
                    assert_eq!(m.embed(N, padding(n)), indecomposables(f)[ind.cl4_index]);
                }
            }
        }
        let non: Vec<(String, String, Vec<usize>)> = cln_catalogue(3)
            .into_iter()
            .filter(|x| x.interval.is_none())
            .map(|x| (x.cl4_name, x.name, x.dims))
            .collect();
        assert_eq!(
            non,
            vec![
                (
                    "N1".to_string(),
                    "N[121/011]".to_string(),
                    vec![0, 1, 1, 1, 2, 1]
                ),
                (
                    "N9".to_string(),
                    "N[110/121]".to_string(),
                    vec![1, 2, 1, 1, 1, 0]
                ),
            ]
        );
        assert!(cln_catalogue(2).iter().all(|x| x.interval.is_some()));
        assert_eq!(cln_catalogue(4)[60].name, "N6");
    }

    fn assert_theorem_3_24(lf: &LadderFiltration, q: u8, f: Field, d: &Decomposition) {
        // For an interval-decomposable module the interval approximation is
        // the multiplicity function (Theorem 3.24), on the same CL(n).
        let n = lf.n();
        let idx = crate::ladder::quiver::IntervalIndex::new(n);
        let mut want = vec![0i64; idx.len()];
        for (ind, m) in d.summands() {
            want[idx.index(&ind.interval.expect("interval-decomposable"))] += m as i64;
        }
        let a = crate::ladder::approx::approximate(lf, q, f).unwrap();
        assert_eq!(a.delta, want, "Theorem 3.24 on CL({n})");
    }

    /// CL(1) … CL(3) from data: the zigzag decomposition of the extension by
    /// zero equals the Hom-dimension decomposition and the dense course
    /// decomposition of the explicit homology module, the summands' CL(n)
    /// dimension vectors add up to it, and interval-decomposable results agree
    /// with the interval approximation computed on CL(n) itself.
    #[test]
    fn cln_random_filtrations_match_oracles() {
        let mut rng = SplitMix64::new(1234);
        let large = 2_147_483_647u32;
        for n in 1..=3u32 {
            for trial in 0..(24 + usize::from(n == 3)) {
                let lf = if trial == 24 {
                    // A CL(3) non-interval module, compared with the same
                    // three independent computations as the random data.
                    let (_, m) = cln_modules(Field::new(2).unwrap(), 3)
                        .into_iter()
                        .find(|(i, _)| i.cl4_index >= INTERVALS)
                        .unwrap();
                    crate::ladder::models::realize_module(&m).unwrap()
                } else if trial % 2 == 0 {
                    random_ladder(&mut rng, n, 7, 0.6, 0.4)
                } else {
                    clique_ladder(&mut rng, 7, n, 2)
                };
                for p in [2u32, 3, large] {
                    let f = Field::new(p).unwrap();
                    for q in 0..=1u8 {
                        let zz = decompose(&lf, q, f).unwrap();
                        assert_eq!(zz.n, n);
                        let h = homology_module(&lf, q, f).unwrap();
                        assert_eq!(
                            zz,
                            decompose_module(&h, f).unwrap(),
                            "CL({n}) trial {trial} p={p}"
                        );
                        let hom = decompose_module_by_hom(&h.embed(N, padding(n)), f).unwrap();
                        assert_eq!(zz.multiplicities, hom, "CL({n}) trial {trial} p={p} q={q}");
                        assert_eq!(zz.dimension_vector(), h.dims().to_vec());
                        if zz.is_interval_decomposable() {
                            assert_theorem_3_24(&lf, q, f, &zz);
                        } else {
                            assert_eq!(n, 3, "CL(1) and CL(2) are interval-decomposable");
                        }
                    }
                }
            }
        }
    }

    /// Constructed direct sums of CL(n) indecomposables, realized as
    /// filtrations (`models::realize_module`), decompose back exactly from
    /// data over GF(2), GF(3) and GF(2^31 − 1): every indecomposable alone and
    /// random sums, named in CL(n) coordinates.
    #[test]
    fn cln_realized_sums_decompose_exactly() {
        use crate::ladder::models::realize_module;
        let mut rng = SplitMix64::new(77);
        for p in [2u32, 3, 2_147_483_647] {
            let f = Field::new(p).unwrap();
            for n in 1..=3u32 {
                let mods = cln_modules(f, n);
                let mut cases: Vec<Vec<usize>> = (0..mods.len()).map(|i| vec![i]).collect();
                for _ in 0..6 {
                    cases.push(
                        (0..rng.range(2, 5))
                            .map(|_| rng.below(mods.len() as u64) as usize)
                            .collect(),
                    );
                }
                for case in cases {
                    let mut m = Module::zero(n);
                    let mut want = vec![0u64; COUNT];
                    for &i in &case {
                        m = m.direct_sum(&mods[i].1);
                        want[mods[i].0.cl4_index] += 1;
                    }
                    let lf = realize_module(&m).unwrap();
                    assert_eq!(lf.n(), n);
                    let d = decompose(&lf, 1, f).unwrap();
                    assert_eq!(d.multiplicities, want, "CL({n}) over GF({p}): {case:?}");
                    for (ind, mult) in d.summands() {
                        assert_eq!(
                            mult,
                            case.iter().filter(|&&i| mods[i].0 == ind).count() as u64
                        );
                    }
                    if d.is_interval_decomposable() {
                        assert_theorem_3_24(&lf, 1, f, &d);
                    }
                }
            }
        }
    }

    /// The support check refuses a summand on the padded columns.
    #[test]
    fn extension_by_zero_check_refuses_padded_summands() {
        let mut mult = vec![0u64; COUNT];
        // [1,1]_1 lives on column 1, which is padding for CL(3).
        mult[0] = 1;
        let err = check_extension_by_zero(3, &mult).unwrap_err();
        assert!(err.to_string().contains("padded columns 1..=1"), "{err}");
        assert!(check_extension_by_zero(4, &mult).is_ok());
        let n1 = names().iter().position(|x| x == "N1").unwrap();
        let mut ok = vec![0u64; COUNT];
        ok[n1] = 2;
        assert!(check_extension_by_zero(3, &ok).is_ok());
        assert!(check_extension_by_zero(2, &ok).is_err());
        // A CL(5) filtration is refused.
        let lf5 = random_ladder(&mut SplitMix64::new(1), 5, 4, 0.5, 0.3);
        assert!(decompose(&lf5, 1, Field::gf2())
            .unwrap_err()
            .to_string()
            .contains("n ≤ 4"));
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
    use crate::ladder::field::Field;
    use crate::ladder::linalg::Mat;
    use crate::ladder::rng::SplitMix64;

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

#[cfg(test)]
mod catalogue_contracts {
    use super::*;
    #[test]
    fn poisoned_basis_contracts_reach_both_decompositions() {
        // A poisoned process-wide cache must not leak to any other test.
        const CHILD: &str = "TDA_CHILD_POISONED_COURSE_BASIS";
        if std::env::var_os(CHILD).is_none() {
            let result=std::process::Command::new(std::env::current_exe().unwrap())
                .args(["--exact","ladder::cl4::catalogue_contracts::poisoned_basis_contracts_reach_both_decompositions"])
                .env(CHILD,"1").output().unwrap();
            let stdout = String::from_utf8_lossy(&result.stdout);
            assert!(
                result.status.success() && stdout.contains("1 passed"),
                "{stdout}"
            );
            return;
        }
        let f = Field::new(3).unwrap();
        let lf = LadderFiltration::new(4, &[0], &[], &[], &[]).unwrap();
        let m = Module::zero(4);
        let clean = decompose(&lf, 0, f).unwrap();
        assert_eq!(clean.multiplicities, [0; COUNT]);
        assert_eq!(decompose_module(&m, f).unwrap(), clean);
        assert!(std::panic::catch_unwind(|| {
            let _lock = COURSE_CACHE.get().unwrap().lock().unwrap();
            panic!("interrupted course-cache update");
        })
        .is_err());
        let e = LadderError::inconsistent("cache poisoned");
        assert_eq!(decompose(&lf, 0, f).unwrap_err(), e);
        assert_eq!(decompose_module(&m, f).unwrap_err(), e);
    }

    #[test]
    fn poisoned_matrix_cache_and_failed_computation_do_not_supply_a_basis() {
        let poison = |cache: &MatrixCache| {
            assert!(std::panic::catch_unwind(|| {
                let _lock = cache.lock().unwrap();
                panic!("interrupted while inserting");
            })
            .is_err());
        };
        let f = Field::new(5).unwrap();
        let cache = MatrixCache::default();
        let failure = LadderError::inconsistent("not a basis");
        assert_eq!(
            cached_courses(&cache, f, || Err(failure.clone())).unwrap_err(),
            failure
        );
        assert!(cache.lock().unwrap().is_empty());
        let basis = validated_courses(f, &indecomposables(f), &courses()).unwrap();
        let result = cached_courses(&cache, f, || {
            poison(&cache);
            Ok(basis)
        });
        assert_eq!(
            result.unwrap_err(),
            LadderError::inconsistent("cache poisoned")
        );
        let ran = std::cell::Cell::new(false);
        let compute = || {
            ran.set(true);
            Ok(Vec::new())
        };
        let result = cached_courses(&cache, f, compute);
        assert_eq!(
            result.unwrap_err(),
            LadderError::inconsistent("cache poisoned")
        );
        assert!(!ran.get());
        let healthy = Mutex::new(Default::default());
        assert!(cached_courses(&healthy, f, compute).unwrap().is_empty());
        assert!(ran.get());
        ran.set(false);
        assert!(cached_courses(&healthy, f, compute).unwrap().is_empty());
        assert!(!ran.get());
    }
    #[test]
    fn a_duplicate_course_or_reducible_representative_is_not_a_basis() {
        for p in [2, 5] {
            let f = Field::new(p).unwrap();
            let mut mods = indecomposables(f);
            let mut labels = courses();
            labels[1] = labels[0].clone();
            assert_eq!(
                validated_courses(f, &mods, &labels).unwrap_err(),
                LadderError::inconsistent(format!("the course matrix over GF({p}) is singular"))
            );
            mods[INTERVALS] = mods[0].direct_sum(&mods[0]);
            let err = validated_courses(f, &mods, &courses())
                .unwrap_err()
                .to_string();
            assert!(err.contains("is not a brick"));
            assert!(solve_course_ranks(f, &[0; 75])
                .unwrap_err()
                .to_string()
                .contains("expected 76 course ranks, got 75"));
            assert!(decompose_module(&Module::zero(5), f).is_err());
            let d = decompose_module(
                &Module::interval(1, &Interval::two_row(1, 1, 1, 1)).power(3),
                f,
            )
            .unwrap();
            let mult = d.cln_multiplicities();
            assert_eq!(mult.len(), 3);
            assert_eq!(mult.iter().sum::<u64>(), 3);
            let index = cln_catalogue(1)
                .iter()
                .position(|x| x.dims == [1, 1])
                .unwrap();
            assert_eq!(mult[index], 3);
        }
        assert!(Decomposition::new(1, vec![0; COUNT], vec![1; COUNT]).is_err());
    }

    #[test]
    fn exact_systems_reject_singular_nonintegral_or_negative_multiplicity() {
        // The two rows of the first system coincide, the second requires
        // 2x=1 and the third x+y=0 with y=1.
        let singular = [vec![1, 1], vec![1, 1]];
        let negative = [vec![1, 1], vec![0, 1]];
        assert_eq!(
            solve_multiplicities(&singular, &[1, 1]).unwrap_err(),
            LadderError::inconsistent("the course matrix is singular")
        );
        assert!(solve_multiplicities(&[vec![2]], &[1])
            .unwrap_err()
            .to_string()
            .contains("not an integer"));
        assert!(solve_multiplicities(&negative, &[0, 1])
            .unwrap_err()
            .to_string()
            .contains("would be -1"));
        assert_eq!(
            solve_hom(&negative, &[0, 1]).unwrap_err(),
            LadderError::inconsistent("negative multiplicity from Hom dimensions")
        );
        assert!(solve_hom(&singular, &[1, 1])
            .unwrap_err()
            .to_string()
            .contains("Singular"));
    }
}
