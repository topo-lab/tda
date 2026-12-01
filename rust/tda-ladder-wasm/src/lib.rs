//! wasm-bindgen surface for `topolab_tda::ladder`.
//!
//! Conventions (as in `ot-wasm`): flat typed arrays in, flat typed arrays
//! out. Every function validates its input and throws a JS `Error` carrying
//! the engine's message rather than trapping. The logic lives in [`api`]
//! (natively testable); this file only adapts types. The typed TypeScript
//! wrapper is `src/ladder.ts` of the `@topolab/tda` package.

#![deny(unsafe_code)]

#[cfg(target_arch = "wasm32")]
#[allow(unsafe_code)]
mod oom;

pub mod api;

use wasm_bindgen::prelude::*;

fn err(e: tda_core::ladder::LadderError) -> JsError {
    JsError::new(&e.to_string())
}

/// The package version this module was built as (package.json's).
#[wasm_bindgen]
pub fn version() -> String {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(1, 23);
    env!("TDA_WASM_VERSION").to_string()
}

/// The source-sink interval approximation of `H_q` of a ladder filtration.
#[wasm_bindgen]
pub struct Approximation {
    inner: api::Approx,
}

#[wasm_bindgen]
impl Approximation {
    /// 4 per interval of CL(n): `b2, d2, b1, d1`, ends inclusive, `0, 0` for
    /// a row the interval does not meet. Order: `[b,d]_1`, `[b,d]_2`, then
    /// `[b2,d2]_2 ⊔ [b1,d1]_1`, each lexicographic.
    #[wasm_bindgen(getter)]
    pub fn intervals(&self) -> Vec<u32> {
        #[cfg(target_arch = "wasm32")]
        crate::oom::enter(2, 15);
        self.inner.intervals.clone()
    }
    /// `c^ξss(I)` per interval.
    #[wasm_bindgen(getter)]
    pub fn compressed(&self) -> Vec<u32> {
        #[cfg(target_arch = "wasm32")]
        crate::oom::enter(3, 15);
        self.inner.compressed.clone()
    }
    /// `δ(I)` per interval (may be negative).
    #[wasm_bindgen(getter)]
    pub fn delta(&self) -> Vec<i32> {
        #[cfg(target_arch = "wasm32")]
        crate::oom::enter(4, 15);
        self.inner.delta.clone()
    }
    /// `δ̃(I)` per interval (Definition 4.5).
    #[wasm_bindgen(getter, js_name = deltaTilde)]
    pub fn delta_tilde(&self) -> Vec<i32> {
        #[cfg(target_arch = "wasm32")]
        crate::oom::enter(5, 15);
        self.inner.delta_tilde.clone()
    }
}

/// Interval approximation of `H_q` over GF(p) of the ladder filtration
/// `(offsets, vertices, lower, upper)` on CL(n).
#[wasm_bindgen(js_name = intervalApproximation)]
#[allow(clippy::too_many_arguments)]
pub fn interval_approximation(
    n: u32,
    offsets: &[u32],
    vertices: &[u32],
    lower: &[u32],
    upper: &[u32],
    q: u32,
    p: u32,
) -> Result<Approximation, JsError> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(6, 21);
    api::interval_approximation(n, offsets, vertices, lower, upper, q, p)
        .map(|inner| Approximation { inner })
        .map_err(err)
}

/// Exact decomposition of `H_q` of a ladder filtration on CL(n), `n ≤ 4`,
/// indexed as on CL(4).
#[wasm_bindgen]
pub struct Cl4Decomposition {
    ranks: Vec<u32>,
    multiplicities: Vec<u32>,
}

#[wasm_bindgen]
impl Cl4Decomposition {
    /// The 76 course ranks, in the order of `cl4_courses.json`.
    #[wasm_bindgen(getter, js_name = courseRanks)]
    pub fn course_ranks(&self) -> Vec<u32> {
        #[cfg(target_arch = "wasm32")]
        crate::oom::enter(7, 21);
        self.ranks.clone()
    }
    /// The 76 multiplicities: 55 intervals, then N1 … N21.
    #[wasm_bindgen(getter)]
    pub fn multiplicities(&self) -> Vec<u32> {
        #[cfg(target_arch = "wasm32")]
        crate::oom::enter(8, 15);
        self.multiplicities.clone()
    }
}

/// Exact decomposition of `H_q` of a ladder filtration on CL(n), `n ≤ 4`
/// (CL(1)…CL(3) are extended by zero into CL(4)). Indexed as on CL(4); see
/// `clnCatalogue(n)` for the CL(n) names.
#[wasm_bindgen(js_name = decomposeCL4)]
#[allow(clippy::too_many_arguments)]
pub fn decompose_cl4(
    n: u32,
    offsets: &[u32],
    vertices: &[u32],
    lower: &[u32],
    upper: &[u32],
    q: u32,
    p: u32,
) -> Result<Cl4Decomposition, JsError> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(9, 21);
    api::cl4_decompose(n, offsets, vertices, lower, upper, q, p)
        .map(|(ranks, multiplicities)| Cl4Decomposition {
            ranks,
            multiplicities,
        })
        .map_err(err)
}

/// The indecomposables of CL(n), `n ≤ 4`, as extensions by zero into CL(4).
#[wasm_bindgen]
pub struct ClnCatalogue {
    inner: api::ClnCatalogue,
}

#[wasm_bindgen]
impl ClnCatalogue {
    /// Index of each among the 76 CL(4) indecomposables.
    #[wasm_bindgen(getter, js_name = cl4Indices)]
    pub fn cl4_indices(&self) -> Vec<u32> {
        #[cfg(target_arch = "wasm32")]
        crate::oom::enter(10, 15);
        self.inner.cl4_indices.clone()
    }
    /// CL(n) names, newline-separated: intervals in CL(n) columns; for
    /// n < 4 a non-interval is `N[upper row/lower row]` by its dimensions.
    #[wasm_bindgen(getter)]
    pub fn names(&self) -> String {
        #[cfg(target_arch = "wasm32")]
        crate::oom::enter(11, 15);
        self.inner.names.clone()
    }
    /// `2n` per indecomposable, index `(row − 1)·n + column − 1`.
    #[wasm_bindgen(getter, js_name = dimensionVectors)]
    pub fn dimension_vectors(&self) -> Vec<u32> {
        #[cfg(target_arch = "wasm32")]
        crate::oom::enter(12, 15);
        self.inner.dimension_vectors.clone()
    }
}

#[wasm_bindgen(js_name = clnCatalogue)]
pub fn cln_catalogue(n: u32) -> Result<ClnCatalogue, JsError> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(13, 23);
    api::cln_catalogue(n)
        .map(|inner| ClnCatalogue { inner })
        .map_err(err)
}

/// The course function (4.1) of `H_q` along an alternating zigzag course
/// given as `column, row` pairs.
#[wasm_bindgen(js_name = courseRank)]
#[allow(clippy::too_many_arguments)]
pub fn course_rank(
    n: u32,
    offsets: &[u32],
    vertices: &[u32],
    lower: &[u32],
    upper: &[u32],
    labels: &[u32],
    q: u32,
    p: u32,
) -> Result<u32, JsError> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(14, 21);
    api::course_function(n, offsets, vertices, lower, upper, labels, q, p).map_err(err)
}

/// The CL(4) catalogue the decomposition is expressed in.
#[wasm_bindgen]
pub struct Cl4Catalogue {
    inner: api::Catalogue,
}

#[wasm_bindgen]
impl Cl4Catalogue {
    /// Names of the 76 indecomposables, newline-separated.
    #[wasm_bindgen(getter)]
    pub fn names(&self) -> String {
        #[cfg(target_arch = "wasm32")]
        crate::oom::enter(15, 15);
        self.inner.names.clone()
    }
    /// 8 per indecomposable, index `(row − 1)·4 + column − 1`.
    #[wasm_bindgen(getter, js_name = dimensionVectors)]
    pub fn dimension_vectors(&self) -> Vec<u32> {
        #[cfg(target_arch = "wasm32")]
        crate::oom::enter(16, 15);
        self.inner.dimension_vectors.clone()
    }
    /// Course `i` has labels `courseLabels[2·courseOffsets[i] ..
    /// 2·courseOffsets[i+1]]` as `column, row` pairs.
    #[wasm_bindgen(getter, js_name = courseOffsets)]
    pub fn course_offsets(&self) -> Vec<u32> {
        #[cfg(target_arch = "wasm32")]
        crate::oom::enter(17, 21);
        self.inner.course_offsets.clone()
    }
    #[wasm_bindgen(getter, js_name = courseLabels)]
    pub fn course_labels(&self) -> Vec<u32> {
        #[cfg(target_arch = "wasm32")]
        crate::oom::enter(18, 21);
        self.inner.course_labels.clone()
    }
    /// Course ids, newline-separated (`c01` … `c76`).
    #[wasm_bindgen(getter, js_name = courseIds)]
    pub fn course_ids(&self) -> String {
        #[cfg(target_arch = "wasm32")]
        crate::oom::enter(19, 21);
        self.inner.course_ids.clone()
    }
    /// Course remarks of the record, newline-separated.
    #[wasm_bindgen(getter, js_name = courseRemarks)]
    pub fn course_remarks(&self) -> String {
        #[cfg(target_arch = "wasm32")]
        crate::oom::enter(20, 21);
        self.inner.course_remarks.clone()
    }
}

#[wasm_bindgen(js_name = cl4Catalogue)]
pub fn cl4_catalogue() -> Cl4Catalogue {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(21, 23);
    Cl4Catalogue {
        inner: api::cl4_catalogue(),
    }
}

/// A ladder filtration in flat form.
#[wasm_bindgen]
pub struct FlatFiltration {
    inner: api::Filtration,
}

#[wasm_bindgen]
impl FlatFiltration {
    #[wasm_bindgen(getter)]
    pub fn n(&self) -> u32 {
        #[cfg(target_arch = "wasm32")]
        crate::oom::enter(22, 15);
        self.inner.n
    }
    #[wasm_bindgen(getter)]
    pub fn offsets(&self) -> Vec<u32> {
        #[cfg(target_arch = "wasm32")]
        crate::oom::enter(23, 15);
        self.inner.offsets.clone()
    }
    #[wasm_bindgen(getter)]
    pub fn vertices(&self) -> Vec<u32> {
        #[cfg(target_arch = "wasm32")]
        crate::oom::enter(24, 15);
        self.inner.vertices.clone()
    }
    #[wasm_bindgen(getter)]
    pub fn lower(&self) -> Vec<u32> {
        #[cfg(target_arch = "wasm32")]
        crate::oom::enter(25, 15);
        self.inner.lower.clone()
    }
    #[wasm_bindgen(getter)]
    pub fn upper(&self) -> Vec<u32> {
        #[cfg(target_arch = "wasm32")]
        crate::oom::enter(26, 15);
        self.inner.upper.clone()
    }
}

/// The Rips thinning ladder: upper row the Rips filtration of `points`
/// (`count × dim`), lower row that of the points with `inLower[i] ≠ 0`, at
/// the strictly increasing edge lengths `thresholds` (the API's `edgeLengths`), simplices up to `max_dim` (`maxSimplexDim`).
#[wasm_bindgen(js_name = ripsThinningLadder)]
pub fn rips_thinning_ladder(
    points: &[f64],
    dim: u32,
    in_lower: &[u8],
    thresholds: &[f64],
    max_dim: u32,
) -> Result<FlatFiltration, JsError> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(27, 1);
    api::rips_thinning_ladder(points, dim, in_lower, thresholds, max_dim)
        .map(|inner| FlatFiltration { inner })
        .map_err(err)
}
