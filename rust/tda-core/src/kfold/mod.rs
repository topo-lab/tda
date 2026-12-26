//! The order-k Delaunay mosaic filtration in 3D, the fixed-k slice: the
//! order-k Delaunay mosaic filtered by the squared radius function.
//!
//! For a finite X in R^3, r >= 0 and k >= 1, `Cover_k(X, r)` is the region
//! covered by at least k balls of radius r. The order-k Delaunay mosaic
//! `Del_k(X)` filtered by the squared radius function `R_k` has the
//! persistent homology of `r -> Cover_k(X, r)` exactly: [16](https://topolab.ai/tda/docs/references/#edelsbrunner-and-osang-2018), Almost Nerve lemma. The naive k-wise Čech complex is not such a model.
//!
//! The construction follows [17](https://topolab.ai/tda/docs/references/#edelsbrunner-and-osang-higher-order-delaunay-mosaics).
//! `tests/fixtures/kfold/rhomboidtiling.txt` records an external oracle.
//!
//! * **Combinatorics** (EO'20 Algorithm 1). `Del_1, ..., Del_k` level by
//!   level, each from one order-1 *weighted* Delaunay triangulation
//!   ([`crate::triangulation::regular_triangulation_3d`], Morton order): a
//!   j-subset `v` of X is the site `loc(v) = (1/j) sum a` with weight
//!   `wt(v) = |loc(v)|^2 - (1/j) sum |a|^2 <= 0`. A tetrahedron whose four
//!   j-subsets meet in j - 1 points is a first-generation cell (EO'20 Lemma
//!   3); its rhomboid has `A_in` = that intersection and `A_on` = the union
//!   minus it (Lemma 2, `|A_on| = 4`). The generation-2 and -3 slices of the
//!   rhomboid feed the later levels' vertex sets (Theorem 5).
//! * **Cells.** A rhomboid `(A_in, A_on)` contributes to `Del_k` its slice at
//!   generation `g = k - |A_in|`: a cell of dimension `|A_on| - 1` for
//!   `1 <= g <= |A_on| - 1`, a vertex otherwise; the faces of a slice are the
//!   slices of the rhomboid's faces, so the complex is enumerated from the
//!   face poset of the 4-rhomboids.
//! * **Radii** (EO'20 Section 6, Lemmas 6 and 7). Rhomboids of equal radius
//!   form intervals `[v, rho_max]`; `R^2(rho_max)` is the squared
//!   circumradius of `A_on(rho_max)` and `v = A_in(rho_max) + A_I`, where `a`
//!   is in `A_I` iff it lies outside the circumsphere of `A_on \ {a}`.
//!   Processing rhomboids by decreasing dimension, each unassigned one is an
//!   interval maximum. For k = 1 this is the alpha complex's rule.
//! * **Octahedra.** For k >= 2 the generation-2 slice of a 4-rhomboid is an
//!   octahedron; it is split along the diagonal {0,1}-{2,3} into four
//!   tetrahedra carrying its radius, a subdivision of the sublevel set at
//!   every threshold (homology unchanged).
//!
//! Scope: unweighted points with full 3D affine rank and no coincident
//! points; the mosaic is 3-dimensional.
//!
//! # Degeneracy
//!
//! 0. The output is a function of the input: the triangulation breaks ties
//!    by a symbolic perturbation with the Morton rank as priority.
//! 1. Translations preserve every input bit, and level coordinates and
//!    lifted heights are exact subset sums.
//!    If a level reports redundant sites, the exact enumeration decides:
//!    a relevant zero in-sphere sign is refused; otherwise its mosaic is
//!    returned with `used_exact_fallback`. The enumeration is O(n^5), at
//!    most [`EXACT_FALLBACK_MAX_POINTS`] points; above the cap we refuse.
//!    The exact enumeration also decides, for k >= 2, when the sweep's own
//!    cells show exact degeneracy: a first-generation
//!    cell whose `A_on` is coplanar or whose `A_in` is not strictly inside
//!    the sphere through `A_on`, or two neighbouring first-generation cells
//!    below level k on one sphere (five or more cospherical points with
//!    fewer than k - 1 inside). Each level's triangulation splits such a
//!    cell by its own perturbation, and the levels' splits do not fit: on
//!    seeded lattice subsets the sweep returned, at k = 2 to 5, 522 of 2,574
//!    complexes that are not `Del_k` (holes, overlaps, flat tetrahedra,
//!    non-vertices, wrong values; Euler characteristic up to 15), measured
//!    against an exact reference written from the definition
//!    (`tests/kfold_exact_reference.rs`). The first sign is kept and the
//!    sweep goes on, so a redundant site found later still reports as
//!    before. At k = 1 the mosaic is one triangulation and nothing is
//!    checked.
//! 2. The `A_I` side test is a sign, decided exactly: `|A_on| <= 2`
//!    trivially; `|A_on| = 3` by the sign of `(b - a) . (c - a)`; `|A_on| = 4`
//!    by the degree-6 polynomial `2 det^2 - G` (see `sides.rs`), each in
//!    double behind a relative guard of `1e-12` and in exact expansion
//!    arithmetic inside it. At every radius the guard uses the full
//!    absolute-value polynomial, including cross-product
//!    cancellation. A zero sign (exactly degenerate input: a right
//!    angle, or the circumcentre on a face plane) counts as inclusion. The other reading is not equivalent for |A_on| = 4: it gives
//!    mosaic vertices a positive value at k = 1; for |A_on| = 3 it assigns the
//!    same radius from another circumsphere; `tests.rs` `side_test_ties` pins this.
//! 3. Radii are the power sphere's ([`crate::geometry::power_sphere`]) of the
//!    input points (not the centred ones), in the units of the scaled cloud,
//!    within 2^-44 of the exact squared radius relatively, then scaled back
//!    and rounded once. Finite radii are retained even
//!    above `4 (bounding-box diagonal)^2`: eventual contractibility does
//!    not bound the radii of individual mosaic cells.

// `!(a <= b)` is true for NaN.
#![allow(clippy::needless_range_loop, clippy::neg_cmp_op_on_partial_ord)]

mod build;
mod insphere;
mod sides;
mod sweep;
mod table;

#[cfg(test)]
mod tests;

use crate::complex::{Complex, Monotonicity};
use crate::sort::{f64_key, sort_by_words};
use crate::{Error, Pair};

/// The largest cloud the exact fallback enumeration (O(n^5)) runs on; above
/// it a cloud whose level sweep cannot be certified is refused.
pub const EXACT_FALLBACK_MAX_POINTS: usize = 128;

/// Numerical diagnostics of a build.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Diagnostics {
    /// The cover multiplicity.
    pub k: usize,
    /// Input points.
    pub num_points: usize,
    /// Mosaic vertices: k-subsets with a non-empty order-k Voronoi domain.
    pub num_mosaic_vertices: usize,
    /// Cells of `Del_k` before the octahedron split (vertices included),
    /// over all radii, before the cutoff and the dimension cap.
    pub num_mosaic_cells: usize,
    /// The same count by cell dimension 0..3.
    pub mosaic_cells_by_dim: [usize; 4],
    /// Octahedra split into four tetrahedra.
    pub num_octahedra: usize,
    /// 4-rhomboids found (by the level sweep or the exact enumeration).
    pub num_top_rhomboids: usize,
    /// Mosaic cells (vertices included) whose squared radius is `+inf`
    /// from overflow or a dependent support, over all radii.
    pub cells_with_nonfinite_squared_radius: usize,
    /// `A_I` side tests redone in exact arithmetic.
    pub exact_sign_fallbacks: usize,
    /// Rhomboids left without a radius by the interval sweep, plus cells not
    /// emitted for a missing vertex (0 in general position).
    pub incomplete_rhomboid_intervals: usize,
    /// Level sites the lifted triangulation reported redundant (non-zero
    /// only with `used_exact_fallback`).
    pub hidden_level_vertices: usize,
    /// The 4-rhomboids came from the exact enumeration.
    pub used_exact_fallback: bool,
    /// Simplices emitted more than once (0).
    pub duplicate_simplices: usize,
    /// Four times the squared bounding-box diagonal, or +∞ for a zero diagonal. Returned radii may exceed this reference.
    pub squared_radius_reference: f64,
}

/// The order-k Delaunay mosaic: the mosaic vertices and the closed simplicial
/// complex over them, faces included.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct OrderKDelaunayMosaic {
    /// Mosaic vertex `i` is the sorted k-subset
    /// `mosaic_vertices[k i..k (i + 1)]` of input point indices, in
    /// increasing lexicographic order.
    pub mosaic_vertices: Vec<i32>,
    /// Simplex `s` is `vertices[offsets[s]..offsets[s + 1]]` (mosaic vertex
    /// ids, increasing), valued `values[s]` (squared radius); simplices by
    /// dimension, then lexicographically.
    pub vertices: Vec<i32>,
    /// CSR offsets into `vertices` (one per simplex, plus one).
    pub offsets: Vec<u32>,
    /// Squared radius per simplex.
    pub values: Vec<f64>,
    /// What happened.
    pub diagnostics: Diagnostics,
}

impl OrderKDelaunayMosaic {
    /// Number of mosaic vertices.
    pub fn num_mosaic_vertices(&self) -> usize {
        self.diagnostics.num_mosaic_vertices
    }

    /// Number of simplices.
    pub fn len(&self) -> usize {
        self.values.len()
    }

    /// No simplex.
    pub fn is_empty(&self) -> bool {
        self.values.is_empty()
    }

    /// The cover as an explicit [`Complex`] in the documented order, with
    /// [`Monotonicity::Keep`]: each radius is computed on its own, so a face
    /// can round a few ulps above a coface ([`Complex::persistence`] reduces
    /// the [`Complex::lowered`] copy then).
    ///
    /// # Errors
    ///
    /// The refusals of [`Complex::from_flat_with`] (none on a cover
    /// [`order_k_delaunay_mosaic`] returns but [`Error::TooLarge`] when memory runs
    /// out).
    pub fn complex(&self) -> Result<Complex, Error> {
        Complex::from_flat_with(
            &self.vertices,
            &self.offsets,
            &self.values,
            Monotonicity::Keep,
        )
    }
}

fn invalid(message: String) -> Error {
    Error::InvalidInput(message)
}

/// The order-k Delaunay mosaic of `points` (`[x, y, z]` per point,
/// unweighted) with the checks and the conventions of the module's entry
/// points (`orderKDelaunayMosaicFlat`, `orderKDelaunayMosaicPipeline`), in this order:
/// the length is a multiple of 3; `max_simplex_dim >= 0`; then
/// [`order_k_delaunay_mosaic_3d`]'s. A non-positive (or NaN)
/// `max_squared_radius` keeps every simplex.
///
/// The messages are the engine's own text (no "invalid input: " prefix is
/// meant: the C ABI passes them on as they are).
pub fn order_k_delaunay_mosaic(
    points: &[f64],
    k: i32,
    max_squared_radius: f64,
    max_simplex_dim: i32,
) -> Result<OrderKDelaunayMosaic, Error> {
    if points.len() % 3 != 0 {
        return Err(invalid(format!(
            "points length must be a multiple of 3 (x,y,z per point). The order-k Delaunay mosaic takes \
             UNWEIGHTED points; weighted multicover slices are not implemented. Got {}",
            points.len()
        )));
    }
    if max_simplex_dim < 0 {
        return Err(invalid(format!(
            "maxSimplexDim must be non-negative, got {max_simplex_dim}"
        )));
    }
    let threshold = if max_squared_radius > 0.0 {
        max_squared_radius
    } else {
        f64::INFINITY
    };
    order_k_delaunay_mosaic_3d(points, k, threshold, max_simplex_dim)
}

/// The persistence of the order-k Delaunay mosaic in one call, as the npm
/// package's `orderKDelaunayMosaicPersistence(points, { k, maxSquaredRadius,
/// maxSimplexDim, coeff })`: [`order_k_delaunay_mosaic`], [`OrderKDelaunayMosaic::complex`], then
/// [`Complex::persistence`] over Z/`coeff_field`. Homology up to
/// `max_simplex_dim`. An empty complex has an empty diagram (the field is
/// still checked).
///
/// The npm options: `k` (required); `maxSquaredRadius` is
/// `max_squared_radius` (npm's default `Infinity`: a non-positive value or
/// NaN keeps every simplex here); `maxSimplexDim` is `max_simplex_dim`
/// (default 3); `coeff` is `coeff_field` (default 2); `minPersistence`
/// (default 0) is [`crate::min_persistence::keeps_pair`] applied to the pairs;
/// `complex: true` is these steps called apart.
///
/// # Errors
///
/// Those of [`order_k_delaunay_mosaic`] (no prefix), then of [`OrderKDelaunayMosaic::complex`] and
/// [`Complex::persistence`].
pub fn order_k_delaunay_mosaic_persistence(
    points: &[f64],
    k: i32,
    max_squared_radius: f64,
    max_simplex_dim: i32,
    coeff_field: i32,
) -> Result<Vec<Pair>, Error> {
    let cover = order_k_delaunay_mosaic(points, k, max_squared_radius, max_simplex_dim)?;
    reduce_cover(cover, coeff_field)
}

fn reduce_cover(cover: OrderKDelaunayMosaic, coeff_field: i32) -> Result<Vec<Pair>, Error> {
    let mut complex = cover.complex()?;
    drop(cover);
    Ok(complex.persistence(coeff_field)?.to_pairs())
}

/// The order-k Delaunay mosaic of `coords` (`[x, y, z]` per point)
/// filtered by the squared radius function, simplices valued above
/// `max_squared_radius` (`!(value <= max_squared_radius)`) or of dimension
/// above `max_simplex_dim` left out.
///
/// Errors, in this order: empty or ragged `coords`; centred coordinates
/// outside the range of the exact signs (`exact::check_exact_range`: a
/// non-finite one, one reaching 2^1021, or a finest bit more than 2^177
/// below the largest); affine rank below 3;
/// coincident points; `k < 1`; `k > n - 3`; then, while building, a level
/// with fewer than 4 vertices, a level without cells, a triangulation
/// refusal, and the refusals of the exact fallback (exactly cospherical
/// input, or more than [`EXACT_FALLBACK_MAX_POINTS`] points).
pub fn order_k_delaunay_mosaic_3d(
    coords: &[f64],
    k: i32,
    max_squared_radius: f64,
    max_simplex_dim: i32,
) -> Result<OrderKDelaunayMosaic, Error> {
    order_k_delaunay_mosaic_3d_with_cap(
        coords,
        k,
        max_squared_radius,
        max_simplex_dim,
        EXACT_FALLBACK_MAX_POINTS,
    )
}

/// [`order_k_delaunay_mosaic_3d`] with another cap on the exact fallback (the
/// native differential lowers it to reach the refusal).
#[doc(hidden)]
pub fn order_k_delaunay_mosaic_3d_with_cap(
    coords: &[f64],
    k: i32,
    max_squared_radius: f64,
    max_simplex_dim: i32,
    exact_fallback_max_points: usize,
) -> Result<OrderKDelaunayMosaic, Error> {
    build_with(
        coords,
        k,
        max_squared_radius,
        max_simplex_dim,
        exact_fallback_max_points,
        Ties::INCLUDE,
    )
}

/// How the `A_I` side tests read an exactly zero sign (a point of `A_on` on
/// the circumsphere of the others, `|A_on| = 3`, or the circumcentre on the
/// plane of the other three, `|A_on| = 4`): `true` puts the point in `A_I`
/// (the builder's rule, [`Ties::INCLUDE`]), `false` leaves it out. Both are
/// valid readings of EO'20 Lemma 7, but they cut the equal-radius rhomboids
/// into different intervals, so on input with such ties the values can
/// differ in the last bits (see `tests.rs`, `side_test_ties`).
#[doc(hidden)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Ties {
    /// `|A_on| = 3`: a right angle counts as acute.
    pub three: bool,
    /// `|A_on| = 4`: a circumcentre on the face plane counts as on the
    /// point's side.
    pub four: bool,
}

impl Ties {
    /// The builder's rule: a zero sign is inclusion.
    pub const INCLUDE: Ties = Ties {
        three: true,
        four: true,
    };
}

/// [`order_k_delaunay_mosaic_3d`] with another reading of zero side signs (for
/// the tests that pin the rule).
#[doc(hidden)]
pub fn order_k_delaunay_mosaic_3d_with_ties(
    coords: &[f64],
    k: i32,
    max_squared_radius: f64,
    max_simplex_dim: i32,
    ties: Ties,
) -> Result<OrderKDelaunayMosaic, Error> {
    build_with(
        coords,
        k,
        max_squared_radius,
        max_simplex_dim,
        EXACT_FALLBACK_MAX_POINTS,
        ties,
    )
}

fn build_with(
    coords: &[f64],
    k: i32,
    max_squared_radius: f64,
    max_simplex_dim: i32,
    exact_fallback_max_points: usize,
    ties: Ties,
) -> Result<OrderKDelaunayMosaic, Error> {
    let (pts, n, scale_exp) = prepare_points(coords)?;
    validate_k(k, n)?;
    let k = k as usize;
    let mut diag = Diagnostics::default();
    let swept = sweep::top_rhomboids_by_levels(&pts, n, k, &mut diag);
    let tops = resolve_sweep(&pts, n, k, exact_fallback_max_points, &mut diag, swept)?;
    Ok(build::from_top_rhomboids(
        &pts,
        coords,
        n,
        k,
        &tops,
        max_squared_radius,
        max_simplex_dim,
        diag,
        ties,
        2 * scale_exp,
    ))
}

fn resolve_sweep(
    pts: &[f64],
    n: usize,
    k: usize,
    exact_fallback_max_points: usize,
    diag: &mut Diagnostics,
    swept: Result<Result<sweep::Sweep, sweep::HiddenSite>, Error>,
) -> Result<Vec<sweep::TopRhomboid>, Error> {
    let exact = |why: String, diag: &mut Diagnostics| -> Result<Vec<sweep::TopRhomboid>, Error> {
        if n > exact_fallback_max_points {
            return Err(invalid(format!(
                "order_k_delaunay_mosaic_3d: the level sweep cannot certify the mosaic: {why}. The cloud \
                 is cospherical to within double precision (or exactly), so the lifted sites cannot \
                 resolve the order-k cells, and the exact fallback enumeration is limited to \
                 {exact_fallback_max_points} points (got {n}); perturb the points or use a smaller subset"
            )));
        }
        let Some(tops) = sweep::top_rhomboids_brute_force(pts, n, k, true) else {
            return Err(invalid(format!(
                "order_k_delaunay_mosaic_3d: degenerate input: {why}. The input contains exactly \
                 cospherical points (an exact zero in-sphere sign), so the order-{k} mosaic is not \
                 unique; perturb the points"
            )));
        };
        diag.used_exact_fallback = true;
        diag.num_top_rhomboids = tops.len();
        Ok(tops)
    };
    match swept? {
        Ok(sweep::Sweep {
            tops,
            degenerate: None,
        }) => Ok(tops),
        // Exactly degenerate input the sweep cannot resolve: the exact
        // enumeration decides (it refuses at an exact zero in-sphere sign).
        Ok(sweep::Sweep {
            degenerate: Some(why),
            ..
        }) => exact(why, diag),
        Err(sweep::HiddenSite(why)) => exact(why, diag),
    }
}

/// The same complex from the exhaustive enumeration of quadruples with exact
/// in-sphere signs (Simulation of Simplicity, the index as priority): an
/// oracle independent of the level sweep, O(n^5).
pub fn order_k_delaunay_mosaic_3d_brute_force(
    coords: &[f64],
    k: i32,
    max_squared_radius: f64,
    max_simplex_dim: i32,
) -> Result<OrderKDelaunayMosaic, Error> {
    let (pts, n, scale_exp) = prepare_points(coords)?;
    validate_k(k, n)?;
    let k = k as usize;
    let mut diag = Diagnostics::default();
    let tops = sweep::top_rhomboids_brute_force(&pts, n, k, false)
        .expect("the perturbed enumeration never reports a degeneracy");
    diag.num_top_rhomboids = tops.len();
    Ok(build::from_top_rhomboids(
        &pts,
        coords,
        n,
        k,
        &tops,
        max_squared_radius,
        max_simplex_dim,
        diag,
        Ties::INCLUDE,
        2 * scale_exp,
    ))
}

/// `x 2^n` rounded once (musl's `scalbn`, MIT): the steps before the last
/// are exact, and below the normal range the last multiplier is at most
/// `2^-53` away from it, so a subnormal result is rounded only once.
pub(crate) fn scalbn(x: f64, n: i32) -> f64 {
    let pow2 = |e: i32| f64::from_bits(((0x3ff + e) as u64) << 52);
    let mut y = x;
    let mut n = n;
    if n > 1023 {
        y *= pow2(1023);
        n -= 1023;
        if n > 1023 {
            y *= pow2(1023);
            n -= 1023;
            if n > 1023 {
                n = 1023;
            }
        }
    } else if n < -1022 {
        // 2^-1022 * 2^53: keep the last step's result above the subnormals'
        // rounding until the final multiplication.
        y *= pow2(-1022) * pow2(53);
        n += 1022 - 53;
        if n < -1022 {
            y *= pow2(-1022) * pow2(53);
            n += 1022 - 53;
            if n < -1022 {
                n = -1022;
            }
        }
    }
    y * pow2(n)
}

/// Translates the cloud without rounding and refuses input outside the
/// exact signs' range, not genuinely 3-dimensional, or repeating a point.
/// Returns the centred coordinates times `2^-e`, with `e` the exponent of the
/// largest centred magnitude (so that magnitude lies in [1, 2)), the number
/// of points and `e`.
///
/// The scaling is exact (the range check leaves every centred coordinate's
/// lowest bit at most 2^177 below the largest), and every later step is a
/// sign or relative to the cloud's own size, so the builder computes the
/// same thing at every scale and only the values are scaled back
/// (`build::from_top_rhomboids`).
fn prepare_points(coords: &[f64]) -> Result<(Vec<f64>, usize, i32), Error> {
    if coords.is_empty() || coords.len() % 3 != 0 {
        return Err(invalid(
            "order_k_delaunay_mosaic_3d: coords must be a non-empty [x,y,z] per point array".into(),
        ));
    }
    let n = coords.len() / 3;
    // Keep the translation whenever all differences are exact.
    // Being the true centroid is unnecessary: any exact translation works.
    let mut centre = [0.0f64; 3];
    for row in coords.chunks_exact(3) {
        for d in 0..3 {
            centre[d] += row[d];
        }
    }
    for c in &mut centre {
        *c /= n as f64;
    }
    let preserves_bits = |c: [f64; 3]| {
        coords.chunks_exact(3).all(|p| {
            (0..3).all(|d| {
                let (x, tail) = crate::triangulation::expansion::two_diff(p[d], c[d]);
                x.is_finite() && tail == 0.0
            })
        })
    };
    if !preserves_bits(centre) {
        // A coarse binary translation often preserves integer/lattice inputs.
        for c in &mut centre {
            if c.is_finite() && c.abs() < 1e100 {
                *c = (*c * 1048576.0).round() / 1048576.0;
            }
        }
        if !preserves_bits(centre) {
            centre = [0.0; 3];
        }
    }
    let mut pts: Vec<f64> =
        memory_phase::capacity_collect!(coords.iter().enumerate().map(|(i, &x)| x - centre[i % 3]));

    // The exact signs below (orientation, in-sphere, side tests) are exact
    // only on points within their range (`exact::check_exact_range`); refuse
    // the rest rather than answer.
    if let Err(err) = crate::triangulation::exact::check_exact_range(&pts) {
        let m = err.map_message(std::convert::identity, std::convert::identity);
        return Err(invalid(format!("order_k_delaunay_mosaic_3d: {m}")));
    }

    // A power of two that brings the largest centred magnitude into [1, 2).
    let largest = pts
        .iter()
        .fold(0.0f64, |m, &x| if x.abs() > m { x.abs() } else { m });
    let scale_exp = if largest > 0.0 {
        let b = largest.to_bits();
        let field = ((b >> 52) & 0x7ff) as i32;
        if field == 0 {
            // Subnormal: the exponent of its leading bit.
            -1074 + 63 - (b & ((1u64 << 52) - 1)).leading_zeros() as i32
        } else {
            field - 1023
        }
    } else {
        0
    };
    if scale_exp != 0 {
        for x in &mut pts {
            *x = scalbn(*x, -scale_exp);
        }
    }

    // Rank screening uses a tolerance. These rounded
    // differences may refuse a thin cloud, but never feed a geometric sign.
    let mut rank_centre = [0.0; 3];
    for p in pts.chunks_exact(3) {
        for d in 0..3 {
            rank_centre[d] += p[d] / n as f64;
        }
    }
    let rank_pts: Vec<f64> = memory_phase::capacity_collect!(pts
        .iter()
        .enumerate()
        .map(|(i, x)| x - rank_centre[i % 3]));
    // Affine rank, with the alpha path's relative tolerance. `arg` keeps the
    // initial value n when no norm beats 0.
    let residual = |e1: Option<&[f64; 3]>, e2: Option<&[f64; 3]>, arg: &mut usize| {
        let mut best = 0.0f64;
        *arg = n;
        for i in 0..n {
            let mut q = [rank_pts[3 * i], rank_pts[3 * i + 1], rank_pts[3 * i + 2]];
            if let Some(e) = e1 {
                let p = q[0] * e[0] + q[1] * e[1] + q[2] * e[2];
                for d in 0..3 {
                    q[d] -= p * e[d];
                }
            }
            if let Some(e) = e2 {
                let p = q[0] * e[0] + q[1] * e[1] + q[2] * e[2];
                for d in 0..3 {
                    q[d] -= p * e[d];
                }
            }
            let norm2 = q[0] * q[0] + q[1] * q[1] + q[2] * q[2];
            if norm2 > best {
                best = norm2;
                *arg = i;
            }
        }
        best
    };
    let mut arg = 0usize;
    let extent2 = residual(None, None, &mut arg);
    let tol2 = 1e-22 * extent2;
    let mut rank = 0;
    if extent2 > 0.0 {
        rank = 1;
        let mut e1 = [0.0f64; 3];
        let norm = extent2.sqrt();
        for d in 0..3 {
            e1[d] = rank_pts[3 * arg + d] / norm;
        }
        if residual(Some(&e1), None, &mut arg) > tol2 {
            rank = 2;
            let mut q = [
                rank_pts[3 * arg],
                rank_pts[3 * arg + 1],
                rank_pts[3 * arg + 2],
            ];
            let p = q[0] * e1[0] + q[1] * e1[1] + q[2] * e1[2];
            for d in 0..3 {
                q[d] -= p * e1[d];
            }
            let norm = (q[0] * q[0] + q[1] * q[1] + q[2] * q[2]).sqrt();
            let mut e2 = [0.0f64; 3];
            for d in 0..3 {
                e2[d] = q[d] / norm;
            }
            if residual(Some(&e1), Some(&e2), &mut arg) > tol2 {
                rank = 3;
            }
        }
    }
    if rank < 3 {
        return Err(invalid(format!(
            "order_k_delaunay_mosaic_3d: input must have full 3D affine rank (got rank {rank}); the order-k \
             Delaunay mosaic is implemented for 3D only"
        )));
    }

    // Coincident points. Full rank leaves every centred coordinate finite,
    // so the lexicographic order is a total order; equal rows keep their
    // index order.
    let mut order: Vec<u32> = memory_phase::capacity_collect!(0..n as u32);
    let row = |i: u32| {
        let i = 3 * i as usize;
        [pts[i], pts[i + 1], pts[i + 2]]
    };
    sort_by_words(&mut order, |i| f64_key(row(i)[0]), 2, &|i, k| {
        f64_key(row(i)[k + 1])
    });
    for w in order.windows(2) {
        if row(w[0]) == row(w[1]) {
            let (lo, hi) = (w[0].min(w[1]), w[0].max(w[1]));
            return Err(invalid(format!(
                "order_k_delaunay_mosaic_3d: input must not contain coincident points; points {lo} and {hi} \
                 are identical. The order-k mosaic construction assumes distinct sites (a repeated site \
                 has an empty order-1 power cell and would silently mislabel the mosaic)"
            )));
        }
    }
    Ok((pts, n, scale_exp))
}

fn validate_k(k: i32, n: usize) -> Result<(), Error> {
    if k < 1 {
        return Err(invalid(format!(
            "order_k_delaunay_mosaic_3d: k must be >= 1, got {k}"
        )));
    }
    if i64::from(k) > n as i64 - 3 {
        return Err(invalid(format!(
            "order_k_delaunay_mosaic_3d: need at least k+3 points to build the order-k mosaic in 3D (k={k}, n={n})"
        )));
    }
    Ok(())
}
