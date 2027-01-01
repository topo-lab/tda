//! Regular (weighted Delaunay) triangulations with exact predicates, the
//! triangulations under the weighted alpha, Delaunay–Čech and order-k Delaunay mosaic
//! builders.
//!
//! * [`regular_triangulation_3d`]: sites `[x, y, z, w]`, the finite
//!   tetrahedra and the hidden (redundant) sites.
//! * [`regular_triangulation_2d`]: sites `[u, v, w]`, the finite triangles
//!   and the hidden sites.
//!
//! Inside the crate, `expansion` (Shewchuk's exact expansion arithmetic),
//! `grid` (integers of a fixed size), `predicates` (filtered exact `orient3d`
//! and the lifted power test with Simulation of Simplicity) and `exact` (the
//! order-k mosaic's exact signs)
//! give the builders their exact signs, in Geogram's conventions; they are
//! not part of the supported API.
//!
//! # What the result is
//!
//! The regular triangulation of the input, in exact arithmetic: every
//! predicate is the exact sign of its polynomial in the caller's coordinates and weights, with the
//! exact lifted heights `h = |p|^2 - w`. The steps:
//!
//! 1. merge the sites at one position (equal coordinates) onto the one of
//!    largest weight, the smallest index on a tie; the others are hidden, as
//!    in a regular triangulation of the input (CGAL and GUDHI hide the
//!    lighter copy too);
//! 2. the priorities of the symbolic perturbation. With `deterministic_order`
//!    a site's priority is its rank in the Morton order of the coordinates
//!    centred on their centroid (summed in index order; used for the order
//!    only) and heights are lowered on ties (Geogram's rule, the
//!    Delaunay–Čech and k-fold paths). Otherwise the priority is the rank in
//!    decreasing lexicographic order of the points and heights are raised
//!    (CGAL's rule: the weighted alpha path, whose triangulation is then the
//!    one under GUDHI's exact alpha complex, simplex for simplex);
//! 3. scale the coordinates by a power of two (and the weights by its
//!    square), which changes no exact sign (`exact_range_scale`);
//! 4. insert in fixed-seed BRIO rounds of a spatial order (at most 64 sites
//!    retain that order), which has no effect on the priorities or the result.
//!
//! (In 2D the same steps, and the spatial order is the Morton order;
//! `regular_triangulation_coplanar` triangulates coplanar points of space in
//! two of their coordinates with their heights in space.)
//!
//! The ties are broken by a consistent symbolic perturbation of the heights
//! (see [`predicates`]; in 2D `predicates2.rs`, whose rule is not Geogram's
//! 2D rule: that one is not consistent). The result is therefore the
//! regular triangulation of the perturbed input: a pure function of the
//! input, the same on every platform, whatever the insertion order.

// Index loops over the vertices of a simplex read more plainly here than
// iterator chains.
#![allow(clippy::needless_range_loop)]

// `exact` and `predicates` are public for the crate's integration tests
// (tests/triangulation_geogram.rs, tests/kfold_*.rs), not for callers.
#[doc(hidden)]
pub mod exact;
pub(crate) mod expansion;
#[doc(hidden)]
pub mod predicates;

mod delaunay2;
mod delaunay3;
mod glue;
pub(crate) mod grid;
pub(crate) mod integers;
mod order;
mod predicates2;

pub use predicates2::{orient2d, orient2d_exact};

use crate::sort::{f64_key, sort_by_words};
use crate::Error;
pub(crate) use delaunay3::Cell;
#[cfg(test)]
pub(crate) use delaunay3::CELLS_OVERRIDE;
use order::cpp_max;
use predicates::Tie;

/// A 3D regular triangulation: the finite tetrahedra as indices into the
/// input sites, and per site whether it is in no tetrahedron.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct RegularTriangulation3 {
    /// The tetrahedra, each positively oriented on the centred coordinates.
    /// Their order depends on nothing but the input; another version of the
    /// crate may return another one.
    pub tets: Vec<[u32; 4]>,
    /// Per input site: in no tetrahedron (hidden, merged or repeated, or
    /// every site of flat input). All false below four sites.
    pub hidden: Vec<bool>,
}

/// Options of [`regular_triangulation_3d`].
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Options3 {
    /// Refuse negative weights (the weighted alpha and Delaunay–Čech paths);
    /// the order-k Delaunay mosaic passes non-positive weights.
    pub require_non_negative_weights: bool,
    /// Morton priority: makes the Morton rank the perturbation
    /// priority (the Delaunay–Čech and k-fold paths); otherwise the input
    /// index is the priority (the weighted alpha path). Insertion uses BRIO
    /// on both paths and does not change this priority.
    pub deterministic_order: bool,
}

/// Largest number of sites (ids are `u32`, and `u32::MAX` marks the vertex
/// at infinity).
pub const MAX_SITES: usize = u32::MAX as usize - 2;

fn check_site_count(n: usize, dim: usize) -> Result<(), Error> {
    if n > MAX_SITES {
        return Err(Error::TooLarge(format!(
            "regular_triangulation_{dim}d: at most {MAX_SITES} points"
        )));
    }
    Ok(())
}

// The last coordinate is the weight in all three storage layouts.
// Reject a negative weight before reporting a nonfinite coordinate, and
// apply the site-id bound last, in the documented order.
fn validate_sites<const STRIDE: usize>(
    coords: &[f64],
    dim: usize,
    nonnegative: bool,
) -> Result<(), Error> {
    if nonnegative && coords.chunks_exact(STRIDE).any(|r| r[STRIDE - 1] < 0.) {
        return Err(Error::InvalidInput(format!(
            "regular_triangulation_{dim}d: weights must be non-negative"
        )));
    }
    if coords.iter().any(|x| !x.is_finite()) {
        return Err(Error::InvalidInput(format!(
            "regular_triangulation_{dim}d: coordinates and weights must be finite"
        )));
    }
    check_site_count(coords.len() / STRIDE, dim)
}

/// The 3D regular triangulation of `coords`, `[x, y, z, w]` per site (see
/// the module documentation for what it is exactly).
///
/// Errors, checked in this order: a length that is not a multiple of 4;
/// (from four sites on) a negative weight when
/// [`Options3::require_non_negative_weights`] is set, a non-finite value,
/// more than [`MAX_SITES`] sites, coordinates outside the range of the exact
/// predicates, or 2^30 cells and more, counting one per facet of the hull.
pub fn regular_triangulation_3d(
    coords: &[f64],
    opts: Options3,
) -> Result<RegularTriangulation3, Error> {
    #[cfg(target_arch = "wasm32")]
    memory_phase::set(5);
    let result = regular_triangulation_3d_with_order(coords, opts, InsertionOrder::Brio);
    #[cfg(test)]
    insertion_tests::check_3d(coords, opts, &result);
    result
}

pub(crate) fn regular_triangulation_3d_with_order(
    coords: &[f64],
    opts: Options3,
    insertion: InsertionOrder,
) -> Result<RegularTriangulation3, Error> {
    if coords.len() % 4 != 0 {
        return Err(Error::InvalidInput(
            "regular_triangulation_3d: coords must be [x,y,z,w] per point".into(),
        ));
    }
    let n = coords.len() / 4;
    let mut out = RegularTriangulation3 {
        tets: Vec::new(),
        hidden: memory_phase::capacity_repeat!(false, n, (n) as u64),
    };
    if n < 4 {
        return Ok(out);
    }
    let t = match Input3::new(coords, opts)? {
        Some(mut i) => {
            let insert = insertion.of(std::mem::take(&mut i.prep.spatial));
            delaunay3::regular_triangulation_3d(&i.pts, &i.w, &insert, i.tie)?.map(|t| (i.prep, t))
        }
        None => None,
    };
    out.hidden.iter_mut().for_each(|x| *x = true);
    let Some((prep, t)) = t else {
        return Ok(out);
    };
    for (v, &hidden) in t.hidden.iter().enumerate() {
        out.hidden[prep.to_input(v as u32) as usize] = hidden;
    }
    out.tets = t.tets;
    for v in out.tets.iter_mut().flatten() {
        *v = prep.to_input(*v);
    }
    Ok(out)
}

/// The tetrahedra of [`regular_triangulation_3d`] with their adjacency.
pub(crate) struct Linked3 {
    /// The vertices of each tetrahedron, by place in `sites` and in ascending
    /// order of their input indices, and its neighbours; a neighbour
    /// `cells.len()` is the outside of the hull.
    pub cells: Vec<Cell>,
    /// The number of the hull's facets.
    pub hull: usize,
    /// The input indices of the sites (one per position) in a spatial order.
    pub sites: Vec<u32>,
}

/// The regular triangulation with its adjacency; none if the sites are
/// affinely dependent.
pub(crate) fn linked_triangulation_3d(
    coords: &[f64],
    opts: Options3,
) -> Result<Option<Linked3>, Error> {
    #[cfg(target_arch = "wasm32")]
    memory_phase::set(5);
    let Some(mut i) = Input3::new(coords, opts)? else {
        return Ok(None);
    };
    let insert = order::brio_order(&i.prep.spatial);
    let mut place = memory_phase::capacity_repeat!(0u32, i.pts.len(), i.pts.len() as u64);
    for (k, &v) in i.prep.spatial.iter().enumerate() {
        place[v as usize] = k as u32;
    }
    let linked = delaunay3::linked_triangulation_3d(&i.pts, &i.w, &insert, i.tie, |v| {
        (i.prep.to_input(v), place[v as usize])
    })?;
    let mut sites = std::mem::take(&mut i.prep.spatial);
    for v in &mut sites {
        *v = i.prep.to_input(*v);
    }
    Ok(linked.map(|(cells, hull)| Linked3 { cells, hull, sites }))
}

/// What the 3D kernel takes for `[x, y, z, w]` rows; none if fewer than four
/// positions remain after merging.
struct Input3 {
    prep: Prepared,
    pts: Vec<[f64; 3]>,
    w: Vec<f64>,
    tie: Tie,
}

impl Input3 {
    fn new(coords: &[f64], opts: Options3) -> Result<Option<Input3>, Error> {
        validate_sites::<4>(coords, 3, opts.require_non_negative_weights)?;
        let n = coords.len() / 4;
        let prep = prepare(coords, &[0, 1, 2], n, opts.deterministic_order)?;
        Ok(prep.map(|mut prep| {
            let (pts, w) = std::mem::take(&mut prep.rows)
                .chunks_exact(4)
                .map(|r| ([r[0], r[1], r[2]], r[3]))
                .unzip();
            let tie = if opts.deterministic_order {
                Tie::Lower
            } else {
                Tie::Raise
            };
            Input3 { prep, pts, w, tie }
        }))
    }
}

/// A 2D regular triangulation: the finite triangles as indices into the
/// input sites, and per site whether it is in no triangle.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct RegularTriangulation2 {
    /// The triangles, each positively oriented on the centred coordinates.
    pub tris: Vec<[u32; 3]>,
    /// Per input site: in no triangle (hidden, merged, or every site of
    /// collinear input). All false below three sites.
    pub hidden: Vec<bool>,
}

/// Options of [`regular_triangulation_2d`].
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Options2 {
    /// Morton priority: makes the Morton rank the perturbation
    /// priority (the Delaunay–Čech path); otherwise the input index is the
    /// priority (the weighted alpha path).
    pub deterministic_order: bool,
}

/// The 2D regular triangulation of `coords`, `[u, v, w]` per site, weights
/// non-negative: the steps of [`regular_triangulation_3d`] in the plane, with
/// the consistent tie rule of `predicates2.rs` (not Geogram's 2D rule, which
/// is not a consistent perturbation).
///
/// Errors, checked in this order: a length that is not a multiple of 3;
/// (from three sites on) a negative weight, a non-finite value, or more than
/// [`MAX_SITES`] sites.
pub fn regular_triangulation_2d(
    coords: &[f64],
    opts: Options2,
) -> Result<RegularTriangulation2, Error> {
    #[cfg(target_arch = "wasm32")]
    memory_phase::set(5);
    let result = regular_triangulation_2d_with_order(coords, opts, InsertionOrder::Brio);
    #[cfg(test)]
    insertion_tests::check_2d(coords, opts, &result);
    result
}

pub(crate) fn regular_triangulation_2d_with_order(
    coords: &[f64],
    opts: Options2,
    insertion: InsertionOrder,
) -> Result<RegularTriangulation2, Error> {
    if coords.len() % 3 != 0 {
        return Err(Error::InvalidInput(
            "regular_triangulation_2d: coords must be [u,v,w] per point".into(),
        ));
    }
    let n = coords.len() / 3;
    let out = RegularTriangulation2 {
        tris: Vec::new(),
        hidden: memory_phase::capacity_repeat!(false, n, (n) as u64),
    };
    if n < 3 {
        return Ok(out);
    }
    validate_sites::<3>(coords, 2, true)?;
    let rows: Vec<f64> = memory_phase::capacity_collect!(coords
        .chunks_exact(3)
        .flat_map(|r| [r[0], r[1], 0.0, r[2]]));
    triangulate_plane(&rows, [0, 1], opts, insertion, out)
}

/// The 2D regular triangulation of coplanar points of space, `[x, y, z, w]`
/// per site, weights non-negative, triangulated in the coordinates `axes`
/// (two of 0, 1, 2) with the exact heights |p|^2 - w of the points in
/// space: the regular triangulation of the sites in their plane (the
/// projection onto the two axes is affine and one to one on the plane, and
/// an affine change of coordinates keeps the lower hull of the lifted
/// sites).
///
/// The points must be coplanar exactly, and the plane must not be parallel
/// to the dropped axis (an exact affine rank of 2 and a nonzero component
/// of the normal along the dropped axis; `alpha::frame::exact_frame` gives
/// both): the lifted test reads heights relative to one site, which equals
/// the test on absolute heights only on a plane. Errors as
/// [`regular_triangulation_2d`]'s, with `[x,y,z,w]` in the first.
pub(crate) fn regular_triangulation_coplanar(
    coords: &[f64],
    axes: [usize; 2],
    opts: Options2,
) -> Result<RegularTriangulation2, Error> {
    #[cfg(target_arch = "wasm32")]
    memory_phase::set(5);
    if coords.len() % 4 != 0 {
        return Err(Error::InvalidInput(
            "regular_triangulation_2d: coords must be [x,y,z,w] per point".into(),
        ));
    }
    let n = coords.len() / 4;
    let out = RegularTriangulation2 {
        tris: Vec::new(),
        hidden: memory_phase::capacity_repeat!(false, n, (n) as u64),
    };
    if n < 3 {
        return Ok(out);
    }
    validate_sites::<4>(coords, 2, true)?;
    triangulate_plane(coords, axes, opts, InsertionOrder::Brio, out)
}

/// Steps 1 to 5 and the triangulation of `rows` (`[x, y, z, w]`, coplanar)
/// in the coordinates `axes`, into `out` (every site visible).
fn triangulate_plane(
    rows: &[f64],
    axes: [usize; 2],
    opts: Options2,
    insertion: InsertionOrder,
    mut out: RegularTriangulation2,
) -> Result<RegularTriangulation2, Error> {
    let n = rows.len() / 4;
    let Some(mut prep) = prepare(rows, &axes, n, opts.deterministic_order)? else {
        out.hidden.iter_mut().for_each(|x| *x = true);
        return Ok(out);
    };
    let insert = insertion.of(std::mem::take(&mut prep.spatial));
    let q: Vec<[f64; 4]> = memory_phase::capacity_collect!(prep
        .rows
        .chunks_exact(4)
        .map(|r| [r[0], r[1], r[2], r[3]]));
    let pts: Vec<[f64; 2]> =
        memory_phase::capacity_collect!(q.iter().map(|r| [r[axes[0]], r[axes[1]]]));
    let tie = if opts.deterministic_order {
        Tie::Lower
    } else {
        Tie::Raise
    };
    let t = match delaunay2::regular_triangulation_2d(&pts, &q, &insert, tie) {
        Ok(t) => t,
        Err(delaunay2::Flat) => {
            out.hidden.iter_mut().for_each(|x| *x = true);
            return Ok(out);
        }
    };
    let mut in_a_cell = memory_phase::capacity_repeat!(false, n, (n) as u64);
    memory_phase::capacity_reserve!(out.tris, t.tris.len(), (t.tris.len()) as u64, reserve);
    for tri in &t.tris {
        let mapped = tri.map(|v| prep.to_input(v));
        for &v in &mapped {
            in_a_cell[v as usize] = true;
        }
        out.tris.push(mapped);
    }
    for (hid, inside) in out.hidden.iter_mut().zip(&in_a_cell) {
        *hid = !inside;
    }
    Ok(out)
}

/// Insertion policy, independent of symbolic perturbation priority.
#[derive(Clone, Copy)]
pub(crate) enum InsertionOrder {
    #[allow(dead_code)] // Retained for the equality oracle and native benchmark.
    Spatial,
    Brio,
}

impl InsertionOrder {
    fn of(self, spatial: Vec<u32>) -> Vec<u32> {
        match self {
            InsertionOrder::Spatial => spatial,
            InsertionOrder::Brio => order::brio_order(&spatial),
        }
    }
}

/// The sites as the triangulation sees them (steps 1 to 5 of the module
/// documentation): rows `[x, y, z, w]` in priority order, scaled by a power
/// of two, and their spatial order.
struct Prepared {
    rows: Vec<f64>,
    spatial: Vec<u32>,
    rank_to_row: Option<Vec<u32>>,
    site: Vec<u32>,
}

impl Prepared {
    /// The input index of the site the triangulation calls `v`.
    fn to_input(&self, v: u32) -> u32 {
        let r = match &self.rank_to_row {
            Some(m) => m[v as usize],
            None => v,
        };
        self.site[r as usize]
    }
}

/// Steps 1 to 5 for `n` sites `[x, y, z, w]` triangulated in the
/// coordinates `axes` (all three, or two for coplanar sites); `None` when
/// fewer than `axes.len() + 1` positions remain after merging.
fn prepare(
    rows4: &[f64],
    axes: &[usize],
    n: usize,
    deterministic: bool,
) -> Result<Option<Prepared>, Error> {
    let dim = axes.len();
    // Repeated positions: one row per position, `site[k]` the input index
    // of row k. The rows are the input's coordinates and weights, unchanged.
    let (site, rows) = merge_repeated_positions(rows4.to_vec(), axes, n);
    let sites = site.len();
    if sites <= dim {
        return Ok(None);
    }
    // The Morton order of the coordinates centred on the centroid of all n
    // input points (summed in index order). Centring is used for nothing else;
    // if it overflows, the order is that of the coordinates themselves.
    let morton = |rows: &[f64]| {
        let mut c = [0.0f64; 3];
        for i in 0..n {
            for (k, &a) in axes.iter().enumerate() {
                c[k] += rows4[4 * i + a];
            }
        }
        for x in &mut c[..dim] {
            *x /= n as f64;
        }
        let finite = (0..sites).all(|i| {
            axes.iter()
                .enumerate()
                .all(|(k, &a)| (rows[4 * i + a] - c[k]).is_finite())
        });
        let offset = if finite { c } else { [0.0; 3] };
        let x = |i: usize, k: usize| rows[4 * i + axes[k]] - offset[k];
        if dim == 3 {
            order::morton_order_3d_by(sites, &x)
        } else {
            order::morton_order_2d_by(sites, x)
        }
    };
    let in_space = |rows: &[f64]| order::spatial_order_3d(sites, &|i, d| rows[4 * i + d]);
    // The priorities. Deterministic paths: the Morton rank, the rows put in
    // Morton order so that a row's index is its priority. Otherwise (the
    // weighted alpha path) the decreasing lexicographic order of the points
    // (CGAL's rule), compared where a tie needs it; the rows stay in input
    // order.
    let (rows, rank_to_row, spatial) = if deterministic {
        let morton = morton(&rows);
        let mut permuted = memory_phase::capacity_vec!(4 * sites, 4u64 * (sites) as u64);
        for &r in &morton {
            permuted.extend_from_slice(&rows[4 * r as usize..4 * (r as usize + 1)]);
        }
        let spatial = if dim == 3 {
            in_space(&permuted)
        } else {
            memory_phase::capacity_collect!(0..sites as u32)
        };
        (permuted, Some(morton), spatial)
    } else {
        let spatial = if dim == 3 {
            in_space(&rows)
        } else {
            morton(&rows)
        };
        (rows, None, spatial)
    };
    let s = exact_range_scale(&rows);
    // Check the original bits before scaling, so underflow cannot erase
    // the evidence needed by the range check.
    check_lowest_bits(&rows, axes, s)?;
    let scaled = scale_rows(rows, s);
    Ok(Some(Prepared {
        rows: scaled,
        spatial,
        rank_to_row,
        site,
    }))
}

/// The error for input outside the range of the exact predicates.
fn out_of_range(dim: usize, why: &str) -> Error {
    Error::InvalidInput(format!(
        "regular_triangulation_{dim}d: input outside the range of the exact predicates: {why}"
    ))
}

/// The exponent of the lowest set bit of a finite nonzero double: the
/// double is an odd multiple of 2^lowest_bit(x).
pub(crate) fn lowest_bit(x: f64) -> i32 {
    let bits = x.to_bits() & !(1u64 << 63);
    let e = (bits >> 52) as i32;
    let m = bits & ((1u64 << 52) - 1);
    if e == 0 {
        -1074 + m.trailing_zeros() as i32
    } else {
        e - 1075 + (m | (1u64 << 52)).trailing_zeros() as i32
    }
}

/// Checks that scaling `[x, y, z, w]` rows by 2^s (coordinates) and 2^(2s)
/// (weights) is exact (no scaled value loses bits below 2^-1074) and that
/// the exact orientations in the coordinates `axes` cannot underflow (their
/// lowest set bits, summed, at or above -1074).
fn check_lowest_bits(rows: &[f64], axes: &[usize], s: i32) -> Result<(), Error> {
    let dim = axes.len();
    let mut low = [0i32; 4];
    let mut seen = [false; 4];
    let w0 = rows[3];
    let mut weighted = false;
    for r in rows.chunks_exact(4) {
        weighted |= r[3] != w0;
        for (k, &x) in r.iter().enumerate() {
            if x != 0.0 {
                let b = lowest_bit(x) + if k == 3 { 2 * s } else { s };
                if !seen[k] || b < low[k] {
                    low[k] = b;
                    seen[k] = true;
                }
            }
        }
    }
    if low[..3].iter().any(|&b| b < -1074) || (weighted && low[3] < -1074) {
        return Err(out_of_range(
            dim,
            "scaling the coordinates into the range of the predicates would round them (their lowest \
             bits lie more than 2^1074 below the scale the weights allow, or weights with bits below \
             2^-1074 times the squared scale)",
        ));
    }
    let coordinate_bits: i32 = axes.iter().map(|&a| low[a]).sum();
    if coordinate_bits < -1074 {
        return Err(out_of_range(
            dim,
            &format!(
                "after scaling, the lowest set bits of the coordinates multiply to 2^{coordinate_bits} \
                 over the axes, below 2^-1074, so exact orientations could underflow (coordinates with \
                 bits far below the extent)"
            ),
        ));
    }
    Ok(())
}

/// `floor(log2(v))` for a finite `v > 0`.
pub(crate) fn exponent(v: f64) -> i32 {
    let bits = v.to_bits();
    let e = ((bits >> 52) & 0x7ff) as i32;
    if e == 0 {
        // subnormal: the position of the leading mantissa bit
        let m = bits & ((1u64 << 52) - 1);
        return -1074 + (63 - m.leading_zeros() as i32);
    }
    e - 1023
}

/// `x * 2^k`, exact unless the result overflows or leaves the normal range.
pub(crate) fn times_pow2(mut x: f64, mut k: i32) -> f64 {
    let pow2 = |k: i32| f64::from_bits(((1023 + k) as u64) << 52);
    while k > 1000 {
        x *= pow2(1000);
        k -= 1000;
    }
    while k < -1000 {
        x *= pow2(-1000);
        k += 1000;
    }
    x * pow2(k)
}

/// The scaled weights stay below 2^(W_EXP + 1); see [`exact_range_scale`].
const W_EXP: i32 = 993;

/// The exponent s for scaling the rows' coordinates by 2^s and weights by
/// 2^(2s), chosen so that the largest coordinate lies in [1, 2), unless
/// that would put the largest weight at or above 2^(W_EXP + 1); then `s` is
/// the largest exponent that keeps it below.
///
/// Why scale. Every predicate is a homogeneous polynomial in the
/// coordinates and the heights h = |p|^2 - w (orient3d of degree 3, the 3D
/// lifted test of degree 5 counting a height as 2; in 2D degrees 2 and 4),
/// and scaling the coordinates by 2^s and the weights by 2^(2s) scales every
/// height by 2^(2s), exactly (the scaling of a double by a power of two is
/// exact in the normal range, and the checks below refuse the rest). So the
/// scaled input has the same exact signs, and the same perturbed ones; only
/// the range of the arithmetic changes.
///
/// Why `W_EXP` = 993 (overflow). After scaling, every coordinate has
/// |x| < 2, so a coordinate difference is below 4 and every weight is below
/// 2^994. In the filters |a_i|^2 - (w_i - w0) is then below 2^995 + 48, the
/// Delta_k are 3x3 (2D: 2x2) determinants of differences, below
/// 6 * 4^3 < 2^9 (2D: 2 * 4^2 = 2^5), and their products are below 2^1005: all
/// finite. The exact lifted test runs in integers, which do not overflow.
///
/// Underflow, checked on every call (`check_lowest_bits`). The orientations
/// are computed in expansions: every component is a multiple of the product
/// of the lowest set bits of its factors, and a product of two components is
/// exact while that product is at least 2^-1074. They are determinants (each
/// monomial one coordinate difference per axis): exact if
/// L_x L_y L_z >= 2^-1074 (2D: L_u L_v), with L_a the smallest lowest set
/// bit of the scaled nonzero coordinates on axis a; inputs that fail it are
/// refused. The scaling itself must be exact: every
/// scaled coordinate and weight keeps its lowest set bit at or above
/// 2^-1074. Inputs of ordinary dynamic range pass with a wide margin
/// (coordinates with 53-bit mantissas at unit scale give about 2^-160 for
/// the three axes); refused are coordinates whose bits reach about 2^1074
/// below the extent (summed over the axes) and weights whose bits reach
/// below 2^-1074 once scaled. With these checks no exact predicate
/// overflows or underflows on an accepted input, so no sign is ever taken
/// of a NaN, in release builds as well.
fn exact_range_scale(rows: &[f64]) -> i32 {
    let mut max_c = 0.0f64;
    let mut max_w = 0.0f64;
    for r in rows.chunks_exact(4) {
        for &x in &r[..3] {
            max_c = cpp_max(max_c, x.abs());
        }
        max_w = cpp_max(max_w, r[3].abs());
    }
    if max_c == 0.0 {
        return 0;
    }
    let mut s = -exponent(max_c);
    if max_w > 0.0 {
        s = s.min((W_EXP - exponent(max_w)).div_euclid(2));
    }
    s
}

/// `[x, y, z, w]` rows with their coordinates scaled by 2^s and weights by
/// 2^(2s).
fn scale_rows(mut rows: Vec<f64>, s: i32) -> Vec<f64> {
    if s != 0 {
        for r in rows.chunks_exact_mut(4) {
            for x in &mut r[..3] {
                *x = times_pow2(*x, s);
            }
            r[3] = times_pow2(r[3], 2 * s);
        }
    }
    rows
}

#[cfg(test)]
fn scaled_to_exact_range(rows: &[f64]) -> (Vec<f64>, i32) {
    let s = exact_range_scale(rows);
    (scale_rows(rows.to_vec(), s), s)
}

/// Merges the sites of `[x, y, z, w]` rows whose positions in the
/// coordinates `axes` are equal (`==`, so -0 equals +0; for coplanar sites
/// triangulated in two coordinates, equal there means equal in space). Each
/// position keeps the site of largest weight, the smallest index on a tie.
/// Returns the input index of each kept row, in index order, and the kept
/// rows.
fn merge_repeated_positions(mut rows: Vec<f64>, axes: &[usize], n: usize) -> (Vec<u32>, Vec<f64>) {
    let same =
        |rows: &[f64], a: usize, b: usize| axes.iter().all(|&d| rows[4 * a + d] == rows[4 * b + d]);
    let mut ord: Vec<u32> = memory_phase::capacity_collect!(0..n as u32);
    let key = |i: u32, d: usize| f64_key(rows[4 * i as usize + d]);
    sort_by_words(&mut ord, |i| key(i, axes[0]), axes.len(), &|i, k| {
        axes.get(k + 1).map_or_else(|| !key(i, 3), |&d| key(i, d))
    });
    let mut kept_flag = memory_phase::capacity_repeat!(true, n, (n) as u64);
    for pair in ord.windows(2) {
        let [before, i] = [pair[0] as usize, pair[1] as usize];
        kept_flag[i] = !same(&rows, before, i);
    }
    // Compact in input order in the owned buffer. Most calls have no
    // repeats: those rows are already in place, so do not copy them.
    let mut kept = memory_phase::capacity_vec!(n, (n) as u64);
    for i in 0..n {
        if kept_flag[i] {
            let dest = kept.len();
            if dest != i {
                rows.copy_within(4 * i..4 * (i + 1), 4 * dest);
            }
            kept.push(i as u32);
        }
    }
    rows.truncate(4 * kept.len());
    (kept, rows)
}

#[cfg(test)]
mod tests;
#[cfg(test)]
mod tests2;

#[cfg(test)]
mod insertion_tests;

// Run the entire immutable Geogram corpus through the test-instrumented
// public wrappers too (integration tests link the non-instrumented library).
// The corpus is the repository's, outside the packaged crate: build.rs sets
// `tda_repository_tests` only where it is present.
#[cfg(all(test, tda_repository_tests))]
#[path = "../../tests/triangulation_geogram.rs"]
mod geogram_recorded;

pub(crate) mod subset;

pub(crate) fn triangulate_subsets(
    sites: &subset::SubsetSites,
) -> Result<RegularTriangulation3, Error> {
    #[cfg(target_arch = "wasm32")]
    memory_phase::set(5);
    let points = sites.points();
    let n = points.len();
    let mut centre = [0.0; 3];
    for p in &points {
        for d in 0..3 {
            centre[d] += p[d] / n as f64;
        }
    }
    let order = order::morton_order_3d_by(n, &|i, d| points[i][d] - centre[d]);
    let exact = sites.reordered(&order);
    let points = exact.points();
    let insert = order::brio_order(&order::spatial_order_3d(n, &|i, d| points[i][d]));
    let mut t =
        delaunay3::regular_triangulation_subsets(&points, &insert, &exact)?.ok_or_else(|| {
            Error::InvalidInput(
                "order_k_delaunay_mosaic_3d: exact level sites have affine rank below 3".into(),
            )
        })?;
    let mut hidden = memory_phase::capacity_repeat!(true, n, (n) as u64);
    for (&v, &h) in order.iter().zip(&t.hidden) {
        hidden[v as usize] = h;
    }
    for v in t.tets.iter_mut().flatten() {
        *v = order[*v as usize];
    }
    Ok(RegularTriangulation3 {
        tets: t.tets,
        hidden,
    })
}

#[cfg(test)]
mod range_contracts {
    use super::*;

    #[test]
    fn projection_validation_and_visibility() {
        let project =
            |rows: &[f64]| regular_triangulation_coplanar(rows, [0, 2], Options2::default());
        assert!(matches!(project(&[0.]),Err(Error::InvalidInput(m)) if m.contains("[x,y,z,w]")));
        assert_eq!(project(&[0.; 8]).unwrap().hidden, [false; 2]);
        assert_eq!(project(&[0.; 12]).unwrap().hidden, [true; 3]);
        let mut rows = [0.; 12];
        rows[11] = -1.;
        assert!(matches!(project(&rows),Err(Error::InvalidInput(m)) if m.contains("non-negative")));
        rows[11] = f64::NAN;
        assert!(matches!(project(&rows),Err(Error::InvalidInput(m)) if m.contains("finite")));
        assert!(
            matches!(regular_triangulation_2d(&[f64::INFINITY;9], Options2::default()),Err(Error::InvalidInput(m)) if m.contains("finite"))
        );
    }

    #[test]
    fn index_and_dyadic_limits() {
        for d in [2, 3] {
            check_site_count(MAX_SITES, d).unwrap();
            assert!(
                matches!(check_site_count(MAX_SITES+1,d),Err(Error::TooLarge(m)) if m.contains(&format!("{d}d: at most {MAX_SITES}")))
            );
        }
        assert_eq!(exact_range_scale(&[0.; 4]), 0);
        let tiny = [f64::from_bits(1), 0., 0., 0.];
        assert!(check_lowest_bits(&tiny, &[0, 1], 0).is_ok());
        assert!(check_lowest_bits(&tiny, &[0, 1], -1).is_err());
        let weighted = [0., 0., 0., 0., 1., 0., 0., f64::from_bits(2)];
        assert!(check_lowest_bits(&weighted, &[0, 1], -1).is_err());
    }

    #[test]
    fn affinely_dependent_sites_have_no_linked_triangulation() {
        let mut rows = [0.; 20];
        for (i, row) in rows.chunks_exact_mut(4).enumerate() {
            (row[0], row[1]) = (i as f64, (i * i) as f64);
        }
        for n in 0..=5 {
            let linked = linked_triangulation_3d(&rows[..4 * n], Options3::default());
            assert!(linked.unwrap().is_none());
        }
        rows[18] = 1.;
        let linked = linked_triangulation_3d(&rows, Options3::default()).unwrap();
        assert_eq!(linked.unwrap().cells.len(), 2);
        rows[18] = f64::NAN;
        assert!(linked_triangulation_3d(&rows, Options3::default()).is_err());
    }

    #[test]
    fn too_many_cells_are_an_error_of_every_triangulation() {
        let points = [0., 0., 0., 1., 0., 0., 0., 1., 0., 0., 0., 1.];
        let rows: Vec<f64> = points
            .chunks_exact(3)
            .flat_map(|p| [p[0], p[1], p[2], 0.])
            .collect();
        let sites = subset::SubsetSites::new(&points, &[&[0], &[1], &[2], &[3]], 1);
        let errors = |most| {
            CELLS_OVERRIDE.set(Some(most));
            let errors = [
                regular_triangulation_3d(&rows, Options3::default()).err(),
                linked_triangulation_3d(&rows, Options3::default()).err(),
                triangulate_subsets(&sites).err(),
            ];
            CELLS_OVERRIDE.set(None);
            errors
        };
        assert_eq!(errors(5), [None, None, None]);
        let refused = Error::TooLarge("regular_triangulation_3d: more than 4 tetrahedra".into());
        assert_eq!(errors(4), [(); 3].map(|()| Some(refused.clone())));
    }

    #[test]
    fn singleton_subsets_in_a_plane_cannot_span_a_tetrahedron() {
        let sites = subset::SubsetSites::new(
            &[0., 0., 0., 1., 0., 0., 0., 1., 0., 1., 1., 0.],
            &[&[0], &[1], &[2], &[3]],
            1,
        );
        assert!(
            matches!(triangulate_subsets(&sites),Err(Error::InvalidInput(m)) if m.contains("affine rank below 3"))
        );
    }
}
