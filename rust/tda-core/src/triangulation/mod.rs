//! Regular (weighted Delaunay) triangulations with exact predicates, the
//! triangulations under the weighted alpha, Delaunay–Čech and k-fold cover
//! builders. They replaced the vendored Geogram Delaunay PSM.
//!
//! * [`regular_triangulation_3d`]: sites `[x, y, z, w]`, the finite
//!   tetrahedra and the hidden (redundant) sites.
//! * [`regular_triangulation_2d`]: sites `[u, v, w]`, the finite triangles
//!   and the hidden sites.
//! * [`expansion`]: Shewchuk's exact expansion arithmetic, public for the
//!   builders' own exact signs.
//! * [`predicates`]: filtered exact `orient3d` and the lifted power test with
//!   Simulation of Simplicity, in Geogram's conventions.
//! * [`exact`]: the k-fold cover's exact signs (the unlifted in-sphere test
//!   with and without perturbation, two sign tests of its own), in Geogram's
//!   conventions.
//!
//! # What the result is
//!
//! The wrapper steps are those of the C++ wrapper the module replaced
//! (`archive/cpp:test/native/regular_triangulation.hpp` before 2026-10-15),
//! operation for operation, because their rounding decides ties:
//!
//! 1. centre the coordinates on their centroid (summed in index order);
//! 2. lift each site to Geogram's BPOW row `[x - c, y - c, z - c, t]` with
//!    `t = sqrt(W - w)`, `W` the largest weight, and its height to
//!    `((t^2 + x^2) + y^2) + z^2` on the centred coordinates;
//! 3. merge the sites at one position (equal centred coordinates) onto the
//!    one of largest weight, the smallest index on a tie; the others are
//!    hidden, as in a regular triangulation of the input (CGAL and GUDHI hide
//!    the lighter copy too);
//! 4. with `deterministic_order`, put the rows in Morton order: the Morton
//!    rank is then each site's priority in the symbolic perturbation;
//!    otherwise the priority is the input index;
//! 5. insert in fixed-seed BRIO rounds of Morton order, without changing
//!    those priorities (at most 64 sites retain Morton insertion).
//!
//! (In 2D the same steps with `[u - c, v - c, t]` and `(t^2 + u^2) + v^2`.)
//!
//! The predicates are exact on these rows and heights (not on the caller's
//! weights), and ties are broken by a consistent symbolic perturbation of the
//! heights (see [`predicates`]; in 2D `predicates2.rs`, whose rule is not
//! Geogram's 2D rule: that one is not consistent). The result is therefore the regular
//! triangulation of the perturbed sites: a pure function of the input, the
//! same on every platform, whatever the insertion order. In 3D it equals
//! Geogram's output wherever Geogram's was a function of its input:
//! everything except repeated positions on the paths that did not merge them
//! (the weighted alpha and k-fold paths), where Geogram kept the copy its
//! insertion order met first, whatever the weights. In 2D it equals
//! Geogram's wherever the triangulation is unique (no four cocircular
//! sites, after lifting); on cocircular input Geogram's rule made the output
//! depend on the insertion order.

// Index loops over the vertices of a simplex read more plainly here than
// iterator chains.
#![allow(clippy::needless_range_loop)]

pub mod exact;
pub mod expansion;
pub mod predicates;

mod delaunay2;
mod delaunay3;
mod glue;
mod order;
mod predicates2;

pub use predicates2::{orient2d, orient2d_exact};

use crate::Error;
use order::cpp_max;

/// A 3D regular triangulation: the finite tetrahedra as indices into the
/// input sites, and per site whether it is in no tetrahedron.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct RegularTriangulation3 {
    /// The tetrahedra, each positively oriented on the centred coordinates.
    pub tets: Vec<[u32; 4]>,
    /// Per input site: in no tetrahedron (hidden, merged or repeated, or
    /// every site of flat input). All false below four sites.
    pub hidden: Vec<bool>,
}

/// Options of [`regular_triangulation_3d`].
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Options3 {
    /// Refuse negative weights (the weighted alpha and Delaunay–Čech paths);
    /// the k-fold cover passes non-positive weights.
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

/// The 3D regular triangulation of `coords`, `[x, y, z, w]` per site (see
/// the module documentation for what it is exactly).
///
/// Errors, checked in this order: a length that is not a multiple of 4;
/// (from four sites on) a negative weight when
/// [`Options3::require_non_negative_weights`] is set, a non-finite value, or
/// more than [`MAX_SITES`] sites. The messages are the C++ wrapper's.
pub fn regular_triangulation_3d(
    coords: &[f64],
    opts: Options3,
) -> Result<RegularTriangulation3, Error> {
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
        hidden: vec![false; n],
    };
    if n < 4 {
        return Ok(out);
    }
    let mut max_w = coords[3];
    for i in 0..n {
        let w = coords[4 * i + 3];
        if opts.require_non_negative_weights && w < 0.0 {
            return Err(Error::InvalidInput(
                "regular_triangulation_3d: weights must be non-negative".into(),
            ));
        }
        max_w = cpp_max(max_w, w);
    }
    if coords.iter().any(|x| !x.is_finite()) {
        return Err(Error::InvalidInput(
            "regular_triangulation_3d: coordinates and weights must be finite".into(),
        ));
    }
    if n > MAX_SITES {
        return Err(Error::TooLarge(format!(
            "regular_triangulation_3d: at most {MAX_SITES} points"
        )));
    }
    let Some(prep) = prepare(coords, 3, n, max_w, opts.deterministic_order, insertion)? else {
        out.hidden.iter_mut().for_each(|x| *x = true);
        return Ok(out);
    };
    let (pts, h) = bpow_heights_3d(&prep.rows);
    check_heights(3, prep.coordinate_bits, &h)?;
    let t = match delaunay3::regular_triangulation_3d(&pts, &h, &prep.insert) {
        Ok(t) => t,
        Err(delaunay3::Flat) => {
            out.hidden.iter_mut().for_each(|x| *x = true);
            return Ok(out);
        }
    };
    let mut in_a_cell = vec![false; n];
    out.tets.reserve(t.tets.len());
    for tet in &t.tets {
        let mapped = tet.map(|v| prep.to_input(v));
        for &v in &mapped {
            in_a_cell[v as usize] = true;
        }
        out.tets.push(mapped);
    }
    for (hid, inside) in out.hidden.iter_mut().zip(&in_a_cell) {
        *hid = !inside;
    }
    Ok(out)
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
/// [`MAX_SITES`] sites. The messages are the C++ wrapper's.
pub fn regular_triangulation_2d(
    coords: &[f64],
    opts: Options2,
) -> Result<RegularTriangulation2, Error> {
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
    let mut out = RegularTriangulation2 {
        tris: Vec::new(),
        hidden: vec![false; n],
    };
    if n < 3 {
        return Ok(out);
    }
    let mut max_w = 0.0f64;
    for i in 0..n {
        let w = coords[3 * i + 2];
        if w < 0.0 {
            return Err(Error::InvalidInput(
                "regular_triangulation_2d: weights must be non-negative".into(),
            ));
        }
        max_w = cpp_max(max_w, w);
    }
    if coords.iter().any(|x| !x.is_finite()) {
        return Err(Error::InvalidInput(
            "regular_triangulation_2d: coordinates and weights must be finite".into(),
        ));
    }
    if n > MAX_SITES {
        return Err(Error::TooLarge(format!(
            "regular_triangulation_2d: at most {MAX_SITES} points"
        )));
    }
    let Some(prep) = prepare(coords, 2, n, max_w, opts.deterministic_order, insertion)? else {
        out.hidden.iter_mut().for_each(|x| *x = true);
        return Ok(out);
    };
    let (pts, h) = bpow_heights_2d(&prep.rows);
    check_heights(2, prep.coordinate_bits, &h)?;
    let t = match delaunay2::regular_triangulation_2d(&pts, &h, &prep.insert) {
        Ok(t) => t,
        Err(delaunay2::Flat) => {
            out.hidden.iter_mut().for_each(|x| *x = true);
            return Ok(out);
        }
    };
    let mut in_a_cell = vec![false; n];
    out.tris.reserve(t.tris.len());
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
    Morton,
    Brio,
}

/// The sites as the triangulation sees them (steps 1 to 5 of the module
/// documentation): rows in priority order, and a separate insertion order.
struct Prepared {
    rows: Vec<f64>,
    insert: Vec<u32>,
    rank_to_row: Option<Vec<u32>>,
    site: Vec<u32>,
    /// The sum over the axes of the lowest set bits of the scaled
    /// coordinates (see `lowest_bits_after_scaling`).
    coordinate_bits: i32,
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

/// Steps 1 to 4 for `n` sites of `dim` coordinates and a weight; `None` when
/// fewer than `dim + 1` positions remain after merging.
fn prepare(
    coords: &[f64],
    dim: usize,
    n: usize,
    max_w: f64,
    deterministic: bool,
    insertion: InsertionOrder,
) -> Result<Option<Prepared>, Error> {
    let stride = dim + 1;
    // Centre (summed in index order), then lift to Geogram's BPOW rows.
    let mut c = [0.0f64; 3];
    for i in 0..n {
        for d in 0..dim {
            c[d] += coords[stride * i + d];
        }
    }
    for x in &mut c[..dim] {
        *x /= n as f64;
    }
    let mut rows = Vec::with_capacity(stride * n);
    for i in 0..n {
        for d in 0..dim {
            rows.push(coords[stride * i + d] - c[d]);
        }
        rows.push((max_w - coords[stride * i + dim]).sqrt());
    }
    if rows.iter().any(|x| !x.is_finite()) {
        return Err(out_of_range(
            dim,
            "centring the coordinates or lifting the weights overflowed (coordinates near the largest \
             double, or weights that differ by more than it)",
        ));
    }
    // Repeated positions: one row per position, `site[k]` the input index of
    // row k.
    let (site, rows) = merge_repeated_positions(rows, coords, dim, n);
    let sites = site.len();
    if sites <= dim {
        return Ok(None);
    }
    // Insertion order and priorities.
    let morton = if dim == 3 {
        order::morton_order_3d(&rows, stride, sites)
    } else {
        order::morton_order_2d(&rows, stride, sites)
    };
    let (rows, rank_to_row, insert) = if deterministic {
        let mut permuted = Vec::with_capacity(stride * sites);
        for &r in &morton {
            permuted.extend_from_slice(&rows[stride * r as usize..stride * (r as usize + 1)]);
        }
        (permuted, Some(morton), (0..sites as u32).collect())
    } else {
        (rows, None, morton)
    };
    let insert = match insertion {
        InsertionOrder::Morton => insert,
        InsertionOrder::Brio => order::brio_order(insert),
    };
    let s = exact_range_scale(&rows, dim);
    // Check the original bits before scaling, so underflow cannot erase
    // the evidence needed by the range check.
    let coordinate_bits = lowest_bits_after_scaling(&rows, dim, s)?;
    let scaled = scale_rows(rows, s);
    Ok(Some(Prepared {
        rows: scaled,
        insert,
        rank_to_row,
        site,
        coordinate_bits,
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

/// Checks that scaling the rows by 2^s is exact (no scaled value loses bits
/// below 2^-1074) and returns the sum over the axes of the lowest set bit of
/// the scaled nonzero coordinates (an axis that is all zeros adds 0). See
/// `exact_range_scale` for how it is used.
fn lowest_bits_after_scaling(rows: &[f64], dim: usize, s: i32) -> Result<i32, Error> {
    let mut low = [0i32; 4];
    let mut seen = [false; 4];
    for r in rows.chunks_exact(dim + 1) {
        for (k, &x) in r.iter().enumerate() {
            if x != 0.0 {
                let b = lowest_bit(x) + s;
                if !seen[k] || b < low[k] {
                    low[k] = b;
                    seen[k] = true;
                }
            }
        }
    }
    if low[..=dim].iter().any(|&b| b < -1074) {
        return Err(out_of_range(
            dim,
            "scaling the coordinates into the range of the predicates would round them (their lowest \
             bits lie more than 2^1074 below the scale the weights allow)",
        ));
    }
    Ok(low[..dim].iter().sum())
}

/// Checks the underflow condition of `exact_range_scale` on the scaled
/// coordinates' lowest bits (`coordinate_bits`, summed over the axes) and
/// the heights.
fn check_heights(dim: usize, coordinate_bits: i32, h: &[f64]) -> Result<(), Error> {
    let height_bits = h
        .iter()
        .filter(|&&x| x != 0.0)
        .map(|&x| lowest_bit(x))
        .min()
        .unwrap_or(0);
    let product = coordinate_bits + height_bits.min(0);
    if coordinate_bits < -1074 || product < -1074 {
        return Err(out_of_range(
            dim,
            &format!(
                "after scaling, the lowest set bits of the coordinates (2^{coordinate_bits} over the axes) \
                 and of the heights (2^{height_bits}) multiply to below 2^-1074, so exact products could \
                 underflow (weights above about 2^992 times the squared extent, or coordinates with bits \
                 far below the extent)"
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
fn times_pow2(mut x: f64, mut k: i32) -> f64 {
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

/// The scaled rows keep the largest `t` below 2^(T_EXP + 1); see
/// [`exact_range_scale`] for the derivation.
const T_EXP: i32 = 496;

/// The exponent s for scaling BPOW rows (`dim` coordinates and `t`) by 2^s,
/// chosen so that the largest coordinate lies in [1, 2), unless that would
/// put the largest `t` at or above 2^(T_EXP + 1); then `s` is lowered until
/// the largest `t` lies in [2^T_EXP, 2^(T_EXP + 1)).
///
/// Why scale. Every predicate is a homogeneous polynomial in the coordinates
/// and heights (orient3d of degree 3, the 3D lifted test of degree 5 counting
/// a height as 2; in 2D degrees 2 and 4), and the heights computed from the
/// scaled rows are exactly 2^(2s) times those of the original rows (squares
/// and sums of doubles commute with a power-of-two scale in the normal
/// range). So the scaled input has the same exact signs, and the same
/// perturbed ones; only the range of the arithmetic changes. Geogram worked
/// on the unscaled rows, and its output was wrong from coordinates of about
/// 1e80 up and 1e-80 down (measured: 34 tetrahedra where the 30-point cloud
/// has 109).
///
/// Why `T_EXP` = 496 (overflow). After scaling, every centred coordinate has
/// |x| < 2, so a coordinate difference is below 4, and every `t` is below
/// 2^497. The heights ((t^2 + x^2) + y^2) + z^2 are >= 0 and below
/// 2^994 + 12 < 2^995 (2D: 2^994 + 8), and so is every height difference
/// h0 - h_k and each component of its expansion. In the exact lifted test
/// (`side4h_exact`; 2D `side3h_exact`) the Delta_k are 3x3 (2D: 2x2)
/// determinants of differences, below 6 * 4^3 < 2^9 (2D: 2 * 4^2 = 2^5),
/// and each is multiplied by a height difference with `scale`, which splits
/// that factor: SPLITTER * b is finite for |b| < 2^1024 / (2^27 + 1), which
/// is more than 2^996, and here |b| < 2^995. The products are below
/// 2^9 * 2^995 = 2^1004 and the four-term sum r (2D: three terms) below
/// 2^1007: all finite. The perturbation terms are cubic (2D: quadratic) in
/// the coordinates. From `T_EXP` = 497 on, heights can reach 2^996 + 12 and
/// the margin is gone; at 500, the value until 2026-10-16, heights reached
/// 2^1002, the split overflowed and the NaN read as a sign (the tests
/// `weights_far_above_the_extent_give_the_moderate_weight_triangulation`,
/// 3D and 2D).
///
/// Underflow, checked on every call (`lowest_bits_after_scaling`,
/// `check_heights`; refused with an `InvalidInput` naming the range). Every
/// expansion component is a multiple of the product of the lowest set bits
/// of its factors, and a product of two components is exact while that
/// product is at least 2^-1074. The lifted test is a sum of terms
/// Delta_k (h0 - h_k), Delta_k a determinant (each monomial one coordinate
/// difference per axis) and h0 - h_k a difference of heights, so with L_a
/// the smallest lowest set bit of the scaled nonzero coordinates on axis a
/// and L_h that of the heights, every product is exact if
/// L_x L_y L_z min(L_h, 1) >= 2^-1074 (2D: L_u L_v min(L_h, 1)); the
/// orientation and the perturbation terms are determinants alone (the
/// L_h-free part of the condition). The scaling itself must be exact: every
/// scaled coordinate and `t` keeps its lowest set bit at or above 2^-1074.
/// Inputs of ordinary dynamic range pass with a wide margin (coordinates
/// with 53-bit mantissas at unit scale give about 2^-160 for the three axes
/// and 2^-110 for the heights); refused are weights above about 2^992 times
/// the squared extent on finely spaced coordinates (the weight caps the
/// scale and the coordinates shrink by the excess factor) and coordinates
/// whose bits reach far below the extent. Rows that are not finite
/// (centring or lifting overflowed) are refused before scaling. With both
/// checks no exact predicate overflows or underflows on an accepted input,
/// so no sign is ever taken of a NaN, in release builds as well.
fn exact_range_scale(rows: &[f64], dim: usize) -> i32 {
    let mut max_c = 0.0f64;
    let mut max_t = 0.0f64;
    for r in rows.chunks_exact(dim + 1) {
        for &x in &r[..dim] {
            max_c = cpp_max(max_c, x.abs());
        }
        max_t = cpp_max(max_t, r[dim].abs());
    }
    if max_c == 0.0 {
        return 0;
    }
    let mut s = -exponent(max_c);
    if max_t > 0.0 {
        s = s.min(T_EXP - exponent(max_t));
    }
    s
}

fn scale_rows(mut rows: Vec<f64>, s: i32) -> Vec<f64> {
    if s != 0 {
        for x in &mut rows {
            *x = times_pow2(*x, s);
        }
    }
    rows
}

#[cfg(test)]
fn scaled_to_exact_range(rows: &[f64], dim: usize) -> (Vec<f64>, i32) {
    let s = exact_range_scale(rows, dim);
    (scale_rows(rows.to_vec(), s), s)
}

/// Geogram's heights from BPOW rows `[x, y, z, t]`: `((t^2 + x^2) + y^2) +
/// z^2` (`Delaunay3d::set_vertices`), with the coordinates split off.
fn bpow_heights_3d(rows: &[f64]) -> (Vec<[f64; 3]>, Vec<f64>) {
    let n = rows.len() / 4;
    let mut pts = Vec::with_capacity(n);
    let mut h = Vec::with_capacity(n);
    for r in rows.chunks_exact(4) {
        let w = -(r[3] * r[3]);
        h.push(-w + r[0] * r[0] + r[1] * r[1] + r[2] * r[2]);
        pts.push([r[0], r[1], r[2]]);
    }
    (pts, h)
}

/// Geogram's heights from 2D BPOW rows `[u, v, t]`: `(t^2 + u^2) + v^2`
/// (`Delaunay2d::set_vertices`), with the coordinates split off.
fn bpow_heights_2d(rows: &[f64]) -> (Vec<[f64; 2]>, Vec<f64>) {
    let n = rows.len() / 3;
    let mut pts = Vec::with_capacity(n);
    let mut h = Vec::with_capacity(n);
    for r in rows.chunks_exact(3) {
        let w = -(r[2] * r[2]);
        h.push(-w + r[0] * r[0] + r[1] * r[1]);
        pts.push([r[0], r[1]]);
    }
    (pts, h)
}

/// Merges the sites whose BPOW rows (`dim` coordinates and `t`) have the
/// same position (`==` on the centred coordinates, so -0 equals +0; two input
/// points that centring rounds onto one position merge too). Each position
/// keeps the site of largest weight (the last column of `coords`), the
/// smallest index on a tie. Returns the input index of each kept row, in
/// index order, and the kept rows.
fn merge_repeated_positions(
    mut rows: Vec<f64>,
    coords: &[f64],
    dim: usize,
    n: usize,
) -> (Vec<u32>, Vec<f64>) {
    use std::cmp::Ordering;
    let stride = dim + 1;
    let pos = |i: usize| &rows[stride * i..stride * i + dim];
    let weight = |i: usize| coords[stride * i + dim];
    let cmp_f64 = |x: f64, y: f64| {
        if x < y {
            Ordering::Less
        } else if y < x {
            Ordering::Greater
        } else {
            Ordering::Equal
        }
    };
    let mut ord: Vec<usize> = (0..n).collect();
    ord.sort_by(|&a, &b| {
        let (x, y) = (pos(a), pos(b));
        let mut o = Ordering::Equal;
        for d in 0..dim {
            o = o.then(cmp_f64(x[d], y[d]));
        }
        o.then(cmp_f64(weight(b), weight(a))).then(a.cmp(&b))
    });
    let mut kept_flag = vec![true; n];
    for k in 1..n {
        if pos(ord[k]) == pos(ord[k - 1]) {
            kept_flag[ord[k]] = false;
        }
    }
    // Compact in input order in the owned buffer. Most calls have no
    // repeats: those rows are already in place, so do not copy them.
    let mut kept = Vec::with_capacity(n);
    for i in 0..n {
        if kept_flag[i] {
            let dest = kept.len();
            if dest != i {
                rows.copy_within(stride * i..stride * (i + 1), stride * dest);
            }
            kept.push(i as u32);
        }
    }
    rows.truncate(stride * kept.len());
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
#[cfg(test)]
#[path = "../../tests/triangulation_geogram.rs"]
mod geogram_recorded;
