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
//! (`src/geom/regular_triangulation.hpp` before 2026-10-15), operation for
//! operation, because their rounding decides ties:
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
//!    otherwise the priority is the input index.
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
    /// Morton order, which also makes the Morton rank the perturbation
    /// priority (the Delaunay–Čech and k-fold paths); otherwise the input
    /// index is the priority (the weighted alpha path).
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
    let Some(prep) = prepare(coords, 3, n, max_w, opts.deterministic_order) else {
        out.hidden.iter_mut().for_each(|x| *x = true);
        return Ok(out);
    };
    let (pts, h) = bpow_heights_3d(&prep.rows);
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
    /// Morton order, which also makes the Morton rank the perturbation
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
    let Some(prep) = prepare(coords, 2, n, max_w, opts.deterministic_order) else {
        out.hidden.iter_mut().for_each(|x| *x = true);
        return Ok(out);
    };
    let (pts, h) = bpow_heights_2d(&prep.rows);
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

/// The sites as the triangulation sees them (steps 1 to 4 of the module
/// documentation): `rows` with `dim + 1` doubles per kept site (coordinates
/// and `t`, scaled into the exact range), in priority order, and the
/// insertion order.
struct Prepared {
    rows: Vec<f64>,
    insert: Vec<u32>,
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

/// Steps 1 to 4 for `n` sites of `dim` coordinates and a weight; `None` when
/// fewer than `dim + 1` positions remain after merging.
fn prepare(
    coords: &[f64],
    dim: usize,
    n: usize,
    max_w: f64,
    deterministic: bool,
) -> Option<Prepared> {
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
    // Repeated positions: one row per position, `site[k]` the input index of
    // row k.
    let (site, rows) = merge_repeated_positions(&rows, coords, dim, n);
    let sites = site.len();
    if sites <= dim {
        return None;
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
    Some(Prepared {
        rows: scaled_to_exact_range(&rows, dim),
        insert,
        rank_to_row,
        site,
    })
}

/// `floor(log2(v))` for a finite `v > 0`.
fn exponent(v: f64) -> i32 {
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
/// [`scaled_to_exact_range`] for the derivation.
const T_EXP: i32 = 496;

/// The BPOW rows (`dim` coordinates and `t`) times one power of two 2^s,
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
/// Underflow. Products are exact while every exact product is a multiple of
/// 2^-1074 (see `predicates`): L_c^3 L_h >= 2^-1074 suffices (2D:
/// L_c^2 L_h), with L_c and L_h the smallest lowest set bits of the scaled
/// nonzero coordinates and heights. The scaling itself is exact while the
/// scaled values stay normal. With the largest coordinate in [1, 2), the
/// cloud's own dynamic range is the only limit: if every nonzero scaled
/// coordinate and `t` has its lowest set bit at or above 2^-200 (so the
/// heights' at or above 2^-400), L_c^3 L_h >= 2^-1000. When `t` caps the
/// scale (weights above about 2^992 times the squared extent of the cloud),
/// the coordinates shrink by the excess factor and L_c^3 L_h by its fifth
/// power, so such weights on finely spaced coordinates (for example
/// coordinates near 1e-250 with weights near 1e300) can still underflow.
/// Not handled.
fn scaled_to_exact_range(rows: &[f64], dim: usize) -> Vec<f64> {
    let mut max_c = 0.0f64;
    let mut max_t = 0.0f64;
    for r in rows.chunks_exact(dim + 1) {
        for &x in &r[..dim] {
            max_c = cpp_max(max_c, x.abs());
        }
        max_t = cpp_max(max_t, r[dim].abs());
    }
    if max_c == 0.0 {
        return rows.to_vec();
    }
    let mut s = -exponent(max_c);
    if max_t > 0.0 {
        s = s.min(T_EXP - exponent(max_t));
    }
    if s == 0 {
        return rows.to_vec();
    }
    rows.iter().map(|&x| times_pow2(x, s)).collect()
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
    rows: &[f64],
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
    let mut kept = Vec::new();
    let mut distinct = Vec::with_capacity(rows.len());
    for i in 0..n {
        if kept_flag[i] {
            kept.push(i as u32);
            distinct.extend_from_slice(&rows[stride * i..stride * (i + 1)]);
        }
    }
    (kept, distinct)
}

#[cfg(test)]
mod tests;
#[cfg(test)]
mod tests2;
