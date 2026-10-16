//! The weighted alpha filtration (`archive/cpp:test/native/alpha_complex.hpp`'s
//! `alpha_cells`, `regular_1d` and `filtration_from_cells`, ported operation
//! for operation; since 2026-10-17 the radii and the Gabriel tests have a
//! stated accuracy instead, report 33).
//!
//! Sweep, per simplex σ by decreasing dimension, and within a dimension in
//! lexicographic order of the (ascending) vertex tuples:
//!
//! ```text
//! if unassigned: filtration(σ) = squared radius of the sphere orthogonal
//!                to σ's weighted vertices (negative in the weighted case)
//! for each facet τ of σ:
//!   if assigned(τ):        filtration(τ) = min(filtration(τ), filtration(σ))
//!   else if τ not Gabriel: filtration(τ) = filtration(σ)
//! ```
//!
//! where "τ not Gabriel" means the vertex of σ opposite τ has negative power
//! distance to τ's orthogonal sphere. A final ascending repair sweep enforces
//! monotonicity against rounding, so every face's value is <= every
//! coface's, exactly.
//!
//! **Accuracy (since 2026-10-17).** Every squared radius is the power
//! sphere's ([`crate::geometry::power_sphere`]): within 2^-44 of the exact
//! value, relatively (the nearest double outside the normal range). Every
//! Gabriel test is exact: a filter in double with a proved bound, exact
//! integer arithmetic when it cannot decide. So every value is within 2^-44
//! of the definition's exact value for the builder's triangulation (the
//! minimum, the copy and the repair keep that bound), and on a Delaunay
//! triangulation that value is the alpha value
//! (`tests/filtration_accuracy.rs`). Until then the radii came from an
//! elimination on the Gram system, off by up to 3e-5 relatively on
//! near-flat hull tetrahedra, and the Gabriel tests were in double.
//!
//! Without weights the sweep takes each tetrahedron's radius and the four
//! Gabriel tests of its facets from one computation (the signs of the
//! circumcentre's barycentric coordinates), an edge's test is the sign of
//! `(a - q) . (b - q)`, and a vertex is never attached; with weights each
//! facet's power sphere is memoized and the test filtered on its centre.
//!
//! "Unassigned" is NaN, as in the C++, and `std::min`/`std::max` keep their
//! C++ semantics on NaN ([`cpp_min`], [`cpp_max`]). No value is NaN since
//! 2026-10-17 (the exact path computes every radius; beyond the double range
//! it is `+-inf`), so the order's NaN refusal is no longer reached from
//! here.

use super::faces::{faces_from_cells, Cells};
use super::frame::affine_frame;
use super::Filtration;
use crate::geometry::power_sphere::{
    fast_sphere, power_side_exact, side_filter, squared_radius, unweighted, Fast, WeightedPoint,
};
use crate::geometry::{cpp_max, cpp_min};
use crate::triangulation::{
    regular_triangulation_2d, regular_triangulation_3d, Options2, Options3,
};
use crate::Error;

/// A total order on doubles that is `<` wherever `<` is defined (`-0.0` and
/// `+0.0` equal), with NaN above everything: the sort key of the 1D paths,
/// so that a sort cannot meet an inconsistent comparison.
#[inline]
pub(crate) fn sort_key(v: f64) -> u64 {
    if v.is_nan() {
        u64::MAX
    } else {
        crate::sort::f64_key(v)
    }
}

/// 1D weighted regular triangulation: indices of surviving (non-hidden)
/// points in line order, via the lower convex hull of `(t, t^2 - w)`. A
/// point below the hull chord of its neighbours has an empty power cell.
///
/// Points are sorted by `t`, then by decreasing weight, then by index, so of
/// points equal in both the smallest index is kept (the rule of the 2D and
/// 3D paths). The keys order doubles by value, `-0` equal to `+0` and NaN
/// last (a NaN `t` comes from coordinates whose centroid overflows).
pub(crate) fn regular_1d(t: &[f64], w: &[f64]) -> Vec<u32> {
    let n = t.len();
    let mut order: Vec<u32> = (0..n as u32).collect();
    order.sort_unstable_by_key(|&i| {
        let i = i as usize;
        (sort_key(t[i]), !sort_key(w[i]), i)
    });
    let h = |i: u32| t[i as usize] * t[i as usize] - w[i as usize];
    let mut hull: Vec<u32> = Vec::new();
    for &i in &order {
        if let Some(&b) = hull.last() {
            if t[b as usize] == t[i as usize] {
                continue; // dominated tie
            }
        }
        while hull.len() >= 2 {
            let o = hull[hull.len() - 2];
            let a = hull[hull.len() - 1];
            let (to, ta, ti) = (t[o as usize], t[a as usize], t[i as usize]);
            let cross = (ta - to) * (h(i) - h(o)) - (h(a) - h(o)) * (ti - to);
            if cross <= 0.0 {
                hull.pop(); // a lies on or above chord o->i: hidden
            } else {
                break;
            }
        }
        hull.push(i);
    }
    hull
}

/// Validation, affine rank detection and triangulation of `coords`
/// (`[x, y, z, w]` per point).
pub fn alpha_cells(coords: &[f64]) -> Result<Cells, Error> {
    if coords.len() % 4 != 0 || coords.is_empty() {
        return Err(Error::InvalidInput(
            "weighted_alpha_complex_3d: coords must be non-empty [x,y,z,w] per point".into(),
        ));
    }
    let n = coords.len() / 4;
    for i in 0..n {
        if coords[4 * i + 3] < 0.0 {
            return Err(Error::InvalidInput(
                "weighted_alpha_complex_3d: weights must be non-negative".into(),
            ));
        }
    }
    if coords.iter().any(|x| !x.is_finite()) {
        return Err(Error::InvalidInput(
            "weighted_alpha_complex_3d: coordinates and weights must be finite".into(),
        ));
    }
    let frame = affine_frame(coords)?;
    let mut out = Cells {
        rank: frame.rank,
        ..Cells::default()
    };

    // Rank 0: coincident points — the max-weight vertex survives.
    if frame.rank == 0 {
        let mut best = 0usize;
        for i in 1..n {
            if coords[4 * i + 3] > coords[4 * best + 3] {
                best = i;
            }
        }
        out.best = best as u32;
        return Ok(out);
    }

    out.hidden = vec![false; n];
    match frame.rank {
        3 => {
            let rt = regular_triangulation_3d(
                coords,
                Options3 {
                    require_non_negative_weights: true,
                    deterministic_order: false,
                },
            )?;
            if rt.tets.is_empty() {
                // Unreachable for full-rank input; the C++ threw a
                // std::runtime_error (an Error in JavaScript), as TooLarge
                // does.
                return Err(Error::TooLarge(
                    "weighted_alpha_complex_3d: full-rank input produced no tetrahedra (unexpected)".into(),
                ));
            }
            out.hidden = rt.hidden;
            out.cells.reserve(4 * rt.tets.len());
            for t in &rt.tets {
                out.cells.extend_from_slice(t);
            }
        }
        2 => {
            let mut uvw = vec![0.0f64; 3 * n];
            for i in 0..n {
                uvw[3 * i] = frame.along_e1(coords, i);
                uvw[3 * i + 1] = frame.along_e2(coords, i);
                uvw[3 * i + 2] = coords[4 * i + 3];
            }
            let rt = regular_triangulation_2d(
                &uvw,
                Options2 {
                    deterministic_order: false,
                },
            )?;
            out.hidden = rt.hidden;
            out.cells.reserve(3 * rt.tris.len());
            for t in &rt.tris {
                out.cells.extend_from_slice(t);
            }
        }
        _ => {
            let mut t = vec![0.0f64; n];
            let mut w = vec![0.0f64; n];
            for i in 0..n {
                t[i] = frame.along_e1(coords, i);
                w[i] = coords[4 * i + 3];
            }
            let hull = regular_1d(&t, &w);
            let mut on_hull = vec![false; n];
            for &i in &hull {
                on_hull[i as usize] = true;
            }
            for i in 0..n {
                out.hidden[i] = !on_hull[i];
            }
            for k in 0..hull.len().saturating_sub(1) {
                out.cells.push(hull[k]);
                out.cells.push(hull[k + 1]);
            }
        }
    }
    Ok(out)
}

/// Point `v` of `coords` (`[x, y, z, w]` per point).
#[inline(always)]
fn point_of(coords: &[f64], v: u32) -> WeightedPoint {
    let v = v as usize;
    WeightedPoint {
        p: [coords[4 * v], coords[4 * v + 1], coords[4 * v + 2]],
        w: coords[4 * v + 3],
    }
}

/// Faces, facet tables, the sweep and the repair sweep, from the cells.
pub fn filtration_from_cells(coords: &[f64], mut tri: Cells) -> Filtration {
    let mut f = Filtration::default();
    let n = coords.len() / 4;
    if tri.rank == 0 {
        f.dimension = 0;
        f.simplices[0] = vec![tri.best];
        f.values[0] = vec![-coords[4 * tri.best as usize + 3]];
        return f;
    }
    let top = tri.rank as usize;
    faces_from_cells(n, &mut tri, &mut f);

    const UNASSIGNED: f64 = f64::NAN;
    for d in 0..=top {
        let count = f.count(d);
        f.values[d] = vec![UNASSIGNED; count];
    }

    if (0..n).all(|v| coords[4 * v + 3] == 0.0) {
        sweep_unweighted(&mut f, coords, top);
    } else {
        sweep_weighted(&mut f, coords, top);
    }

    // Ascending repair sweep (rounding-safe monotonicity).
    for d in 1..=top {
        let m = d + 1;
        let (lower, rest) = f.values.split_at_mut(d);
        let lower = &lower[d - 1];
        let value = &mut rest[0];
        let facets = &f.facets[d];
        for i in 0..value.len() {
            for skip in 0..m {
                value[i] = cpp_max(value[i], lower[facets[i * m + skip] as usize]);
            }
        }
    }
    f
}

/// The sweep with weights: tier-1 power spheres memoized per facet, the
/// Gabriel test filtered on their centres ([`side_filter`]), exact when the
/// filter cannot decide.
fn sweep_weighted(f: &mut Filtration, coords: &[f64], top: usize) {
    let wpoint = |v: u32| point_of(coords, v);
    let points_of = |simplices: &[u32], d: usize, i: usize| {
        let m = d + 1;
        let mut wps = [WeightedPoint::default(); 4];
        for j in 0..m {
            wps[j] = wpoint(simplices[i * m + j]);
        }
        wps
    };
    // Tier-1 spheres are memoized for the dimension being swept (`own`,
    // filled while its cofaces were swept) and the one below (`lower`). A
    // top-dimensional simplex is nobody's facet, so it needs no cache.
    let mut own_sphere: Vec<Fast> = Vec::new();
    let mut own_has: Vec<bool> = Vec::new();
    let mut lower_sphere: Vec<Fast> = Vec::new();
    let mut lower_has: Vec<bool> = Vec::new();
    for d in (0..=top).rev() {
        let m = d + 1;
        if d >= 1 {
            let below = f.count(d - 1);
            lower_sphere.clear();
            lower_sphere.resize(below, Fast::NONE);
            lower_has.clear();
            lower_has.resize(below, false);
        }
        let count = f.count(d);
        let (lower_values, rest) = f.values.split_at_mut(d);
        let value = &mut rest[0];
        for i in 0..count {
            if value[i].is_nan() {
                value[i] = if d < top && own_has[i] && own_sphere[i].r2_ok {
                    own_sphere[i].r2
                } else {
                    let wps = points_of(&f.simplices[d], d, i);
                    squared_radius(&wps[..m])
                };
            }
            if d == 0 {
                continue;
            }
            let f_i = value[i];
            let s = &f.simplices[d][i * m..i * m + m];
            let target_values = &mut lower_values[d - 1];
            for skip in 0..m {
                let fj = f.facets[d][i * m + skip] as usize;
                let target = &mut target_values[fj];
                if !target.is_nan() {
                    *target = cpp_min(*target, f_i);
                } else {
                    if !lower_has[fj] {
                        let facet = points_of(&f.simplices[d - 1], d - 1, fj);
                        lower_sphere[fj] = fast_sphere(&facet[..d]);
                        lower_has[fj] = true;
                    }
                    let q = wpoint(s[skip]);
                    let side = match side_filter(&lower_sphere[fj], &q) {
                        Some(sign) => sign,
                        None => {
                            let facet = points_of(&f.simplices[d - 1], d - 1, fj);
                            power_side_exact(&facet[..d], &q)
                        }
                    };
                    if side < 0 {
                        // Not Gabriel: attached by this coface.
                        *target = f_i;
                    }
                }
            }
        }
        core::mem::swap(&mut own_sphere, &mut lower_sphere);
        core::mem::swap(&mut own_has, &mut lower_has);
    }
}

/// The sweep without weights: a tetrahedron's radius and the sides of its
/// circumcentre come together ([`unweighted::tetrahedron`]), an edge's
/// Gabriel test is the sign of `(a - q) . (b - q)`, and a vertex is never
/// attached (its power distance to another vertex is a squared distance).
/// The same decisions and radii as [`sweep_weighted`] with zero weights.
fn sweep_unweighted(f: &mut Filtration, coords: &[f64], top: usize) {
    let wpoint = |v: u32| point_of(coords, v);
    for d in (0..=top).rev() {
        let m = d + 1;
        let count = f.count(d);
        let (lower_values, rest) = f.values.split_at_mut(d);
        let value = &mut rest[0];
        let simplices = &f.simplices[d];
        for i in 0..count {
            let s = &simplices[i * m..i * m + m];
            let mut sides = [1i32; 4];
            if d == 3 {
                let wps = [wpoint(s[0]), wpoint(s[1]), wpoint(s[2]), wpoint(s[3])];
                let (r2, sd) = unweighted::tetrahedron(&wps);
                if value[i].is_nan() {
                    value[i] = r2;
                }
                sides = sd;
            } else if value[i].is_nan() {
                value[i] = match d {
                    2 => unweighted::triangle_r2(&[wpoint(s[0]), wpoint(s[1]), wpoint(s[2])]),
                    1 => unweighted::edge_r2(&[wpoint(s[0]), wpoint(s[1])]),
                    // A vertex's own value is -w: -0 for w = 0, as on the
                    // weighted path.
                    _ => -0.0,
                };
            }
            if d == 0 {
                continue;
            }
            let f_i = value[i];
            let target_values = &mut lower_values[d - 1];
            for skip in 0..m {
                let fj = f.facets[d][i * m + skip] as usize;
                let target = &mut target_values[fj];
                if !target.is_nan() {
                    *target = cpp_min(*target, f_i);
                    continue;
                }
                let side = match d {
                    3 => sides[skip],
                    2 => {
                        let (a, b) = match skip {
                            0 => (s[1], s[2]),
                            1 => (s[0], s[2]),
                            _ => (s[0], s[1]),
                        };
                        unweighted::edge_side(&wpoint(a), &wpoint(b), &wpoint(s[skip]))
                    }
                    _ => 1,
                };
                if side < 0 {
                    // Not Gabriel: attached by this coface.
                    *target = f_i;
                }
            }
        }
    }
}

/// The full weighted alpha filtration (no cutoff), in bulk form.
pub fn weighted_alpha_filtration(coords: &[f64]) -> Result<Filtration, Error> {
    Ok(filtration_from_cells(coords, alpha_cells(coords)?))
}
