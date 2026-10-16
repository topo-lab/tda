//! The weighted alpha filtration
//! (`archive/cpp:test/native/alpha_complex.hpp`'s `alpha_cells`, `regular_1d`
//! and `filtration_from_cells`, operation for operation).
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
//! distance to τ's orthogonal sphere. The order matters: a facet that is
//! Gabriel for one coface and not for a later one only takes the later
//! coface's value. A final ascending repair sweep enforces monotonicity
//! against rounding, so every face's value is <= every coface's, exactly.
//!
//! "Unassigned" is NaN, as in the C++: a value that overflowed to NaN counts
//! as unassigned when a later coface or the simplex's own turn comes, and
//! `std::min`/`std::max` keep their C++ semantics on NaN ([`cpp_min`],
//! [`cpp_max`]), so NaN values come out where the C++ gave them (and are then
//! refused by the order, as before).

use super::faces::{faces_from_cells, Cells};
use super::frame::affine_frame;
use super::Filtration;
use crate::geometry::power_sphere::{sphere as power_sphere_unchecked, Sphere, WeightedPoint};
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

    let wpoint = |v: u32| {
        let v = v as usize;
        WeightedPoint {
            p: [coords[4 * v], coords[4 * v + 1], coords[4 * v + 2]],
            w: coords[4 * v + 3],
        }
    };
    let power_distance = |s: &Sphere, v: u32| {
        let wp = wpoint(v);
        let dx = wp.p[0] - s.center[0];
        let dy = wp.p[1] - s.center[1];
        let dz = wp.p[2] - s.center[2];
        dx * dx + dy * dy + dz * dz - s.r2 - wp.w
    };
    let sphere_of = |simplices: &[u32], d: usize, i: usize| {
        let m = d + 1;
        let mut wps = [WeightedPoint::default(); 4];
        for j in 0..m {
            wps[j] = wpoint(simplices[i * m + j]);
        }
        power_sphere_unchecked(&wps[..m])
    };

    const UNASSIGNED: f64 = f64::NAN;
    for d in 0..=top {
        let count = f.count(d);
        f.values[d] = vec![UNASSIGNED; count];
    }

    // Spheres are memoized for the dimension being swept (`own`, filled
    // while its cofaces were swept) and the one below (`lower`). A
    // top-dimensional simplex is nobody's facet, so it needs no cache.
    let mut own_sphere: Vec<Sphere> = Vec::new();
    let mut own_has: Vec<bool> = Vec::new();
    let mut lower_sphere: Vec<Sphere> = Vec::new();
    let mut lower_has: Vec<bool> = Vec::new();
    for d in (0..=top).rev() {
        let m = d + 1;
        if d >= 1 {
            let below = f.count(d - 1);
            lower_sphere.clear();
            lower_sphere.resize(below, Sphere::default());
            lower_has.clear();
            lower_has.resize(below, false);
        }
        let count = f.count(d);
        let (lower_values, rest) = f.values.split_at_mut(d);
        let value = &mut rest[0];
        for i in 0..count {
            if value[i].is_nan() {
                if d == top {
                    value[i] = sphere_of(&f.simplices[d], d, i).r2;
                } else {
                    if !own_has[i] {
                        own_sphere[i] = sphere_of(&f.simplices[d], d, i);
                        own_has[i] = true;
                    }
                    value[i] = own_sphere[i].r2;
                }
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
                        lower_sphere[fj] = sphere_of(&f.simplices[d - 1], d - 1, fj);
                        lower_has[fj] = true;
                    }
                    let gabriel = power_distance(&lower_sphere[fj], s[skip]) >= 0.0;
                    if !gabriel {
                        *target = f_i;
                    }
                }
            }
        }
        core::mem::swap(&mut own_sphere, &mut lower_sphere);
        core::mem::swap(&mut own_has, &mut lower_has);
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

/// The full weighted alpha filtration (no cutoff), in bulk form.
pub fn weighted_alpha_filtration(coords: &[f64]) -> Result<Filtration, Error> {
    Ok(filtration_from_cells(coords, alpha_cells(coords)?))
}
