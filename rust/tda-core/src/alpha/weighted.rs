//! The weighted alpha filtration.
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
//! **Accuracy.** Every squared radius is the power
//! sphere's ([`crate::geometry::power_sphere`]): within 2^-44 of the exact
//! value, relatively (the nearest double outside the normal range). Every
//! Gabriel test is exact: a filter in double with a proved bound, exact
//! integer arithmetic when it cannot decide. So every value is within 2^-44
//! of the definition's exact value for the builder's triangulation (the
//! minimum, the copy and the repair keep that bound), and on a Delaunay
//! triangulation that value is the alpha value
//! (`tests/filtration_accuracy.rs`). The
//! triangulation is the regular triangulation of the input in exact
//! arithmetic, at the input's exact affine rank, with CGAL's tie rule: the
//! complex is GUDHI's exact alpha complex simplex for simplex
//! (`tests/alpha_exact_gudhi.rs`), the exact sweep is monotone, and the
//! repair raises nothing on the recorded corpus (0 of 1,700 cases).
//!
//! The sweep takes each tetrahedron's radius and the four Gabriel tests of
//! its facets from one computation (the signs of the orthogonal centre's
//! barycentric coordinates), with or without weights; without weights an
//! edge's test is the sign of `(a - q) . (b - q)` and a vertex is never
//! attached. Without weights, undecided signs on small integer coordinates
//! (lattices) are computed exactly in double before the arbitrary-precision
//! fallback.
//!
//! "Unassigned" is NaN; `std::min`/`std::max` keep their NaN semantics
//! (`cpp_min`, `cpp_max`). The exact path distinguishes a true zero from
//! underflow. A retained radius that underflows to zero or overflows gives
//! [`Error::InvalidInput`].

use super::faces::{faces_from_cells, Cells};
use super::frame::{exact_frame, ExactFrame};
use super::Filtration;
use crate::geometry::power_sphere::{
    alpha_kernels, has_orthogonal_sphere, zero_radius, WeightedPoint,
};
use crate::geometry::{cpp_max, cpp_min};
use crate::sort::sort_by_words;
use crate::triangulation::expansion::Expansion;
use crate::triangulation::{
    regular_triangulation_3d, regular_triangulation_coplanar, Options2, Options3,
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

/// 1D weighted regular triangulation of collinear `[x, y, z, w]` rows:
/// indices of surviving (non-hidden) points in line order, via the lower
/// convex hull of `(t, |p|^2 - w)` with `t` the coordinate `axis` (a
/// monotone affine parameter of the line, [`super::frame::ExactFrame`]) and
/// the exact heights of the points in space. A point on or above the hull
/// chord of its neighbours has an empty power cell (on it: a tie, hidden).
/// Every test is exact (expansions in a safe range, exact integers otherwise).
///
/// Points are sorted by `t`, then by decreasing weight, then by index, so of
/// points equal in both the smallest index is kept (the rule of the 2D and
/// 3D paths). The keys order doubles by value, `-0` equal to `+0`.
pub(crate) fn regular_1d(coords: &[f64], axis: usize) -> Vec<u32> {
    // A cubic predicate: the conservative window keeps every lowest bit
    // of its products above -1074 and its largest term below overflow.
    // Preserve the existing expansion operations inside that window.
    if coords.iter().any(|&x| {
        x != 0.0 && (x.abs() > 2f64.powi(200) || crate::geometry::exact_int::low_exponent(x) < -300)
    }) {
        return regular_1d_integer(coords, axis);
    }
    let n = coords.len() / 4;
    let t = |i: u32| coords[4 * i as usize + axis];
    let w = |i: u32| coords[4 * i as usize + 3];
    let mut order: Vec<u32> = memory_phase::capacity_collect!(0..n as u32);
    sort_by_words(&mut order, |i| sort_key(t(i)), 1, &|i, _| !sort_key(w(i)));
    let height = |i: u32| {
        let p = &coords[4 * i as usize..4 * i as usize + 3];
        Expansion::product(p[0], p[0])
            .add(&Expansion::product(p[1], p[1]))
            .add(&Expansion::product(p[2], p[2]))
            .sub(&Expansion::from_f64(w(i)))
    };
    let h: Vec<Expansion> = memory_phase::capacity_collect!((0..n as u32).map(height));
    let hd = |a: u32, b: u32| h[a as usize].sub(&h[b as usize]);
    let mut hull: Vec<u32> = Vec::new();
    for &i in &order {
        if let Some(&b) = hull.last() {
            if t(b) == t(i) {
                continue; // dominated tie
            }
        }
        while hull.len() >= 2 {
            let o = hull[hull.len() - 2];
            let a = hull[hull.len() - 1];
            let cross = Expansion::diff(t(a), t(o))
                .mul(&hd(i, o))
                .sub(&hd(a, o).mul(&Expansion::diff(t(i), t(o))));
            if cross.sign() <= 0 {
                hull.pop(); // a lies on or above chord o->i: hidden
            } else {
                break;
            }
        }
        hull.push(i);
    }
    hull
}

/// The same lower hull on an exact integer grid. Coordinates use 2^e,
/// weights 2^(2e); no floating products or rounded rescaling enter a sign.
/// Filtration values still use the original input and the power-sphere
/// kernels' one-rounding exact fallback.
fn regular_1d_integer(coords: &[f64], axis: usize) -> Vec<u32> {
    use crate::geometry::exact_int::{low_exponent, Int};
    let e = coords
        .chunks_exact(4)
        .flat_map(|p| {
            p.iter()
                .enumerate()
                .filter(|(_, x)| **x != 0.0)
                .map(|(d, &x)| {
                    let e = low_exponent(x);
                    if d == 3 {
                        e.div_euclid(2)
                    } else {
                        e
                    }
                })
        })
        .min()
        .unwrap_or(0);
    let p: Vec<[Int; 4]> = memory_phase::capacity_collect!(coords
        .chunks_exact(4)
        .map(|p| std::array::from_fn(|d| Int::from_f64_at(p[d], if d == 3 { 2 * e } else { e }))));
    let h: Vec<Int> = memory_phase::capacity_collect!(p.iter().map(|p| {
        p[0].mul(&p[0])
            .add(&p[1].mul(&p[1]))
            .add(&p[2].mul(&p[2]))
            .sub(&p[3])
    }));
    let mut order: Vec<u32> = memory_phase::capacity_collect!(0..p.len() as u32);
    let at = |i: u32, d: usize| sort_key(coords[4 * i as usize + d]);
    sort_by_words(&mut order, |i| at(i, axis), 1, &|i, _| !at(i, 3));
    let mut hull: Vec<u32> = Vec::new();
    for i in order {
        if hull
            .last()
            .is_some_and(|&b| p[b as usize][axis] == p[i as usize][axis])
        {
            continue;
        }
        while hull.len() >= 2 {
            let o = hull[hull.len() - 2] as usize;
            let a = hull[hull.len() - 1] as usize;
            let i = i as usize;
            let cross = p[a][axis]
                .sub(&p[o][axis])
                .mul(&h[i].sub(&h[o]))
                .sub(&h[a].sub(&h[o]).mul(&p[i][axis].sub(&p[o][axis])));
            if cross.signum() <= 0 {
                hull.pop();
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
    alpha_in_frame(coords, checked_frame(coords)?)
}

/// Validation and affine rank detection.
pub(super) fn checked_frame(coords: &[f64]) -> Result<ExactFrame, Error> {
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
    Ok(exact_frame(coords))
}

/// The regular triangulation of the filtration at full rank.
pub(super) const IN_SPACE: Options3 = Options3 {
    require_non_negative_weights: true,
    deterministic_order: false,
};

pub(super) fn alpha_in_frame(coords: &[f64], frame: ExactFrame) -> Result<Cells, Error> {
    let n = coords.len() / 4;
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

    out.hidden = memory_phase::capacity_repeat!(false, n, (n) as u64);
    match frame.rank {
        3 => {
            let rt = regular_triangulation_3d(coords, IN_SPACE)?;
            if rt.tets.is_empty() {
                // Unreachable for full-rank input; TooLarge becomes an Error in JavaScript.
                return Err(Error::TooLarge(
                    "weighted_alpha_complex_3d: full-rank input produced no tetrahedra (unexpected)".into(),
                ));
            }
            out.hidden = rt.hidden;
            memory_phase::capacity_reserve!(
                out.cells,
                4 * rt.tets.len(),
                4u64 * (rt.tets.len()) as u64,
                reserve
            );
            for t in &rt.tets {
                out.cells.extend_from_slice(t);
            }
        }
        2 => {
            let rt = regular_triangulation_coplanar(
                coords,
                frame.axes,
                Options2 {
                    deterministic_order: false,
                },
            )?;
            out.hidden = rt.hidden;
            memory_phase::capacity_reserve!(
                out.cells,
                3 * rt.tris.len(),
                3u64 * (rt.tris.len()) as u64,
                reserve
            );
            for t in &rt.tris {
                out.cells.extend_from_slice(t);
            }
        }
        _ => {
            let hull = regular_1d(coords, frame.axes[0]);
            let mut on_hull = memory_phase::capacity_repeat!(false, n, (n) as u64);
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
pub(super) fn point_of(coords: &[f64], v: u32) -> WeightedPoint {
    let v = v as usize;
    WeightedPoint {
        p: [coords[4 * v], coords[4 * v + 1], coords[4 * v + 2]],
        w: coords[4 * v + 3],
    }
}

/// Faces, facet tables, the sweep and the repair sweep, from the cells.
/// If a nonzero squared radius rounds to zero or a squared radius overflows,
/// an [`Error::InvalidInput`] is raised. Rescale the points by a factor and
/// the weights by its square.
pub fn filtration_from_cells(coords: &[f64], tri: Cells) -> Result<Filtration, Error> {
    filtration_with_range(coords, tri).and_then(|(f, range)| {
        // Only a retained infinity is an overflow. A simplex without an
        // orthogonal sphere used the same sentinel before pruning.
        if range.infinite {
            return Err(Error::InvalidInput(super::OVERFLOW.into()));
        }
        if range.underflow {
            return Err(Error::InvalidInput(super::UNDERFLOW.into()));
        }
        Ok(f)
    })
}

pub(super) fn filtration_with_range(
    coords: &[f64],
    mut tri: Cells,
) -> Result<(Filtration, RadiusRange), Error> {
    #[cfg(target_arch = "wasm32")]
    memory_phase::set(6);
    let mut f = Filtration::default();
    let n = coords.len() / 4;
    if tri.rank == 0 {
        f.dimension = 0;
        f.simplices[0] = vec![tri.best];
        f.values[0] = vec![-coords[4 * tri.best as usize + 3]];
        return Ok((f, RadiusRange::default()));
    }
    let top = tri.rank as usize;
    faces_from_cells(n, &mut tri, &mut f).map(|()| {
        // When simplices are left out, again on what is left, so that no value
        // depends on a simplex left out (it could have attached a face that
        // stays); the second pass leaves out nothing more.
        let mut range = sweep_and_repair(&mut f, coords, top);
        if range.infinite && leave_out_non_nerve(&mut f, coords, top) {
            range = sweep_and_repair(&mut f, coords, top);
        }
        (f, range)
    })
}

#[derive(Default)]
pub(super) struct RadiusRange {
    infinite: bool,
    underflow: bool,
}

/// The sweep, then the ascending repair (rounding-safe monotonicity).
fn sweep_and_repair(f: &mut Filtration, coords: &[f64], top: usize) -> RadiusRange {
    const UNASSIGNED: f64 = f64::NAN;
    for d in 0..=top {
        let count = f.count(d);
        f.values[d] = memory_phase::capacity_repeat!(UNASSIGNED, count, (count) as u64);
    }

    let range = if coords.chunks_exact(4).any(|c| c[3] != 0.0) {
        sweep::<true>(f, coords, top)
    } else {
        sweep::<false>(f, coords, top)
    };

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
    range
}

/// Leaves out the simplices of the triangulation that are not in the alpha
/// complex (the nerve of the balls clipped to the power cells): those whose
/// points have no common orthogonal sphere (affinely dependent with
/// inconsistent weights, valued `+inf`: no point has the same power to all
/// of them, so their cells share none), and then, from the top dimension
/// down, every simplex all of whose cofaces were left out. The 2D path's
/// triangulation has zero-area triangles on the border of the hull where
/// three or more points are collinear: such a triangle abc (b between a and
/// c) and its edge ac are not in the nerve (b's cell separates a's from
/// c's), and GUDHI's exact alpha complex does not list them
/// (`tests/alpha_coplanar_gudhi.rs`). A superset of points without an
/// orthogonal sphere has none either, so the result is closed. Every such
/// simplex is valued `+inf` (its own radius, and its cofaces have no sphere
/// either), so the values select the candidates. Returns whether any was
/// left out (the caller then sweeps again).
fn leave_out_non_nerve(f: &mut Filtration, coords: &[f64], top: usize) -> bool {
    // Candidates first, without allocating: a +inf value is rare.
    let mut left_out: Vec<(usize, usize)> = Vec::new();
    for d in 1..=top {
        let m = d + 1;
        for (i, &v) in f.values[d].iter().enumerate() {
            if v == f64::INFINITY {
                let wps: Vec<WeightedPoint> = memory_phase::capacity_collect!(f.simplices[d]
                    [i * m..i * m + m]
                    .iter()
                    .map(|&v| point_of(coords, v)));
                if !has_orthogonal_sphere(&wps) {
                    left_out.push((d, i));
                }
            }
        }
    }
    if left_out.is_empty() {
        return false;
    }
    let mut keep: [Vec<bool>; 4] = Default::default();
    for d in 0..=top {
        keep[d] = memory_phase::capacity_repeat!(true, f.count(d), (f.count(d)) as u64);
    }
    for &(d, i) in &left_out {
        keep[d][i] = false;
    }
    for d in (2..=top).rev() {
        let m = d + 1;
        let mut cofaces =
            memory_phase::capacity_repeat!((0u32, 0u32), f.count(d - 1), (f.count(d - 1)) as u64);
        for i in 0..f.count(d) {
            for skip in 0..m {
                let c = &mut cofaces[f.facets[d][i * m + skip] as usize];
                c.0 += 1;
                c.1 += keep[d][i] as u32;
            }
        }
        for (j, &(all, kept)) in cofaces.iter().enumerate() {
            if all > 0 && kept == 0 {
                keep[d - 1][j] = false;
            }
        }
    }
    // Compact, keeping the lexicographic order, and renumber the facets.
    let mut new_index: [Vec<u32>; 4] = Default::default();
    for d in 0..=top {
        let m = d + 1;
        let mut next = 0u32;
        new_index[d] = memory_phase::capacity_collect!(keep[d].iter().map(|&k| {
            let id = next;
            next += k as u32;
            if k {
                id
            } else {
                u32::MAX
            }
        }));
        let mut w = 0usize;
        for i in 0..f.count(d) {
            if !keep[d][i] {
                continue;
            }
            f.simplices[d].copy_within(i * m..i * m + m, w * m);
            f.values[d][w] = f.values[d][i];
            if d > 0 {
                for skip in 0..m {
                    let old = f.facets[d][i * m + skip] as usize;
                    let new = new_index[d - 1][old];
                    debug_assert_ne!(new, u32::MAX, "a kept simplex has a left-out facet");
                    f.facets[d][w * m + skip] = new;
                }
            }
            w += 1;
        }
        f.simplices[d].truncate(w * m);
        f.values[d].truncate(w);
        if d > 0 {
            f.facets[d].truncate(w * m);
        }
    }
    true
}

/// The sweep: a tetrahedron's squared radius and the Gabriel tests of its
/// facets come from one computation ([`alpha_kernels::tetrahedron`]); a
/// triangle's and an edge's own radius are computed at their turn when they
/// are still unassigned; an edge's Gabriel test in a triangle and a
/// vertex's in an edge are exact signs ([`alpha_kernels::edge_side`],
/// [`alpha_kernels::vertex_side`]). Without weights a vertex is never
/// attached (its power distance to another vertex is a squared distance).
///
/// `W`: whether some weight is nonzero (`false` leaves the weight terms
/// out).
fn sweep<const W: bool>(f: &mut Filtration, coords: &[f64], top: usize) -> RadiusRange {
    let mut range = RadiusRange::default();
    for d in (0..=top).rev() {
        let m = d + 1;
        let count = f.count(d);
        let (lower_values, rest) = f.values.split_at_mut(d);
        let value = &mut rest[0];
        let simplices = &f.simplices[d];
        for i in 0..count {
            let s = &simplices[i * m..i * m + m];
            let mut sides = [1i32; 4];
            let own = value[i].is_nan();
            if d == 3 {
                let wps = [
                    point_of(coords, s[0]),
                    point_of(coords, s[1]),
                    point_of(coords, s[2]),
                    point_of(coords, s[3]),
                ];
                let (r2, sd) = alpha_kernels::tetrahedron::<W>(&wps);
                value[i] = r2;
                sides = sd;
            } else if own {
                value[i] = match d {
                    2 => alpha_kernels::triangle_r2::<W>(&[
                        point_of(coords, s[0]),
                        point_of(coords, s[1]),
                        point_of(coords, s[2]),
                    ]),
                    1 => alpha_kernels::edge_r2::<W>(&[
                        point_of(coords, s[0]),
                        point_of(coords, s[1]),
                    ]),
                    // A vertex's own value is -w (-0 for w = 0).
                    _ => -coords[4 * s[0] as usize + 3],
                };
            }
            if d == 0 {
                continue;
            }
            let f_i = value[i];
            range.infinite |= f_i.is_infinite();
            // A copied zero was checked at its source. Test an own zero
            // against the exact power-sphere numerator before propagation.
            if own && f_i == 0.0 {
                let mut points = [point_of(coords, s[0]); 4];
                for j in 1..m {
                    points[j] = point_of(coords, s[j]);
                }
                range.underflow |= !zero_radius(&points[..m]);
            }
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
                        alpha_kernels::edge_side::<W>(
                            &point_of(coords, a),
                            &point_of(coords, b),
                            &point_of(coords, s[skip]),
                        )
                    }
                    _ if W => {
                        let a = if skip == 0 { s[1] } else { s[0] };
                        alpha_kernels::vertex_side(&point_of(coords, a), &point_of(coords, s[skip]))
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
    range
}

/// The full weighted alpha filtration (no cutoff), in bulk form.
/// The same range checks apply as in [`filtration_from_cells`].
pub fn weighted_alpha_filtration(coords: &[f64]) -> Result<Filtration, Error> {
    filtration_from_cells(coords, alpha_cells(coords)?)
}

#[test]
fn lower_hull_contracts() {
    assert!(sort_key(f64::NAN) > sort_key(f64::INFINITY));
    assert_eq!(sort_key(-0.), sort_key(0.));
    // The first point's higher weight wins the duplicate. Lifted heights
    // -4, 1, 4, 9 put (1,1) above the chord joining the first and third.
    let cloud = [
        0., 0., 0., 4., 0., 0., 0., 0., 1., 0., 0., 0., 2., 0., 0., 0., 3., 0., 0., 0.,
    ];
    assert_eq!(regular_1d_integer(&cloud, 0), [0, 3, 4]);
    assert_eq!(regular_1d(&cloud, 0), [0, 3, 4]);
}

#[cfg(test)]
mod line_contracts {
    use super::*;
    #[test]
    fn exact_lift_with_duplicate_and_hidden_vertices() {
        assert_eq!(sort_key(-0.), sort_key(0.));
        assert!(sort_key(f64::NAN) > sort_key(f64::INFINITY));
        // In units of t^2 the lower hull has heights 0,4,9.
        // At t the height 2 lies exactly on the first chord.
        let t = 2f64.powi(410);
        let mut points = [
            0.,
            0.,
            0.,
            0.,
            t,
            0.,
            0.,
            -t * t,
            2. * t,
            0.,
            0.,
            0.,
            2. * t,
            0.,
            0.,
            -t * t,
            3. * t,
            0.,
            0.,
            0.,
        ];
        assert_eq!(regular_1d(&points, 0), [0, 2, 4]);
        points[7] = -2. * t * t;
        assert_eq!(regular_1d(&points, 0), [0, 2, 4]);
        points[7] = 0.;
        assert_eq!(regular_1d(&points, 0), [0, 1, 2, 4]);
    }
}

#[test]
fn a_spatial_frame_needs_tetrahedra() {
    let plane = [
        0., 0., 0., 0., 1., 0., 0., 0., 0., 1., 0., 0., 1., 1., 0., 0.,
    ];
    let frame = exact_frame(&plane);
    assert_eq!(frame.rank, 2);
    let spatial = ExactFrame { rank: 3, ..frame };
    assert_eq!(
        alpha_in_frame(&plane, spatial).err(),
        Some(Error::TooLarge(
            "weighted_alpha_complex_3d: full-rank input produced no tetrahedra (unexpected)".into()
        ))
    );
}
