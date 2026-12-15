//! The Delaunay–Čech filtration of points in R^1, R^2 or R^3:
//! every face of the Delaunay triangulation, each valued by the radius of the
//! smallest ball enclosing its vertices.
//!
//! [4](https://topolab.ai/tda/docs/references/#bauer-and-edelsbrunner-2017): for a finite point set in
//! general position the Čech, Delaunay–Čech and alpha filtrations have
//! homotopy-equivalent sublevel sets, compatibly with the inclusions, so the
//! three persistence diagrams agree after converting alpha squared radii
//! to radii. With a simplex dimension cap the guarantee holds strictly
//! below that dimension.
//!
//! Triangulation: the alpha builder's affine rank detection, then the 3D or
//! 2D regular triangulation with equal weights, or the 1D path for collinear
//! input, with two differences that make the complex a pure function of the
//! input: repeated points are merged onto their first copy before
//! triangulating (they are not vertices of the complex), and the Morton rank
//! is the priority of the symbolic perturbation. Points are padded to 3D for
//! the triangulation only; every radius is computed on the input coordinates
//! in the input dimension.
//!
//! Values: the value rule of the full Čech builder ([`ball_values`]: an
//! edge's ball is its diametral ball; a higher simplex takes the ball of the
//! first facet, omitting the last vertex, then the one before, ..., whose
//! ball contains the omitted vertex, tested exactly, and otherwise the
//! circumscribed ball of its vertices), so a simplex of both complexes gets
//! the same value bit for bit. Every value is the radius of
//! the smallest ball enclosing the simplex's vertices within 2^-44,
//! relatively (its nearest double outside [2^-1021, 2^1023)), never NaN
//! (`crate::geometry::circumball`). Then an ascending sweep
//! raises a simplex to the largest value of its facets and counts the raises
//! (`repairs`), so the output is a filtration and a cutoff keeps the complex
//! closed; a raise moves a value by no more than the contract allows, the
//! exact radii being monotone.

use super::faces::{faces_from_cells, Cells};
use super::frame::{exact_frame, exact_frame_x_axis};
use super::order::radix_sort_by_key;
use super::weighted::sort_key;
use super::Filtration;
use crate::geometry::cech::{ball_values, BallLevel};
use crate::geometry::cpp_max;
use crate::triangulation::{
    regular_triangulation_3d, regular_triangulation_coplanar, Options2, Options3,
};
use crate::Error;

/// The Delaunay–Čech filtration before any cutoff.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct DelaunayCechFiltration {
    /// The simplices, their facets and their radii.
    pub filtration: Filtration,
    /// Values raised to a facet's value by the monotonicity sweep.
    pub repairs: usize,
    /// Input points that are not vertices: repeated points (and points of a
    /// flat input that the projection onto its line or plane identifies).
    pub merged_points: usize,
}

/// The cells of the Delaunay triangulation of `coords` (`[x, y, z, 0]` per
/// point), at the affine rank of the input; repeated points hidden. `dim` is
/// the input's dimension (1 to 3): the coordinates after the first `dim` are
/// the padding `+0.0`. The rank is exact ([`exact_frame`]; for `dim == 1`
/// [`exact_frame_x_axis`], the same with less work), and a coplanar
/// (collinear) cloud is triangulated in two (one) of its own coordinates.
pub fn delaunay_cells(coords: &[f64], dim: usize) -> Result<Cells, Error> {
    let frame = if dim == 1 {
        exact_frame_x_axis(coords)
    } else {
        exact_frame(coords)
    };
    delaunay_in_frame(coords, frame)
}

fn delaunay_in_frame(coords: &[f64], frame: super::frame::ExactFrame) -> Result<Cells, Error> {
    let n = coords.len() / 4;
    let mut out = Cells {
        rank: frame.rank,
        ..Cells::default()
    };
    if frame.rank == 0 {
        // Every point equal: the first survives.
        out.best = 0;
        out.hidden = memory_phase::capacity_repeat!(true, n, (n) as u64);
        out.hidden[0] = false;
        return Ok(out);
    }
    out.hidden = memory_phase::capacity_repeat!(false, n, (n) as u64);
    match frame.rank {
        3 => {
            let rt = regular_triangulation_3d(
                coords,
                Options3 {
                    require_non_negative_weights: true,
                    deterministic_order: true,
                },
            )?;
            if rt.tets.is_empty() {
                // Unreachable for full-rank input; TooLarge becomes an Error in JavaScript.
                return Err(Error::TooLarge(
                    "delaunay_cech: full-rank input produced no tetrahedra (unexpected)".into(),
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
                    deterministic_order: true,
                },
            )?;
            if rt.tris.is_empty() {
                return Err(Error::TooLarge(
                    "delaunay_cech: planar input produced no triangles (unexpected)".into(),
                ));
            }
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
            // The points in line order; repeated positions keep the first.
            // The order is (key of t, index). A stable sort of the keys of the points in index order
            // (radix_sort_by_key) gives exactly that order: equal keys keep
            // increasing indices.
            let t: Vec<f64> =
                memory_phase::capacity_collect!((0..n).map(|i| coords[4 * i + frame.axes[0]]));
            let mut keys: Vec<u64> =
                memory_phase::capacity_collect!(t.iter().map(|&x| sort_key(x)));
            let mut line: Vec<u32> = memory_phase::capacity_collect!(0..n as u32);
            radix_sort_by_key(&mut keys, &mut line);
            memory_phase::capacity_reserve!(out.cells, 2 * n, 2u64 * (n) as u64, reserve);
            let mut previous: Option<u32> = None;
            for k in 0..n {
                let i = line[k];
                if k > 0 && t[i as usize] == t[line[k - 1] as usize] {
                    out.hidden[i as usize] = true;
                    continue;
                }
                if let Some(p) = previous {
                    out.cells.push(p);
                    out.cells.push(i);
                }
                previous = Some(i);
            }
        }
    }
    Ok(out)
}

/// The whole Delaunay–Čech filtration of `points` (flat, `dim` coordinates
/// per point, `dim` from 1 to 3).
pub fn delaunay_cech_filtration(
    points: &[f64],
    dim: usize,
) -> Result<DelaunayCechFiltration, Error> {
    let bad = |m: &str| Err(Error::InvalidInput(m.into()));
    if !(1..=3).contains(&dim) {
        return bad("delaunay_cech: dim must be 1, 2 or 3");
    }
    if points.len() % dim != 0 {
        return bad("delaunay_cech: points length must be a multiple of dim");
    }
    if points.is_empty() {
        return bad("delaunay_cech: need at least one point");
    }
    if points.iter().any(|x| !x.is_finite()) {
        return bad("delaunay_cech: coordinates must be finite");
    }
    let n = points.len() / dim;
    let mut coords = memory_phase::capacity_repeat!(0.0f64, 4 * n, 4u64 * (n) as u64);
    for i in 0..n {
        coords[4 * i..4 * i + dim].copy_from_slice(&points[i * dim..(i + 1) * dim]);
    }

    let mut out = DelaunayCechFiltration::default();
    let mut cells = delaunay_cells(&coords, dim)?;
    out.merged_points = cells.hidden.iter().filter(|&&h| h).count();
    let f = &mut out.filtration;
    if cells.rank == 0 {
        f.dimension = 0;
        f.simplices[0] = vec![cells.best];
        f.values[0] = vec![0.0];
        return Ok(out);
    }
    faces_from_cells(n, &mut cells, f).and_then(|()| value_faces(points, dim, out))
}

fn value_faces(
    points: &[f64],
    dim: usize,
    mut out: DelaunayCechFiltration,
) -> Result<DelaunayCechFiltration, Error> {
    let f = &mut out.filtration;
    let top = f.dimension as usize;

    // Values by the full Čech builder's rule, dimension by dimension.
    f.values[0] = memory_phase::capacity_repeat!(0.0, f.count(0), (f.count(0)) as u64);
    for d in 1..=top {
        f.values[d] = memory_phase::capacity_repeat!(0.0, f.count(d), (f.count(d)) as u64);
    }
    {
        let (_, values) = f.values.split_at_mut(1);
        let mut levels: Vec<BallLevel<'_>> = memory_phase::capacity_collect!(values[..top]
            .iter_mut()
            .enumerate()
            .map(|(k, v)| BallLevel {
                simplices: &f.simplices[k + 1],
                facets: if k == 0 { &[] } else { &f.facets[k + 1] },
                values: v,
            }));
        // The indices and lengths are valid by construction. A nonzero
        // radius can still round to zero or infinity on this input.
        ball_values(points, dim, &mut levels)?;
    }

    // The ascending monotonicity sweep (no value is NaN: see above).
    for d in 1..=top {
        let m = d + 1;
        let (lower, rest) = f.values.split_at_mut(d);
        let lower = &lower[d - 1];
        let value = &mut rest[0];
        let facets = &f.facets[d];
        for i in 0..value.len() {
            let mut v = value[i];
            for skip in 0..m {
                v = cpp_max(v, lower[facets[i * m + skip] as usize]);
            }
            if v != value[i] {
                value[i] = v;
                out.repairs += 1;
            }
        }
    }
    Ok(out)
}

/// The checks of the cutoff and the dimension cap (`validate_cutoff`).
pub fn validate_cutoff(max_radius: f64, max_simplex_dimension: i32) -> Result<(), Error> {
    if !(max_radius > 0.0) {
        return Err(Error::InvalidInput(
            "delaunay_cech: max_radius must be positive".into(),
        ));
    }
    if max_simplex_dimension < 0 {
        return Err(Error::InvalidInput(
            "delaunay_cech: max_simplex_dimension must be non-negative".into(),
        ));
    }
    Ok(())
}

#[cfg(test)]
mod frame_contracts {
    use super::super::{frame::ExactFrame, weighted::alpha_cells};
    use super::*;
    #[test]
    fn an_overstated_rank_cannot_produce_the_required_top_cells() {
        let line = [
            0., 0., 0., 0., 1., 0., 0., 0., 2., 0., 0., 0., 3., 0., 0., 0.,
        ];
        assert_eq!(exact_frame(&line).rank, 1);
        for (rank, why) in [
            (2, "planar input produced no triangles"),
            (3, "full-rank input produced no tetrahedra"),
        ] {
            let frame = ExactFrame { rank, axes: [0, 1] };
            assert_eq!(
                delaunay_in_frame(&line, frame).err(),
                Some(Error::TooLarge(format!(
                    "delaunay_cech: {why} (unexpected)"
                )))
            );
        }
    }
    #[test]
    fn scaling_would_erase_a_nonzero_coordinate() {
        let tiny = f64::from_bits(1);
        let sites = [
            [0., 0., 0., 0.],
            [2., 0., 0., 0.],
            [0., tiny, 0., 0.],
            [0., 0., 1., 0.],
        ];
        for dim in [2, 3] {
            let rows = &sites[..=dim];
            let pts: Vec<_> = rows.iter().flat_map(|v| v[..dim].iter().copied()).collect();
            assert_eq!(exact_frame(rows.as_flattened()).rank, dim as u32);
            let error=Error::InvalidInput(format!("regular_triangulation_{dim}d: input outside the range of the exact predicates: scaling the coordinates into the range of the predicates would round them (their lowest bits lie more than 2^1074 below the scale the weights allow, or weights with bits below 2^-1074 times the squared scale)"));
            assert_eq!(delaunay_cech_filtration(&pts, dim).unwrap_err(), error);
            assert_eq!(alpha_cells(rows.as_flattened()).err(), Some(error));
        }
    }
}

#[test]
fn invalid_edge_radii_propagate_through_delaunay_cells() {
    use crate::geometry::{VALUE_OVERFLOW, VALUE_UNDERFLOW};
    let m = f64::MAX;
    // The half length of one subnormal step rounds to zero. The
    // half diagonal between these opposite corners exceeds MAX.
    for (pts, d, reason) in [
        (vec![0., f64::from_bits(1)], 1, VALUE_UNDERFLOW),
        (vec![-m, -m, m, m], 2, VALUE_OVERFLOW),
    ] {
        assert_eq!(
            delaunay_cech_filtration(&pts, d).unwrap_err(),
            Error::InvalidInput(reason.into())
        );
    }
}
