//! The vineyard of a moving point cloud: one flag complex for every frame,
//! valued at each frame by the Rips value of its simplices there.

use super::{check_rep_request, invalid, simplicial_vineyard, RepresentativesRequest, Vineyard};
use crate::complex::{too_many, Complex, MAX_SIMPLICES};
use crate::persistence::validate_coefficient_field;
use crate::rips::graph::{euclidean, grid_pairs, point};
use crate::Error;

/// The result of [`rips_vineyard`]: the complex the vines live on and the
/// vines.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct RipsVineyard {
    /// Vertex ids (point indices) per simplex, increasing within a simplex.
    pub vertices: Vec<i32>,
    /// CSR offsets: simplex `k` owns `vertices[offsets[k]..offsets[k + 1]]`.
    pub offsets: Vec<u32>,
    /// The value of each simplex at time 0 (its longest edge in the first
    /// cloud), non-decreasing: the complex is in the documented order of a
    /// [`Complex`].
    pub values: Vec<f64>,
    /// The vines; their cells index the simplices above.
    pub vines: Vineyard,
}

/// The vineyard of the Rips filtrations of `clouds` (each row-major, `dim`
/// coordinates per point, the same points in the same order in every
/// cloud), homology up to dimension `max_dim`.
///
/// The complex holds every simplex of up to `max_dim + 1` dimensions whose
/// edges are each at most `threshold` long in at least one cloud (the flag
/// complex of the union of the clouds' Rips graphs; every simplex when
/// `threshold` is infinite). At frame `m` a simplex is valued by its longest
/// edge in `clouds[m]` (GUDHI's Euclidean distance, as
/// [`Complex::flag_from_points`]), and between two frames every value moves
/// on a straight line (the homotopy of [`super::vineyard`]: values, not
/// points, are interpolated).
///
/// Below `threshold` the filtration at each frame, and at each time between
/// two frames, is the Rips filtration cut at `threshold`: every simplex of
/// value at most `threshold` there is in the complex at its own value. So a
/// vine's point with a death below `threshold` is exact, and a death at or
/// above it says only that the class persists until `threshold` at least.
/// With an infinite `threshold` every vine is exact.
///
/// The vines of dimension above `max_dim` are left out.
///
/// Refused: a `coeff` that is not a prime in `[2, 2^31 - 1]` (checked first),
/// no cloud, clouds of different sizes, a coordinate that is not finite, a
/// negative or NaN `threshold`, `max_dim` of `usize::MAX`, a requested
/// representative time outside `[0, clouds.len() - 1]`, a complex of more
/// than [`MAX_SIMPLICES`] simplices.
pub fn rips_vineyard(
    clouds: &[&[f64]],
    dim: usize,
    threshold: f64,
    max_dim: usize,
    min_persistence: f64,
    coeff: i32,
    representatives: Option<RepresentativesRequest<'_>>,
) -> Result<RipsVineyard, Error> {
    validate_coefficient_field(coeff)?;
    let Some(first) = clouds.first() else {
        return Err(invalid("at least one point cloud is required".into()));
    };
    check_rep_request(representatives, (clouds.len() - 1) as f64)?;
    if dim == 0 {
        return Err(invalid("dimension must be positive".into()));
    }
    if threshold.is_nan() || threshold < 0.0 {
        return Err(invalid(format!(
            "threshold must be non-negative or +infinity, got {threshold}"
        )));
    }
    if first.is_empty() || first.len() % dim != 0 {
        return Err(invalid(format!(
            "cloud 0 has {} coordinates, not a positive multiple of dimension {dim}",
            first.len()
        )));
    }
    for (m, c) in clouds.iter().enumerate() {
        if c.len() != first.len() {
            return Err(invalid(format!(
                "cloud {m} has {} coordinates, cloud 0 has {}",
                c.len(),
                first.len()
            )));
        }
        if let Some(i) = c.iter().position(|x| !x.is_finite()) {
            return Err(invalid(format!(
                "cloud {m}: coordinate {i} is not finite ({})",
                c[i]
            )));
        }
    }
    let mut complex = flag_complex(clouds, dim, threshold, max_dim, MAX_SIMPLICES)?;
    let length = |c: &[f64], v: usize, u: usize| euclidean(point(c, dim, v), point(c, dim, u));
    complex.prepare(true, false)?;
    let (vertices, offsets, values) = (
        complex.vertices().to_vec(),
        complex.offsets().to_vec(),
        complex.values().to_vec(),
    );
    drop(complex);

    // Every later frame's values: the longest edge of each simplex there.
    let count = values.len();
    let mut later: Vec<Vec<f64>> = Vec::with_capacity(clouds.len() - 1);
    for c in &clouds[1..] {
        let mut f = Vec::with_capacity(count);
        for k in 0..count {
            let row = &vertices[offsets[k] as usize..offsets[k + 1] as usize];
            let mut worst = 0.0f64;
            for (i, &a) in row.iter().enumerate() {
                for &b in &row[i + 1..] {
                    // Rows are increasing: `a` is the smaller index.
                    let d = length(c, a as usize, b as usize);
                    if d > worst {
                        worst = d;
                    }
                }
            }
            f.push(worst);
        }
        later.push(f);
    }
    let mut frames: Vec<&[f64]> = Vec::with_capacity(clouds.len());
    frames.push(&values);
    frames.extend(later.iter().map(Vec::as_slice));
    // Intersect requested representative dimensions with 0..=max_dim so vines
    // above max_dim (truncated below) never get representatives.
    let capped_dims: Vec<u32>;
    let capped_reps = match representatives {
        None => None,
        Some(req) => {
            capped_dims = match req.dims {
                None => (0..=max_dim.min(u32::MAX as usize) as u32).collect(),
                Some(ds) => ds
                    .iter()
                    .copied()
                    .filter(|&d| (d as usize) <= max_dim)
                    .collect(),
            };
            Some(RepresentativesRequest {
                times: req.times,
                dims: Some(&capped_dims),
            })
        }
    };
    let mut vines = simplicial_vineyard(
        &vertices,
        &offsets,
        &frames,
        min_persistence,
        coeff,
        capped_reps,
    )?;
    drop(later);

    // The vines come by dimension: cut those above `max_dim`.
    if let Some(v) = vines.dims.iter().position(|&d| d as usize > max_dim) {
        let breakpoints = vines.offsets[v] as usize;
        vines.dims.truncate(v);
        vines.offsets.truncate(v + 1);
        vines.times.truncate(breakpoints);
        vines.births.truncate(breakpoints);
        vines.deaths.truncate(breakpoints);
        vines.birth_cells.truncate(breakpoints);
        vines.death_cells.truncate(breakpoints);
    }
    Ok(RipsVineyard {
        vertices,
        offsets,
        values,
        vines,
    })
}

/// Bound both the vertices and edge working set before constructing cliques.
/// The complex builder independently enforces the total simplex limit.
fn flag_complex(
    clouds: &[&[f64]],
    dim: usize,
    threshold: f64,
    max_dim: usize,
    limit: usize,
) -> Result<Complex, Error> {
    let first = clouds[0];
    let n = first.len() / dim;
    if n > limit {
        return Err(too_many("the Rips complex", n));
    }
    let Some(top) = max_dim.checked_add(1) else {
        return Err(invalid(format!("max_dim {max_dim} is too large")));
    };

    // The edges: every pair at most `threshold` apart in some cloud, valued
    // by its length in the first (the smaller index is GUDHI's first
    // operand).
    let length = |c: &[f64], v: usize, u: usize| euclidean(point(c, dim, v), point(c, dim, u));
    let mut edges: Vec<(u32, u32, f64)> = Vec::new();
    if n > 1 {
        if threshold == f64::INFINITY {
            // In u64: n * (n - 1) overflows a 32-bit usize from n = 65537.
            let pairs = n as u64 * (n as u64 - 1) / 2;
            if pairs > limit as u64 {
                return Err(too_many(
                    "the Rips complex",
                    usize::try_from(pairs + n as u64).unwrap_or(usize::MAX),
                ));
            }
            for u in 1..n {
                for v in 0..u {
                    edges.push((u as u32, v as u32, length(first, v, u)));
                }
            }
        } else {
            // Pairs (u, v), v < u, as u * n + v; sorted and deduplicated.
            let mut pairs: Vec<u64> = Vec::new();
            for c in clouds {
                let overflow = core::cell::Cell::new(false);
                {
                    let mut push = |u: usize, v: usize| {
                        if overflow.get() {
                            return;
                        }
                        if length(c, v, u) <= threshold {
                            if pairs.len() >= 2 * limit {
                                overflow.set(true);
                            } else {
                                pairs.push(u as u64 * n as u64 + v as u64);
                            }
                        }
                    };
                    if !grid_pairs(c, dim, n, threshold, &mut push) {
                        'all: for u in 1..n {
                            for v in 0..u {
                                push(u, v);
                            }
                            if overflow.get() {
                                break 'all;
                            }
                        }
                    }
                }
                if overflow.get() {
                    return Err(too_many("the Rips complex", limit + n));
                }
                pairs.sort_unstable();
                pairs.dedup();
            }
            if pairs.len() > limit {
                return Err(too_many("the Rips complex", pairs.len() + n));
            }
            for p in pairs {
                let (u, v) = ((p / n as u64) as usize, (p % n as u64) as usize);
                edges.push((u as u32, v as u32, length(first, v, u)));
            }
        }
    }
    Complex::flag_from_edges(n, &edges, top)
}
#[cfg(test)]
mod edge_contracts {
    use super::*;
    #[test]
    fn counted_pairs_before_and_after_deduplication() {
        let c = [0.; 6];
        // Six coincident vertices produce fifteen pairs. The double-size
        // working set overflows on pair 13 and two callbacks follow it.
        for (limit, reported) in [(5, 6), (6, 12), (14, 21)] {
            assert_eq!(
                flag_complex(&[&c], 1, 0., 1, limit).err().unwrap(),
                too_many("the Rips complex", reported)
            );
        }
        // The second cloud may exactly fill the working set with duplicates.
        let complex = flag_complex(&[&c, &c], 1, 0., 1, 15).unwrap();
        // The flag complex through dimension two also has C(6, 3) triangles.
        assert_eq!(complex.len(), 6 + 15 + 20);
    }
}
