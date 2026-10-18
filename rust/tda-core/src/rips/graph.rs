//! The filtered 1-skeleton: edges sorted by length, then by colex index.
//!
//! Distances are computed exactly like GUDHI's `Euclidean_distance` (and the
//! engine's C++ `euclidean_distance`): `diff = a - b; sum += diff * diff` in
//! coordinate order starting from `0.0`, then `sqrt`. Rust never contracts
//! `a * b + c` into a fused multiply-add, so the doubles are identical to the
//! wasm build of the GUDHI path.

use crate::complex::{alloc, with_capacity};
use crate::sort::f64_key;
use crate::sort::try_radix_sort;
use crate::Error;

/// Edges of a flag filtration, by rank: `d` is non-decreasing, ties are in
/// increasing colex order (`u` then `v`), `u > v`.
#[derive(Clone, Debug, Default)]
pub(crate) struct Edges {
    pub n: usize,
    pub u: Vec<u32>,
    pub v: Vec<u32>,
    pub d: Vec<f64>,
}

impl Edges {
    pub fn len(&self) -> usize {
        self.d.len()
    }
}

/// GUDHI's Euclidean distance. `a` is the point with the smaller index.
#[inline]
pub(crate) fn euclidean(a: &[f64], b: &[f64]) -> f64 {
    let mut sum = 0.0f64;
    for (x, y) in a.iter().zip(b) {
        let diff = x - y;
        sum += diff * diff;
    }
    sum.sqrt()
}

pub(crate) fn point(points: &[f64], dim: usize, i: usize) -> &[f64] {
    &points[i * dim..(i + 1) * dim]
}

/// Lower bound on the enclosing radius: `max_i max_j d(i, j) >= extent / 2`
/// along every axis, hence `min_i max_j d(i, j) >= max_axis_extent / 2`.
fn enclosing_radius_lower_bound(points: &[f64], dim: usize, n: usize) -> f64 {
    let mut best = 0.0f64;
    for k in 0..dim {
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for i in 0..n {
            let x = points[i * dim + k];
            lo = lo.min(x);
            hi = hi.max(x);
        }
        best = best.max((hi - lo) / 2.0);
    }
    // `(hi - lo) / 2` is rounded; stay strictly below the true bound.
    best * (1.0 - 1e-12)
}

/// `min_i max_j d(i, j)`: past this value every Rips complex is a cone.
/// Rows are abandoned as soon as they exceed the best row found so far; a
/// few extreme points are probed first so that most rows are abandoned
/// after a handful of distances.
fn try_enclosing_radius_points(points: &[f64], dim: usize, n: usize) -> Result<f64, Error> {
    if n < 2 {
        return Ok(0.0);
    }
    let dist = |i: usize, j: usize| {
        let (a, b) = if i < j { (i, j) } else { (j, i) };
        euclidean(point(points, dim, a), point(points, dim, b))
    };
    // Probes: the extreme points along every axis.
    let mut probes: Vec<usize> = with_capacity(dim.saturating_mul(2))?;
    for k in 0..dim {
        let (mut lo, mut hi) = (0usize, 0usize);
        for i in 1..n {
            if points[i * dim + k] < points[lo * dim + k] {
                lo = i;
            }
            if points[i * dim + k] > points[hi * dim + k] {
                hi = i;
            }
        }
        probes.push(lo);
        probes.push(hi);
    }
    probes.sort_unstable();
    probes.dedup();
    // Start from the point nearest the bounding-box centre.
    let mut centre = alloc(dim, 0.0f64)?;
    for (k, c) in centre.iter_mut().enumerate() {
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for i in 0..n {
            let x = points[i * dim + k];
            lo = lo.min(x);
            hi = hi.max(x);
        }
        *c = lo + (hi - lo) / 2.0;
    }
    let mut start = 0usize;
    let mut start_d = f64::INFINITY;
    for i in 0..n {
        let d = euclidean(point(points, dim, i), &centre);
        if d < start_d {
            start_d = d;
            start = i;
        }
    }
    let mut best = (0..n)
        .filter(|&j| j != start)
        .map(|j| dist(start, j))
        .fold(0.0f64, f64::max);
    'rows: for i in 0..n {
        if i == start {
            continue;
        }
        let mut m = 0.0f64;
        for &p in &probes {
            if p != i {
                m = m.max(dist(i, p));
                if m >= best {
                    continue 'rows;
                }
            }
        }
        for j in 0..n {
            if j != i {
                m = m.max(dist(i, j));
                if m >= best {
                    continue 'rows;
                }
            }
        }
        best = m;
    }
    Ok(best)
}

fn finish(n: usize, mut keys: Vec<u64>, mut packed: Vec<u64>) -> Result<Edges, Error> {
    try_radix_sort(&mut keys, &mut packed)?;
    let m = keys.len();
    let mut e = Edges {
        n,
        u: with_capacity(m)?,
        v: with_capacity(m)?,
        d: with_capacity(m)?,
    };
    for (&k, &p) in keys.iter().zip(&packed) {
        // Keys of non-negative doubles are `bits | 1 << 63`.
        e.d.push(f64::from_bits(k & !(1u64 << 63)));
        e.u.push((p >> 32) as u32);
        e.v.push(p as u32);
    }
    Ok(e)
}

/// Validates a point cloud and returns the number of points.
pub(crate) fn check_points(points: &[f64], dim: usize) -> Result<usize, Error> {
    if dim == 0 {
        return Err(Error::InvalidInput("dimension must be positive".into()));
    }
    if points.is_empty() || points.len() % dim != 0 {
        return Err(Error::InvalidInput(format!(
            "points length {} is not a positive multiple of dimension {dim}",
            points.len()
        )));
    }
    if let Some(i) = points.iter().position(|x| !x.is_finite()) {
        return Err(Error::InvalidInput(format!(
            "coordinate {i} is not finite ({})",
            points[i]
        )));
    }
    let n = points.len() / dim;
    if n > u32::MAX as usize / 2 {
        return Err(Error::TooLarge(format!("{n} points")));
    }
    Ok(n)
}

/// Builds the edges of length `<= threshold` (or `<= enclosing radius` when
/// that is smaller). Returns the edges and the cutoff actually used.
pub(crate) fn try_edges_from_points(
    points: &[f64],
    dim: usize,
    threshold: f64,
) -> Result<(Edges, f64), Error> {
    let n = points.len() / dim;
    let cutoff = if threshold < enclosing_radius_lower_bound(points, dim, n) {
        threshold
    } else {
        threshold.min(try_enclosing_radius_points(points, dim, n)?)
    };
    let mut keys = Vec::new();
    let mut packed = Vec::new();
    let mut failure = None;
    let mut push = |u: usize, v: usize| -> bool {
        // v < u: the point with the smaller index is GUDHI's first operand.
        let d = euclidean(point(points, dim, v), point(points, dim, u));
        if d <= cutoff {
            let result = crate::memory::push_named(&mut keys, f64_key(d), "rips-edge-lengths")
                .and_then(|()| {
                    crate::memory::push_named(
                        &mut packed,
                        ((u as u64) << 32) | v as u64,
                        "rips-edge-indices",
                    )
                });
            if let Err(e) = result {
                failure = Some(e);
                return false;
            }
        }
        true
    };
    if !grid_pairs(points, dim, n, cutoff, &mut push)? {
        'all: for u in 1..n {
            for v in 0..u {
                if !push(u, v) {
                    break 'all;
                }
            }
        }
    }
    if let Some(e) = failure {
        return Err(e);
    }
    Ok((finish(n, keys, packed)?, cutoff))
}

/// Calls `f(u, v)` (`v < u`) for every pair of points in the same or
/// adjacent cells of a uniform grid with cells no smaller than `cutoff`, a
/// superset of the pairs within `cutoff` (the caller still tests the exact
/// distance). Cells are `cutoff * (1 + 1e-9)` or coarser, so a pair within
/// `cutoff` differs by at most one cell per axis despite rounding in the
/// cell computation. Returns false (and does nothing) when a grid would not
/// help: more than 3 dimensions, or fewer than 3 cells along every axis.
pub(crate) fn grid_pairs(
    points: &[f64],
    dim: usize,
    n: usize,
    cutoff: f64,
    f: &mut impl FnMut(usize, usize) -> bool,
) -> Result<bool, Error> {
    if dim > 3 || n < 64 || !cutoff.is_finite() || cutoff <= 0.0 {
        return Ok(false);
    }
    let mut lo = [0.0f64; 3];
    let mut ext = [0.0f64; 3];
    for k in 0..dim {
        let (mut a, mut b) = (f64::INFINITY, f64::NEG_INFINITY);
        for i in 0..n {
            let x = points[i * dim + k];
            a = a.min(x);
            b = b.max(x);
        }
        lo[k] = a;
        ext[k] = b - a;
    }
    // At most ~4n cells: coarsen if the cutoff is tiny.
    let max_ext = ext[..dim].iter().copied().fold(0.0, f64::max);
    let per_axis = musl_math::pow((4 * n) as f64, 1.0 / dim as f64)
        .ceil()
        .max(1.0);
    let cell = (cutoff * (1.0 + 1e-9)).max(max_ext / per_axis);
    let mut nc = [1usize; 3];
    for k in 0..dim {
        nc[k] = (ext[k] / cell) as usize + 1;
    }
    if nc[..dim].iter().all(|&c| c < 3) {
        return Ok(false);
    }
    let cell_of = |i: usize| {
        let mut c = [0usize; 3];
        for k in 0..dim {
            c[k] = (((points[i * dim + k] - lo[k]) / cell) as usize).min(nc[k] - 1);
        }
        c
    };
    let lin = |c: [usize; 3]| (c[2] * nc[1] + c[1]) * nc[0] + c[0];
    let ncells = nc[0] * nc[1] * nc[2];
    // Counting sort of the points by cell.
    let mut start = alloc(ncells + 1, 0u32)?;
    let mut cells = with_capacity(n)?;
    cells.extend((0..n).map(cell_of));
    for c in &cells {
        start[lin(*c) + 1] += 1;
    }
    for i in 0..ncells {
        start[i + 1] += start[i];
    }
    let mut fill = with_capacity(start.len())?;
    fill.extend_from_slice(&start);
    let mut members = alloc(n, 0u32)?;
    for (i, c) in cells.iter().enumerate() {
        let l = lin(*c);
        members[fill[l] as usize] = i as u32;
        fill[l] += 1;
    }
    let range = |k: usize, c: usize| {
        if k < dim {
            (c.saturating_sub(1), (c + 1).min(nc[k] - 1))
        } else {
            (0, 0)
        }
    };
    for (u, &c) in cells.iter().enumerate() {
        let (x0, x1) = range(0, c[0]);
        let (y0, y1) = range(1, c[1]);
        let (z0, z1) = range(2, c[2]);
        for z in z0..=z1 {
            for y in y0..=y1 {
                for x in x0..=x1 {
                    let l = lin([x, y, z]);
                    for &v in &members[start[l] as usize..start[l + 1] as usize] {
                        if (v as usize) < u && !f(u, v as usize) {
                            return Ok(true);
                        }
                    }
                }
            }
        }
    }
    Ok(true)
}

/// Validates a dense `n x n` distance matrix. Only the strict lower triangle
/// (`matrix[i * n + j]`, `i > j`) is read, as GUDHI's `Rips_complex` does.
/// Entries must be non-negative; `+inf` means "no edge".
pub(crate) fn check_matrix(matrix: &[f64], n: usize) -> Result<(), Error> {
    if n == 0 {
        return Err(Error::InvalidInput("need at least one point".into()));
    }
    if n > u32::MAX as usize / 2 || n.checked_mul(n).is_none() {
        return Err(Error::TooLarge(format!("{n} points")));
    }
    if matrix.len() != n * n {
        return Err(Error::InvalidInput(format!(
            "distance matrix has {} entries, expected {n}^2",
            matrix.len()
        )));
    }
    for i in 1..n {
        for j in 0..i {
            let x = matrix[i * n + j];
            if x.is_nan() || x < 0.0 {
                return Err(Error::InvalidInput(format!(
                    "distance ({i}, {j}) must be non-negative, got {x}"
                )));
            }
        }
    }
    Ok(())
}

/// Edges from the lower triangle of a distance matrix, cut at
/// `min(threshold, enclosing radius)`. `+inf` entries are not edges.
pub(crate) fn try_edges_from_matrix(
    matrix: &[f64],
    n: usize,
    threshold: f64,
) -> Result<(Edges, f64), Error> {
    // Enclosing radius over the lower triangle; an absent (+inf) edge makes
    // its row's maximum infinite, as it should (no cone through that row).
    let mut row_max = alloc(n, 0.0f64)?;
    for i in 1..n {
        for j in 0..i {
            let x = matrix[i * n + j];
            row_max[i] = row_max[i].max(x);
            row_max[j] = row_max[j].max(x);
        }
    }
    let radius = row_max.iter().copied().fold(f64::INFINITY, f64::min);
    let cutoff = threshold.min(radius);
    let mut keys = Vec::new();
    let mut packed = Vec::new();
    for u in 1..n {
        for v in 0..u {
            let d = matrix[u * n + v];
            if d <= cutoff && d.is_finite() {
                crate::memory::push(&mut keys, f64_key(d))?;
                crate::memory::push(&mut packed, ((u as u64) << 32) | v as u64)?;
            }
        }
    }
    Ok((finish(n, keys, packed)?, cutoff))
}

#[cfg(test)]
pub(crate) fn edges_from_points(p: &[f64], d: usize, t: f64) -> (Edges, f64) {
    try_edges_from_points(p, d, t).unwrap()
}
#[cfg(test)]
fn enclosing_radius_points(p: &[f64], d: usize, n: usize) -> f64 {
    try_enclosing_radius_points(p, d, n).unwrap()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn enclosing_radius_matches_definition() {
        let mut s = 99u64;
        let mut next = || {
            s = s
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (s >> 11) as f64 / (1u64 << 53) as f64
        };
        for &(n, dim) in &[(2usize, 1usize), (5, 2), (50, 2), (80, 3), (40, 5)] {
            let pts: Vec<f64> = (0..n * dim).map(|_| next()).collect();
            let mut want = f64::INFINITY;
            for i in 0..n {
                let mut m = 0.0f64;
                for j in 0..n {
                    if i != j {
                        let (a, b) = if i < j { (i, j) } else { (j, i) };
                        m = m.max(euclidean(point(&pts, dim, a), point(&pts, dim, b)));
                    }
                }
                want = want.min(m);
            }
            assert_eq!(enclosing_radius_points(&pts, dim, n), want);
            assert!(enclosing_radius_lower_bound(&pts, dim, n) <= want);
        }
    }
}
