//! Flag complexes by clique enumeration over a sorted neighbour graph.
//!
//! The graph and the blocks number the vertices backwards (vertex `p` of `n`
//! is ordinal `n - 1 - p`; see `mod.rs`), so that a row of decreasing
//! ordinals is the increasing vertex list; below, "vertex" is an ordinal.
//!
//! The graph keeps, for every vertex `u`, its neighbours `v < u` in
//! increasing order with the edge value. Cliques are enumerated by their
//! largest vertex `u` (increasing), then by their next largest vertex
//! (increasing), and so on: a clique `{u > v1 > ... > vd}` extends
//! `{u > v1 > ... > v(d-1)}` by a common lower neighbour `vd < v(d-1)`. The
//! candidates of the next level are the candidates below `vd` that are also
//! neighbours of `vd` (one merge of two sorted lists), each carrying the
//! largest edge from it to the clique so far. Every simplex is emitted once,
//! and the simplices of each dimension come out in colex order, which is the
//! order a [`Block`](super::Block) keeps.
//!
//! A simplex's value is the largest value of its edges (a vertex is at 0),
//! as GUDHI's `Simplex_tree::expansion` gives it on a Rips graph: the maximum
//! of doubles is exact, so the values are GUDHI's to the bit. The
//! enumeration works on the rank of each edge value among the distinct
//! values (equal values, equal ranks), which makes the final sort by value a
//! counting sort. A `-0` edge value is read as `+0` (the two are equal; only
//! a distance matrix can hold a `-0`).
//!
//! Size: before storing anything, a bound (per vertex, the number of subsets
//! of its lower neighbours of each size) is compared with
//! [`MAX_SIMPLICES`](super::MAX_SIMPLICES); when the bound is above it, the
//! cliques are counted first, and a complex above the limit is refused
//! without being built.

use super::{alloc, too_many, with_capacity, Block, Complex, Ids, MAX_DIMENSION, MAX_SIMPLICES};
use crate::rips::graph::{euclidean, grid_pairs, point};
use crate::Error;

/// Lower adjacency: `nbr[start[u]..start[u + 1]]` are the neighbours `v < u`
/// of `u` in increasing order, with the rank of the edge value in `table`.
struct LowerGraph {
    n: usize,
    start: Vec<u32>,
    nbr: Vec<(u32, u32)>,
    /// The distinct values (edge values and 0, the vertices' value), increasing.
    table: Vec<f64>,
    /// Rank of 0 in `table`.
    zero: u32,
}

impl LowerGraph {
    #[inline(always)]
    fn lower(&self, u: u32) -> &[(u32, u32)] {
        &self.nbr[self.start[u as usize] as usize..self.start[u as usize + 1] as usize]
    }

    /// From edges `(u, v, value)` with `v < u`, in any order. A repeated edge
    /// keeps its smallest value (as a second `insert_simplex` would).
    fn from_edges(n: usize, edges: &[(u32, u32, f64)]) -> Result<Self, Error> {
        // Distinct values, -0 read as +0, with the vertices' 0.
        let mut table: Vec<f64> = with_capacity(edges.len() + 1)?;
        table.push(0.0);
        for &(_, _, w) in edges {
            table.push(if w == 0.0 { 0.0 } else { w });
        }
        table.sort_unstable_by(f64::total_cmp);
        table.dedup_by(|a, b| a.to_bits() == b.to_bits());
        let rank = |w: f64| -> u32 {
            let w = if w == 0.0 { 0.0 } else { w };
            table.partition_point(|&x| x < w) as u32
        };
        let zero = rank(0.0);
        let mut start = alloc(n + 1, 0u32)?;
        for &(u, _, _) in edges {
            start[u as usize + 1] += 1;
        }
        for u in 0..n {
            start[u + 1] += start[u];
        }
        let mut fill: Vec<u32> = start[..n].to_vec();
        let mut nbr = alloc(edges.len(), (0u32, 0u32))?;
        for &(u, v, w) in edges {
            let at = &mut fill[u as usize];
            nbr[*at as usize] = (v, rank(w));
            *at += 1;
        }
        let mut g = LowerGraph {
            n,
            start,
            nbr,
            table,
            zero,
        };
        g.sort_and_dedup();
        Ok(g)
    }

    /// Sorts every neighbour list (stable, so a repeated edge stays in input
    /// order) and keeps the smallest value of a repeated edge.
    fn sort_and_dedup(&mut self) {
        let mut out = 0usize;
        let mut new_start: Vec<u32> =
            memory_phase::capacity_vec!(self.n + 1, (self.n) as u64 + 1u64);
        new_start.push(0u32);
        for u in 0..self.n {
            let (a, b) = (self.start[u] as usize, self.start[u + 1] as usize);
            let seg = &mut self.nbr[a..b];
            if !seg.windows(2).all(|w| w[0].0 < w[1].0) {
                seg.sort_by_key(|&(v, _)| v);
            }
            let mut i = a;
            while i < b {
                let (v, mut w) = self.nbr[i];
                let mut j = i + 1;
                while j < b && self.nbr[j].0 == v {
                    if self.nbr[j].1 < w {
                        w = self.nbr[j].1;
                    }
                    j += 1;
                }
                self.nbr[out] = (v, w);
                out += 1;
                i = j;
            }
            new_start.push(out as u32);
        }
        self.nbr.truncate(out);
        self.start = new_start;
    }
}

/// Where the enumeration sends each simplex.
trait Sink {
    fn vertex(&mut self, u: u32) -> Result<(), Error>;
    fn simplex(&mut self, clique: &[u32], rank: u32) -> Result<(), Error>;
}

/// Counts simplices, stopping at the limit.
struct Counter {
    total: usize,
}

impl Sink for Counter {
    #[inline]
    fn vertex(&mut self, _u: u32) -> Result<(), Error> {
        self.bump()
    }
    #[inline]
    fn simplex(&mut self, _clique: &[u32], _rank: u32) -> Result<(), Error> {
        self.bump()
    }
}

impl Counter {
    #[inline]
    fn bump(&mut self) -> Result<(), Error> {
        self.total += 1;
        if self.total > MAX_SIMPLICES {
            return Err(too_many("the flag complex", self.total));
        }
        Ok(())
    }
}

/// Stores simplices block by block.
struct Builder {
    blocks: Vec<Block>,
    total: usize,
    zero: u32,
}

impl Sink for Builder {
    #[inline]
    fn vertex(&mut self, u: u32) -> Result<(), Error> {
        self.total += 1;
        let b = &mut self.blocks[0];
        // build has already reserved g.n slots for each of these
        // arrays. enumerate emits every vertex once.
        b.verts.push(u);
        b.ranks.push(self.zero);
        Ok(())
    }
    #[inline]
    fn simplex(&mut self, clique: &[u32], rank: u32) -> Result<(), Error> {
        self.total += 1;
        if self.total > MAX_SIMPLICES {
            return Err(too_many("the flag complex", self.total));
        }
        let b = &mut self.blocks[clique.len() - 1];
        if b.verts.len() + clique.len() > b.verts.capacity() {
            memory_phase::capacity_try_reserve!(
                b.verts,
                b.verts.len().max(1024),
                (b.verts.len().max(1024)) as u64,
                try_reserve
            )
            .map_err(|_| super::out_of_memory(b.verts.len()))?;
        }
        b.verts.extend_from_slice(clique);
        push(&mut b.ranks, rank)
    }
}

#[inline]
fn push<T>(v: &mut Vec<T>, x: T) -> Result<(), Error> {
    if v.len() == v.capacity() {
        memory_phase::capacity_try_reserve!(
            v,
            v.len().max(1024),
            (v.len().max(1024)) as u64,
            try_reserve
        )
        .map_err(|_| super::out_of_memory(v.len()))?;
    }
    v.push(x);
    Ok(())
}

/// The candidates of `cand` (increasing) that are also in `lower` (the lower
/// neighbours of the vertex just added), each with the larger of its two
/// edge ranks.
#[inline]
fn intersect(cand: &[(u32, u32)], lower: &[(u32, u32)], out: &mut Vec<(u32, u32)>) {
    let (mut i, mut j) = (0, 0);
    while i < cand.len() && j < lower.len() {
        let (a, b) = (cand[i].0, lower[j].0);
        if a < b {
            i += 1;
        } else if b < a {
            j += 1;
        } else {
            out.push((a, cand[i].1.max(lower[j].1)));
            i += 1;
            j += 1;
        }
    }
}

/// Extends `clique[..=depth]` (value rank `value`) by every candidate, emits
/// the new simplices, and recurses while the dimension stays `<= max_simplex_dim`.
#[allow(clippy::too_many_arguments)]
fn expand<S: Sink>(
    g: &LowerGraph,
    clique: &mut [u32; MAX_DIMENSION + 1],
    depth: usize,
    value: u32,
    cand: &[(u32, u32)],
    max_simplex_dim: usize,
    sink: &mut S,
    pool: &mut Vec<Vec<(u32, u32)>>,
) -> Result<(), Error> {
    let d = depth + 1;
    for (i, &(v, m)) in cand.iter().enumerate() {
        // An edge is at its own value; a larger simplex at the largest of its edges.
        let val = if depth == 0 { m } else { m.max(value) };
        clique[d] = v;
        sink.simplex(&clique[..=d], val)?;
        if d < max_simplex_dim && i > 0 {
            let mut next = pool.pop().unwrap_or_default();
            next.clear();
            intersect(&cand[..i], g.lower(v), &mut next);
            let r = if next.is_empty() {
                Ok(())
            } else {
                expand(g, clique, d, val, &next, max_simplex_dim, sink, pool)
            };
            pool.push(next);
            r?;
        }
    }
    Ok(())
}

fn enumerate<S: Sink>(g: &LowerGraph, max_simplex_dim: usize, sink: &mut S) -> Result<(), Error> {
    let mut clique = [0u32; MAX_DIMENSION + 1];
    let mut pool: Vec<Vec<(u32, u32)>> = Vec::new();
    for u in 0..g.n as u32 {
        sink.vertex(u)?;
        if max_simplex_dim == 0 {
            continue;
        }
        clique[0] = u;
        expand(
            g,
            &mut clique,
            0,
            0,
            g.lower(u),
            max_simplex_dim,
            sink,
            &mut pool,
        )?;
    }
    Ok(())
}

/// Upper bound on the number of simplices: per vertex, the subsets of its
/// lower neighbours of each size up to `max_simplex_dim`.
fn simplex_bound(g: &LowerGraph, max_simplex_dim: usize) -> usize {
    let mut total = 0usize;
    for u in 0..g.n as u32 {
        let k = g.lower(u).len();
        // sum_{j=0}^{max_simplex_dim} C(k, j), saturating
        let mut c = 1usize;
        let mut s = 1usize;
        for j in 1..=max_simplex_dim.min(k) {
            c = c.saturating_mul(k + 1 - j) / j;
            s = s.saturating_add(c);
            if s > MAX_SIMPLICES {
                return usize::MAX;
            }
        }
        total = total.saturating_add(s);
        if total > MAX_SIMPLICES {
            return usize::MAX;
        }
    }
    total
}

fn build(g: LowerGraph, max_simplex_dim: usize) -> Result<Complex, Error> {
    #[cfg(target_arch = "wasm32")]
    memory_phase::set(6);
    let max_simplex_dim = max_simplex_dim
        .min(MAX_DIMENSION)
        .min(g.n.saturating_sub(1));
    let mut counts: Option<usize> = None;
    if simplex_bound(&g, max_simplex_dim) > MAX_SIMPLICES {
        let mut c = Counter { total: 0 };
        enumerate(&g, max_simplex_dim, &mut c)?;
        counts = Some(c.total);
    }
    let mut blocks: Vec<Block> =
        memory_phase::capacity_collect!((0..=max_simplex_dim).map(|d| Block::new(d + 1)));
    blocks[0].verts = with_capacity(g.n)?;
    blocks[0].ranks = with_capacity(g.n)?;
    if counts.is_some() && max_simplex_dim >= 1 {
        // Exact sizes are not known per dimension; reserve the edges at least.
        let e = g.nbr.len();
        blocks[1].verts = with_capacity(2 * e)?;
        blocks[1].ranks = with_capacity(e)?;
    }
    let mut b = Builder {
        blocks,
        total: 0,
        zero: g.zero,
    };
    enumerate(&g, max_simplex_dim, &mut b)?;
    let mut blocks = b.blocks;
    // Drop empty top blocks (a cap above the largest clique).
    while blocks.len() > 1 && blocks.last().is_some_and(|b| b.len() == 0) {
        blocks.pop();
    }
    for blk in &mut blocks {
        blk.verts.shrink_to_fit();
        blk.ranks.shrink_to_fit();
        blk.index_first(g.n)?;
    }
    Ok(Complex::from_blocks(
        Ids::Reversed(g.n),
        Some(g.table),
        blocks,
    ))
}

fn check_threshold(threshold: f64) -> Result<(), Error> {
    if threshold.is_nan() || threshold < 0.0 {
        return Err(Error::InvalidInput(format!(
            "threshold must be non-negative or +infinity, got {threshold}"
        )));
    }
    Ok(())
}

fn check_rips_vertices(n: usize) -> Result<(), Error> {
    if n > MAX_SIMPLICES {
        return Err(too_many("the Rips complex", n));
    }
    Ok(())
}

fn check_matrix_shape(n: usize, entries: usize) -> Result<(), Error> {
    if n == 0 {
        return Err(Error::InvalidInput("need at least one point".into()));
    }
    if n.checked_mul(n) != Some(entries) {
        return Err(Error::InvalidInput(format!(
            "distance matrix has {entries} entries, expected {n}^2"
        )));
    }
    check_rips_vertices(n)
}

impl Complex {
    /// The Vietoris–Rips complex of a point cloud (`points` row-major, `dim`
    /// coordinates per point): every vertex at 0, every edge of length
    /// `<= threshold` at its length, every clique of up to `max_simplex_dim + 1`
    /// vertices at its largest edge, as GUDHI's `Rips_complex` +
    /// `create_complex(max_simplex_dim)` builds it. Distances are GUDHI's
    /// `Euclidean_distance`, bit for bit.
    pub fn flag_from_points(
        points: &[f64],
        dim: usize,
        threshold: f64,
        max_simplex_dim: usize,
    ) -> Result<Complex, Error> {
        check_threshold(threshold)?;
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
        check_rips_vertices(n)?;
        let mut edges: Vec<(u32, u32, f64)> = Vec::new();
        let overflow = core::cell::Cell::new(false);
        {
            let mut push = |u: usize, v: usize| {
                if overflow.get() {
                    return;
                }
                // v < u: the point with the smaller index is GUDHI's first operand.
                let d = euclidean(point(points, dim, v), point(points, dim, u));
                if d <= threshold {
                    if edges.len() >= MAX_SIMPLICES {
                        overflow.set(true);
                    } else {
                        // Ordinals: n - 1 - v > n - 1 - u.
                        edges.push(((n - 1 - v) as u32, (n - 1 - u) as u32, d));
                    }
                }
            };
            if max_simplex_dim >= 1 && !grid_pairs(points, dim, n, threshold, &mut push) {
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
            return Err(too_many("the Rips complex", MAX_SIMPLICES + n));
        }
        build(LowerGraph::from_edges(n, &edges)?, max_simplex_dim)
    }

    /// The Vietoris–Rips complex of a dense row-major `n x n` distance
    /// matrix. Only the strict lower triangle is read (`matrix[i * n + j]`,
    /// `i > j`), as GUDHI's `Rips_complex` reads it; an entry `<= threshold`
    /// is an edge at that value (`+inf` under a `+inf` threshold too, as in
    /// GUDHI). Entries must not be NaN or negative.
    pub fn flag_from_matrix(
        matrix: &[f64],
        n: usize,
        threshold: f64,
        max_simplex_dim: usize,
    ) -> Result<Complex, Error> {
        check_threshold(threshold)?;
        check_matrix_shape(n, matrix.len())?;
        let mut edges: Vec<(u32, u32, f64)> = Vec::new();
        for u in 1..n {
            for v in 0..u {
                let d = matrix[u * n + v];
                if d.is_nan() || d < 0.0 {
                    return Err(Error::InvalidInput(format!(
                        "distance ({u}, {v}) must be a non-negative number, got {d}"
                    )));
                }
                if max_simplex_dim >= 1 && d <= threshold {
                    if edges.len() >= MAX_SIMPLICES {
                        return Err(too_many("the Rips complex", edges.len() + n));
                    }
                    edges.push(((n - 1 - v) as u32, (n - 1 - u) as u32, d));
                }
            }
        }
        build(LowerGraph::from_edges(n, &edges)?, max_simplex_dim)
    }

    /// The flag complex of `n` vertices (at 0) and the given edges
    /// `(u, v, value)` (`u != v`, `value >= 0`, not NaN; a repeated edge
    /// keeps its smallest value), up to dimension `max_simplex_dim`.
    pub fn flag_from_edges(
        n: usize,
        edges: &[(u32, u32, f64)],
        max_simplex_dim: usize,
    ) -> Result<Complex, Error> {
        if n > MAX_SIMPLICES || edges.len() > MAX_SIMPLICES {
            return Err(too_many("the flag complex", n.saturating_add(edges.len())));
        }
        let mut lower = with_capacity(if max_simplex_dim >= 1 { edges.len() } else { 0 })?;
        for (k, &(a, b, w)) in edges.iter().enumerate() {
            if a as usize >= n || b as usize >= n || a == b {
                return Err(Error::InvalidInput(format!(
                    "edge {k} ({a}, {b}) is not a pair of distinct vertices below {n}"
                )));
            }
            if w.is_nan() || w < 0.0 {
                return Err(Error::InvalidInput(format!(
                    "edge {k} ({a}, {b}) has value {w}; edge values must be non-negative numbers"
                )));
            }
            if max_simplex_dim >= 1 {
                // Ordinals: n - 1 - min(a, b) > n - 1 - max(a, b).
                let (hi, lo) = (a.max(b), a.min(b));
                lower.push(((n - 1) as u32 - lo, (n - 1) as u32 - hi, w));
            }
        }
        build(LowerGraph::from_edges(n, &lower)?, max_simplex_dim)
    }
}

#[cfg(test)]
mod flag_contracts {
    use super::*;
    #[test]
    fn edge_order_and_dimension_zero_contracts() {
        // The larger of two parallel weights must not replace the first.
        let edges = [(0, 1, 1.), (1, 0, 2.)];
        for dim in [0, 1] {
            let mut c = Complex::flag_from_edges(2, &edges, dim).unwrap();
            c.prepare(true, true).unwrap();
            assert_eq!(c.values(), &[0., 0., 1.][..2 + dim]);
            assert_eq!(c.vertices(), &[0, 1, 0, 1][..2 + 2 * dim]);
        }
    }

    #[test]
    fn checked_vertex_and_simplex_counts() {
        for order in [MAX_SIMPLICES + 1, usize::MAX] {
            let shape = check_matrix_shape(order, order.saturating_mul(order));
            if order.checked_mul(order).is_some() {
                assert_eq!(shape, Err(too_many("the Rips complex", order)));
            } else {
                assert_eq!(
                    shape,
                    Err(Error::InvalidInput(format!(
                        "distance matrix has {} entries, expected {order}^2",
                        usize::MAX
                    )))
                );
            }
        }
        let n = MAX_SIMPLICES + 1;
        assert_eq!(
            Complex::flag_from_edges(n, &[], 1).err(),
            Some(too_many("the flag complex", n))
        );
        assert_eq!(
            Complex::flag_from_edges(usize::MAX, &[(0, 1, 1.)], 1).err(),
            Some(too_many("the flag complex", usize::MAX))
        );
        let mut b = Builder {
            blocks: Vec::new(),
            total: MAX_SIMPLICES,
            zero: 0,
        };
        assert_eq!(
            b.simplex(&[0, 1], 1).unwrap_err(),
            too_many("the flag complex", n)
        );
        let g = LowerGraph::from_edges(1, &[]).unwrap();
        let mut count = Counter {
            total: MAX_SIMPLICES,
        };
        assert_eq!(
            enumerate(&g, 0, &mut count).unwrap_err(),
            too_many("the flag complex", n)
        );
    }

    #[test]
    fn the_edge_budget_is_independent_of_the_distance_source() {
        // 8192 choose two is 4096 short of the reserved limit. The
        // next row crosses it, with more candidates still to visit.
        let n = 8193;
        assert!((n - 1) * (n - 2) / 2 < MAX_SIMPLICES && n * (n - 1) / 2 > MAX_SIMPLICES);
        let expected = too_many("the Rips complex", MAX_SIMPLICES + n);
        let from_points = Complex::flag_from_points(&vec![0.; n], 1, f64::INFINITY, 1);
        assert_eq!(from_points.err(), Some(expected.clone()));
        let from_table = Complex::flag_from_matrix(&vec![0.; n * n], n, f64::INFINITY, 1);
        assert_eq!(from_table.err(), Some(expected));
        let too_many_vertices = Complex::flag_from_points(&vec![0.; MAX_SIMPLICES + 1], 1, 0., 0);
        assert_eq!(
            too_many_vertices.err(),
            Some(too_many("the Rips complex", MAX_SIMPLICES + 1))
        );
    }
}

#[test]
fn matrix_contracts() {
    let bad = Complex::flag_from_matrix(&[], 0, -1., 1).err().unwrap();
    assert!(bad.to_string().contains("threshold"));
    let empty = Complex::flag_from_matrix(&[], 0, 1., 1).err().unwrap();
    assert!(empty.to_string().contains("at least one point"));
}
