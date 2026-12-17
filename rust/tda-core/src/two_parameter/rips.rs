// Carlsson and Zomorodian, "The theory of multidimensional persistence", Discrete Comput. Geom. 42, 2009.
//! The function-Rips bifiltration: the Vietoris–Rips complex of a point
//! cloud or a distance matrix with a function on the points. A simplex is
//! present at `(a, r)` when its vertices have function value `<= a` and
//! pairwise distance `<= r`: its grade is `[largest function value,
//! diameter]`.

use super::{minimal_presentation, Bifiltration, Firep, GradedMatrix, Presentation};
use crate::complex::Complex;
use crate::rips::graph::{check_matrix, check_points, euclidean, grid_pairs, point};
use crate::Error;

fn with_function(mut complex: Complex, function: &[f64]) -> Result<Bifiltration, Error> {
    if let Some(i) = function.iter().position(|v| !v.is_finite()) {
        return Err(Error::InvalidInput(format!(
            "function-Rips: the function value of point {i} is not finite"
        )));
    }
    complex.prepare(true, true)?;
    let offsets = complex.offsets();
    let vertices = complex.vertices();
    let mut x = Vec::with_capacity(complex.len());
    for k in 0..complex.len() {
        let mut top = f64::NEG_INFINITY;
        for &v in &vertices[offsets[k] as usize..offsets[k + 1] as usize] {
            let Some(&value) = function.get(v as usize) else {
                return Err(Error::InvalidInput(format!(
                    "function-Rips: {} function values, but the complex has a vertex {v}",
                    function.len()
                )));
            };
            top = top.max(value);
        }
        x.push(top);
    }
    Bifiltration::from_complex(&mut complex, &x)
}

/// The function-Rips bifiltration of a point cloud (`points` row-major,
/// `dim` coordinates per point; `function[i]` the value at point `i`):
/// simplices up to dimension `max_simplex_dim` and diameter `threshold`, distances
/// as [`Complex::flag_from_points`] computes them.
pub fn function_rips_points(
    points: &[f64],
    dim: usize,
    function: &[f64],
    threshold: f64,
    max_simplex_dim: usize,
) -> Result<Bifiltration, Error> {
    if dim != 0 && points.len() / dim != function.len() {
        return Err(Error::InvalidInput(format!(
            "function-Rips: {} function values for {} points",
            function.len(),
            points.len() / dim
        )));
    }
    with_function(
        Complex::flag_from_points(points, dim, threshold, max_simplex_dim)?,
        function,
    )
}

/// The function-Rips bifiltration of a dense row-major `n x n` distance
/// matrix (read as [`Complex::flag_from_matrix`] reads it).
pub fn function_rips_matrix(
    matrix: &[f64],
    n: usize,
    function: &[f64],
    threshold: f64,
    max_simplex_dim: usize,
) -> Result<Bifiltration, Error> {
    if function.len() != n {
        return Err(Error::InvalidInput(format!(
            "function-Rips: {} function values for {n} points",
            function.len()
        )));
    }
    with_function(
        Complex::flag_from_matrix(matrix, n, threshold, max_simplex_dim)?,
        function,
    )
}

fn check_boundary_size(stored: usize, extra: usize) -> Result<(), Error> {
    #[cfg(test)]
    let stored = crate::packed_tests::count("triangles", stored);
    if stored.saturating_add(extra) >= u32::MAX as usize {
        return Err(Error::TooLarge(
            "function-Rips: the reduced boundary matrix has 2^32 entries or more".into(),
        ));
    }
    Ok(())
}

/// How many vertices the search for a component of a lens may expand.
const SEARCH_BUDGET: usize = 32;

/// The neighbourhood graph with its vertices relabelled by function value
/// and its edges ranked by length.
struct Graph {
    n: usize,
    /// Function values in the new labels, non-decreasing.
    function: Vec<f64>,
    /// Edges `(a, b, length)` with `a < b`, by length, then by `(a, b)`.
    edges: Vec<(u32, u32, f64)>,
    /// `rank[a * n + b]`: the position of the edge `ab` in `edges`, or
    /// `u32::MAX`. Empty when the low-degree reduction can index just
    /// the retained edges.
    rank: Vec<u32>,
}

impl Graph {
    /// `dist(i, j)` is asked for `i > j` only, in the input's labels.
    fn new(
        function: &[f64],
        threshold: f64,
        cloud: Option<(&[f64], usize)>,
        dist: impl Fn(usize, usize) -> f64,
    ) -> Result<Graph, Error> {
        let n = function.len();
        if n > 46_000 {
            return Err(Error::TooLarge(format!(
                "function-Rips: {n} points; at most 46000 are supported"
            )));
        }
        // New label -> input label, by function value, then index.
        let mut order: Vec<u32> = (0..n as u32).collect();
        order.sort_unstable_by(|&p, &q| {
            function[p as usize]
                .total_cmp(&function[q as usize])
                .then(p.cmp(&q))
        });
        let mut edges = Vec::new();
        // The grid emits input labels (i > j). Evaluate distances in
        // that order, then restore the labels used to break length ties.
        let gridded = if let Some((points, dim)) = cloud {
            let mut label = memory_phase::capacity_repeat!(0u32, n, n as u64);
            for (i, &v) in order.iter().enumerate() {
                label[v as usize] = i as u32;
            }
            grid_pairs(points, dim, n, threshold, &mut |i, j| {
                let d = dist(i, j);
                if d <= threshold {
                    let (a, b) = (label[i], label[j]);
                    edges.push((a.min(b), a.max(b), d));
                }
            })
        } else {
            false
        };
        if !gridded {
            for b in 1..n {
                for a in 0..b {
                    let (i, j) = (order[a] as usize, order[b] as usize);
                    let d = dist(i.max(j), i.min(j));
                    if d <= threshold {
                        edges.push((a as u32, b as u32, d));
                    }
                }
            }
        }
        edges.sort_unstable_by(|p, q| p.2.total_cmp(&q.2).then((p.0, p.1).cmp(&(q.0, q.1))));
        let rank = if cloud.is_some() && edges.len() < n * n / 16 {
            Vec::new()
        } else {
            let mut rank = crate::complex::alloc(n * n, u32::MAX)?;
            for (r, e) in edges.iter().enumerate() {
                rank[e.0 as usize * n + e.1 as usize] = r as u32;
                rank[e.1 as usize * n + e.0 as usize] = r as u32;
            }
            rank
        };
        Ok(Graph {
            n,
            function: order.iter().map(|&i| function[i as usize] + 0.0).collect(),
            edges,
            rank,
        })
    }
}

/// An edge in the reduced complex.
#[derive(Clone, Copy)]
enum Source {
    /// Kept, with its index among the kept edges.
    Kept(u32),
    /// Cancelled against a triangle: the sum of these two edges (ranks).
    Triangle(u32, u32),
}

fn push_column(m: &mut GradedMatrix, grade: [f64; 2], rows: &[u32]) {
    m.grades.push(grade);
    m.rows.extend_from_slice(rows);
    m.offsets.push(m.rows.len() as u32);
}

/// Symmetric difference of two increasing lists, appended to `out`.
fn xor_into(a: &[u32], b: &[u32], out: &mut Vec<u32>) {
    let (mut i, mut j) = (0, 0);
    while i < a.len() && j < b.len() {
        match a[i].cmp(&b[j]) {
            core::cmp::Ordering::Less => {
                out.push(a[i]);
                i += 1;
            }
            core::cmp::Ordering::Greater => {
                out.push(b[j]);
                j += 1;
            }
            core::cmp::Ordering::Equal => {
                i += 1;
                j += 1;
            }
        }
    }
    out.extend_from_slice(&a[i..]);
    out.extend_from_slice(&b[j..]);
}

/// A chain complex with the homology of the function-Rips bifiltration in
/// `degree` (0 or 1), built from the distances without the complex.
///
/// Order the simplices of one dimension by grade (colexicographically),
/// then by the rank of their longest edge, then by the vertex opposite to
/// it (vertices by function value, then index). Two cancellations are read
/// off the distances:
///
/// * A triangle that is a facet of a tetrahedron of its own grade is the sum
///   of the other facets, whose grades are at most its own. Fix an edge `e`
///   and call its lens the vertices nearer to both ends than `e` is long,
///   two of them adjacent when they are nearer to each other than that. The
///   triangles on `e` with apex `c` and `w` differ by two triangles with a
///   shorter longest edge when `c` and `w` are adjacent and `f(w)` is at
///   most the first coordinate of the first triangle's grade. So, of the
///   triangles on `e` with one grade (a level of the lens), those whose
///   apexes are in one connected component of the level are equal modulo
///   earlier triangles, and a component adjacent to a lower level is zero
///   modulo earlier triangles. Here: a triangle whose apex has an earlier
///   neighbour in the lens is left out, and on the lowest level (apexes with
///   function value at most the edge's) one triangle is kept per component,
///   as far as a bounded search can tell the components apart. Leaving
///   these out changes the image at no grade.
/// * An edge `e` whose first triangle (the first vertex `c` nearer to both
///   ends than `e` is long) has the edge's own grade, that is, `f(c)` at most
///   the edge's function value, cancels against that triangle: both are
///   removed, and `e` is replaced by the two other edges of the triangle
///   wherever it occurs. This is a local pair of the chunk algorithm
///   ([21](https://topolab.ai/tda/docs/references/#fugacci-and-kerber-2019), section 3: the largest row of the triangle's
///   column is `e`, of the column's grade), and the first case is the same
///   pair one dimension up. The complex that is left has the same homology.
///
/// What is left is the edges without such a triangle (for degree 0, the
/// relations among the vertices) and, for degree 1, the triangles that
/// survive, written in those edges.
fn pruned_firep(g: &Graph, degree: u32) -> Result<Firep, Error> {
    let n = g.n;
    let f = &g.function;
    // For a sparse graph store ab only at its smaller endpoint. All
    // lookups below are edges already found in the common neighborhood.
    // H₀ needs no rank lookups at all.
    let mut sparse = Vec::new();
    if degree == 1 && g.rank.is_empty() {
        sparse = memory_phase::capacity_repeat!(Vec::new(), n, n as u64);
        for (r, &(a, b, _)) in g.edges.iter().enumerate() {
            sparse[a as usize].push((b, r as u32));
        }
        for row in &mut sparse {
            row.sort_unstable_by_key(|p| p.0);
        }
    }
    let rank = |u: usize, v: usize| {
        if sparse.is_empty() {
            g.rank[u * n + v]
        } else {
            let row = &sparse[u.min(v)];
            let pos = row
                .binary_search_by_key(&(u.max(v) as u32), |p| p.0)
                .expect("edge in the common neighborhood");
            row[pos].1
        }
    };
    let words = n.div_ceil(64);
    let empty = || GradedMatrix {
        offsets: vec![0],
        ..GradedMatrix::default()
    };
    let mut kept_edges = empty();
    // adjacency[a] is the set of vertices joined to `a` by an edge of
    // smaller rank than the current one.
    let mut adjacency = crate::complex::alloc(n * words, 0u64)?;
    let mut lens = vec![0u64; words];
    let mut rest = vec![0u64; words];
    let mut component = vec![0u64; words];
    let mut pending = vec![0u64; words];
    let mut reach: Vec<u64> = Vec::new();
    // One past the last vertex with the same function value as each vertex.
    let mut level_end = vec![n; n];
    for i in (0..n.saturating_sub(1)).rev() {
        level_end[i] = if f[i] == f[i + 1] {
            level_end[i + 1]
        } else {
            i + 1
        };
    }
    // Where each edge went: kept, or cancelled against a triangle.
    let mut source: Vec<Source> = Vec::new();
    // The kept triangles: grade and the ranks of the three edges.
    let mut kept_triangles: Vec<([f64; 2], [u32; 3])> = Vec::new();

    for (r, e) in g.edges.iter().enumerate() {
        let (a, b) = (e.0 as usize, e.1 as usize);
        let top = f[b];
        let mut first = None;
        for w in 0..words {
            lens[w] = adjacency[a * words + w] & adjacency[b * words + w];
            if first.is_none() && lens[w] != 0 {
                first = Some(w * 64 + lens[w].trailing_zeros() as usize);
            }
        }
        let local = first.filter(|&c| f[c] <= top);
        if local.is_none() {
            push_column(&mut kept_edges, [top, e.2], &[e.0, e.1]);
        }
        if degree == 1 {
            source.push(match local {
                Some(c) => Source::Triangle(rank(a, c), rank(b, c)),
                None => Source::Kept(kept_edges.len() as u32 - 1),
            });
            // The apexes still to look at, in increasing order.
            rest.copy_from_slice(&lens);
            let mut from = 0;
            // The plateau: the vertices with function value at most the
            // edge's. `reach` holds, for each component found on it, the
            // vertices known to be in it.
            let plateau = level_end[b];
            let plateau_word = (plateau - 1) / 64;
            let plateau_mask = |v: usize| -> u64 {
                if (v + 1) * 64 <= plateau {
                    u64::MAX
                } else {
                    // All callers stop at (plateau - 1) / 64, so this
                    // last word has between one and 63 occupied bits.
                    (1u64 << (plateau - v * 64)) - 1
                }
            };
            let mut roots = 0usize;
            loop {
                while from < words && rest[from] == 0 {
                    from += 1;
                }
                if from == words {
                    break;
                }
                let bit = rest[from].trailing_zeros() as usize;
                let c = from * 64 + bit;
                let near = &adjacency[c * words..(c + 1) * words];
                rest[from] &= !(1u64 << bit);
                // An earlier vertex of the lens adjacent to `c` covers it,
                // and every later vertex of the lens adjacent to itself.
                let mut cover = None;
                for v in 0..=from {
                    let mut common = lens[v] & near[v];
                    if v == from {
                        common &= (1u64 << bit) - 1;
                    }
                    if common != 0 {
                        cover = Some(v * 64 + common.trailing_zeros() as usize);
                        break;
                    }
                }
                if let Some(w) = cover {
                    let struck = &adjacency[w * words..(w + 1) * words];
                    for v in from..words {
                        rest[v] &= !struck[v];
                    }
                    if c < plateau {
                        // The neighbours of `w` on the plateau are in its
                        // component.
                        // Each earlier plateau vertex has either been
                        // visited or struck. Both steps insert the vertex
                        // into a root's reach before the scan advances.
                        let i = (0..roots)
                            .find(|&i| reach[i * words + w / 64] & (1u64 << (w % 64)) != 0)
                            .expect("earlier plateau neighbour belongs to a root");
                        for v in 0..=plateau_word {
                            reach[i * words + v] |= lens[v] & plateau_mask(v) & struck[v];
                        }
                    }
                    continue;
                }
                for v in from..words {
                    rest[v] &= !near[v];
                }
                if c >= plateau {
                    // Above the edge's own function value the grade of the
                    // triangle is the apex's: with no earlier neighbour in
                    // the lens, it is kept.
                } else {
                    // On the plateau (apexes whose triangle has the edge's
                    // grade) one triangle per connected component is enough.
                    // The search for the component of `c` is bounded: when
                    // it gives up, the triangle is kept, which is always
                    // correct.
                    for v in 0..=plateau_word {
                        component[v] = lens[v] & plateau_mask(v) & near[v];
                    }
                    component[from] |= 1u64 << bit;
                    let meets = |component: &[u64], reach: &[u64]| {
                        (0..roots).find(|&i| {
                            (0..=plateau_word).any(|v| component[v] & reach[i * words + v] != 0)
                        })
                    };
                    let mut merged = meets(&component, &reach);
                    if merged.is_none() && roots > 0 {
                        pending[..=plateau_word].copy_from_slice(&component[..=plateau_word]);
                        let mut budget = SEARCH_BUDGET;
                        'grow: for (v, &word) in pending.iter().enumerate().take(plateau_word + 1) {
                            let mut bits = word;
                            while bits != 0 {
                                let m = v * 64 + bits.trailing_zeros() as usize;
                                bits &= bits - 1;
                                if budget == 0 {
                                    break 'grow;
                                }
                                budget -= 1;
                                let other = &adjacency[m * words..(m + 1) * words];
                                for u in 0..=plateau_word {
                                    component[u] |= lens[u] & plateau_mask(u) & other[u];
                                }
                                merged = meets(&component, &reach);
                                if merged.is_some() {
                                    break 'grow;
                                }
                            }
                        }
                    }
                    if let Some(i) = merged {
                        for v in 0..=plateau_word {
                            reach[i * words + v] |= component[v];
                        }
                        continue;
                    }
                    if reach.len() < (roots + 1) * words {
                        reach.resize((roots + 1) * words, 0);
                    }
                    reach[roots * words..roots * words + plateau_word + 1]
                        .copy_from_slice(&component[..=plateau_word]);
                    roots += 1;
                    if local == Some(c) {
                        continue;
                    }
                }
                kept_triangles.push(([top.max(f[c]), e.2], [r as u32, rank(a, c), rank(b, c)]));
            }
        }
        adjacency[a * words + b / 64] |= 1 << (b % 64);
        adjacency[b * words + a / 64] |= 1 << (a % 64);
    }

    // Write the kept triangles in the kept edges. A cancelled edge is the
    // sum of the two other edges of its triangle, themselves written in the
    // kept edges: only the edges that the kept triangles reach are expanded.
    let mut triangles = empty();
    let mut chains: Vec<u32> = Vec::new();
    let mut span: Vec<(usize, usize)> = Vec::new();
    let mut slot = crate::complex::alloc(source.len(), u32::MAX)?;
    let mut stack: Vec<u32> = Vec::new();
    let mut scratch: Vec<u32> = Vec::new();
    let mut boundary: Vec<u32> = Vec::new();
    for (grade, sides) in &kept_triangles {
        for &side in sides {
            stack.push(side);
            while let Some(&k) = stack.last() {
                if slot[k as usize] != u32::MAX {
                    stack.pop();
                    continue;
                }
                match source[k as usize] {
                    Source::Kept(id) => {
                        slot[k as usize] = span.len() as u32;
                        span.push((chains.len(), chains.len() + 1));
                        chains.push(id);
                        stack.pop();
                    }
                    Source::Triangle(p, q) => {
                        let (sp, sq) = (slot[p as usize], slot[q as usize]);
                        if sp == u32::MAX {
                            stack.push(p);
                        }
                        if sq == u32::MAX {
                            stack.push(q);
                        }
                        if sp != u32::MAX && sq != u32::MAX {
                            let (p, q) = (span[sp as usize], span[sq as usize]);
                            scratch.clear();
                            xor_into(&chains[p.0..p.1], &chains[q.0..q.1], &mut scratch);
                            slot[k as usize] = span.len() as u32;
                            span.push((chains.len(), chains.len() + scratch.len()));
                            chains.extend_from_slice(&scratch);
                            stack.pop();
                        }
                    }
                }
            }
        }
        let chain = |k: u32| {
            let s = span[slot[k as usize] as usize];
            &chains[s.0..s.1]
        };
        scratch.clear();
        xor_into(chain(sides[1]), chain(sides[2]), &mut scratch);
        boundary.clear();
        xor_into(chain(sides[0]), &scratch, &mut boundary);
        if boundary.is_empty() {
            continue;
        }
        check_boundary_size(triangles.rows.len(), boundary.len())?;
        push_column(&mut triangles, *grade, &boundary);
    }
    Ok(if degree == 0 {
        let mut vertices = empty();
        for &v in f {
            push_column(&mut vertices, [v, 0.0], &[]);
        }
        Firep {
            high: kept_edges,
            low: vertices,
            low_rank: 0,
        }
    } else {
        Firep {
            high: triangles,
            low: kept_edges,
            low_rank: n,
        }
    })
}

fn check_threshold(threshold: f64) -> Result<(), Error> {
    if threshold.is_nan() || threshold < 0.0 {
        return Err(Error::InvalidInput(format!(
            "threshold must be non-negative or +infinity, got {threshold}"
        )));
    }
    Ok(())
}

fn check_function(function: &[f64], n: usize) -> Result<(), Error> {
    if function.len() != n {
        return Err(Error::InvalidInput(format!(
            "function-Rips: {} function values for {n} points",
            function.len()
        )));
    }
    if let Some(i) = function.iter().position(|v| !v.is_finite()) {
        return Err(Error::InvalidInput(format!(
            "function-Rips: the function value of point {i} is not finite"
        )));
    }
    Ok(())
}

/// The minimal presentation of `H_degree` of the function-Rips bifiltration
/// of a point cloud ([`function_rips_points`]). Degrees 0, 1 and 2 never
/// build the complex: the simplices that cancel are found from the distances
/// as the edges are enumerated.
pub fn function_rips_presentation_points(
    points: &[f64],
    dim: usize,
    function: &[f64],
    threshold: f64,
    degree: u32,
) -> Result<Presentation, Error> {
    if degree > 2 {
        return function_rips_points(
            points,
            dim,
            function,
            threshold,
            (degree as usize).saturating_add(1),
        )?
        .minimal_presentation(degree);
    }
    let n = check_points(points, dim)?;
    check_threshold(threshold)?;
    check_function(function, n)?;
    let cloud =
        (degree <= 1 && n >= 512 && dim <= 3 && threshold.is_finite()).then_some((points, dim));
    let g = Graph::new(function, threshold, cloud, |i, j| {
        euclidean(point(points, dim, j), point(points, dim, i))
    })?;
    if degree == 2 {
        return minimal_presentation(&pruned_firep_degree_2(&g)?);
    }
    minimal_presentation(&pruned_firep(&g, degree)?)
}

/// The minimal presentation of `H_degree` of the function-Rips bifiltration
/// of a distance matrix ([`function_rips_matrix`]).
pub fn function_rips_presentation_matrix(
    matrix: &[f64],
    n: usize,
    function: &[f64],
    threshold: f64,
    degree: u32,
) -> Result<Presentation, Error> {
    if degree > 2 {
        return function_rips_matrix(
            matrix,
            n,
            function,
            threshold,
            (degree as usize).saturating_add(1),
        )?
        .minimal_presentation(degree);
    }
    check_matrix(matrix, n)?;
    check_threshold(threshold)?;
    check_function(function, n)?;
    let g = Graph::new(function, threshold, None, |i, j| matrix[i * n + j])?;
    if degree == 2 {
        return minimal_presentation(&pruned_firep_degree_2(&g)?);
    }
    minimal_presentation(&pruned_firep(&g, degree)?)
}

/// A triangle as (rank of its longest edge, the vertex opposite to it).
type Triangle = (u32, u32);

/// The triangle on three vertices, by its longest edge.
fn triangle(g: &Graph, p: usize, q: usize, s: usize) -> Triangle {
    let n = g.n;
    let (pq, ps, qs) = (g.rank[p * n + q], g.rank[p * n + s], g.rank[q * n + s]);
    if pq > ps && pq > qs {
        (pq, s as u32)
    } else if ps > qs {
        (ps, q as u32)
    } else {
        (qs, p as u32)
    }
}

/// A chain complex with the homology of the function-Rips bifiltration in
/// degree 2, built from the distances without the complex.
///
/// A simplex with longest edge `e` is `e` with a clique of the lens of `e`
/// (see [`pruned_firep`]); its grade is the edge's length and the largest
/// function value among the edge and the clique. So the tetrahedron on `e`
/// with apexes `w < a` has the grade of the triangle on `e` with apex `a`,
/// which is the largest row of its column:
///
/// * a triangle `(e, a)` with an earlier neighbour in the lens cancels
///   against the tetrahedron `(e, a, w)`, `w` the first such neighbour (a
///   local pair of the chunk reduction), and is replaced by the three other
///   triangles of that tetrahedron wherever it occurs;
/// * a tetrahedron `(e, a, w)` for which a vertex before `w` is adjacent to
///   `a` and `w` in the lens is the last facet of a 4-simplex of its own
///   grade, the sum of facets before it: it is left out.
///
/// What is left is the triangles whose apex has no earlier neighbour in the
/// lens, and the tetrahedra `(e, a, w)` with `w` a later neighbour of `a`
/// that no earlier neighbour of `a` is adjacent to, written in those
/// triangles.
fn pruned_firep_degree_2(g: &Graph) -> Result<Firep, Error> {
    use std::collections::HashMap;
    let n = g.n;
    let f = &g.function;
    let words = n.div_ceil(64);
    let mut kept_triangles = GradedMatrix {
        offsets: vec![0],
        ..GradedMatrix::default()
    };
    let mut kept: HashMap<Triangle, u32> = HashMap::new();
    let mut tetrahedra: Vec<([f64; 2], [Triangle; 4])> = Vec::new();
    let mut adjacency = crate::complex::alloc(n * words, 0u64)?;
    let mut lens = vec![0u64; words];
    let mut near_apex = vec![0u64; words];
    let mut rest = vec![0u64; words];

    for (r, e) in g.edges.iter().enumerate() {
        let (va, vb) = (e.0 as usize, e.1 as usize);
        let top = f[vb];
        for w in 0..words {
            lens[w] = adjacency[va * words + w] & adjacency[vb * words + w];
        }
        for word in 0..words {
            let mut apexes = lens[word];
            while apexes != 0 {
                let bit = apexes.trailing_zeros() as usize;
                apexes &= apexes - 1;
                let apex = word * 64 + bit;
                // The earlier neighbours of the apex in the lens.
                let near = &adjacency[apex * words..(apex + 1) * words];
                let mut any = false;
                for v in 0..=word {
                    near_apex[v] = lens[v] & near[v];
                    if v == word {
                        near_apex[v] &= (1u64 << bit) - 1;
                    }
                    any |= near_apex[v] != 0;
                }
                if !any {
                    kept.insert((r as u32, apex as u32), kept_triangles.len() as u32);
                    push_column(
                        &mut kept_triangles,
                        [top.max(f[apex]), e.2],
                        &[r as u32, g.rank[va * n + apex], g.rank[vb * n + apex]],
                    );
                    continue;
                }
                // The first of them cancels the triangle; of the others,
                // those with no earlier neighbour among them give a
                // tetrahedron.
                rest[..=word].copy_from_slice(&near_apex[..=word]);
                let mut first = true;
                let mut from = 0;
                loop {
                    while from <= word && rest[from] == 0 {
                        from += 1;
                    }
                    if from > word {
                        break;
                    }
                    let b = rest[from].trailing_zeros() as usize;
                    let c = from * 64 + b;
                    rest[from] &= !(1u64 << b);
                    let near_c = &adjacency[c * words..(c + 1) * words];
                    let mut cover = None;
                    for v in 0..=from {
                        let mut common = near_apex[v] & near_c[v];
                        if v == from {
                            common &= (1u64 << b) - 1;
                        }
                        if common != 0 {
                            cover = Some(v * 64 + common.trailing_zeros() as usize);
                            break;
                        }
                    }
                    let strike = cover.unwrap_or(c);
                    let struck = &adjacency[strike * words..(strike + 1) * words];
                    for v in from..=word {
                        rest[v] &= !struck[v];
                    }
                    if cover.is_none() {
                        if !first {
                            tetrahedra.push((
                                [top.max(f[apex]), e.2],
                                [
                                    (r as u32, apex as u32),
                                    (r as u32, c as u32),
                                    triangle(g, va, apex, c),
                                    triangle(g, vb, apex, c),
                                ],
                            ));
                        }
                        first = false;
                    }
                }
            }
        }
        adjacency[va * words + vb / 64] |= 1 << (vb % 64);
        adjacency[vb * words + va / 64] |= 1 << (va % 64);
    }
    drop(adjacency);

    // Write the tetrahedra in the kept triangles: a cancelled triangle is
    // the sum of the three other triangles of its tetrahedron.
    let mut high = GradedMatrix {
        offsets: vec![0],
        ..GradedMatrix::default()
    };
    let mut chains: Vec<u32> = Vec::new();
    let mut span: HashMap<Triangle, (usize, usize)> = HashMap::new();
    let mut stack: Vec<Triangle> = Vec::new();
    let mut scratch: Vec<u32> = Vec::new();
    let mut sum: Vec<u32> = Vec::new();
    // The three triangles a cancelled triangle is the sum of: with the
    // first earlier neighbour `w` of its apex in the lens of its edge, the
    // other triangles of the tetrahedron it cancels against. A triangle is
    // cancelled exactly when its apex has one (`near_apex` above), so `w`
    // exists for every triangle not kept.
    let parts = |t: Triangle| -> [Triangle; 3] {
        let e = g.edges[t.0 as usize];
        let (p, q, a) = (e.0 as usize, e.1 as usize, t.1 as usize);
        let w = (0..a)
            .find(|&w| {
                g.rank[p * n + w] < t.0 && g.rank[q * n + w] < t.0 && g.rank[a * n + w] < t.0
            })
            .expect("a triangle not kept has an earlier neighbour of its apex in the lens");
        [(t.0, w as u32), triangle(g, p, a, w), triangle(g, q, a, w)]
    };
    for (grade, faces) in &tetrahedra {
        for &face in faces {
            stack.push(face);
            while let Some(&t) = stack.last() {
                if span.contains_key(&t) {
                    stack.pop();
                    continue;
                }
                if let Some(&id) = kept.get(&t) {
                    span.insert(t, (chains.len(), chains.len() + 1));
                    chains.push(id);
                    stack.pop();
                    continue;
                }
                let ps = parts(t);
                let missing: Vec<Triangle> = ps
                    .iter()
                    .copied()
                    .filter(|p| !span.contains_key(p))
                    .collect();
                if !missing.is_empty() {
                    stack.extend(missing);
                    continue;
                }
                let (a, b, c) = (span[&ps[0]], span[&ps[1]], span[&ps[2]]);
                scratch.clear();
                xor_into(&chains[a.0..a.1], &chains[b.0..b.1], &mut scratch);
                sum.clear();
                xor_into(&scratch, &chains[c.0..c.1], &mut sum);
                span.insert(t, (chains.len(), chains.len() + sum.len()));
                chains.extend_from_slice(&sum);
                stack.pop();
            }
        }
        let chain = |t: &Triangle| {
            let s = span[t];
            &chains[s.0..s.1]
        };
        scratch.clear();
        xor_into(chain(&faces[0]), chain(&faces[1]), &mut scratch);
        sum.clear();
        xor_into(chain(&faces[2]), chain(&faces[3]), &mut sum);
        let mut boundary = Vec::new();
        xor_into(&scratch, &sum, &mut boundary);
        if boundary.is_empty() {
            continue;
        }
        check_boundary_size(high.rows.len(), boundary.len())?;
        push_column(&mut high, *grade, &boundary);
    }
    Ok(Firep {
        high,
        low: kept_triangles,
        low_rank: g.edges.len(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sparse_presentation_matches_full_rank_table() {
        let n = 640;
        let mut state = 296_u32;
        let mut draw = || {
            state = state.wrapping_mul(1664525).wrapping_add(1013904223);
            f64::from(state) / 4294967296.
        };
        for dim in [2, 3] {
            let points: Vec<_> = (0..n * dim).map(|_| (draw() * 32.).floor() / 32.).collect();
            let values: Vec<_> = (0..n).map(|_| (draw() * 4.).floor()).collect();
            for t in [0., 0.075] {
                let dist = |i, j| euclidean(point(&points, dim, j), point(&points, dim, i));
                let dense = Graph::new(&values, t, None, dist).unwrap();
                let sparse = Graph::new(&values, t, Some((&points, dim)), dist).unwrap();
                assert!(sparse.rank.is_empty());
                assert_eq!(dense.edges, sparse.edges);
                for degree in [0, 1] {
                    let want =
                        minimal_presentation(&pruned_firep(&dense, degree).unwrap()).unwrap();
                    assert_eq!(
                        function_rips_presentation_points(&points, dim, &values, t, degree)
                            .unwrap(),
                        want
                    );
                }
            }
        }
    }
}

#[cfg(test)]
mod lens_contracts {
    use super::*;

    #[test]
    fn an_octahedral_shell_dies_at_the_first_diagonal() {
        // Put the shell across a word boundary. The first 61 points
        // are isolated. At radius one the six remaining points give
        // the join S^0 * S^0 * S^0. Adding one diagonal cones it off.
        let n = 67;
        let mut matrix = vec![3.; n * n];
        for i in 0..n {
            matrix[i * n + i] = 0.;
        }
        for i in 0..6 {
            for j in 0..i {
                let d = if i / 2 != j / 2 {
                    1.
                } else if j == 0 {
                    2.
                } else {
                    3.
                };
                matrix[(61 + i) * n + 61 + j] = d;
                matrix[(61 + j) * n + 61 + i] = d;
            }
        }
        let f = vec![0.; n];
        let run = || function_rips_presentation_matrix(&matrix, n, &f, 2., 2);
        let p = run().unwrap();
        assert_eq!(p.generator_grades(), [[0., 1.]]);
        assert_eq!(p.relation_grades(), [[0., 2.]]);
        assert_eq!(p.relation(0), [0]);
        let full = function_rips_matrix(&matrix, n, &f, 2., 3)
            .unwrap()
            .minimal_presentation(2)
            .unwrap();
        assert_eq!(p.generator_grades(), full.generator_grades());
        assert_eq!(p.relation_grades(), full.relation_grades());
        assert_eq!(full.relation(0), [0]);
        let err =
            crate::packed_tests::with_prefix("triangles", u32::MAX as usize - 1, run).unwrap_err();
        assert_eq!(
            err,
            Error::TooLarge(
                "function-Rips: the reduced boundary matrix has 2^32 entries or more".into()
            )
        );
        assert_eq!(run().unwrap(), p);
    }

    #[test]
    fn distinct_lens_components_can_give_the_same_chain() {
        // At edge 25 the lens is {1,4}, without edge 14. Both paths
        // 215 and 245 reduce to 21 + 15 over Z/2. The remaining
        // triangle has zero boundary, so it imposes no relation.
        let edges = [
            (0, 4),
            (1, 3),
            (0, 1),
            (0, 3),
            (1, 5),
            (0, 5),
            (1, 2),
            (2, 3),
            (3, 4),
            (4, 5),
            (2, 4),
            (2, 5),
        ];
        let mut matrix = [13.; 36];
        for i in 0..6 {
            matrix[7 * i] = 0.;
        }
        for (i, (u, v)) in edges.into_iter().enumerate() {
            matrix[6 * u + v] = (i + 1) as f64;
            matrix[6 * v + u] = (i + 1) as f64;
        }
        let f = [0.; 6];
        let graph = Graph::new(&f, 12., None, |i, j| matrix[6 * i + j]).unwrap();
        let reduced = pruned_firep(&graph, 1).unwrap();
        assert_eq!((reduced.low.len(), reduced.high.len()), (5, 0));
        let full = function_rips_matrix(&matrix, 6, &f, 12., 2)
            .unwrap()
            .minimal_presentation(1)
            .unwrap();
        let fast = function_rips_presentation_matrix(&matrix, 6, &f, 12., 1).unwrap();
        assert_eq!(fast.generator_grades(), full.generator_grades());
        assert!(fast.generator_grades().is_empty());
        assert!(full.relation_grades().is_empty());
        assert!(fast.relation_grades().is_empty());
    }

    #[test]
    fn a_large_second_component_in_the_lens() {
        // Before ab arrives, the clique complex is the suspension of
        // a simplex and a disjoint point. Joining the poles cones it off.
        let n = 38;
        let mut matrix = vec![0.; n * n];
        for i in 0..n {
            for j in 0..i {
                let d = if j == n - 2 {
                    2.
                } else if j == 0 && i < n - 2 {
                    3.
                } else {
                    1.
                };
                matrix[i * n + j] = d;
                matrix[j * n + i] = d;
            }
        }
        let f = vec![0.; n];
        let run = || function_rips_presentation_matrix(&matrix, n, &f, 2., 1);
        let err =
            crate::packed_tests::with_prefix("triangles", u32::MAX as usize - 1, run).unwrap_err();
        assert_eq!(
            err,
            Error::TooLarge(
                "function-Rips: the reduced boundary matrix has 2^32 entries or more".into()
            )
        );
        let p = run().unwrap();
        assert_eq!(p.generator_grades(), [[0., 1.]]);
        assert_eq!(p.relation_grades(), [[0., 2.]]);
        assert_eq!(p.relation(0), [0]);
    }

    #[test]
    fn rips_contracts_bad_geometry_at_each_degree() {
        use super::super::{degree_rips_presentation_matrix, degree_rips_presentation_points};
        for d in [0, 1, 2, 3] {
            for err in [
                function_rips_presentation_matrix(&[], 1, &[0.], 1., d),
                degree_rips_presentation_matrix(&[], 1, 1., d),
            ] {
                assert!(matches!(err,Err(Error::InvalidInput(m)) if m.contains("matrix")));
            }
            for err in [
                function_rips_presentation_points(&[0.], 1, &[0.], -1., d),
                degree_rips_presentation_points(&[0.], 1, -1., d),
            ] {
                assert!(matches!(err,Err(Error::InvalidInput(m)) if m.contains("threshold")));
            }
            let p = function_rips_presentation_points(&[0., 1.], 1, &[0., 0.], 1., d).unwrap();
            assert_eq!(p.num_generators(), if d == 0 { 2 } else { 0 });
            assert_eq!(p.num_relations(), usize::from(d == 0));
        }
    }

    #[test]
    fn checked_graph_and_matrix_inputs() {
        check_boundary_size(u32::MAX as usize - 2, 1).unwrap();
        assert!(
            matches!(check_boundary_size(u32::MAX as usize - 2, 2),Err(Error::TooLarge(m)) if m.contains("boundary matrix"))
        );
        assert!(check_boundary_size(u32::MAX as usize - 2, 4).is_err());
        let c = Complex::flag_from_edges(2, &[], 0).unwrap();
        assert!(
            matches!(with_function(c,&[0.]), Err(Error::InvalidInput(m)) if m.contains("vertex 1"))
        );
        let x = vec![0.; 46001];
        assert!(
            matches!(function_rips_presentation_points(&x,1,&x,0.,1),Err(Error::TooLarge(m)) if m.contains("46001 points"))
        );
        assert!(
            matches!(function_rips_presentation_matrix(&[0.],1,&[f64::NAN],0.,1),Err(Error::InvalidInput(m)) if m.contains("point 0"))
        );
        assert!(function_rips_presentation_matrix(&[0.], 1, &[0.], -1., 0).is_err());
        assert!(function_rips_matrix(&[], 1, &[0.], 1., 2).is_err());
        for d in [2, 3] {
            let p = function_rips_presentation_matrix(&[0.], 1, &[0.], 1., d).unwrap();
            assert_eq!((p.num_generators(), p.num_relations()), (0, 0));
        }
    }
}
