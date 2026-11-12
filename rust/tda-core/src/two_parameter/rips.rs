//! The function-Rips bifiltration: the Vietoris–Rips complex of a point
//! cloud or a distance matrix with a function on the points. A simplex is
//! present at `(a, r)` when its vertices have function value `<= a` and
//! pairwise distance `<= r`: its grade is `[largest function value,
//! diameter]` (Carlsson and Zomorodian, "The theory of multidimensional
//! persistence", Discrete Comput. Geom. 42, 2009, section 1).

use super::{minimal_presentation, Bifiltration, Firep, GradedMatrix, Presentation};
use crate::complex::Complex;
use crate::rips::graph::{check_matrix, check_points, euclidean, point};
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
/// simplices up to dimension `max_dim` and diameter `threshold`, distances
/// as [`Complex::flag_from_points`] computes them.
pub fn function_rips_points(
    points: &[f64],
    dim: usize,
    function: &[f64],
    threshold: f64,
    max_dim: usize,
) -> Result<Bifiltration, Error> {
    if dim != 0 && points.len() / dim != function.len() {
        return Err(Error::InvalidInput(format!(
            "function-Rips: {} function values for {} points",
            function.len(),
            points.len() / dim
        )));
    }
    with_function(
        Complex::flag_from_points(points, dim, threshold, max_dim)?,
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
    max_dim: usize,
) -> Result<Bifiltration, Error> {
    if function.len() != n {
        return Err(Error::InvalidInput(format!(
            "function-Rips: {} function values for {n} points",
            function.len()
        )));
    }
    with_function(
        Complex::flag_from_matrix(matrix, n, threshold, max_dim)?,
        function,
    )
}

/// The neighbourhood graph with its vertices relabelled by function value
/// and its edges ranked by length.
struct Graph {
    n: usize,
    /// Function values in the new labels, non-decreasing.
    function: Vec<f64>,
    /// Edges `(a, b, length)` with `a < b`, by length, then by `(a, b)`.
    edges: Vec<(u32, u32, f64)>,
    /// `rank[a * n + b]`: the position of the edge `ab` in `edges`, or
    /// `u32::MAX`.
    rank: Vec<u32>,
}

impl Graph {
    /// `dist(i, j)` is asked for `i > j` only, in the input's labels.
    fn new(
        function: &[f64],
        threshold: f64,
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
        for b in 1..n {
            for a in 0..b {
                let (i, j) = (order[a] as usize, order[b] as usize);
                let d = dist(i.max(j), i.min(j));
                if d <= threshold {
                    edges.push((a as u32, b as u32, d));
                }
            }
        }
        edges.sort_unstable_by(|p, q| p.2.total_cmp(&q.2).then((p.0, p.1).cmp(&(q.0, q.1))));
        let mut rank = crate::complex::alloc(n * n, u32::MAX)?;
        for (r, e) in edges.iter().enumerate() {
            rank[e.0 as usize * n + e.1 as usize] = r as u32;
            rank[e.1 as usize * n + e.0 as usize] = r as u32;
        }
        Ok(Graph {
            n,
            function: order.iter().map(|&i| function[i as usize] + 0.0).collect(),
            edges,
            rank,
        })
    }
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
/// * A triangle that is the last facet, in that order, of a tetrahedron of
///   its own grade is the sum of the other facets, which come before it with
///   grades at most its own: it is not a minimal generator of the image, and
///   leaving it out changes the image at no grade. For the triangle with
///   longest edge `e` and apex `c` this happens when a vertex before `c` is
///   nearer to both ends of `e` and to `c` than `e` is long.
/// * An edge `e` whose first triangle (the first vertex `c` nearer to both
///   ends than `e` is long) has the edge's own grade, that is, `f(c)` at most
///   the edge's function value, cancels against that triangle: both are
///   removed, and `e` is replaced by the two other edges of the triangle
///   wherever it occurs. This is a local pair of the chunk algorithm
///   (Fugacci and Kerber, "Chunk reduction for multi-parameter persistent
///   homology", SoCG 2019, section 4: the largest row of the triangle's
///   column is `e`, of the column's grade), and the first case is the same
///   pair one dimension up. The complex that is left has the same homology.
///
/// What is left is the edges without such a triangle (for degree 0, the
/// relations among the vertices) and, for degree 1, the triangles that
/// survive, written in those edges.
fn pruned_firep(g: &Graph, degree: u32) -> Result<Firep, Error> {
    let n = g.n;
    let f = &g.function;
    let words = n.div_ceil(64);
    let empty = || GradedMatrix {
        offsets: vec![0],
        ..GradedMatrix::default()
    };
    let mut kept_edges = empty();
    let mut triangles = empty();
    // adjacency[a] is the set of vertices joined to `a` by an edge of
    // smaller rank than the current one.
    let mut adjacency = crate::complex::alloc(n * words, 0u64)?;
    let mut lens = vec![0u64; words];
    // Each edge written in the kept edges.
    let mut starts: Vec<usize> = Vec::with_capacity(g.edges.len() + 1);
    let mut chains: Vec<u32> = Vec::new();
    starts.push(0);
    let mut scratch: Vec<u32> = Vec::new();
    let mut boundary: Vec<u32> = Vec::new();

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
            let chain = |k: u32| &chains[starts[k as usize]..starts[k as usize + 1]];
            match local {
                Some(c) => {
                    scratch.clear();
                    xor_into(
                        chain(g.rank[a * n + c]),
                        chain(g.rank[b * n + c]),
                        &mut scratch,
                    );
                    chains.extend_from_slice(&scratch);
                }
                None => chains.push(kept_edges.len() as u32 - 1),
            }
            starts.push(chains.len());
            for w in 0..words {
                let mut bits = lens[w];
                while bits != 0 {
                    let bit = bits.trailing_zeros() as usize;
                    bits &= bits - 1;
                    let c = w * 64 + bit;
                    if local == Some(c) {
                        continue;
                    }
                    let near = &adjacency[c * words..(c + 1) * words];
                    let covered = (0..w).any(|v| lens[v] & near[v] != 0)
                        || lens[w] & near[w] & ((1u64 << bit) - 1) != 0;
                    if covered {
                        continue;
                    }
                    let chain = |k: u32| &chains[starts[k as usize]..starts[k as usize + 1]];
                    scratch.clear();
                    xor_into(
                        chain(g.rank[a * n + c]),
                        chain(g.rank[b * n + c]),
                        &mut scratch,
                    );
                    boundary.clear();
                    xor_into(chain(r as u32), &scratch, &mut boundary);
                    if boundary.is_empty() {
                        continue;
                    }
                    if triangles.rows.len() + boundary.len() >= u32::MAX as usize {
                        return Err(Error::TooLarge(
                            "function-Rips: the reduced boundary matrix has 2^32 entries or more"
                                .into(),
                        ));
                    }
                    push_column(&mut triangles, [top.max(f[c]), e.2], &boundary);
                }
            }
        }
        adjacency[a * words + b / 64] |= 1 << (b % 64);
        adjacency[b * words + a / 64] |= 1 << (a % 64);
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
/// of a point cloud ([`function_rips_points`]). Degrees 0 and 1 never build
/// the complex: the edges and triangles that cannot be minimal generators
/// are left out as they are enumerated.
pub fn function_rips_presentation_points(
    points: &[f64],
    dim: usize,
    function: &[f64],
    threshold: f64,
    degree: u32,
) -> Result<Presentation, Error> {
    if degree > 1 {
        return function_rips_points(points, dim, function, threshold, degree as usize + 1)?
            .minimal_presentation(degree);
    }
    let n = check_points(points, dim)?;
    check_threshold(threshold)?;
    check_function(function, n)?;
    let g = Graph::new(function, threshold, |i, j| {
        euclidean(point(points, dim, j), point(points, dim, i))
    })?;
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
    if degree > 1 {
        return function_rips_matrix(matrix, n, function, threshold, degree as usize + 1)?
            .minimal_presentation(degree);
    }
    check_matrix(matrix, n)?;
    check_threshold(threshold)?;
    check_function(function, n)?;
    let g = Graph::new(function, threshold, |i, j| matrix[i * n + j])?;
    minimal_presentation(&pruned_firep(&g, degree)?)
}
