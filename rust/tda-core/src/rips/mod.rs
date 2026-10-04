//! Vietoris–Rips persistence.
//!
//! Pipeline:
//!
//! 1. Edges of length `<= min(threshold, enclosing radius)`, distances in
//!    GUDHI's double-precision order (`graph.rs`), sorted by
//!    (length, colex index). Past the enclosing radius every Rips complex is
//!    a cone, so the cut changes no pair.
//! 2. H0 by union-find over the sorted edges.
//! 3. Optionally (dimension 2 and up by default) an edge collapse that
//!    preserves the persistence diagram (`collapse.rs`).
//! 4. Each dimension `d >= 1`: assemble the columns by a bitset sweep
//!    (`sweep.rs`), then reduce them (`reduce.rs`); the pivots of dimension
//!    `d` clear columns of dimension `d + 1`.

mod adj;
mod collapse;
mod graph;
mod reduce;
mod simplex;
mod sweep;

use crate::field::{check_modulus, Field, Zp, Z2};
use crate::{Error, Pair};
use adj::{Adj, DenseAdj, SparseAdj, MAX_VERTS};
use graph::Edges;
use crate::pivots::PivotMap;
use reduce::Ctx;
use simplex::Binom;

/// When to run the edge collapse before the dimensions `>= 1`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum Collapse {
    /// Collapse when `max_dim >= 2` (where it pays off; measured).
    #[default]
    Auto,
    /// Never collapse.
    Never,
    /// Always collapse (for testing).
    Always,
}

/// Options for [`rips_from_points`] and [`rips_from_distance_matrix`].
#[derive(Clone, Copy, Debug)]
pub struct RipsOptions {
    /// Diameter cutoff: simplices with diameter `<= threshold` are kept.
    /// `f64::INFINITY` means the enclosing radius (no pair is lost).
    pub threshold: f64,
    /// Largest homology dimension computed.
    pub max_dim: usize,
    /// Prime coefficient modulus in `[2, 251]`.
    pub modulus: u32,
    /// Edge collapse policy.
    pub collapse: Collapse,
}

impl Default for RipsOptions {
    fn default() -> Self {
        RipsOptions {
            threshold: f64::INFINITY,
            max_dim: 1,
            modulus: 2,
            collapse: Collapse::Auto,
        }
    }
}

/// Largest supported `max_dim` (simplices of up to `MAX_VERTS` vertices).
pub const MAX_DIM: usize = MAX_VERTS - 3;

fn check_options(o: &RipsOptions) -> Result<(), Error> {
    if o.threshold.is_nan() || o.threshold < 0.0 {
        return Err(Error::InvalidInput(format!(
            "threshold must be non-negative or +infinity, got {}",
            o.threshold
        )));
    }
    if o.max_dim > MAX_DIM {
        return Err(Error::TooLarge(format!(
            "max_dim {} exceeds the supported maximum {MAX_DIM}",
            o.max_dim
        )));
    }
    check_modulus(o.modulus)
}

/// Rips persistence of a point cloud (`points` row-major, `dim`
/// coordinates per point). Returns the off-diagonal pairs of `H_0` to
/// `H_max_dim`, essential classes with infinite death.
pub fn rips_from_points(points: &[f64], dim: usize, opts: &RipsOptions) -> Result<Vec<Pair>, Error> {
    check_options(opts)?;
    graph::check_points(points, dim)?;
    let (edges, _) = graph::edges_from_points(points, dim, opts.threshold);
    run(edges, opts)
}

/// Rips persistence of a dense `n x n` distance matrix (row-major). Only
/// the strict lower triangle is read; `+inf` entries are absent edges.
pub fn rips_from_distance_matrix(
    matrix: &[f64],
    n: usize,
    opts: &RipsOptions,
) -> Result<Vec<Pair>, Error> {
    check_options(opts)?;
    graph::check_matrix(matrix, n)?;
    let (edges, _) = graph::edges_from_matrix(matrix, n, opts.threshold);
    run(edges, opts)
}

/// Union-find over the sorted edges. Appends the `H_0` pairs (all births are
/// 0) and returns, per edge rank, whether the edge merged two components.
fn h0(e: &Edges, out: &mut Vec<Pair>) -> Vec<bool> {
    let n = e.n;
    let mut parent: Vec<u32> = (0..n as u32).collect();
    let mut size = vec![1u32; n];
    let find = |parent: &mut Vec<u32>, mut x: u32| {
        while parent[x as usize] != x {
            let g = parent[parent[x as usize] as usize];
            parent[x as usize] = g;
            x = g;
        }
        x
    };
    let mut is_mst = vec![false; e.len()];
    let mut components = n;
    for r in 0..e.len() {
        let a = find(&mut parent, e.u[r]);
        let b = find(&mut parent, e.v[r]);
        if a == b {
            continue;
        }
        let (big, small) = if size[a as usize] >= size[b as usize] {
            (a, b)
        } else {
            (b, a)
        };
        parent[small as usize] = big;
        size[big as usize] += size[small as usize];
        is_mst[r] = true;
        components -= 1;
        if e.d[r] > 0.0 {
            out.push(Pair {
                dim: 0,
                birth: 0.0,
                death: e.d[r],
            });
        }
    }
    for _ in 0..components {
        out.push(Pair {
            dim: 0,
            birth: 0.0,
            death: f64::INFINITY,
        });
    }
    is_mst
}

/// Dense rank matrix when it is small (`<= 16 MiB`) or the graph is dense.
fn use_dense(e: &Edges) -> bool {
    let n = e.n as u64;
    let cells = n * n;
    cells <= 4 << 20 || (cells <= 16 << 20 && 8 * e.len() as u64 >= cells)
}

fn run(edges: Edges, opts: &RipsOptions) -> Result<Vec<Pair>, Error> {
    let mut out = Vec::new();
    let is_mst = h0(&edges, &mut out);
    if opts.max_dim == 0 || edges.len() == 0 {
        return Ok(out);
    }
    let n = edges.n;
    // Keys hold the max-edge rank in 32 bits and colex(S) in 32 bits; the
    // largest S is that of a (max_dim + 1)-simplex: C(n, max_dim) values.
    let binom = Binom::new(n, opts.max_dim + 2);
    if edges.len() >= NONE_RANK as usize {
        return Err(Error::TooLarge(format!("{} edges", edges.len())));
    }
    if binom.c(n as u32, opts.max_dim) > u64::from(u32::MAX) {
        return Err(Error::TooLarge(format!(
            "{n} points at max_dim {}: simplex keys exceed 64 bits",
            opts.max_dim
        )));
    }
    let collapse = match opts.collapse {
        Collapse::Always => true,
        Collapse::Never => false,
        Collapse::Auto => opts.max_dim >= 2,
    };
    let (edges, is_mst) = if collapse {
        let c = if use_dense(&edges) {
            collapse::collapse(&edges, &DenseAdj::new(&edges))
        } else {
            collapse::collapse(&edges, &SparseAdj::new(&edges))
        };
        let mut scratch = Vec::new();
        let mst = h0(&c, &mut scratch);
        (c, mst)
    } else {
        (edges, is_mst)
    };
    if opts.modulus == 2 {
        higher(&edges, &is_mst, &binom, opts, &Z2, &mut out);
    } else {
        higher(&edges, &is_mst, &binom, opts, &Zp::new(opts.modulus), &mut out);
    }
    Ok(out)
}

const NONE_RANK: u32 = adj::NONE;

fn higher<F: Field>(
    e: &Edges,
    is_mst: &[bool],
    binom: &Binom,
    opts: &RipsOptions,
    f: &F,
    out: &mut Vec<Pair>,
) {
    if use_dense(e) {
        higher_with(&DenseAdj::new(e), e, is_mst, binom, opts, f, out);
    } else {
        higher_with(&SparseAdj::new(e), e, is_mst, binom, opts, f, out);
    }
}

fn higher_with<A: Adj, F: Field>(
    adj: &A,
    e: &Edges,
    is_mst: &[bool],
    binom: &Binom,
    opts: &RipsOptions,
    f: &F,
    out: &mut Vec<Pair>,
) {
    let (lens_min, cols1) = sweep::sweep_edges(e, is_mst);
    let ctx = Ctx {
        adj,
        e,
        binom,
        lens_min: &lens_min,
    };
    let mut prev: PivotMap = reduce::reduce(&ctx, f, 1, &cols1, out);
    for d in 2..=opts.max_dim {
        let cols = sweep::sweep_simplices(e, d, binom, &prev);
        prev = reduce::reduce(&ctx, f, d, &cols, out);
    }
}
