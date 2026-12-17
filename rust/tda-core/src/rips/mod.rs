//! Vietoris–Rips persistence.
//!
//! For H₀ alone without a diameter cutoff, Prim's algorithm computes the
//! merge values directly from distances. For all other requests:
//!
//! 1. Edges of length `<= min(threshold, enclosing radius)`, distances in
//!    GUDHI's double-precision order (`graph.rs`), sorted by
//!    (length, colex index). Past the enclosing radius every Rips complex is
//!    a cone, so the cut changes no pair.
//! 2. H0 by union-find over the sorted edges.
//! 3. Optionally an edge collapse that preserves the persistence diagram
//!    (`collapse.rs`): by default first thing for dimension 2 and up, and
//!    for H1 alone only when the uncollapsed reduction outgrows its budget
//!    (`auto_limit`).
//! 4. Each dimension `d >= 1`: assemble the columns by a bitset sweep
//!    (`sweep.rs`), then reduce them (`reduce.rs`); the pivots of dimension
//!    `d` clear columns of dimension `d + 1`.
//!
//! With representatives (`reps.rs`), steps 2 and 4 run without the collapse
//! and keep, per dimension, the reduction columns (cocycles) or the death
//! simplices, whose boundary columns a second, homology-side reduction turns
//! into cycles.

mod adj;
mod collapse;
pub(crate) mod graph;
mod reduce;
mod reps;
mod simplex;
mod sweep;

pub use reps::{RepresentativeKind, Representatives, RipsRepresentatives};

use crate::field::{check_modulus, Field, Zp, Z2};
use crate::heap::Entry;
use crate::{Error, Pair};
use adj::{Adj, DenseAdj, SparseAdj, MAX_VERTS};
use graph::Edges;
use reduce::{Ctx, Record};
use simplex::Binom;

/// When to run the edge collapse before the dimensions `>= 1`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
#[non_exhaustive]
pub enum Collapse {
    /// Collapse first when `max_dim >= 2` (where it pays off; measured).
    /// With `max_dim == 1`, reduce the uncollapsed filtration and collapse
    /// only if one working column outgrows a budget that depends on the
    /// shape of the data (low-dimensional: `max(2^20, 2m)` entries;
    /// otherwise 128 MiB).
    #[default]
    Auto,
    /// Never collapse.
    Never,
    /// Always collapse: for the crate's tests, not a supported setting.
    #[doc(hidden)]
    Always,
}

/// Options for [`rips_from_points`] and [`rips_from_distance_matrix`].
#[derive(Clone, Copy, Debug)]
pub struct RipsOptions {
    /// Diameter cutoff: simplices with diameter `<= threshold` are kept.
    /// `f64::INFINITY` means the enclosing radius (no pair is lost).
    /// Maximum edge length in input distance units, inclusive. The Rips filtration value of a simplex is its diameter.
    pub threshold: f64,
    /// Largest homology dimension computed.
    pub max_dim: usize,
    /// Prime coefficient modulus in `[2, 2^31 - 1]` ([`crate::MAX_MODULUS`]).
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
            "maxDim {} exceeds the supported maximum {MAX_DIM}",
            o.max_dim
        )));
    }
    check_modulus(o.modulus)
}

/// Rips persistence of a point cloud (`points` row-major, `dim`
/// coordinates per point). Returns the off-diagonal pairs of `H_0` to
/// `H_max_dim`, essential classes with infinite death.
pub fn rips_from_points(
    points: &[f64],
    dim: usize,
    opts: &RipsOptions,
) -> Result<Vec<Pair>, Error> {
    check_options(opts)?;
    let n = graph::check_points(points, dim)?;
    if opts.max_dim == 0 && opts.threshold == f64::INFINITY {
        return Ok(dense_h0(n, |i, j| {
            graph::euclidean(graph::point(points, dim, j), graph::point(points, dim, i))
        }));
    }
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
    if opts.max_dim == 0 && opts.threshold == f64::INFINITY {
        return Ok(dense_h0(n, |i, j| matrix[i * n + j]));
    }
    let (edges, _) = graph::edges_from_matrix(matrix, n, opts.threshold);
    run(edges, opts)
}

/// Prim's algorithm on the complete graph, calling distance with i > j.
/// At each radius a minimum spanning tree connects precisely the components
/// of the threshold graph, so its positive edge lengths give the H₀ deaths
/// with multiplicity, even for ties. The graph is already connected by the
/// enclosing radius when that is finite. Each infinite edge starts another
/// component of the finite graph, hence another essential interval.
fn dense_h0(n: usize, distance: impl Fn(usize, usize) -> f64) -> Vec<Pair> {
    #[cfg(target_arch = "wasm32")]
    memory_phase::set(1);
    let mut pairs = memory_phase::capacity_vec!(n, n as u64);
    let mut pending: Vec<_> = memory_phase::capacity_collect!((1..n).map(|i| (i, f64::INFINITY)));
    let mut vertex = 0;
    while !pending.is_empty() {
        let mut next = 0;
        let mut death = f64::INFINITY;
        for (pos, (other, best)) in pending.iter_mut().enumerate() {
            let d = distance(vertex.max(*other), vertex.min(*other));
            if d < *best {
                *best = d;
            }
            if *best < death {
                next = pos;
                death = *best;
            }
        }
        vertex = pending.swap_remove(next).0;
        if death > 0.0 {
            pairs.push(Pair {
                dim: 0,
                birth: 0.0,
                death,
            });
        }
    }
    pairs.sort_unstable_by(|p, q| p.death.total_cmp(&q.death));
    pairs.push(Pair {
        dim: 0,
        birth: 0.0,
        death: f64::INFINITY,
    });
    pairs
}

/// Rips persistence of a point cloud with representatives of the pairs of the
/// dimensions in `dims` (dimensions above `max_dim` are ignored): cycles or
/// cocycles, see [`RepresentativeKind`] and [`Representatives`]. Cycles are
/// given for the finite pairs, cocycles for every pair. The pairs are the
/// multiset [`rips_from_points`] returns. Computed on the uncollapsed
/// filtration whatever `opts.collapse` says (an edge collapse changes the
/// complex the representatives live in).
pub fn rips_representatives_from_points(
    points: &[f64],
    dim: usize,
    opts: &RipsOptions,
    kind: RepresentativeKind,
    dims: &[usize],
) -> Result<RipsRepresentatives, Error> {
    check_options(opts)?;
    graph::check_points(points, dim)?;
    let (edges, _) = graph::edges_from_points(points, dim, opts.threshold);
    reps::run(edges, opts, kind, dims)
}

/// [`rips_representatives_from_points`] for a dense `n x n` distance matrix
/// (strict lower triangle read, `+inf` = no edge).
pub fn rips_representatives_from_distance_matrix(
    matrix: &[f64],
    n: usize,
    opts: &RipsOptions,
    kind: RepresentativeKind,
    dims: &[usize],
) -> Result<RipsRepresentatives, Error> {
    check_options(opts)?;
    graph::check_matrix(matrix, n)?;
    let (edges, _) = graph::edges_from_matrix(matrix, n, opts.threshold);
    reps::run(edges, opts, kind, dims)
}

/// Union-find over the sorted edges. Appends the `H_0` pairs (all births are
/// 0) and returns, per edge rank, whether the edge merged two components.
fn h0(e: &Edges, out: &mut Vec<Pair>) -> Vec<bool> {
    let n = e.n;
    let mut parent: Vec<u32> = memory_phase::capacity_collect!(0..n as u32);
    let mut size = memory_phase::capacity_repeat!(1u32, n, (n) as u64);
    let find = |parent: &mut Vec<u32>, mut x: u32| {
        while parent[x as usize] != x {
            let g = parent[parent[x as usize] as usize];
            parent[x as usize] = g;
            x = g;
        }
        x
    };
    let mut is_mst = memory_phase::capacity_repeat!(false, e.len(), (e.len()) as u64);
    let mut components = n;
    for (r, merged) in is_mst.iter_mut().enumerate() {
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
        *merged = true;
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

/// Dense rank matrix (O(n) per coboundary scan, O(1) lookups) when the graph
/// is dense, i.e. at least 1/8 of all pairs are edges, and the matrix fits in
/// 64 MiB; otherwise CSR lists (O(degree) scans).
fn use_dense(e: &Edges) -> bool {
    let n = e.n as u64;
    let cells = n * n;
    cells <= 16 << 20 && 16 * e.len() as u64 >= cells
}

fn check_edge_count(count: usize) -> Result<(), Error> {
    if count >= NONE_RANK as usize {
        return Err(too_many_edges(count));
    }
    Ok(())
}

/// The refusal of more edges than a 32-bit edge rank numbers.
pub(crate) fn too_many_edges(count: usize) -> Error {
    Error::TooLarge(format!(
        "{count} edges: edge ranks are 32-bit; use fewer points or a smaller maxEdgeLength"
    ))
}

/// The refusal of `n` points at `max_dim` when a simplex key's colex half
/// does not fit: a key holds the rank of the simplex's longest edge in 32
/// bits and the colex index of its other vertices, one of `C(n, max_dim)`
/// values, in the other 32.
pub(crate) fn colex_too_large(n: usize, max_dim: usize) -> Error {
    Error::TooLarge(format!(
        "{n} points at maxDim {max_dim}: a simplex of dimension maxDim + 1 is keyed by the index of \
         its vertices off its longest edge, one of C({n}, {max_dim}) values, and they do not fit in \
         32 bits; use fewer points or a smaller maxDim"
    ))
}

fn key_table(n: usize, max_dim: usize, edge_count: usize) -> Result<Binom, Error> {
    // Keys hold the max-edge rank in 32 bits and colex(S) in 32 bits; the
    // largest S is that of a (max_dim + 1)-simplex: C(n, max_dim) values.
    let binom = Binom::new(n, max_dim + 2);
    check_edge_count(edge_count)?;
    if binom.c(n as u32, max_dim) > u64::from(u32::MAX) {
        return Err(colex_too_large(n, max_dim));
    }
    Ok(binom)
}

fn run(edges: Edges, opts: &RipsOptions) -> Result<Vec<Pair>, Error> {
    let mut out = Vec::new();
    let is_mst = h0(&edges, &mut out);
    if opts.max_dim == 0 || edges.len() == 0 {
        return Ok(out);
    }
    let n = edges.n;
    let binom = key_table(n, opts.max_dim, edges.len())?;
    let mut higher_pairs = Vec::new();
    // The collapse works on n x n bitsets; past `bitset_limit` it is skipped.
    let can_collapse = n <= bitset_limit();
    let collapse_now = can_collapse
        && match opts.collapse {
            Collapse::Always => true,
            Collapse::Never => false,
            Collapse::Auto => opts.max_dim >= 2,
        };
    if !collapse_now {
        // H1 only (or collapse disabled): reduce the full filtration, but in
        // Auto mode give up if one working column grows past `auto_limit`
        // entries, then collapse and start over on the collapsed filtration.
        let limit = if opts.collapse == Collapse::Auto && can_collapse {
            auto_limit(&edges, opts.modulus)
        } else {
            usize::MAX
        };
        if higher(&edges, &is_mst, &binom, opts, limit, &mut higher_pairs) {
            out.append(&mut higher_pairs);
            return Ok(out);
        }
        higher_pairs.clear();
    }
    let c = if use_dense(&edges) {
        collapse::collapse(&edges, &DenseAdj::new(&edges))
    } else {
        collapse::collapse(&edges, &SparseAdj::new(&edges))
    };
    let mst = h0(&c, &mut Vec::new());
    let done = higher(&c, &mst, &binom, opts, usize::MAX, &mut higher_pairs);
    debug_assert!(done);
    out.append(&mut higher_pairs);
    Ok(out)
}

const NONE_RANK: u32 = adj::NONE;

#[cfg(test)]
thread_local! {
    static LIMIT_OVERRIDE: core::cell::Cell<Option<usize>> = const { core::cell::Cell::new(None) };
}

#[cfg(test)]
thread_local! {
    static BITSET_OVERRIDE: core::cell::Cell<Option<usize>> = const { core::cell::Cell::new(None) };
}

/// Largest `n` for the `n x n` adjacency bitsets of the sweeps and the
/// collapse (16384: 32 MiB per bitset). Larger inputs use list-based sweeps
/// and no collapse.
fn bitset_limit() -> usize {
    #[cfg(test)]
    if let Some(l) = BITSET_OVERRIDE.with(|c| c.get()) {
        return l;
    }
    1 << 14
}

/// Working-column memory of the uncollapsed H1 attempt in `Collapse::Auto`
/// on data that is not low-dimensional (2^24 heap entries over Z/2).
const UNCOLLAPSED_BYTES: usize = 1 << 27;

/// `5^(1 / 2.2)`: see [`low_dimensional`].
const LOW_DIM_RATIO: f64 = 2.078;

/// Heap-size limit (entries of one working column) for the uncollapsed H1
/// attempt in `Collapse::Auto`; past it the attempt is dropped and the
/// collapsed filtration reduced instead.
///
/// The uncollapsed reduction blows up on a long-lived class whose cocycle
/// grows with the scale. On low-dimensional data (a noisy circle at the
/// enclosing radius: 10^7 entries, seconds) the collapse keeps about 4% of
/// the edges and finishes in a fraction of that time, so the attempt gives
/// up early, at `max(2^20, 2m)` entries, as it always did. Elsewhere (fat
/// tori, solids, higher-dimensional clouds) the collapse keeps more edges
/// and costs more per edge, often more than the whole uncollapsed reduction
/// (2x on a torus of 1,000 points, 7x on a 10D cloud), while that reduction
/// mostly fits in [`UNCOLLAPSED_BYTES`]; the attempt may use that much.
fn auto_limit(e: &Edges, modulus: u32) -> usize {
    #[cfg(test)]
    if let Some(l) = LIMIT_OVERRIDE.with(|c| c.get()) {
        return l;
    }
    let base = (2 * e.len()).max(1 << 20);
    if low_dimensional(&e.d) {
        return base;
    }
    let entry = if modulus == 2 {
        core::mem::size_of::<Entry<<Z2 as Field>::E>>()
    } else {
        core::mem::size_of::<Entry<<Zp as Field>::E>>()
    };
    base.max(UNCOLLAPSED_BYTES / entry)
}

/// Whether the number of pairs within distance `r` grows slower than
/// `r^2.2` between the 5% and 25% quantiles of the sorted edge lengths `d`,
/// that is `q25 / q05 > 5^(1 / 2.2)`: a large-scale correlation-dimension
/// estimate below 2.2. Measured at the enclosing radius: noisy circles and
/// thin annuli 1.0–1.6; squares and spheres 1.8–2.1; tori with a thin tube
/// (radius at most a quarter of the ring's) 1.9–2.2, with a fatter one
/// 2.2–2.4; Klein bottles 2.4; cubes 2.6; 10D clouds 6.6. A zero quantile
/// (many coincident points) counts as low-dimensional: the old limit.
fn low_dimensional(d: &[f64]) -> bool {
    let m = d.len();
    let (lo, hi) = (d[m / 20], d[m / 4]);
    !(lo > 0.0 && hi <= lo * LOW_DIM_RATIO)
}

/// Dimensions `1..=max_dim`. Returns false if a reduction hit `limit`.
fn higher(
    e: &Edges,
    is_mst: &[bool],
    binom: &Binom,
    opts: &RipsOptions,
    limit: usize,
    out: &mut Vec<Pair>,
) -> bool {
    match (opts.modulus == 2, use_dense(e)) {
        (true, true) => higher_with(&DenseAdj::new(e), e, is_mst, binom, opts, &Z2, limit, out),
        (true, false) => higher_with(&SparseAdj::new(e), e, is_mst, binom, opts, &Z2, limit, out),
        (false, dense) => {
            let f = Zp::new(opts.modulus);
            if dense {
                higher_with(&DenseAdj::new(e), e, is_mst, binom, opts, &f, limit, out)
            } else {
                higher_with(&SparseAdj::new(e), e, is_mst, binom, opts, &f, limit, out)
            }
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn higher_with<A: Adj, F: Field>(
    adj: &A,
    e: &Edges,
    is_mst: &[bool],
    binom: &Binom,
    opts: &RipsOptions,
    f: &F,
    limit: usize,
    out: &mut Vec<Pair>,
) -> bool {
    let bits = e.n <= bitset_limit();
    let (lens_min, cols1) = if bits {
        sweep::sweep_edges(e, is_mst)
    } else {
        sweep::sweep_edges_lists(e, adj, is_mst)
    };
    let ctx = Ctx {
        adj,
        e,
        binom,
        lens_min: &lens_min,
    };
    let Some(mut prev) = reduce::reduce(
        &ctx,
        f,
        1,
        &cols1,
        limit,
        out,
        &mut Record::new(false, false, false),
    ) else {
        return false;
    };
    for d in 2..=opts.max_dim {
        let cols = if bits {
            sweep::sweep_simplices(e, d, binom, &prev)
        } else {
            sweep::sweep_simplices_lists(e, adj, d, binom, &prev)
        };
        let Some(p) = reduce::reduce(
            &ctx,
            f,
            d,
            &cols,
            limit,
            out,
            &mut Record::new(false, false, false),
        ) else {
            return false;
        };
        prev = p;
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn zero_dimensional_pairs_match_the_sorted_edges() {
        let mut state = 296_u32;
        let mut draw = || {
            state = state.wrapping_mul(1664525).wrapping_add(1013904223);
            f64::from(state) / 4294967296.
        };
        let same = |got: Vec<Pair>, want: Vec<Pair>| {
            assert_eq!(got.len(), want.len());
            for (p, q) in got.iter().zip(want) {
                assert_eq!(p.dim, q.dim);
                assert_eq!(p.birth.to_bits(), q.birth.to_bits());
                assert_eq!(p.death.to_bits(), q.death.to_bits());
            }
        };
        for (n, dim) in [(1, 2), (31, 1), (128, 3), (257, 2), (320, 5)] {
            for ties in [true, false] {
                let points: Vec<_> = (0..n * dim)
                    .map(|_| {
                        let x = draw();
                        if ties {
                            (x * 3.).floor()
                        } else {
                            x
                        }
                    })
                    .collect();
                let mut matrix = vec![f64::NAN; n * n];
                for i in 1..n {
                    for j in 0..i {
                        // Two disconnected components and asymmetric storage.
                        matrix[i * n + j] = if (i ^ j) & 1 != 0 {
                            f64::INFINITY
                        } else if ties {
                            -0.0_f64 + (draw() * 8.).floor()
                        } else {
                            draw()
                        };
                    }
                }
                for threshold in [f64::INFINITY, 0.5] {
                    let opts = RipsOptions {
                        max_dim: 0,
                        threshold,
                        modulus: 3,
                        ..Default::default()
                    };
                    let want =
                        run(graph::edges_from_points(&points, dim, threshold).0, &opts).unwrap();
                    same(rips_from_points(&points, dim, &opts).unwrap(), want);
                    let want =
                        run(graph::edges_from_matrix(&matrix, n, threshold).0, &opts).unwrap();
                    same(rips_from_distance_matrix(&matrix, n, &opts).unwrap(), want);
                }
            }
        }
        let opts = RipsOptions {
            max_dim: 0,
            ..Default::default()
        };
        for scale in [0., f64::from_bits(1), f64::MAX] {
            let x: Vec<_> = (0..192).map(|i| (f64::from(i % 3) - 1.) * scale).collect();
            let want = run(graph::edges_from_points(&x, 1, opts.threshold).0, &opts).unwrap();
            same(rips_from_points(&x, 1, &opts).unwrap(), want);
        }
    }

    /// The list-based sweeps (used past `bitset_limit`) against the bitset
    /// sweeps, in every dimension up to 3, with ties and both fields.
    #[test]
    fn list_sweeps_match_bitset_sweeps() {
        let mut s = 7u64;
        let mut next = || {
            s = s
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (s >> 11) as f64 / (1u64 << 53) as f64
        };
        for case in 0..200 {
            let n = 4 + case % 30;
            let dim = 1 + case % 4;
            let lattice = case % 3 == 0;
            let pts: Vec<f64> = (0..n * dim)
                .map(|_| {
                    if lattice {
                        (next() * 4.0).floor()
                    } else {
                        next()
                    }
                })
                .collect();
            let opts = RipsOptions {
                threshold: if case % 2 == 0 { f64::INFINITY } else { 0.8 },
                max_dim: 1 + case % 3,
                modulus: if case % 5 == 0 { 3 } else { 2 },
                collapse: Collapse::Never,
            };
            let mut want = rips_from_points(&pts, dim, &opts).unwrap();
            BITSET_OVERRIDE.with(|c| c.set(Some(0)));
            let mut got = rips_from_points(&pts, dim, &opts).unwrap();
            BITSET_OVERRIDE.with(|c| c.set(None));
            crate::sort_pairs(&mut want);
            crate::sort_pairs(&mut got);
            assert_eq!(got, want, "case {case}");
        }
    }

    /// Forces the Auto fallback (abort, collapse, redo) on every input and
    /// checks it against the uncollapsed computation.
    #[test]
    fn auto_fallback_matches() {
        let mut s = 42u64;
        let mut next = || {
            s = s
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (s >> 11) as f64 / (1u64 << 53) as f64
        };
        for case in 0..300 {
            let n = 3 + case % 25;
            let dim = 1 + case % 3;
            let pts: Vec<f64> = (0..n * dim).map(|_| next()).collect();
            for modulus in [2u32, 3] {
                let base = RipsOptions {
                    threshold: if case % 2 == 0 { f64::INFINITY } else { 0.6 },
                    max_dim: 1,
                    modulus,
                    collapse: Collapse::Never,
                };
                let mut want = rips_from_points(&pts, dim, &base).unwrap();
                LIMIT_OVERRIDE.with(|c| c.set(Some(case % 3)));
                let auto = RipsOptions {
                    collapse: Collapse::Auto,
                    ..base
                };
                let mut got = rips_from_points(&pts, dim, &auto).unwrap();
                LIMIT_OVERRIDE.with(|c| c.set(None));
                crate::sort_pairs(&mut want);
                crate::sort_pairs(&mut got);
                assert_eq!(got, want, "case {case} p={modulus}");
            }
        }
    }

    /// The shape test behind `auto_limit`: a noisy circle and a square are
    /// low-dimensional at large scale, a torus with a fat tube and a 10D
    /// cloud are not, and only the latter get the larger budget (by field).
    #[test]
    fn auto_limit_follows_the_shape() {
        let mut s = 99u64;
        let mut next = || {
            s = s
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (s >> 11) as f64 / (1u64 << 53) as f64
        };
        let tau = std::f64::consts::TAU;
        let mut circle = Vec::new();
        let mut torus = Vec::new();
        for _ in 0..400 {
            let (a, r) = (next() * tau, 1.0 + 0.1 * (next() - 0.5));
            circle.extend([r * a.cos(), r * a.sin()]);
            let (u, v) = (next() * tau, next() * tau);
            let ring = 1.0 + 0.4 * v.cos();
            torus.extend([ring * u.cos(), ring * u.sin(), 0.4 * v.sin()]);
        }
        let square: Vec<f64> = (0..400 * 2).map(|_| next()).collect();
        let cloud: Vec<f64> = (0..400 * 10).map(|_| next()).collect();
        let edges = |p: &[f64], dim| graph::edges_from_points(p, dim, f64::INFINITY).0;
        let base = |e: &Edges| (2 * e.len()).max(1 << 20);
        for (pts, dim) in [(&circle, 2), (&square, 2)] {
            let e = edges(pts, dim);
            assert!(low_dimensional(&e.d), "dim {dim}");
            assert_eq!(auto_limit(&e, 2), base(&e));
        }
        for (pts, dim) in [(&torus, 3), (&cloud, 10)] {
            let e = edges(pts, dim);
            assert!(!low_dimensional(&e.d), "dim {dim}");
            assert_eq!(auto_limit(&e, 2), 1 << 24);
            assert_eq!(auto_limit(&e, 3), 1 << 23);
        }
        assert!(low_dimensional(&[0.0, 0.0, 0.0, 0.0, 1.0]));
    }
}

#[test]
fn edge_count_contracts() {
    check_edge_count(u32::MAX as usize - 1).unwrap();
    let sentinel = u32::MAX as usize;
    assert_eq!(
        key_table(100_000, 1, sentinel).err(),
        Some(too_many_edges(sentinel))
    );
    assert_eq!(
        key_table(100_000, 1, sentinel - 1).unwrap().c(100_000, 1),
        100_000
    );
    assert!(
        matches!(check_edge_count(u32::MAX as usize),Err(Error::TooLarge(m)) if m.contains("edge ranks"))
    );
}
