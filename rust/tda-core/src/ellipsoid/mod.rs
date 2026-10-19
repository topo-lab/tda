//! Local-PCA ellipsoids and the Rips-type ellipsoid complex of Canova,
//! Kališnik, Moser, Rieck and Žegarac, "Persistent Homology via Ellipsoids"
//! (arXiv:2408.11450).
//!
//! A port of `archive/cpp:test/native/ellipsoid_complex.hpp` (the native
//! tests' oracle from 2026-10-15,
//! `archive/cpp:test/native/ellipsoid_complex.hpp` since 2026-10-16; its
//! recorded outputs are `test/fixtures/ellipsoid_rust/` and
//! `tests/fixtures/ellipsoid/cpp_pairs.txt`) and of the ellipsoid entry
//! points of the C++ glue the module once had (now
//! `rust/tda-wasm/src/api/ellipsoid.rs`); see the header for the derivations:
//!
//! * every point gets an ellipsoid from the PCA of its k nearest neighbours
//!   (paper Algorithm 1): `Sigma = F^T diag(L^2) F`, `M = Sigma^{-1}`,
//!   `E_r(c) = { x : (x - c)^T M (x - c) <= r^2 }`;
//! * two ellipsoids first touch at `r*`, `r*^2 = max_{mu in [0, 1]} g(mu)`,
//!   `g(mu) = mu (1 - mu) v^T N(mu)^{-1} v`, `N(mu) = mu Sigma_A + (1 - mu)
//!   Sigma_B` (the concave dual), found by Illinois regula falsi on `g'`
//!   with a certified enclosure (secant below, tangent above);
//! * the complex is the FLAG complex of the edges at `2 r*` (the
//!   Rips-comparable scale), not a nerve (paper Def. 2.2).
//!
//! Same operations in the same order as the header, so every value is the
//! C++'s to the bit: Rust never fuses `a * b + c`, and the 2D eigensolve's
//! `hypot` is the `libm` crate's, a port of the musl code the Emscripten
//! build of the C++ linked.

// The port keeps the C++'s comparisons, `!(x > 0.0)` included (true for
// NaN, where `x <= 0.0` is not), and its index loops over parallel arrays, so
// that a reader can check it line by line against the header.
#![allow(clippy::neg_cmp_op_on_partial_ord, clippy::needless_range_loop)]

pub mod cech;
mod linalg;

use core::fmt;

use crate::complex::Complex;
use linalg::{by_dim, cholesky, cholesky_solve, dot, eigen_symmetric, quad_form, MAX_DIM};

/// A refusal of the ellipsoid builders: the C++ engine's message, verbatim.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Error {
    /// An argument the builder refuses (the C++ threw
    /// `std::invalid_argument`; a `RangeError` in JavaScript).
    Invalid(String),
    /// A failure on accepted input (the C++ threw `std::runtime_error`; an
    /// `Error` in JavaScript): a fitted shape that is not positive definite.
    Failed(String),
    /// A complex past the core's limits ([`crate::Error::TooLarge`]), with the
    /// core's `input too large: ` prefix, as the C++ passed it on.
    TooLarge(String),
}

impl Error {
    /// The message.
    pub fn message(&self) -> &str {
        match self {
            Error::Invalid(m) | Error::Failed(m) | Error::TooLarge(m) => m,
        }
    }
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.message())
    }
}

impl std::error::Error for Error {}

impl From<crate::Error> for Error {
    /// The flag and explicit builders' errors with the core's prefix, as the
    /// C++ passed them on (an invalid edge or simplex cannot occur: the
    /// builders make their own).
    fn from(e: crate::Error) -> Self {
        match e {
            crate::Error::InvalidInput(_) => Error::Invalid(e.to_string()),
            crate::Error::TooLarge(_) => Error::TooLarge(e.to_string()),
        }
    }
}

/// The `hypot` of the 2D eigensolve: the `libm` crate's, a port of musl's
/// (Apple's libm differs in about 3% of values). Public for the C ABI's
/// probe that the native differential runs the C++ oracle with.
#[doc(hidden)]
pub fn libm_hypot(x: f64, y: f64) -> f64 {
    libm::hypot(x, y)
}

/// `std::max(a, b)`: `a` unless `a < b` (so a NaN `a` is kept, a NaN `b`
/// dropped, and of two zeros the first).
#[inline]
pub(crate) fn cmax(a: f64, b: f64) -> f64 {
    if a < b {
        b
    } else {
        a
    }
}

/// `std::min(a, b)`: `a` unless `b < a`.
#[inline]
pub(crate) fn cmin(a: f64, b: f64) -> f64 {
    if b < a {
        b
    } else {
        a
    }
}

/// How the semi-axis profile is chosen.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AxesMode {
    /// Paper 2.1: the first `tangent_dimension` axes have length 1, the
    /// others `1 / axes_ratio`.
    FixedRatio,
    /// Paper Appendix 8.1: axes proportional to the local singular values,
    /// normalised by the largest and floored at `min_semi_axis`.
    PcaSingularValues,
}

/// The fitting and solver options (`EllipsoidOptions` of the header).
#[derive(Clone, Debug, PartialEq)]
pub struct Options {
    /// k, counting the point itself; clamped to the number of points.
    pub neighborhood_size: i32,
    /// See [`AxesMode`].
    pub axes_mode: AxesMode,
    /// q >= 1; read in [`AxesMode::FixedRatio`] only.
    pub axes_ratio: f64,
    /// m; -1 means `dim - 1`. Read in [`AxesMode::FixedRatio`] only.
    pub tangent_dimension: i32,
    /// Floor on the normalised semi-axes.
    pub min_semi_axis: f64,
    /// Cutoff on the emitted value `2 r*`; pairs certified to be born later
    /// are dropped without running the solver.
    pub max_filtration: f64,
    /// Certified relative tolerance on `r*`.
    pub solver_tolerance: f64,
    /// Hard cap on solver iterations.
    pub solver_max_iterations: i32,
}

impl Default for Options {
    fn default() -> Self {
        Options {
            neighborhood_size: 10,
            axes_mode: AxesMode::FixedRatio,
            axes_ratio: 2.0,
            tangent_dimension: -1,
            min_semi_axis: 1e-4,
            max_filtration: f64::INFINITY,
            solver_tolerance: 1e-6,
            solver_max_iterations: 64,
        }
    }
}

/// One fitted ellipsoid.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Ellipsoid {
    /// Ambient dimension, 2 or 3.
    pub dim: usize,
    /// The centre: the point itself.
    pub center: Vec<f64>,
    /// Orthonormal principal axes as rows, descending variance.
    pub frame: Vec<f64>,
    /// The profile at unit scale, descending, `semi_axes[0] == 1`.
    pub semi_axes: Vec<f64>,
    /// `Sigma = frame^T diag(semi^2) frame`.
    pub shape: Vec<f64>,
    /// `M = Sigma^{-1}`.
    pub inverse_shape: Vec<f64>,
    /// The lower Cholesky factor of `Sigma`.
    pub shape_cholesky: Vec<f64>,
    /// Every semi-axis exactly 1 (then `shape` is exactly the identity).
    pub is_ball: bool,
}

/// The checks of `validate_ellipsoid_input`, in its order.
pub fn validate(points: &[f64], dim: usize, o: &Options) -> Result<(), Error> {
    use Error::Invalid;
    if dim != 2 && dim != 3 {
        return Err(Invalid(format!(
            "ellipsoid_complex: only ambient dimension 2 and 3 are supported, got {dim}; higher \
             dimensions need a general symmetric eigensolver and are out of scope"
        )));
    }
    if points.len() % dim != 0 {
        return Err(Invalid(
            "ellipsoid_complex: points length must be a multiple of dim".into(),
        ));
    }
    if points.iter().any(|x| !x.is_finite()) {
        return Err(Invalid(
            "ellipsoid_complex: point coordinates must be finite".into(),
        ));
    }
    if o.neighborhood_size < 2 {
        return Err(Invalid(format!(
            "ellipsoid_complex: neighborhood_size must be at least 2, got {}",
            o.neighborhood_size
        )));
    }
    if o.axes_mode == AxesMode::FixedRatio {
        if !(o.axes_ratio >= 1.0) || !o.axes_ratio.is_finite() {
            return Err(Invalid(
                "ellipsoid_complex: axes_ratio must be finite and >= 1".into(),
            ));
        }
        let m = if o.tangent_dimension < 0 {
            dim as i32 - 1
        } else {
            o.tangent_dimension
        };
        if m < 1 || m > dim as i32 {
            return Err(Invalid(format!(
                "ellipsoid_complex: tangent_dimension must be in [1, dim], got {m}"
            )));
        }
    }
    if !(o.min_semi_axis > 0.0) || o.min_semi_axis > 1.0 {
        return Err(Invalid(
            "ellipsoid_complex: min_semi_axis must be in (0, 1]".into(),
        ));
    }
    if !(o.solver_tolerance > 0.0) {
        return Err(Invalid(
            "ellipsoid_complex: solver_tolerance must be positive".into(),
        ));
    }
    if o.solver_max_iterations < 1 {
        return Err(Invalid(
            "ellipsoid_complex: solver_max_iterations must be positive".into(),
        ));
    }
    Ok(())
}

/// Completes an ellipsoid from its centre, frame and profile:
/// `shape`, `inverse_shape` and the Cholesky factor of `shape`.
pub fn finalize_ellipsoid(e: &mut Ellipsoid) -> Result<(), Error> {
    let dim = e.dim;
    e.shape = memory_phase::capacity_repeat!(0.0, dim * dim, (dim) as u64 * (dim) as u64);
    e.inverse_shape = memory_phase::capacity_repeat!(0.0, dim * dim, (dim) as u64 * (dim) as u64);
    e.is_ball = true;
    for i in 1..dim {
        if e.semi_axes[i] != e.semi_axes[0] {
            e.is_ball = false;
        }
    }
    if e.is_ball && e.semi_axes[0] == 1.0 {
        // Exactly the unit ball: Sigma and M the identity to the last bit.
        for i in 0..dim {
            e.shape[i * dim + i] = 1.0;
            e.inverse_shape[i * dim + i] = 1.0;
        }
    } else {
        for a in 0..dim {
            let l2 = e.semi_axes[a] * e.semi_axes[a];
            let inv_l2 = 1.0 / l2;
            for i in 0..dim {
                for j in 0..dim {
                    let (ri, rj) = (e.frame[a * dim + i], e.frame[a * dim + j]);
                    e.shape[i * dim + j] += l2 * ri * rj;
                    e.inverse_shape[i * dim + j] += inv_l2 * ri * rj;
                }
            }
        }
        // Symmetrise the accumulation so Cholesky sees an exactly symmetric
        // matrix.
        for i in 0..dim {
            for j in i + 1..dim {
                let s = 0.5 * (e.shape[i * dim + j] + e.shape[j * dim + i]);
                e.shape[i * dim + j] = s;
                e.shape[j * dim + i] = s;
                let t = 0.5 * (e.inverse_shape[i * dim + j] + e.inverse_shape[j * dim + i]);
                e.inverse_shape[i * dim + j] = t;
                e.inverse_shape[j * dim + i] = t;
            }
        }
    }
    e.shape_cholesky = memory_phase::capacity_repeat!(0.0, dim * dim, (dim) as u64 * (dim) as u64);
    if !cholesky(&e.shape, dim, &mut e.shape_cholesky) {
        return Err(Error::Failed(
            "ellipsoid_complex: fitted shape matrix is not positive definite; raise min_semi_axis"
                .into(),
        ));
    }
    Ok(())
}

/// Whether `(d2, i)` comes before `(e2, j)`: by squared distance, then by
/// index. Finite coordinates give `d2` in `[0, inf]`, never NaN or -0, so
/// this is the strict order of the header's `std::pair<double, int>`.
#[inline(always)]
fn nearer(a: (f64, u32), b: (f64, u32)) -> bool {
    a.0 < b.0 || (a.0 == b.0 && a.1 < b.1)
}

/// The k points nearest to `query` (itself included), ascending by (squared
/// distance, index): the header's `std::partial_sort` on those pairs. The
/// pairs are distinct, so the answer is unique, and a bounded max-heap gives
/// it in one pass (O(n log k), comparisons on doubles) instead of a
/// selection over every pair.
///
/// Not inlined into [`fit_ellipsoids`], and specialised by dimension: the
/// scan is the hot loop of the fit (n squared distances), and inside the
/// fit's large body V8 kept fewer of its values in registers (one more spill
/// and reload per point in the wasm-bindgen module than in the Emscripten
/// one; `research/rust-port-2026-10/21-bindgen-compute-gap.md`). The same
/// operations in the same order.
#[inline(never)]
fn knn_indices(
    points: &[f64],
    dim: usize,
    query: usize,
    k: usize,
    out: &mut Vec<usize>,
    heap: &mut Vec<(f64, u32)>,
) {
    by_dim(dim, |dim| knn_indices_in(points, dim, query, k, out, heap));
}

/// [`knn_indices`] in dimension `dim` (inlined into [`by_dim`]'s arms).
#[inline(always)]
fn knn_indices_in(
    points: &[f64],
    dim: usize,
    query: usize,
    k: usize,
    out: &mut Vec<usize>,
    heap: &mut Vec<(f64, u32)>,
) {
    let n = points.len() / dim;
    let q = &points[query * dim..query * dim + dim];
    let kk = k.min(n);
    heap.clear();
    if kk == 0 {
        out.clear();
        return;
    }
    for i in 0..n {
        let p = &points[i * dim..i * dim + dim];
        let mut d2 = 0.0;
        for d in 0..dim {
            let diff = p[d] - q[d];
            d2 += diff * diff;
        }
        let item = (d2, i as u32);
        if heap.len() < kk {
            // Sift up: the root is the farthest kept pair.
            heap.push(item);
            let mut c = heap.len() - 1;
            while c > 0 {
                let parent = (c - 1) / 2;
                if nearer(heap[parent], heap[c]) {
                    heap.swap(parent, c);
                    c = parent;
                } else {
                    break;
                }
            }
        } else if nearer(item, heap[0]) {
            // Replace the farthest and sift down.
            heap[0] = item;
            let mut c = 0;
            loop {
                let (l, r) = (2 * c + 1, 2 * c + 2);
                let mut far = c;
                if l < kk && nearer(heap[far], heap[l]) {
                    far = l;
                }
                if r < kk && nearer(heap[far], heap[r]) {
                    far = r;
                }
                if far == c {
                    break;
                }
                heap.swap(c, far);
                c = far;
            }
        }
    }
    heap.sort_unstable_by(|a, b| {
        if nearer(*a, *b) {
            core::cmp::Ordering::Less
        } else if nearer(*b, *a) {
            core::cmp::Ordering::Greater
        } else {
            core::cmp::Ordering::Equal
        }
    });
    out.clear();
    out.extend(heap.iter().map(|p| p.1 as usize));
}

/// Local-PCA fitting (paper Algorithm 1): the PCA of the k nearest
/// neighbours centred at their own mean, the ellipsoid at the point.
pub fn fit_ellipsoids(points: &[f64], dim: usize, o: &Options) -> Result<Vec<Ellipsoid>, Error> {
    validate(points, dim, o)?;
    let n = points.len() / dim;
    let m = if o.tangent_dimension < 0 {
        dim - 1
    } else {
        o.tangent_dimension as usize
    };
    let mut fits = memory_phase::capacity_vec!(n, (n) as u64);
    let mut nbr = Vec::new();
    let mut scratch = Vec::new();
    for i in 0..n {
        knn_indices(
            points,
            dim,
            i,
            o.neighborhood_size as usize,
            &mut nbr,
            &mut scratch,
        );
        let k = nbr.len();
        let mut mean = [0.0; MAX_DIM];
        for &j in &nbr {
            for d in 0..dim {
                mean[d] += points[j * dim + d];
            }
        }
        for v in &mut mean[..dim] {
            *v /= k as f64;
        }
        let mut cov = [0.0; MAX_DIM * MAX_DIM];
        for &j in &nbr {
            let mut c = [0.0; MAX_DIM];
            for d in 0..dim {
                c[d] = points[j * dim + d] - mean[d];
            }
            for a in 0..dim {
                for b in 0..dim {
                    cov[a * dim + b] += c[a] * c[b];
                }
            }
        }
        for v in &mut cov[..dim * dim] {
            *v /= k as f64;
        }
        let mut e = Ellipsoid {
            dim,
            center: points[i * dim..(i + 1) * dim].to_vec(),
            frame: memory_phase::capacity_repeat!(0.0, dim * dim, (dim) as u64 * (dim) as u64),
            semi_axes: memory_phase::capacity_repeat!(1.0, dim, (dim) as u64),
            ..Ellipsoid::default()
        };
        let mut values = [0.0; MAX_DIM];
        eigen_symmetric(&cov, dim, &mut values, &mut e.frame);
        if o.axes_mode == AxesMode::FixedRatio {
            for a in m..dim {
                e.semi_axes[a] = 1.0 / o.axes_ratio;
            }
        } else {
            let lead = values[0];
            if !(lead > 0.0) || !lead.is_finite() {
                // Degenerate neighbourhood: a plain ball, as the reference.
                for a in 0..dim {
                    e.semi_axes[a] = 1.0;
                }
            } else {
                for a in 0..dim {
                    let ratio = if values[a] > 0.0 {
                        values[a] / lead
                    } else {
                        0.0
                    };
                    let len = ratio.sqrt();
                    e.semi_axes[a] = cmax(if len.is_finite() { len } else { 0.0 }, o.min_semi_axis);
                }
                e.semi_axes[0] = 1.0; // exact, not sqrt(1.0)
            }
        }
        finalize_ellipsoid(&mut e)?;
        fits.push(e);
    }
    Ok(fits)
}

/// The touch radius of two ellipsoids with its certified enclosure.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PairBirth {
    /// `radius_lower`, the value the filtration uses.
    pub radius: f64,
    /// Lower end of the enclosure.
    pub radius_lower: f64,
    /// Upper end of the enclosure.
    pub radius_upper: f64,
    /// The argmax of the dual.
    pub mu: f64,
    /// Iterations spent.
    pub iterations: i32,
    /// Whether the enclosure met the tolerance.
    pub converged: bool,
}

#[derive(Clone, Copy, Default)]
struct DualEval {
    g: f64,
    gp: f64,
    ok: bool,
}

/// `g(mu)` and `g'(mu)` with `u = N(mu)^{-1} v`.
#[inline(always)]
fn dual_eval(sa: &[f64], sb: &[f64], diff: &[f64], v: &[f64], dim: usize, mu: f64) -> DualEval {
    let mut n = [0.0; MAX_DIM * MAX_DIM];
    for i in 0..dim * dim {
        n[i] = mu * sa[i] + (1.0 - mu) * sb[i];
    }
    let mut l = [0.0; MAX_DIM * MAX_DIM];
    if !cholesky(&n, dim, &mut l) {
        return DualEval::default();
    }
    let mut u = [0.0; MAX_DIM];
    cholesky_solve(&l, v, dim, &mut u);
    let vu = dot(v, &u, dim);
    DualEval {
        g: mu * (1.0 - mu) * vu,
        gp: (1.0 - 2.0 * mu) * vu - mu * (1.0 - mu) * quad_form(diff, &u, dim),
        ok: true,
    }
}

/// The smallest `r` at which `E_r(a)` and `E_r(b)` meet
/// (`ellipsoid_pair_birth`). Both must have the same dimension.
pub fn pair_birth(a: &Ellipsoid, b: &Ellipsoid, tolerance: f64, max_iterations: i32) -> PairBirth {
    by_dim(a.dim, |dim| {
        pair_birth_in(a, b, tolerance, max_iterations, dim)
    })
}

/// [`pair_birth`] in dimension `dim` (inlined into [`by_dim`]'s arms).
#[inline(always)]
fn pair_birth_in(
    a: &Ellipsoid,
    b: &Ellipsoid,
    tolerance: f64,
    max_iterations: i32,
    dim: usize,
) -> PairBirth {
    let mut out = PairBirth {
        radius: 0.0,
        radius_lower: 0.0,
        radius_upper: 0.0,
        mu: 0.5,
        iterations: 0,
        converged: true,
    };
    let mut v = [0.0; MAX_DIM];
    let mut coincident = true;
    for d in 0..dim {
        v[d] = a.center[d] - b.center[d];
        if v[d] != 0.0 {
            coincident = false;
        }
    }
    // Duplicate points share their centre at every scale.
    if coincident {
        return out;
    }
    let mut diff = [0.0; MAX_DIM * MAX_DIM];
    for i in 0..dim * dim {
        diff[i] = a.shape[i] - b.shape[i];
    }
    // Warm start from the support functions along v.
    let norm_v = dot(&v, &v, dim).sqrt();
    let sa = quad_form(&a.shape, &v, dim).sqrt() / norm_v;
    let sb = quad_form(&b.shape, &v, dim).sqrt() / norm_v;
    let mut mu0 = 0.5;
    if sa > 0.0 && sb > 0.0 {
        mu0 = sb / (sa + sb);
    }
    if !(mu0 > 0.0 && mu0 < 1.0) {
        mu0 = 0.5;
    }
    let qa = quad_form(&a.inverse_shape, &v, dim);
    let qb = quad_form(&b.inverse_shape, &v, dim);

    // Bracket the root of g' on [0, 1].
    let (mut lo, mut hi) = (0.0, 1.0);
    let mut e_lo = DualEval {
        g: 0.0,
        gp: qb,
        ok: true,
    };
    let mut e_hi = DualEval {
        g: 0.0,
        gp: -qa,
        ok: true,
    };
    let e0 = dual_eval(&a.shape, &b.shape, &diff, &v, dim, mu0);
    if e0.ok {
        if e0.gp == 0.0 {
            let r = cmax(e0.g, 0.0).sqrt();
            out.radius = r;
            out.radius_lower = r;
            out.radius_upper = r;
            out.mu = mu0;
            return out;
        }
        if e0.gp > 0.0 {
            lo = mu0;
            e_lo = e0;
        } else {
            hi = mu0;
            e_hi = e0;
        }
    }
    // Certified enclosure of max g from the bracket (concavity).
    let enclose = |e_lo: &DualEval, e_hi: &DualEval, lo: f64, hi: f64| -> (f64, f64) {
        let mut g_lo = cmax(e_lo.g, e_hi.g);
        let w = hi - lo;
        let mut g_hi = cmin(e_lo.g + e_lo.gp * w, e_hi.g - e_hi.gp * w);
        if g_hi < g_lo {
            g_hi = g_lo;
        }
        if g_lo < 0.0 {
            g_lo = 0.0;
        }
        (g_lo, g_hi)
    };
    let (mut g_lo, mut g_hi) = enclose(&e_lo, &e_hi, lo, hi);
    out.converged = false;

    // Illinois-modified regula falsi on g'.
    let (mut f_lo, mut f_hi) = (e_lo.gp, e_hi.gp);
    for it in 0..max_iterations {
        out.iterations = it + 1;
        let (r_lo, r_hi) = (g_lo.sqrt(), g_hi.sqrt());
        if r_hi - r_lo <= tolerance * r_hi {
            out.converged = true;
            break;
        }
        let mut mid = lo + (hi - lo) * (f_lo / (f_lo - f_hi));
        let guard = 0.01 * (hi - lo);
        if !(mid > lo + guard) || !(mid < hi - guard) {
            mid = 0.5 * (lo + hi);
        }
        let em = dual_eval(&a.shape, &b.shape, &diff, &v, dim, mid);
        if !em.ok {
            break;
        }
        if em.gp == 0.0 {
            let g = cmax(em.g, 0.0);
            g_lo = g;
            g_hi = g;
            out.mu = mid;
            out.converged = true;
            break;
        }
        if em.gp > 0.0 {
            lo = mid;
            e_lo = em;
            f_lo = em.gp;
            f_hi *= 0.5;
        } else {
            hi = mid;
            e_hi = em;
            f_hi = em.gp;
            f_lo *= 0.5;
        }
        (g_lo, g_hi) = enclose(&e_lo, &e_hi, lo, hi);
        out.mu = 0.5 * (lo + hi);
    }
    out.radius_lower = g_lo.sqrt();
    out.radius_upper = g_hi.sqrt();
    out.radius = out.radius_lower;
    out
}

/// An edge of the Rips-type complex: `filtration = 2 r*`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Edge {
    /// The smaller vertex.
    pub u: u32,
    /// The larger vertex.
    pub v: u32,
    /// `2 r*`, the Rips-comparable scale.
    pub filtration: f64,
}

/// The ellipsoids and the edge stream (`ellipsoid_rips_edges`).
#[derive(Clone, Debug)]
pub struct RipsEdges {
    /// The fitted ellipsoids, one per point.
    pub ellipsoids: Vec<Ellipsoid>,
    /// Edges `(i, j)`, `i < j`, in that order, born at or below the cutoff.
    pub edges: Vec<Edge>,
    /// Pairs the cheap lower bound skipped without the solver.
    pub pruned_pairs: usize,
    /// Pairs whose enclosure did not reach the tolerance.
    pub unconverged_pairs: usize,
}

/// Fits the ellipsoids and emits the edges of the Rips-type complex.
pub fn rips_edges(points: &[f64], dim: usize, o: &Options) -> Result<RipsEdges, Error> {
    let ellipsoids = fit_ellipsoids(points, dim, o)?;
    let mut out = RipsEdges {
        ellipsoids,
        edges: Vec::new(),
        pruned_pairs: 0,
        unconverged_pairs: 0,
    };
    by_dim(dim, |dim| pairs_in(&mut out, o, dim));
    Ok(out)
}

/// The pair phase of [`rips_edges`] in dimension `dim` (inlined into
/// [`by_dim`]'s arms).
#[inline(always)]
fn pairs_in(out: &mut RipsEdges, o: &Options, dim: usize) {
    let n = out.ellipsoids.len();
    for i in 0..n {
        for j in i + 1..n {
            let (ei, ej) = (&out.ellipsoids[i], &out.ellipsoids[j]);
            if o.max_filtration.is_finite() {
                // A separating hyperplane orthogonal to v exists while
                // r (sa + sb) < |v|, so 2 r* >= 2 |v| / (sa + sb).
                let mut v = [0.0; MAX_DIM];
                let mut dist2 = 0.0;
                for d in 0..dim {
                    v[d] = ei.center[d] - ej.center[d];
                    dist2 += v[d] * v[d];
                }
                if dist2 > 0.0 {
                    let norm_v = dist2.sqrt();
                    let support = (quad_form(&ei.shape, &v, dim).sqrt()
                        + quad_form(&ej.shape, &v, dim).sqrt())
                        / norm_v;
                    if support > 0.0 && 2.0 * norm_v / support > o.max_filtration {
                        out.pruned_pairs += 1;
                        continue;
                    }
                }
            }
            let birth = pair_birth_in(ei, ej, o.solver_tolerance, o.solver_max_iterations, dim);
            if !birth.converged {
                out.unconverged_pairs += 1;
            }
            let filtration = 2.0 * birth.radius;
            if filtration <= o.max_filtration {
                out.edges.push(Edge {
                    u: i as u32,
                    v: j as u32,
                    filtration,
                });
            }
        }
    }
}

/// The checks and the options of the module's ellipsoid entry points
/// (`makeEllipsoidOptions` of the C++ glue they were ported from), in their
/// order and with their messages: `axes_ratio > 0` is the fixed ratio,
/// anything else `'pca'`; `max_filtration > 0` is a cutoff, anything else
/// none.
pub fn entry_options(
    points: &[f64],
    dimension: i32,
    neighborhood_size: i32,
    axes_ratio: f64,
    max_filtration: f64,
) -> Result<Options, Error> {
    if dimension != 2 && dimension != 3 {
        return Err(Error::Invalid(format!(
            "Ellipsoid complex supports dimension 2 and 3 only, got {dimension}"
        )));
    }
    let dim = dimension as usize;
    if points.len() % dim != 0 {
        return Err(Error::Invalid(format!(
            "Points length must be multiple of dimension, got {} points with dimension {dimension}",
            points.len()
        )));
    }
    let num_points = points.len() / dim;
    if num_points < 2 {
        return Err(Error::Invalid(format!(
            "Need at least 2 points for the ellipsoid complex, got {num_points}"
        )));
    }
    if neighborhood_size < 2 {
        return Err(Error::Invalid(format!(
            "neighborhood_size must be at least 2, got {neighborhood_size}"
        )));
    }
    let mut options = Options {
        neighborhood_size,
        ..Options::default()
    };
    if axes_ratio > 0.0 {
        options.axes_mode = AxesMode::FixedRatio;
        options.axes_ratio = axes_ratio;
    } else {
        options.axes_mode = AxesMode::PcaSingularValues;
    }
    if max_filtration > 0.0 {
        options.max_filtration = max_filtration;
    }
    Ok(options)
}

/// The Rips-type ellipsoid complex (`buildEllipsoidRips`): the vertices at
/// 0, the edges at `2 r*` up to `max_filtration` (non-positive: no cutoff),
/// every clique up to `max_simplex_dim` at its largest edge. With
/// `max_simplex_dim < 1` nothing is fitted.
pub fn rips_complex(
    points: &[f64],
    dimension: i32,
    neighborhood_size: i32,
    axes_ratio: f64,
    max_simplex_dim: i32,
    max_filtration: f64,
) -> Result<Complex, Error> {
    let options = entry_options(
        points,
        dimension,
        neighborhood_size,
        axes_ratio,
        max_filtration,
    )?;
    let dim = dimension as usize;
    let n = points.len() / dim;
    let mut edges: Vec<(u32, u32, f64)> = Vec::new();
    if max_simplex_dim >= 1 {
        let stream = rips_edges(points, dim, &options)?;
        memory_phase::capacity_reserve!(
            edges,
            stream.edges.len(),
            (stream.edges.len()) as u64,
            reserve_exact
        );
        edges.extend(stream.edges.iter().map(|e| (e.u, e.v, e.filtration)));
    }
    Ok(Complex::flag_from_edges(
        n,
        &edges,
        max_simplex_dim.max(0) as usize,
    )?)
}

/// The fitted ellipsoids for drawing (`computeEllipsoidGeometry`): per
/// point the centre (`dimension`), the frame row-major (`dimension^2`) and
/// the semi-axis profile (`dimension`).
pub fn geometry(
    points: &[f64],
    dimension: i32,
    neighborhood_size: i32,
    axes_ratio: f64,
) -> Result<Vec<f64>, Error> {
    let options = entry_options(points, dimension, neighborhood_size, axes_ratio, 0.0)?;
    let dim = dimension as usize;
    let fits = fit_ellipsoids(points, dim, &options)?;
    let mut out = memory_phase::capacity_vec!(
        fits.len() * (2 * dim + dim * dim),
        (fits.len()) as u64 * (2u64 * (dim) as u64 + (dim) as u64 * (dim) as u64)
    );
    for fit in &fits {
        out.extend_from_slice(&fit.center);
        out.extend_from_slice(&fit.frame);
        out.extend_from_slice(&fit.semi_axes);
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ball(center: &[f64]) -> Ellipsoid {
        let dim = center.len();
        let mut e = Ellipsoid {
            dim,
            center: center.to_vec(),
            frame: (0..dim * dim)
                .map(|k| if k % (dim + 1) == 0 { 1.0 } else { 0.0 })
                .collect(),
            semi_axes: vec![1.0; dim],
            ..Ellipsoid::default()
        };
        finalize_ellipsoid(&mut e).unwrap();
        e
    }

    #[test]
    fn unit_balls_touch_at_half_the_distance_exactly() {
        // q = 1: the warm start lands on mu = 1/2 with g' = 0, so 2 r* is the
        // Rips edge length bit for bit.
        let a = ball(&[0.0, 0.0, 0.0]);
        let b = ball(&[0.3, -1.7, 2.9]);
        let r = pair_birth(&a, &b, 1e-6, 64);
        let d = (0.3f64 * 0.3 + 1.7 * 1.7 + 2.9 * 2.9).sqrt();
        assert_eq!(2.0 * r.radius, d);
        assert!(r.converged);
    }

    #[test]
    fn coincident_centres_are_born_at_zero() {
        let a = ball(&[1.0, 2.0]);
        let r = pair_birth(&a, &a.clone(), 1e-6, 64);
        assert_eq!(r.radius, 0.0);
        assert_eq!(r.iterations, 0);
    }

    #[test]
    fn a_zero_semi_axis_is_refused_with_the_header_message() {
        let mut e = Ellipsoid {
            dim: 2,
            center: vec![0.0, 0.0],
            frame: vec![1.0, 0.0, 0.0, 1.0],
            semi_axes: vec![1.0, 0.0],
            ..Ellipsoid::default()
        };
        assert_eq!(
            finalize_ellipsoid(&mut e),
            Err(Error::Failed(
                "ellipsoid_complex: fitted shape matrix is not positive definite; raise min_semi_axis"
                    .into()
            ))
        );
    }

    #[test]
    fn neighbours_are_the_smallest_distance_index_pairs() {
        // Points 1, 2, 3 at distance 1 from point 0, point 4 at 2.
        let pts = [0.0, 0.0, 1.0, 0.0, 0.0, 1.0, -1.0, 0.0, 2.0, 0.0];
        let (mut out, mut scratch) = (Vec::new(), Vec::new());
        knn_indices(&pts, 2, 0, 3, &mut out, &mut scratch);
        assert_eq!(out, [0, 1, 2]);
        knn_indices(&pts, 2, 4, 2, &mut out, &mut scratch);
        assert_eq!(out, [4, 1]);
        knn_indices(&pts, 2, 3, 9, &mut out, &mut scratch);
        assert_eq!(out, [3, 0, 2, 1, 4]);
    }
}
