//! Local-PCA ellipsoids and the Rips-type ellipsoid complex [7](https://topolab.ai/tda/docs/references/#canova-et-al).
//!
//! The construction follows the paper:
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

// `!(x > 0.0)` is true for NaN, where `x <= 0.0` is not.
#![allow(clippy::neg_cmp_op_on_partial_ord, clippy::needless_range_loop)]

pub mod cech;
mod linalg;

use core::fmt;

use crate::complex::{too_many, Complex, MAX_DIMENSION, MAX_SIMPLICES};
use crate::geometry::kdtree::KdTree;
use crate::geometry::{
    length_exponent, restore_length, scaled_points, VALUE_OVERFLOW, VALUE_UNDERFLOW,
};
use linalg::{by_dim, cholesky, cholesky_solve, dot, eigen_symmetric, quad_form, MAX_DIM};

/// A refusal of the ellipsoid builders.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Error {
    /// An argument the builder refuses; a `RangeError` in JavaScript.
    /// Invalid input. An argument fails the documented preconditions.
    Invalid(String),
    /// A failure on accepted input: a fitted shape that is not positive
    /// definite. An `Error` in JavaScript.
    Failed(String),
    /// A complex past the core's limits ([`crate::Error::TooLarge`]), with the
    /// core's `input too large: ` prefix.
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
    /// Forward the range message verbatim and keep the size-limit prefix.
    fn from(e: crate::Error) -> Self {
        match e {
            crate::Error::InvalidInput(m) => Error::Invalid(m),
            crate::Error::TooLarge(_) => Error::TooLarge(e.to_string()),
        }
    }
}

/// The `hypot` of the 2D eigensolve: the `libm` crate's, a port of musl's
/// (Apple's libm differs in about 3% of values).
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
    /// Use the k nearest points including the centre, capped at the sample size. Choose a fixed tangent-to-normal axis ratio q ≥ 1 or estimate relative axis lengths by PCA.
    pub neighborhood_size: i32,
    /// See [`AxesMode`].
    pub axes_mode: AxesMode,
    /// q >= 1; read in [`AxesMode::FixedRatio`] only.
    pub axes_ratio: f64,
    /// m; -1 means `dim - 1`. Read in [`AxesMode::FixedRatio`] only.
    pub tangent_dimension: i32,
    /// Floor on the normalised semi-axes.
    pub min_semi_axis: f64,
    /// Cutoff on the emitted value `2 r*`; pairs certified to be created later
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
            "ellipsoid_complex: a fitted ellipsoid is too thin for double precision (its shape matrix is not positive definite); use a smaller axes ratio"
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

fn neighbour_order(a: (f64, u32), b: (f64, u32)) -> core::cmp::Ordering {
    if nearer(a, b) {
        core::cmp::Ordering::Less
    } else if nearer(b, a) {
        core::cmp::Ordering::Greater
    } else {
        core::cmp::Ordering::Equal
    }
}

/// The k points nearest to `query` (itself included), ascending by (squared
/// distance, index). The
/// pairs are distinct, so the answer is unique, and a bounded max-heap gives
/// it in one pass (O(n log k), comparisons on doubles) instead of a
/// selection over every pair.
///
/// Not inlined into [`fit_ellipsoids`], and specialised by dimension: the
/// scan is the hot loop of the fit (n squared distances), and inside the
/// fit's large body V8 keeps fewer values in registers. The same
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
    heap.sort_unstable_by(|a, b| neighbour_order(*a, *b));
    out.clear();
    out.extend(heap.iter().map(|p| p.1 as usize));
}

/// Local-PCA fitting (paper Algorithm 1): the PCA of the k nearest
/// neighbours centred at their own mean, the ellipsoid at the point.
pub fn fit_ellipsoids(points: &[f64], dim: usize, o: &Options) -> Result<Vec<Ellipsoid>, Error> {
    validate(points, dim, o)?;
    // The PCA uses squared distances and a covariance matrix. Restore
    // centres in the caller's units, leaving frames and axes unchanged.
    if let Some((scaled, _)) = scaled_points(points)? {
        let mut fits = fit_ellipsoids(&scaled, dim, o)?;
        for (e, center) in fits.iter_mut().zip(points.chunks_exact(dim)) {
            e.center.copy_from_slice(center);
        }
        return Ok(fits);
    }
    let n = points.len() / dim;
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
        fits.push(fit_one(points, dim, o, i, &nbr)?);
    }
    Ok(fits)
}

/// Accumulate in (squared distance, point index) order for both searches.
fn fit_one(
    points: &[f64],
    dim: usize,
    o: &Options,
    i: usize,
    nbr: &[usize],
) -> Result<Ellipsoid, Error> {
    let m = if o.tangent_dimension < 0 {
        dim - 1
    } else {
        o.tangent_dimension as usize
    };
    let k = nbr.len();
    let mut mean = [0.0; MAX_DIM];
    for &j in nbr {
        for d in 0..dim {
            mean[d] += points[j * dim + d];
        }
    }
    for v in &mut mean[..dim] {
        *v /= k as f64;
    }
    let mut cov = [0.0; MAX_DIM * MAX_DIM];
    for &j in nbr {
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
                // sort_and_flip put the largest positive value first.
                // With a finite positive lead, ratio is in [0, 1].
                e.semi_axes[a] = cmax(ratio.sqrt(), o.min_semi_axis);
            }
            e.semi_axes[0] = 1.0; // exact, not sqrt(1.0)
        }
    }
    finalize_ellipsoid(&mut e)?;
    Ok(e)
}

/// Minimal intersection radius r of two ellipsoids. Returns the lower estimate,
/// both enclosure endpoints, the optimizer, iterations and convergence.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PairMinimalIntersectionRadius {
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

// Certified enclosure of max g from the bracket (concavity).
fn enclose(e_lo: &DualEval, e_hi: &DualEval, lo: f64, hi: f64) -> (f64, f64) {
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
}

/// The smallest `r` at which `E_r(a)` and `E_r(b)` meet
/// (`ellipsoid_pair_birth`). Both must have the same dimension.
/// Returns [`Error::Invalid`] if the contact radius rounds to zero for
/// distinct centres or overflows. Rescale the points in that case.
pub fn pair_minimal_intersection_radius(
    a: &Ellipsoid,
    b: &Ellipsoid,
    tolerance: f64,
    max_iterations: i32,
) -> Result<PairMinimalIntersectionRadius, Error> {
    by_dim(a.dim, |dim| {
        pair_birth_in(a, b, tolerance, max_iterations, dim, 0)
    })
}

/// [`pair_minimal_intersection_radius`] in dimension `dim` (inlined into [`by_dim`]'s arms).
#[inline(always)]
fn pair_birth_in(
    a: &Ellipsoid,
    b: &Ellipsoid,
    tolerance: f64,
    max_iterations: i32,
    dim: usize,
    // The edge stream uses twice the radius. Apply the factor before
    // rounding back to subnormal units.
    double: i32,
) -> Result<PairMinimalIntersectionRadius, Error> {
    let mut v = [0.; MAX_DIM];
    let mut largest = 0.0_f64;
    for d in 0..dim {
        v[d] = a.center[d] - b.center[d];
        largest = largest.max(v[d].abs());
    }
    // The dual and its derivative are quadratic in v. Even when both
    // overflow, the contact radius can be an ordinary finite number.
    let exponent = length_exponent(largest);
    if exponent != 0 {
        for d in 0..dim {
            v[d] = if v[d].is_finite() {
                libm::scalbn(v[d], -exponent)
            } else {
                libm::scalbn(a.center[d], -exponent) - libm::scalbn(b.center[d], -exponent)
            };
        }
    }
    let mut out = solve_pair(a, b, tolerance, max_iterations, dim, v);
    let shift = exponent + double;
    if shift == 1 {
        out.radius *= 2.;
        out.radius_lower = out.radius;
        out.radius_upper *= 2.;
    } else if shift != 0 {
        out.radius = libm::scalbn(out.radius, shift);
        out.radius_lower = out.radius;
        out.radius_upper = libm::scalbn(out.radius_upper, shift);
    }
    if !out.radius.is_finite() {
        return Err(Error::Invalid(VALUE_OVERFLOW.into()));
    }
    if out.radius == 0. && largest != 0. {
        return Err(Error::Invalid(VALUE_UNDERFLOW.into()));
    }
    Ok(out)
}

#[inline(always)]
fn solve_pair(
    a: &Ellipsoid,
    b: &Ellipsoid,
    tolerance: f64,
    max_iterations: i32,
    dim: usize,
    v: [f64; MAX_DIM],
) -> PairMinimalIntersectionRadius {
    let mut out = PairMinimalIntersectionRadius {
        radius: 0.0,
        radius_lower: 0.0,
        radius_upper: 0.0,
        mu: 0.5,
        iterations: 0,
        converged: true,
    };
    // Duplicate points share their centre at every scale.
    if v[..dim].iter().all(|&x| x == 0.) {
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

/// The ellipsoids and the edge stream (`rips_type_ellipsoid_edges`).
#[derive(Clone, Debug)]
pub struct RipsEdges {
    /// The fitted ellipsoids, one per point.
    pub ellipsoids: Vec<Ellipsoid>,
    /// Edges `(i, j)`, `i < j`, in that order, created at or below the cutoff.
    pub edges: Vec<Edge>,
    /// Pairs the cheap lower bound skipped without the solver.
    pub pruned_pairs: usize,
    /// Pairs whose enclosure did not reach the tolerance.
    pub unconverged_pairs: usize,
}

/// Fits the ellipsoids and emits the edges of the Rips-type complex.
pub fn rips_edges(points: &[f64], dim: usize, o: &Options) -> Result<RipsEdges, Error> {
    let ellipsoids = fit_ellipsoids(points, dim, o)?;
    Ok(pair_edges(ellipsoids, dim, o, usize::MAX)?
        .expect("a vector of nonzero-sized edges cannot reach usize::MAX"))
}

/// The edges of the Rips-type complex of fitted `ellipsoids`, or `None` as
/// soon as more than `max_edges` are kept (the pairs after that are not
/// solved).
pub(crate) fn pair_edges(
    ellipsoids: Vec<Ellipsoid>,
    dim: usize,
    o: &Options,
    max_edges: usize,
) -> Result<Option<RipsEdges>, Error> {
    let mut out = RipsEdges {
        ellipsoids,
        edges: Vec::new(),
        pruned_pairs: 0,
        unconverged_pairs: 0,
    };
    Ok(by_dim(dim, |dim| pairs_in(&mut out, o, dim, max_edges))?.then_some(out))
}

/// The pair phase of [`pair_edges`] in dimension `dim` (inlined into
/// [`by_dim`]'s arms); `false` when it stopped past `max_edges` edges.
#[inline(always)]
fn pairs_in(out: &mut RipsEdges, o: &Options, dim: usize, max_edges: usize) -> Result<bool, Error> {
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
                if dist2.is_normal() {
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
            let birth = pair_birth_in(ei, ej, o.solver_tolerance, o.solver_max_iterations, dim, 1)?;
            if !birth.converged {
                out.unconverged_pairs += 1;
            }
            let filtration = birth.radius;
            if filtration <= o.max_filtration {
                if out.edges.len() == max_edges {
                    return Ok(false);
                }
                crate::grow::push(
                    &mut out.edges,
                    Edge {
                        u: i as u32,
                        v: j as u32,
                        filtration,
                    },
                );
            }
        }
    }
    Ok(true)
}

/// Whether every family of `ellipsoids` shares a point at a value (twice
/// the radius) not above `cutoff`: with no cutoff, and when the centroid of
/// the centres lies in every ellipsoid at a radius whose double is below
/// it. The intersection radius of any family is then at most that radius,
/// so every pair is an edge and every candidate of a nerve is kept. The
/// margin covers the rounding of the Mahalanobis distances; an input inside
/// it is left to the builders' own limits.
pub(crate) fn all_kept(ellipsoids: &[Ellipsoid], dim: usize, cutoff: f64) -> bool {
    if cutoff == f64::INFINITY {
        return true;
    }
    let mut x = [0.0; MAX_DIM];
    for e in ellipsoids {
        for a in 0..dim {
            x[a] += e.center[a];
        }
    }
    for a in x.iter_mut().take(dim) {
        *a /= ellipsoids.len() as f64;
    }
    let mut r2 = 0.0f64;
    for e in ellipsoids {
        let mut t = [0.0; MAX_DIM];
        for a in 0..dim {
            t[a] = x[a] - e.center[a];
        }
        let q = quad_form(&e.inverse_shape, &t, dim);
        if !(q <= r2) {
            r2 = q;
        }
    }
    2.0 * r2.sqrt() * (1.0 + 1e-6) <= cutoff
}

/// Whether the sets of 1 to `max_dim + 1` of `n` points are more than
/// `limit`: the size of a complex that has every such set (exactly, with
/// `C(n, k)` from `C(n, k - 1)`).
pub(crate) fn all_sets_exceed(n: usize, max_dim: usize, limit: usize) -> bool {
    let (mut sets, mut total) = (1u128, 0u128);
    for k in 1..=(max_dim as u128 + 1).min(n as u128) {
        sets = sets * (n as u128 + 1 - k) / k;
        total += sets;
        if total > limit as u128 {
            return true;
        }
    }
    false
}

/// The checks and options of the ellipsoid entry points: `axes_ratio > 0` is the fixed ratio,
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

/// The Rips-type ellipsoid complex (`buildRipsTypeEllipsoid`): the vertices at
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
    flag_with_budget(
        points,
        dimension as usize,
        options,
        max_simplex_dim,
        MAX_SIMPLICES,
    )
}

fn flag_with_budget(
    points: &[f64],
    dim: usize,
    options: Options,
    max_simplex_dim: i32,
    limit: usize,
) -> Result<Complex, Error> {
    let n = points.len() / dim;
    let mut edges: Vec<(u32, u32, f64)> = Vec::new();
    if max_simplex_dim >= 1 {
        // The flag complex's limit, refused as it refuses it, before the
        // pairs that would pass it are solved: at once when every pair is
        // an edge (the complex is then every set of at most
        // `max_simplex_dim + 1` points), else at the first edge past it.
        let over = || Error::from(too_many("the flag complex", limit + 1));
        if n > limit {
            return Err(over());
        }
        let ellipsoids = fit_ellipsoids(points, dim, &options)?;
        let top = (max_simplex_dim as usize).min(MAX_DIMENSION);
        if all_kept(&ellipsoids, dim, options.max_filtration) && all_sets_exceed(n, top, limit) {
            return Err(over());
        }
        let Some(stream) = pair_edges(ellipsoids, dim, &options, limit - n)? else {
            return Err(over());
        };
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

/// The persistence of the Rips-type ellipsoid complex in one call, as the
/// npm package's `ripsTypeEllipsoidPersistence(points, { neighbors, axes,
/// maxFiltration, maxSimplexDim, coeff })`: [`rips_complex`], then
/// [`Complex::persistence`] over Z/`coeff_field`. Homology up to
/// `max_simplex_dim`. An empty complex has an empty diagram (the field is
/// still checked).
///
/// The npm options: `neighbors` is `neighborhood_size` (required); `axes`
/// is `axes_ratio` (a ratio `>= 1`, or a non-positive value for npm's
/// `'pca'`; required); `maxFiltration` is `max_filtration` (npm's default
/// `Infinity`: a non-positive value keeps every edge here);
/// `maxSimplexDim` is `max_simplex_dim` (default 2); `coeff` is
/// `coeff_field` (default 2); `minPersistence` (default 0) is
/// [`crate::min_persistence::keeps_pair`] applied to the pairs; `complex: true`
/// is the two steps called apart.
///
/// # Errors
///
/// Those of [`rips_complex`], then those of [`Complex::persistence`]
/// through `From<crate::Error>` (with the core's prefix, such as
/// "invalid input: coefficient field must be a prime, got 4").
pub fn rips_persistence(
    points: &[f64],
    dimension: i32,
    neighborhood_size: i32,
    axes_ratio: f64,
    max_simplex_dim: i32,
    max_filtration: f64,
    coeff_field: i32,
) -> Result<Vec<crate::Pair>, Error> {
    let mut c = rips_complex(
        points,
        dimension,
        neighborhood_size,
        axes_ratio,
        max_simplex_dim,
        max_filtration,
    )?;
    Ok(c.persistence(coeff_field)?.to_pairs())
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
    let n = points.len() / dim;
    let k = neighborhood_size as usize;
    // For small clouds and broad neighborhoods keep the batch scan.
    if n < 1024 || k > 32 {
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
        return Ok(out);
    }
    validate(points, dim, &options)?;
    let mut out = memory_phase::capacity_vec!(
        n * (2 * dim + dim * dim),
        (n) as u64 * (2u64 * (dim) as u64 + (dim) as u64 * (dim) as u64)
    );
    // Drawing needs only the centre, frame and axes of each fit. Write
    // them immediately so the full ellipsoids never coexist in memory.
    // The tree and the covariance must see the same scale as the batch
    // fit. Only the centres in the drawing use the original units.
    let scaled = scaled_points(points)?;
    let work = scaled.as_ref().map_or(points, |(p, _)| p.as_slice());
    // Validation requires dim 2 or 3 and finite coordinates.
    // Scaling also requires an exact round trip back to each input.
    let tree = KdTree::new(work, n, dim).expect("finite points of validated dimension");
    let mut hits = Vec::new();
    let mut nbr = Vec::new();
    for (i, q) in work.chunks_exact(dim).enumerate() {
        tree.knn_into(q, k, &mut hits)
            .expect("query is a row of the same finite cloud");
        nbr.clear();
        nbr.extend(hits.iter().map(|p| p.index));
        let fit = fit_one(work, dim, &options, i, &nbr)?;
        out.extend_from_slice(&points[i * dim..(i + 1) * dim]);
        out.extend_from_slice(&fit.frame);
        out.extend_from_slice(&fit.semi_axes);
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pair_stream_handles_coincidences_and_propagates_range_errors() {
        let opts = Options {
            axes_ratio: 1.,
            max_filtration: 1.,
            ..Options::default()
        };
        let out = rips_edges(&[0., 0., 0., 0., 2., 0.], 2, &opts).unwrap();
        assert_eq!(out.pruned_pairs, 2);
        assert_eq!(out.edges.len(), 1);
        assert_eq!(out.edges[0].filtration, 0.);

        let wide = [-f64::MAX, 0., f64::MAX, 0.];
        assert!(matches!(rips_edges(&wide, 2, &opts), Err(Error::Invalid(m)) if m==VALUE_OVERFLOW));
    }

    #[test]
    fn drawing_checks_the_cloud_before_streaming_neighbours() {
        let mut points = vec![0.; 2048];
        points[0] = f64::MAX;
        points[1] = f64::MIN_POSITIVE;
        assert_eq!(
            geometry(&points, 2, 5, 2.),
            Err(Error::Invalid(VALUE_UNDERFLOW.into()))
        );
        points[0] = f64::INFINITY;
        assert_eq!(
            geometry(&points, 2, 5, 2.),
            Err(Error::Invalid(
                "ellipsoid_complex: point coordinates must be finite".into()
            ))
        );
        points[0] = 2.0_f64.powi(-650);
        points[1] = 0.;
        let result = geometry(&points, 2, 5, 2.).unwrap();
        assert_eq!(result.len(), 1024 * 8);
        assert_eq!(&result[..2], &points[..2]);
        assert!(result.iter().all(|v| v.is_finite()));
    }

    #[test]
    fn drawing_matches_the_full_fits_including_ties() {
        let mut state = 296_u32;
        for (n, dim, k, ratio) in [
            (17, 2, 20, 2.),
            (1023, 2, 5, 0.),
            (1024, 2, 5, 0.),
            (1100, 3, 7, 2.),
            (1025, 3, 33, 0.),
        ] {
            let points: Vec<_> = (0..n * dim)
                .map(|_| {
                    state = state.wrapping_mul(1664525).wrapping_add(1013904223);
                    f64::from(state >> 28)
                })
                .collect();
            let opts = entry_options(&points, dim as i32, k, ratio, 0.).unwrap();
            let want = fit_ellipsoids(&points, dim, &opts).unwrap();
            let got = geometry(&points, dim as i32, k, ratio).unwrap();
            let values = want
                .iter()
                .flat_map(|e| e.center.iter().chain(&e.frame).chain(&e.semi_axes));
            assert!(got
                .iter()
                .map(|x| x.to_bits())
                .eq(values.map(|x| x.to_bits())));
        }
    }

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
        let r = pair_minimal_intersection_radius(&a, &b, 1e-6, 64).unwrap();
        let d = (0.3f64 * 0.3 + 1.7 * 1.7 + 2.9 * 2.9).sqrt();
        assert_eq!(2.0 * r.radius, d);
        assert!(r.converged);
    }

    #[test]
    fn coincident_centres_are_born_at_zero() {
        let a = ball(&[1.0, 2.0]);
        let r = pair_minimal_intersection_radius(&a, &a.clone(), 1e-6, 64).unwrap();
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
                "ellipsoid_complex: a fitted ellipsoid is too thin for double precision (its shape matrix is not positive definite); use a smaller axes ratio"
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

    /// Points in the unit square, the same on every platform.
    fn square(n: usize) -> Vec<f64> {
        let mut a = 1u64;
        (0..2 * n)
            .map(|_| {
                a = a * 48271 % 2147483647;
                a as f64 / 2147483647.0
            })
            .collect()
    }

    #[test]
    fn the_sets_of_n_points_are_counted_exactly() {
        // 8 + 28 + 56 + 70 = 162 sets of 1 to 4 of 8 points.
        assert!(!all_sets_exceed(8, 3, 162));
        assert!(all_sets_exceed(8, 3, 161));
        // At most n points to a set, whatever the dimension.
        assert!(!all_sets_exceed(8, 100, 255));
        assert!(all_sets_exceed(8, 100, 254));
        assert!(all_sets_exceed(30, 15, 1 << 25));
    }

    #[test]
    fn the_pairs_stop_at_the_edge_limit() {
        let pts = square(12);
        let o = entry_options(&pts, 2, 4, 2.0, 0.0).unwrap();
        let fits = fit_ellipsoids(&pts, 2, &o).unwrap();
        let all = pair_edges(fits.clone(), 2, &o, usize::MAX)
            .unwrap()
            .unwrap();
        assert_eq!(all.edges.len(), 66);
        assert_eq!(
            pair_edges(fits.clone(), 2, &o, 66).unwrap().unwrap().edges,
            all.edges
        );
        assert!(pair_edges(fits, 2, &o, 65).unwrap().is_none());
        assert_eq!(rips_edges(&pts, 2, &o).unwrap().edges, all.edges);
    }

    #[test]
    fn a_flag_complex_over_the_limit_is_refused_before_its_pairs_are_solved() {
        // Without a cutoff every pair is an edge: 8193 points have
        // 33,566,721 vertices and edges, refused at once.
        let message = "input too large: the flag complex would have more than 33554432 simplices \
                       (33554433 or more); lower the threshold or the simplex dimension";
        let e = rips_complex(&square(8193), 2, 4, 2.0, 1, 0.0).unwrap_err();
        assert_eq!(e, Error::TooLarge(message.into()));
        // A cutoff every family reaches is the same complex.
        let e = rips_complex(&square(8193), 2, 4, 2.0, 1, 100.0).unwrap_err();
        assert_eq!(e, Error::TooLarge(message.into()));
        // Below the limit the complex is every set of points.
        let c = rips_complex(&square(20), 2, 4, 2.0, 3, 0.0).unwrap();
        assert_eq!(c.len(), 20 + 190 + 1140 + 4845);
    }
}

#[cfg(test)]
mod fit_contracts {
    use super::*;

    #[test]
    fn empty_neighbourhood_and_refusals() {
        let mut ids = vec![99];
        let mut heap = vec![(9., 9)];
        knn_indices_in(&[1., 2.], 2, 0, 0, &mut ids, &mut heap);
        assert!(heap.is_empty() && ids.is_empty());
        assert_eq!(libm_hypot(-3., 4.), 5.);
        for (e, m) in [
            (
                crate::Error::TooLarge("edges".into()),
                "input too large: edges",
            ),
            (crate::Error::InvalidInput("points".into()), "points"),
        ] {
            let error = Error::from(e);
            assert_eq!(error.message(), m);
            assert_eq!(error.to_string(), m);
        }
        assert!(rips_edges(&[1.], 2, &Options::default()).is_err());
    }

    #[test]
    fn two_disks_meet_at_half_the_distance() {
        let pts = [0., 0., 3., 4.];
        let run = |dim, p| rips_persistence(&pts, dim, 2, 1., 1, 5., p);
        assert!(run(0, 2).is_err());
        assert!(run(2, 4).is_err());
        for p in [2, 7] {
            let mut pairs = run(2, p).unwrap();
            pairs.sort_by(|a, b| a.death.total_cmp(&b.death));
            assert_eq!(pairs.len(), 2);
            assert!(pairs.iter().all(|v| v.dim == 0 && v.birth == 0.));
            assert_eq!(pairs[0].death, 5.);
            assert_eq!(pairs[1].death, f64::INFINITY);
        }
    }

    #[test]
    fn a_singular_dual_cannot_certify_a_radius() {
        let z = [0.; 4];
        assert!(!dual_eval(&z, &z, &z, &[1., 0.], 2, 0.5).ok);
        let mut a = Ellipsoid {
            dim: 2,
            center: vec![0.; 2],
            shape: z.to_vec(),
            inverse_shape: vec![1., 0., 0., 1.],
            ..Ellipsoid::default()
        };
        let mut b = a.clone();
        b.center[0] = 1.;
        let mut v = [0.; MAX_DIM];
        v[0] = -1.;
        let failed = solve_pair(&a, &b, 1e-8, 30, 2, v);
        assert_eq!(
            pair_minimal_intersection_radius(&a, &b, 1e-8, 30).unwrap_err(),
            Error::Invalid(VALUE_UNDERFLOW.into())
        );
        assert!(!failed.converged);
        assert_eq!(failed.radius_lower, 0.);
        assert!(failed.radius_upper > failed.radius_lower);
        // The support ratio 1/(1+1e-20) rounds to one. For two
        // axis-aligned ellipses this same ratio is the true contact
        // radius. It must remain in the solver's enclosure.
        a.shape = vec![1e-40, 0., 0., 1.];
        a.inverse_shape[0] = 1e40;
        b.shape = vec![1., 0., 0., 1.];
        let contact = pair_minimal_intersection_radius(&a, &b, 1e-8, 100).unwrap();
        assert!(contact.radius_lower <= 1. && contact.radius_upper >= 1.);
    }
}

#[cfg(test)]
mod contact_contracts {
    use super::*;
    #[test]
    fn nested_chords_and_roundoff() {
        assert_eq!(neighbour_order((1., 7), (1., 7)), std::cmp::Ordering::Equal);
        // Roundoff just below zero on both sides of a concave maximum.
        let a = DualEval {
            g: -f64::EPSILON,
            gp: 1.,
            ok: true,
        };
        let b = DualEval { gp: -1., ..a };
        assert_eq!(enclose(&a, &b, 0., 1.), (0., 1. - f64::EPSILON));
        let disk = |r: f64, x| Ellipsoid {
            dim: 2,
            shape: vec![r * r, 0., 0., r * r],
            inverse_shape: vec![1. / (r * r), 0., 0., 1. / (r * r)],
            center: vec![x, 0.],
            ..Default::default()
        };
        // A negative tolerance disables early exit by interval width.
        // The stationary point still terminates the iteration.
        let contact =
            pair_minimal_intersection_radius(&disk(1., 0.), &disk(2., 1.), -1., 100).unwrap();
        assert!(contact.converged && contact.iterations > 0);
        assert_eq!(contact.radius_lower, contact.radius_upper);
        assert!((contact.mu - 2. / 3.).abs() <= f64::EPSILON);
        assert!((contact.radius - 1. / 3.).abs() <= f64::EPSILON);
    }
    #[test]
    fn pruned_star_exhausts_the_edge_budget() {
        let points = [0., 0., 1., 0., 0., 1., 20., 0.];
        let options = || entry_options(&points, 2, 3, 1., 1.5).unwrap();
        for limit in [3, 6] {
            assert_eq!(
                flag_with_budget(&points, 2, options(), 1, limit).unwrap_err(),
                Error::from(too_many("the flag complex", limit + 1))
            );
        }
        assert_eq!(
            flag_with_budget(&points, 2, options(), 1, 7).unwrap().len(),
            7
        );
    }
}
