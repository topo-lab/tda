//! The ellipsoidal Čech complex, a true nerve ([22](https://topolab.ai/tda/docs/references/#giunti-hill-and-ye)): a simplex enters at the smallest radius at
//! which the ellipsoids of ALL its vertices share a point, its minimal
//! intersection radius (MIR). All public values and cutoffs here are radii r.
//!
//! The construction follows the paper:
//!
//! * the ellipsoids and pairwise contacts match the Rips-type builder
//!   ([`super::rips_edges`]). Čech reports r and the flag expansion reports 2r.
//! * `MIR^2 = max_{lambda in the simplex} h(lambda)` (the Lagrangian dual,
//!   Thm. 2.12-2.13), solved by projected Newton on the active face with
//!   ridge retries, a Frank-Wolfe fallback and backtracking, with a
//!   certified two-sided enclosure (`sqrt(h(lambda))` below, a feasible
//!   point's worst Mahalanobis norm above);
//! * a simplex supported on a proper face takes the largest facet value
//!   so that the same contact has one filtration value. Above dimension
//!   `d` this always holds by Helly's theorem.
//!
//! The shared nerve enumerator ([`crate::geometry::nerve`]) expands the
//! cliques of the pairwise graph, checking closure and the radius cutoff.

use super::linalg::{cholesky, cholesky_solve, dot, mat_vec, quad_form, MAX_DIM};
use super::{
    all_kept, all_sets_exceed, cmax, cmin, entry_options, fit_ellipsoids, pair_edges, Ellipsoid,
    Error, Options, RipsEdges,
};
use crate::complex::{Complex, Monotonicity, MAX_SIMPLICES};
use crate::geometry::nerve::{
    self, Certificate, Closure, Cutoff, Edges, Facet, InheritFrom, NerveOptions, NerveRule,
};

/// Largest family the MIR solver accepts (the size of its fixed buffers).
pub const MAX_FAMILY: usize = 16;

/// Two-sided certificate for the MIR of a family (`EllipsoidMirCertificate`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MirCertificate {
    /// `radius_lower`, the value the filtration uses.
    pub radius: f64,
    /// The family does not intersect below this radius (witness: `weights`).
    pub radius_lower: f64,
    /// The family intersects at this radius (witness: `witness`).
    pub radius_upper: f64,
    /// A point of the intersection at `radius_upper`.
    pub witness: [f64; MAX_DIM],
    /// The infeasibility witness lambda, over the family in its order; the
    /// first `family_size` entries are meaningful.
    pub weights: [f64; MAX_FAMILY],
    /// Number of ellipsoids.
    pub family_size: usize,
    /// Dual iterations spent (on the reduction path, the total).
    pub iterations: i32,
    /// Whether `radius_upper - radius_lower <= tolerance * radius_upper`.
    pub converged: bool,
}

impl Default for MirCertificate {
    fn default() -> Self {
        MirCertificate {
            radius: 0.0,
            radius_lower: 0.0,
            radius_upper: 0.0,
            witness: [0.0; MAX_DIM],
            weights: [0.0; MAX_FAMILY],
            family_size: 0,
            iterations: 0,
            converged: true,
        }
    }
}

/// One evaluation of the dual at `lambda`, in the frame translated to the
/// first member (`MirEval`).
#[derive(Clone, Copy)]
struct MirEval {
    m: [f64; MAX_DIM],
    q: [f64; MAX_FAMILY],
    chol: [f64; MAX_DIM * MAX_DIM],
    h: f64,
    q_max: f64,
    arg_max: usize,
    ok: bool,
}

impl Default for MirEval {
    fn default() -> Self {
        MirEval {
            m: [0.0; MAX_DIM],
            q: [0.0; MAX_FAMILY],
            chol: [0.0; MAX_DIM * MAX_DIM],
            h: 0.0,
            q_max: 0.0,
            arg_max: 0,
            ok: false,
        }
    }
}

fn mir_eval(e: &[&Ellipsoid], n: usize, dim: usize, offsets: &[f64], lambda: &[f64]) -> MirEval {
    let mut out = MirEval::default();
    let mut a = [0.0; MAX_DIM * MAX_DIM];
    let mut rhs = [0.0; MAX_DIM];
    for i in 0..n {
        let li = lambda[i];
        if li <= 0.0 {
            continue;
        }
        let m = &e[i].inverse_shape;
        let d = &offsets[i * dim..];
        for k in 0..dim * dim {
            a[k] += li * m[k];
        }
        let mut md = [0.0; MAX_DIM];
        mat_vec(m, d, dim, &mut md);
        for k in 0..dim {
            rhs[k] += li * md[k];
        }
    }
    if !cholesky(&a, dim, &mut out.chol) {
        return out;
    }
    cholesky_solve(&out.chol, &rhs, dim, &mut out.m);

    out.h = 0.0;
    out.q_max = -1.0;
    for i in 0..n {
        let mut v = [0.0; MAX_DIM];
        let d = &offsets[i * dim..];
        for k in 0..dim {
            v[k] = d[k] - out.m[k];
        }
        let mut qi = quad_form(&e[i].inverse_shape, &v, dim);
        if !(qi > 0.0) {
            qi = 0.0; // also normalizes -0.0 and NaN
        }
        out.q[i] = qi;
        if lambda[i] > 0.0 {
            out.h += lambda[i] * qi;
        }
        if qi > out.q_max {
            out.q_max = qi;
            out.arg_max = i;
        }
    }
    if !(out.h > 0.0) {
        out.h = 0.0;
    }
    out.ok = true;
    out
}

/// Solves the `k x k` SPD system `B y = rhs` in place (`B` becomes its
/// Cholesky factor, `rhs` the solution); `false` on a non-positive pivot.
fn small_spd_solve(b: &mut [f64], k: usize, rhs: &mut [f64]) -> bool {
    for i in 0..k {
        for j in 0..=i {
            let mut s = b[i * k + j];
            for t in 0..j {
                s -= b[i * k + t] * b[j * k + t];
            }
            if i == j {
                if !(s > 0.0) {
                    return false;
                }
                b[i * k + i] = s.sqrt();
            } else {
                b[i * k + j] = s / b[j * k + j];
            }
        }
    }
    for i in 0..k {
        let mut s = rhs[i];
        for t in 0..i {
            s -= b[i * k + t] * rhs[t];
        }
        rhs[i] = s / b[i * k + i];
    }
    for i in (0..k).rev() {
        let mut s = rhs[i];
        for t in i + 1..k {
            s -= b[t * k + i] * rhs[t];
        }
        rhs[i] = s / b[i * k + i];
    }
    true
}

/// The Newton system's buffers (`16 x 16` each), kept across solves: every
/// entry is written before it is read, so they need no clearing.
pub struct MirScratch {
    x: [f64; MAX_FAMILY * MAX_FAMILY],
    bm: [f64; MAX_FAMILY * MAX_FAMILY],
}

impl Default for MirScratch {
    fn default() -> Self {
        MirScratch {
            x: [0.0; MAX_FAMILY * MAX_FAMILY],
            bm: [0.0; MAX_FAMILY * MAX_FAMILY],
        }
    }
}

/// The Newton direction on the face spanned by `support`, in the tangent
/// space `sum v_i = 0`, zero outside the support (`mir_newton_direction`).
#[allow(clippy::too_many_arguments)]
fn mir_newton_direction(
    e: &[&Ellipsoid],
    n: usize,
    dim: usize,
    offsets: &[f64],
    ev: &MirEval,
    support: &[usize],
    k: usize,
    v_out: &mut [f64],
    scratch: &mut MirScratch,
) -> bool {
    for x in &mut v_out[..n] {
        *x = 0.0;
    }
    if k < 2 {
        return false;
    }
    // w_i = M_i (m - d_i) and u_i = A(lambda)^{-1} w_i.
    let mut w = [0.0; MAX_FAMILY * MAX_DIM];
    let mut u = [0.0; MAX_FAMILY * MAX_DIM];
    for a in 0..k {
        let i = support[a];
        let mut t = [0.0; MAX_DIM];
        let d = &offsets[i * dim..];
        for c in 0..dim {
            t[c] = ev.m[c] - d[c];
        }
        mat_vec(&e[i].inverse_shape, &t, dim, &mut w[a * dim..a * dim + dim]);
        let (wa, ua) = (&w[a * dim..a * dim + dim], &mut u[a * dim..a * dim + dim]);
        cholesky_solve(&ev.chol, wa, dim, ua);
    }
    // X = -Hessian(h) on the support, then B = Z^T X Z.
    let x = &mut scratch.x;
    let mut scale = 0.0;
    for a in 0..k {
        for b in 0..=a {
            let val = 2.0 * dot(&w[a * dim..], &u[b * dim..], dim);
            x[a * k + b] = val;
            x[b * k + a] = val;
        }
        scale = cmax(scale, x[a * k + a].abs());
    }
    let last = k - 1;
    let kk = k - 1;
    let bm = &mut scratch.bm;
    let mut y = [0.0; MAX_FAMILY];
    let mut ridge = 0.0;
    for _attempt in 0..4 {
        for a in 0..kk {
            for b in 0..kk {
                bm[a * kk + b] =
                    x[a * k + b] - x[a * k + last] - x[last * k + b] + x[last * k + last];
            }
            bm[a * kk + a] += ridge;
            y[a] = ev.q[support[a]] - ev.q[support[last]];
        }
        if small_spd_solve(bm, kk, &mut y) {
            let mut sum = 0.0;
            for a in 0..kk {
                if !y[a].is_finite() {
                    return false;
                }
                v_out[support[a]] = y[a];
                sum += y[a];
            }
            v_out[support[last]] = -sum;
            return true;
        }
        ridge = if ridge > 0.0 {
            ridge * 100.0
        } else {
            1e-12 * (scale + 1e-300)
        };
    }
    false
}

/// The dual solve proper, for `count <= dim + 1` (`mir_solve_direct`).
fn mir_solve_direct(
    members: &[&Ellipsoid],
    count: usize,
    dim: usize,
    tolerance: f64,
    max_iterations: i32,
    scratch: &mut MirScratch,
) -> MirCertificate {
    let mut out = mir_solve_local(members, count, dim, tolerance, max_iterations, scratch);
    for a in 0..dim {
        out.witness[a] += members[0].center[a];
    }
    out
}

// Newton and Frank-Wolfe use the same snapping and backtracking
// rule. Only the initial step length and direction differ.
fn projected_step<T>(
    mut s: f64,
    lambda: &[f64],
    v: &[f64],
    trial: &mut [f64],
    mut evaluate: impl FnMut(&[f64]) -> Option<T>,
) -> Option<T> {
    let count = lambda.len();
    // lambda + s v projected onto the simplex, snapping to the faces reached.
    let project = |s: f64, lambda: &[f64], v: &[f64], trial: &mut [f64]| -> bool {
        let mut sum = 0.0;
        for i in 0..count {
            let mut t = lambda[i] + s * v[i];
            if v[i] < 0.0 && s * (-v[i]) >= lambda[i] * (1.0 - 1e-12) {
                t = 0.0;
            }
            if t < 0.0 {
                t = 0.0;
            }
            trial[i] = t;
            sum += t;
        }
        if !(sum > 0.0) {
            return false;
        }
        for t in &mut trial[..count] {
            *t /= sum;
        }
        true
    };

    let mut back = 0;
    while back < 60 && s > 0. {
        if project(s, lambda, v, trial) {
            if let Some(value) = evaluate(&trial[..count]) {
                return Some(value);
            }
        }
        s *= 0.5;
        back += 1;
    }
    None
}

// Keep the witness relative to the first centre until all containment
// tests are done. Adding a large common translation can lose the contact.
fn mir_solve_local(
    members: &[&Ellipsoid],
    count: usize,
    dim: usize,
    tolerance: f64,
    max_iterations: i32,
    scratch: &mut MirScratch,
) -> MirCertificate {
    let mut out = MirCertificate {
        family_size: count,
        ..MirCertificate::default()
    };
    if count == 1 {
        out.weights[0] = 1.0;
        return out;
    }

    // Translate to the first centre; detect coincident centres.
    let mut offsets = [0.0; MAX_FAMILY * MAX_DIM];
    let mut coincident = true;
    for i in 0..count {
        for a in 0..dim {
            let d = members[i].center[a] - members[0].center[a];
            offsets[i * dim + a] = d;
            if d != 0.0 {
                coincident = false;
            }
        }
    }
    if coincident {
        for i in 0..count {
            out.weights[i] = 1.0 / count as f64;
        }
        return out;
    }

    // Squaring the offsets can overflow or lose a dual term even
    // when the answer is representable. Scale *lengths* by one
    // power of two. The precision matrices and weights are unchanged.
    let offsets = &mut offsets[..count * dim];
    let largest = offsets.iter().fold(0.0f64, |m, d| m.max(d.abs()));
    if (largest * largest).is_normal() {
        return solve_offsets(
            &members[..count],
            dim,
            offsets,
            tolerance,
            max_iterations,
            scratch,
        );
    }
    let exponent = crate::triangulation::exponent(largest.min(f64::MAX));
    for (i, d) in offsets.iter_mut().enumerate() {
        *d = if d.is_finite() {
            libm::scalbn(*d, -exponent)
        } else {
            // Subtract opposite, finite endpoints after scaling.
            let axis = i % dim;
            libm::scalbn(members[i / dim].center[axis], -exponent)
                - libm::scalbn(members[0].center[axis], -exponent)
        };
    }
    let mut result = solve_offsets(
        &members[..count],
        dim,
        offsets,
        tolerance,
        max_iterations,
        scratch,
    );
    for d in &mut result.witness[..dim] {
        *d = libm::scalbn(*d, exponent);
    }
    result.radius_lower = libm::scalbn(result.radius_lower, exponent);
    result.radius_upper = libm::scalbn(result.radius_upper, exponent);
    result.radius = result.radius_lower;
    result
}

/// Dual iteration in the translated coordinate system. The caller
/// chooses units so squared distances and weighted sums have headroom.
fn solve_offsets(
    members: &[&Ellipsoid],
    dim: usize,
    offsets: &[f64],
    tolerance: f64,
    max_iterations: i32,
    scratch: &mut MirScratch,
) -> MirCertificate {
    let count = members.len();
    let mut out = MirCertificate {
        family_size: count,
        ..MirCertificate::default()
    };
    let mut lambda = [0.0; MAX_FAMILY];
    let mut trial = [0.0; MAX_FAMILY];
    let mut v = [0.0; MAX_FAMILY];
    let mut support = [0usize; MAX_FAMILY];
    for l in &mut lambda[..count] {
        *l = 1.0 / count as f64;
    }
    let mut best_h = 0.0; // lower bound^2
    let mut best_q = f64::INFINITY; // upper bound^2
    out.weights[..count].copy_from_slice(&lambda[..count]);
    out.converged = false;

    let mut ev = mir_eval(members, count, dim, offsets, &lambda);
    if !ev.ok {
        // Cannot happen for well-formed input; the cheap feasible point of
        // Lemma 2.16 rather than an uncertified bound.
        let mut worst = 0.0;
        for i in 0..count {
            let mut t = [0.0; MAX_DIM];
            t[..dim].copy_from_slice(&offsets[i * dim..i * dim + dim]);
            worst = cmax(worst, quad_form(&members[i].inverse_shape, &t, dim));
        }
        out.radius_lower = 0.0;
        out.radius_upper = worst.sqrt();
        out.radius = 0.0;
        return out;
    }

    let record = |e_in: &MirEval,
                  lam: &[f64],
                  best_h: &mut f64,
                  best_q: &mut f64,
                  out: &mut MirCertificate| {
        if e_in.h > *best_h {
            *best_h = e_in.h;
            out.weights[..count].copy_from_slice(&lam[..count]);
        }
        if e_in.q_max < *best_q {
            *best_q = e_in.q_max;
            out.witness = e_in.m;
        }
    };
    record(&ev, &lambda, &mut best_h, &mut best_q, &mut out);

    // The certificate gap is the merit function; a step that improves either
    // bound is progress.
    let merit = |e_in: &MirEval| e_in.q_max - e_in.h;
    let is_progress = |cand: &MirEval, from: &MirEval| cand.h > from.h || merit(cand) < merit(from);

    let improve = |s: f64, lambda: &[f64], v: &[f64], trial: &mut [f64], from: &MirEval| {
        projected_step(s, &lambda[..count], v, trial, |weights| {
            let cand = mir_eval(members, count, dim, offsets, weights);
            (cand.ok && is_progress(&cand, from)).then_some(cand)
        })
    };

    for it in 0..max_iterations {
        out.iterations = it + 1;
        let lo = best_h.sqrt();
        let hi = best_q.sqrt();
        if hi - lo <= tolerance * hi {
            out.converged = true;
            break;
        }

        // Active face plus every ellipsoid violating the KKT inequality.
        let mut k = 0;
        for i in 0..count {
            if lambda[i] > 0.0 || ev.q[i] > ev.h {
                support[k] = i;
                k += 1;
            }
        }

        let mut moved = false;
        // Projected Newton, purging indices pushed negative out of an
        // inactive coordinate.
        let mut purge = 0;
        while purge < count && k >= 2 && !moved {
            if !mir_newton_direction(
                members, count, dim, offsets, &ev, &support, k, &mut v, scratch,
            ) {
                break;
            }
            let mut drop = None;
            for a in 0..k {
                let i = support[a];
                if lambda[i] <= 0.0 && v[i] < 0.0 {
                    drop = Some(a);
                    break;
                }
            }
            if let Some(drop) = drop {
                for a in drop..k - 1 {
                    support[a] = support[a + 1];
                }
                k -= 1;
                purge += 1;
                continue;
            }
            // Directional derivative of h; a non-ascent direction is useless.
            let mut slope = 0.0;
            for i in 0..count {
                slope += ev.q[i] * v[i];
            }
            if !(slope > 0.0) {
                break;
            }
            let mut s_max = 1.0;
            for i in 0..count {
                if v[i] < 0.0 {
                    s_max = cmin(s_max, -lambda[i] / v[i]);
                }
            }
            if let Some(cand) = improve(cmin(1., s_max), &lambda, &v, &mut trial, &ev) {
                lambda[..count].copy_from_slice(&trial[..count]);
                ev = cand;
                record(&ev, &lambda, &mut best_h, &mut best_q, &mut out);
                moved = true;
            }
            break;
        }

        if moved {
            continue;
        }

        // Frank-Wolfe fallback toward the worst-violated ellipsoid.
        let star = ev.arg_max;
        if !(ev.q[star] > ev.h) {
            break;
        }
        for i in 0..count {
            v[i] = (if i == star { 1.0 } else { 0.0 }) - lambda[i];
        }
        if let Some(cand) = improve(1., &lambda, &v, &mut trial, &ev) {
            lambda[..count].copy_from_slice(&trial[..count]);
            ev = cand;
            record(&ev, &lambda, &mut best_h, &mut best_q, &mut out);
            moved = true;
        }
        if !moved {
            break;
        }
    }

    out.radius_lower = best_h.sqrt();
    out.radius_upper = best_q.sqrt();
    if out.radius_upper < out.radius_lower {
        out.radius_upper = out.radius_lower;
    }
    out.radius = out.radius_lower;
    out
}

/// `max_i ||x - c_i||^2_{M_i}`: a value `<= r^2` proves that the family's
/// radius-`r` ellipsoids share `x` (`ellipsoid_family_worst_sq_norm`).
pub fn family_worst_sq_norm(members: &[&Ellipsoid], x: &[f64]) -> f64 {
    let mut worst = 0.0;
    for m in members {
        let dim = m.dim;
        let mut v = [0.0; MAX_DIM];
        for a in 0..dim {
            v[a] = x[a] - m.center[a];
        }
        worst = cmax(worst, quad_form(&m.inverse_shape, &v, dim));
    }
    worst
}

/// The minimal intersection radius of a family with its two-sided
/// certificate (`ellipsoid_mir`): direct for `d + 1` members or fewer,
/// otherwise the best of the `(d + 1)`-subsets in lexicographic order, its
/// witness re-tested against the whole family.
pub fn mir(
    members: &[&Ellipsoid],
    tolerance: f64,
    max_iterations: i32,
) -> Result<MirCertificate, Error> {
    mir_with(
        members,
        tolerance,
        max_iterations,
        &mut MirScratch::default(),
    )
}

/// [`mir`] with the caller's buffers (for many solves in a row).
pub fn mir_with(
    members: &[&Ellipsoid],
    tolerance: f64,
    max_iterations: i32,
    scratch: &mut MirScratch,
) -> Result<MirCertificate, Error> {
    let count = members.len();
    if count < 1 {
        return Err(Error::Invalid(
            "ellipsoid_mir: need at least one ellipsoid".into(),
        ));
    }
    if count > MAX_FAMILY {
        return Err(Error::Invalid(format!(
            "ellipsoid_mir: family size {count} exceeds the supported maximum {MAX_FAMILY}"
        )));
    }
    if !(tolerance > 0.0) {
        return Err(Error::Invalid(
            "ellipsoid_mir: tolerance must be positive".into(),
        ));
    }
    if max_iterations < 1 {
        return Err(Error::Invalid(
            "ellipsoid_mir: max_iterations must be positive".into(),
        ));
    }
    let dim = members[0].dim;
    if members[1..].iter().any(|m| m.dim != dim) {
        return Err(Error::Invalid(
            "ellipsoid_mir: mismatched ambient dimensions".into(),
        ));
    }
    if count <= dim + 1 {
        return Ok(mir_solve_direct(
            members,
            count,
            dim,
            tolerance,
            max_iterations,
            scratch,
        ));
    }

    let basis = dim + 1;
    let mut pick = [0usize; MAX_FAMILY];
    let mut best_pick = [0usize; MAX_FAMILY];
    let mut sub: [&Ellipsoid; MAX_FAMILY] = [members[0]; MAX_FAMILY];
    for (a, p) in pick[..basis].iter_mut().enumerate() {
        *p = a;
    }
    let mut best = MirCertificate::default();
    let mut have_best = false;
    let mut total_iterations = 0i32;
    loop {
        for a in 0..basis {
            sub[a] = members[pick[a]];
        }
        let cert = mir_solve_direct(
            &sub[..basis],
            basis,
            dim,
            tolerance,
            max_iterations,
            scratch,
        );
        total_iterations += cert.iterations;
        if !have_best || cert.radius_lower > best.radius_lower {
            best = cert;
            have_best = true;
            best_pick[..basis].copy_from_slice(&pick[..basis]);
        }
        // Next combination in lexicographic order.
        let mut a = basis;
        while a > 0 && pick[a - 1] == count - basis + (a - 1) {
            a -= 1;
        }
        if a == 0 {
            break;
        }
        let a = a - 1;
        pick[a] += 1;
        for b in a + 1..basis {
            pick[b] = pick[b - 1] + 1;
        }
    }

    let mut out = MirCertificate {
        family_size: count,
        iterations: total_iterations,
        radius_lower: best.radius_lower,
        ..MirCertificate::default()
    };
    for a in 0..basis {
        out.weights[best_pick[a]] = best.weights[a];
    }
    out.witness[..dim].copy_from_slice(&best.witness[..dim]);
    out.radius_upper = cmax(0.0, family_worst_sq_norm(members, &out.witness)).sqrt();
    if out.radius_upper < out.radius_lower {
        out.radius_upper = out.radius_lower;
    }
    out.radius = out.radius_lower;
    out.converged = out.radius_upper - out.radius_lower <= tolerance * out.radius_upper;
    Ok(out)
}

/// The options of [`complex`] (`EllipsoidalCechOptions`).
#[derive(Clone, Debug, PartialEq)]
pub struct CechOptions {
    /// Fitting and pair solver options. For this call `fit.max_filtration` is
    /// the inclusive radius cutoff r, in the same units as `CechSimplices::values`.
    pub fit: Options,
    /// Highest simplex dimension.
    pub max_simplex_dimension: i32,
    /// Most simplices, vertices and edges included (default: the explicit
    /// complex's limit, [`MAX_SIMPLICES`]).
    pub max_simplices: usize,
    /// Certified relative tolerance on the MIR of 3 or more members.
    pub mir_tolerance: f64,
    /// Iteration cap of each MIR solve.
    pub mir_max_iterations: i32,
}

impl Default for CechOptions {
    fn default() -> Self {
        CechOptions {
            fit: Options::default(),
            max_simplex_dimension: 2,
            max_simplices: MAX_SIMPLICES,
            mir_tolerance: 1e-10,
            mir_max_iterations: 128,
        }
    }
}

/// The nerve as the header emits it: vertices, then edges, then each level
/// in the order found. Values are minimal intersection radii.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct CechSimplices {
    /// Vertex ids per simplex, concatenated (ascending within a simplex).
    pub vertices: Vec<u32>,
    /// `offsets[i]..offsets[i + 1]` is simplex `i`.
    pub offsets: Vec<u32>,
    /// Minimal intersection radius (MIR) per simplex.
    pub values: Vec<f64>,
}

/// The nerve stores twice the radius. The witness is relative to the
/// first centre of a triangle, the only facet needed for a 3D solve.
struct MirRule<'a> {
    ellipsoids: &'a [Ellipsoid],
    dim: usize,
    tolerance: f64,
    max_iterations: i32,
    members: Vec<&'a Ellipsoid>,
    scratch: MirScratch,
    largest_facet: f64,
    facet_tolerance: f64,
}

// Every fitted precision matrix is >= I. Hence the maximum squared
// norm F is 2-strongly convex: F(x) >= min F + |x - argmin F|².
// For a feasible witness at hi and a lower bound lo, the minimizer is
// within sqrt(hi² - lo²). An ellipsoid containing that whole ball at lo
// is slack at the optimum. Its norm is 1 / shortest_axis Lipschitz.
fn covers_contact(e: &Ellipsoid, origin: &[f64], witness: &[f64], lo: f64, hi: f64) -> bool {
    let mut delta = [0.0; MAX_DIM];
    for a in 0..e.dim {
        delta[a] = (e.center[a] - origin[a]) - witness[a];
    }
    let norm = quad_form(&e.inverse_shape, &delta, e.dim).sqrt();
    // Allow for roundoff even when both squared bounds round to the same value.
    let uncertainty = ((hi - lo) * (hi + lo)).sqrt() + 32.0 * f64::EPSILON.sqrt() * hi;
    norm + uncertainty / e.semi_axes[e.dim - 1] < lo
}

impl NerveRule for MirRule<'_> {
    fn witness_len(&self) -> usize {
        self.dim
    }

    fn covers(&mut self, facet: &Facet<'_>, opposite: u32) -> bool {
        self.largest_facet = self.largest_facet.max(facet.value);
        // Edges have no witness. Only a tetrahedron in 3D can need
        // a triangle's witness. Check all four possible supporting faces.
        if self.dim != 3 || facet.vertices.len() != 3 {
            return false;
        }
        let e = &self.ellipsoids[opposite as usize];
        let origin = &self.ellipsoids[facet.vertices[0] as usize].center;
        let mut delta = [0.0; MAX_DIM];
        for a in 0..self.dim {
            delta[a] = (e.center[a] - origin[a]) - facet.witness[a];
        }
        // The triangle's feasible point and upper bound certify this
        // tetrahedron too. Its lower bound remains valid by inclusion.
        facet.upper.is_finite()
            && 0.5 * facet.value >= (1.0 - self.facet_tolerance) * facet.upper
            && quad_form(&e.inverse_shape, &delta, self.dim) <= facet.upper * facet.upper
    }

    fn inherit(&mut self, facet: &Facet<'_>, _witness: &mut [f64]) -> Certificate {
        self.largest_facet = 0.0;
        Certificate {
            value: facet.value,
            upper: facet.upper,
        }
    }

    fn solve(&mut self, simplex: &[u32], witness: &mut [f64]) -> Certificate {
        let largest = core::mem::take(&mut self.largest_facet);
        if simplex.len() > self.dim + 1 {
            // Helly: every (d + 1)-subset already lies in a facet.
            // No larger simplex reads a witness.
            return Certificate {
                value: largest,
                upper: f64::INFINITY,
            };
        }

        self.members.clear();
        for &u in simplex {
            self.members.push(&self.ellipsoids[u as usize]);
        }
        let cert = mir_solve_local(
            &self.members,
            simplex.len(),
            self.dim,
            self.tolerance,
            self.max_iterations,
            &mut self.scratch,
        );
        witness.copy_from_slice(&cert.witness[..self.dim]);
        // A strictly slack constraint can be dropped without changing
        // the minimum. Reuse the stored radius, including the pair
        // solver's rounding, before the nerve applies the cutoff.
        // A failed or iteration-limited pair solve can leave a much
        // weaker lower bound. Never replace a certified contact by a
        // facet value outside the solver's relative error allowance.
        let compatible = largest >= (1.0 - self.facet_tolerance) * (2.0 * cert.radius_lower);
        let supported = compatible
            && self.members.iter().enumerate().any(|(i, e)| {
                // Equal centres have identical neighbourhoods and fitted shapes.
                self.members[..i].iter().any(|p| p.center == e.center)
                    || (cert.converged
                        && covers_contact(
                            e,
                            &self.members[0].center,
                            witness,
                            cert.radius_lower,
                            cert.radius_upper,
                        ))
            });
        Certificate {
            value: if supported {
                largest
            } else {
                2.0 * cert.radius_lower
            },
            upper: cert.radius_upper,
        }
    }
}

/// The ellipsoidal Čech complex of the fitted ellipsoids
/// (`ellipsoidal_cech_complex`), in the header's emission order.
pub fn simplices(points: &[f64], dim: usize, opts: &CechOptions) -> Result<CechSimplices, Error> {
    build(points, dim, opts, -1)
}

// Internally the solver uses twice the radius. The public Čech complex
// uses the radius, so convert to its units in the final rounding.
fn build(
    points: &[f64],
    dim: usize,
    opts: &CechOptions,
    shift: i32,
) -> Result<CechSimplices, Error> {
    super::validate(points, dim, &opts.fit)?;
    if opts.max_simplex_dimension < 0 {
        return Err(Error::Invalid(
            "ellipsoidal_cech_complex: max_simplex_dimension must be non-negative".into(),
        ));
    }
    if opts.max_simplex_dimension as usize + 1 > MAX_FAMILY {
        return Err(Error::Invalid(format!(
            "ellipsoidal_cech_complex: maxSimplexDim must be at most {}, got {}",
            MAX_FAMILY - 1,
            opts.max_simplex_dimension
        )));
    }
    if !(opts.mir_tolerance > 0.0) {
        return Err(Error::Invalid(
            "ellipsoidal_cech_complex: mir_tolerance must be positive".into(),
        ));
    }
    if opts.mir_max_iterations < 1 {
        return Err(Error::Invalid(
            "ellipsoidal_cech_complex: mir_max_iterations must be positive".into(),
        ));
    }

    // Use the same units for the pair and family solves. Their squared
    // norms may overflow even when the full filtration is representable.
    let scaled = if opts.max_simplex_dimension > 0 {
        super::scaled_points(points)?
    } else {
        None
    };
    let (points, exponent) = scaled
        .as_ref()
        .map_or((points, 0), |(p, e)| (p.as_slice(), *e));
    let mut options = opts.clone();
    let shift = exponent + shift;
    options.fit.max_filtration = libm::scalbn(opts.fit.max_filtration, -shift);
    let opts = &options;
    let budget = |limit: usize| {
        Error::TooLarge(format!(
            "ellipsoidal_cech_complex: more than {limit} simplices; use a smaller maxRadius or maxSimplexDim"
        ))
    };
    let ellipsoids = fit_ellipsoids(points, dim, &opts.fit)?;
    let n = ellipsoids.len();
    // The vertices alone over the budget (the nerve's first refusal).
    if n > opts.max_simplices {
        return Err(budget(opts.max_simplices));
    }
    // Every candidate is kept without a cutoff (every family of ellipsoids
    // shares a point at some radius), and below a cutoff that one point
    // reaches from every ellipsoid ([`all_kept`]): the nerve is then every
    // set of at most `max_simplex_dimension + 1` points, counted here before
    // any pair or family is solved.
    if all_kept(&ellipsoids, dim, opts.fit.max_filtration)
        && all_sets_exceed(n, opts.max_simplex_dimension as usize, opts.max_simplices)
    {
        return Err(budget(opts.max_simplices));
    }
    // The edges, refused at the first one past the budget; none are needed
    // for the vertices alone.
    let pairs = if opts.max_simplex_dimension == 0 {
        RipsEdges {
            ellipsoids,
            edges: Vec::new(),
            pruned_pairs: 0,
            unconverged_pairs: 0,
        }
    } else {
        pair_edges(ellipsoids, dim, &opts.fit, opts.max_simplices - n)?
            .ok_or_else(|| budget(opts.max_simplices))?
    };
    let m = pairs.edges.len();
    let (mut u, mut v, mut values) = (
        memory_phase::capacity_vec!(m, (m) as u64),
        memory_phase::capacity_vec!(m, (m) as u64),
        memory_phase::capacity_vec!(m, (m) as u64),
    );
    for e in &pairs.edges {
        u.push(e.u);
        v.push(e.v);
        values.push(e.filtration);
    }
    // The edges' upper bounds and (empty) witnesses are read by the
    // triangles only.
    let certified = if opts.max_simplex_dimension >= 2 {
        m
    } else {
        0
    };
    let uppers = memory_phase::capacity_repeat!(0.0, certified, (certified) as u64);
    let witnesses =
        memory_phase::capacity_repeat!(0.0, certified * dim, (certified) as u64 * (dim) as u64);
    let edges = Edges {
        u: &u,
        v: &v,
        values: &values,
        uppers: &uppers,
        witnesses: &witnesses,
    };
    let mut rule = MirRule {
        ellipsoids: &pairs.ellipsoids,
        dim,
        tolerance: opts.mir_tolerance,
        max_iterations: opts.mir_max_iterations,
        members: memory_phase::capacity_vec!(
            opts.max_simplex_dimension as usize + 1,
            (opts.max_simplex_dimension as usize) as u64 + 1u64
        ),
        scratch: MirScratch::default(),
        largest_facet: 0.0,
        facet_tolerance: opts.fit.solver_tolerance.max(opts.mir_tolerance),
    };
    let nerve_opts = NerveOptions {
        max_dimension: opts.max_simplex_dimension as usize,
        max_simplices: opts.max_simplices,
        inherit_from: InheritFrom::Facets,
        closure: Closure::BeforeValue,
        cutoff: Cutoff::NotAbove(opts.fit.max_filtration),
    };
    let nerve = nerve::expand(n, &edges, &mut rule, &nerve_opts).map_err(|b| budget(b.limit))?;
    // Vertices, edges, then each level in the order found: the header's
    // emission order.
    let total = nerve.len();
    let entries: usize = nerve.levels.iter().map(|l| l.vertices.len()).sum();
    let mut out = CechSimplices {
        vertices: memory_phase::capacity_vec!(entries, (entries) as u64),
        offsets: memory_phase::capacity_vec!(total + 1, (total) as u64 + 1u64),
        values: memory_phase::capacity_vec!(total, (total) as u64),
    };
    out.offsets.push(0);
    for level in &nerve.levels {
        for (i, &value) in level.values.iter().enumerate() {
            out.vertices
                .extend_from_slice(&level.vertices[i * level.width..(i + 1) * level.width]);
            out.offsets.push(out.vertices.len() as u32);
            out.values.push(super::restore_length(value, shift)?);
        }
    }
    Ok(out)
}

/// The ellipsoidal Čech complex of the module's entry point
/// (`buildEllipsoidalCech`): the checks of the ellipsoid entry points with the
/// cutoff `2 * max_radius` (non-positive: none), then `max_simplex_dim`'s,
/// the nerve, every value halved to the radius scale, and the explicit
/// complex in the documented order.
pub fn complex(
    points: &[f64],
    dimension: i32,
    neighborhood_size: i32,
    axes_ratio: f64,
    max_simplex_dim: i32,
    max_radius: f64,
) -> Result<Complex, Error> {
    let fit = entry_options(points, dimension, neighborhood_size, axes_ratio, max_radius)?;
    if max_simplex_dim < 0 {
        return Err(Error::Invalid(format!(
            "maxSimplexDim must be non-negative, got {max_simplex_dim}"
        )));
    }
    let opts = CechOptions {
        fit,
        max_simplex_dimension: max_simplex_dim,
        ..CechOptions::default()
    };
    let s = simplices(points, dimension as usize, &opts)?;
    let vertices: Vec<i32> = memory_phase::capacity_collect!(s.vertices.iter().map(|&v| v as i32));
    Ok(Complex::from_flat_with(
        &vertices,
        &s.offsets,
        &s.values,
        Monotonicity::Keep,
    )?)
}

/// The persistence of the ellipsoidal Čech complex in one call, as the npm
/// package's `ellipsoidalCechPersistence(points, { neighbors, axes, maxRadius,
/// maxSimplexDim, coeff })`: [`complex`], then [`Complex::persistence`] over
/// Z/`coeff_field`. Homology up to `max_simplex_dim`. An empty complex has an
/// empty diagram (the field is still checked).
///
/// The npm options: `neighbors` is `neighborhood_size` (required); `axes`
/// is `axes_ratio` (a ratio `>= 1`, or a non-positive value for npm's
/// `'pca'`; required); `maxRadius` is `max_radius` (npm's default
/// `Infinity`: a non-positive value keeps every simplex here; without a
/// cutoff every triple reaches the solver); `maxSimplexDim` is
/// `max_simplex_dim` (default 2); `coeff` is `coeff_field` (default 2);
/// `minPersistence` (default 0) is [`crate::min_persistence::keeps_pair`]
/// applied to the pairs; `complex: true` is the two steps called apart.
///
/// # Errors
///
/// Those of [`complex`], then those of [`Complex::persistence`] through
/// `From<crate::Error>` (with the core's prefix).
pub fn persistence(
    points: &[f64],
    dimension: i32,
    neighborhood_size: i32,
    axes_ratio: f64,
    max_simplex_dim: i32,
    max_radius: f64,
    coeff_field: i32,
) -> Result<Vec<crate::Pair>, Error> {
    let mut c = complex(
        points,
        dimension,
        neighborhood_size,
        axes_ratio,
        max_simplex_dim,
        max_radius,
    )?;
    Ok(c.persistence(coeff_field)?.to_pairs())
}

#[cfg(test)]
mod tests;

#[cfg(test)]
mod mir_contracts {
    use super::*;

    #[test]
    fn singular_forms_return_only_the_feasible_upper_bound() {
        let a = Ellipsoid {
            dim: 2,
            center: vec![0., 0.],
            inverse_shape: vec![1., 0., 0., 0.],
            ..Default::default()
        };
        let b = Ellipsoid {
            center: vec![3., 1.],
            ..a.clone()
        };
        let mut scratch = MirScratch::default();
        let cert = mir_solve_local(&[&a, &b], 2, 2, 1e-9, 64, &mut scratch);
        assert!(!cert.converged);
        assert_eq!(
            (cert.radius_lower, cert.radius, cert.radius_upper),
            (0., 0., 3.)
        );
        let mut v = [1.];
        assert!(!mir_newton_direction(
            &[&a],
            1,
            2,
            &[0.; 2],
            &MirEval::default(),
            &[0],
            1,
            &mut v,
            &mut scratch
        ));
        assert_eq!(v, [0.]);
    }

    #[test]
    fn budgets_for_edges_and_higher_cells_after_pruning() {
        let pts = [0., 0., 1., 0., 0., 1., 20., 0.];
        let mut opts = CechOptions {
            fit: Options {
                axes_ratio: 1.,
                max_filtration: 1.5,
                ..Default::default()
            },
            ..Default::default()
        };
        // Three nearby unit balls and an isolated fourth. The face is born
        // at the same radius as the hypotenuse.
        assert_eq!(simplices(&pts, 2, &opts).unwrap().values.len(), 8);
        for budget in [6, 7] {
            opts.max_simplices = budget;
            assert_eq!(simplices(&pts,2,&opts).err(),Some(Error::TooLarge(format!("ellipsoidal_cech_complex: more than {budget} simplices; use a smaller maxRadius or maxSimplexDim"))));
        }
        assert!(persistence(&pts, 0, 3, 1., 2, 1., 2).is_err());
        assert!(persistence(&pts, 2, 3, 1., 2, 1., 4).is_err());
    }
}

#[test]
fn projected_step_contracts_snap_normalize_and_reject_empty_faces() {
    let mut trial = [0.; 2];
    // The full step collapses both weights. The first evaluable half
    // step gives the same point again, then a rejected score halves once more.
    let mut calls = 0;
    let got = projected_step(1., &[0.5, 0.5], &[-0.5, -0.5], &mut trial, |x| {
        calls += 1;
        assert_eq!(x, [0.5, 0.5]);
        (calls == 2).then_some(x[0] + x[1])
    });
    assert_eq!((got, calls), (Some(1.), 2));
    // Roundoff outside a face is clipped before normalizing.
    let got = projected_step(
        1.,
        &[-f64::EPSILON, 1. + f64::EPSILON],
        &[0., 0.],
        &mut trial,
        |x| Some([x[0], x[1]]),
    );
    assert_eq!(got, Some([0., 1.]));
    let mut evaluations = 0;
    let result = projected_step(1., &[0.5, 0.5], &[0., 0.], &mut trial, |_| {
        evaluations += 1;
        None::<()>
    });
    assert_eq!((result, evaluations), (None, 60));
}
