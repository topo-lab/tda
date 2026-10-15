//! The ellipsoidal Čech complex, a true nerve (Giunti, Hill and Ye,
//! "Minimal intersection radius for n growing, non-homogeneous ellipsoids
//! in R^d", arXiv:2606.01548): a simplex enters at the smallest radius at
//! which the ellipsoids of ALL its vertices share a point, its minimal
//! intersection radius (MIR).
//!
//! A port of `src/geom/ellipsoid_cech.hpp` (kept in `test/native` as the
//! oracle) and of `buildEllipsoidCech` of `src/persistent_cohomology.cpp`;
//! see the header for the derivations, which this file cites rather than
//! repeats:
//!
//! * the ellipsoids, the pair births and the 1-skeleton are the Rips-type
//!   builder's ([`super::rips_edges`]), verbatim, so the two complexes share
//!   their 1-skeleton bit for bit;
//! * `MIR^2 = max_{lambda in the simplex} h(lambda)` (the Lagrangian dual,
//!   Thm. 2.12-2.13), solved by projected Newton on the active face with
//!   ridge retries, a Frank-Wolfe fallback and backtracking, with a
//!   certified two-sided enclosure (`sqrt(h(lambda))` below, a feasible
//!   point's worst Mahalanobis norm above);
//! * families of more than `d + 1` ellipsoids are reduced to their
//!   `(d + 1)`-subsets (the LP-type bound, Prop. 2.18), in lexicographic
//!   order;
//! * candidates are the cliques of the pairwise graph, expanded level by
//!   level; a candidate inherits its parent's enclosure when the parent's
//!   witness point lies in the new ellipsoid, is dropped when a facet is
//!   missing, and is raised to its largest facet value (a filtration has
//!   no face above a coface).
//!
//! Same operations in the same order as the header, so every value is the
//! C++'s to the bit (Rust never fuses `a * b + c`; `std::max`/`std::min`
//! keep their NaN and -0 semantics through [`cmax`]/[`cmin`]). The clique
//! expansion is written here rather than taken from the shared nerve
//! enumerator of the Čech/witness port (`geometry::nerve` in PR #38), which
//! fits this builder exactly (inheritance from the parent, closure after the
//! value, cutoff `not above`): that PR is not on main yet, and switching to
//! it after it merges is a follow-up guarded by the same differential.

use std::collections::HashMap;

use super::linalg::{cholesky, cholesky_solve, dot, mat_vec, quad_form, MAX_DIM};
use super::{cmax, cmin, entry_options, rips_edges, Ellipsoid, Error, Options};
use crate::complex::{Complex, Monotonicity};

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
    let mut x = [0.0; MAX_FAMILY * MAX_FAMILY];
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
    let mut bm = [0.0; MAX_FAMILY * MAX_FAMILY];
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
        if small_spd_solve(&mut bm, kk, &mut y) {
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
) -> MirCertificate {
    let mut out = MirCertificate {
        family_size: count,
        ..MirCertificate::default()
    };
    out.witness[..dim].copy_from_slice(&members[0].center[..dim]);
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

    let mut ev = mir_eval(members, count, dim, &offsets, &lambda);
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
            for a in 0..dim {
                out.witness[a] = members[0].center[a] + e_in.m[a];
            }
        }
    };
    record(&ev, &lambda, &mut best_h, &mut best_q, &mut out);

    // The certificate gap is the merit function; a step that improves either
    // bound is progress.
    let merit = |e_in: &MirEval| e_in.q_max - e_in.h;
    let is_progress = |cand: &MirEval, from: &MirEval| cand.h > from.h || merit(cand) < merit(from);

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
            if !mir_newton_direction(members, count, dim, &offsets, &ev, &support, k, &mut v) {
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
            let mut s = cmin(1.0, s_max);
            let mut back = 0;
            while back < 60 && s > 0.0 {
                if project(s, &lambda, &v, &mut trial) {
                    let cand = mir_eval(members, count, dim, &offsets, &trial);
                    if cand.ok && is_progress(&cand, &ev) {
                        lambda[..count].copy_from_slice(&trial[..count]);
                        ev = cand;
                        record(&ev, &lambda, &mut best_h, &mut best_q, &mut out);
                        moved = true;
                        break;
                    }
                }
                s *= 0.5;
                back += 1;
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
        let mut s = 1.0;
        for _back in 0..60 {
            if project(s, &lambda, &v, &mut trial) {
                let cand = mir_eval(members, count, dim, &offsets, &trial);
                if cand.ok && is_progress(&cand, &ev) {
                    lambda[..count].copy_from_slice(&trial[..count]);
                    ev = cand;
                    record(&ev, &lambda, &mut best_h, &mut best_q, &mut out);
                    moved = true;
                    break;
                }
            }
            s *= 0.5;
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
        let cert = mir_solve_direct(&sub[..basis], basis, dim, tolerance, max_iterations);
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

/// The options of [`complex`] (`EllipsoidCechOptions`).
#[derive(Clone, Debug, PartialEq)]
pub struct CechOptions {
    /// Fitting, pair solver and cutoff (`2 * radius` scale), the Rips-type
    /// builder's.
    pub fit: Options,
    /// Highest simplex dimension.
    pub max_simplex_dimension: i32,
    /// Most simplices, vertices and edges included.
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
            max_simplices: usize::MAX,
            mir_tolerance: 1e-10,
            mir_max_iterations: 128,
        }
    }
}

/// The nerve as the header emits it: vertices, then edges, then each level
/// in the order found; values `2 * MIR`.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct CechSimplices {
    /// Vertex ids per simplex, concatenated (ascending within a simplex).
    pub vertices: Vec<u32>,
    /// `offsets[i]..offsets[i + 1]` is simplex `i`.
    pub offsets: Vec<u32>,
    /// `2 * MIR` per simplex.
    pub values: Vec<f64>,
}

/// One simplex of the level being expanded (`Frontier`).
#[derive(Clone)]
struct Frontier {
    vertices: Vec<u32>,
    filtration: f64,
    witness: [f64; MAX_DIM],
    radius_upper: f64,
    has_witness: bool,
}

/// The ellipsoidal Čech complex of the fitted ellipsoids
/// (`ellipsoid_cech_complex`), in the header's emission order.
pub fn simplices(points: &[f64], dim: usize, opts: &CechOptions) -> Result<CechSimplices, Error> {
    super::validate(points, dim, &opts.fit)?;
    if opts.max_simplex_dimension < 0 {
        return Err(Error::Invalid(
            "ellipsoid_cech_complex: max_simplex_dimension must be non-negative".into(),
        ));
    }
    if opts.max_simplex_dimension as usize + 1 > MAX_FAMILY {
        return Err(Error::Invalid(format!(
            "ellipsoid_cech_complex: max_simplex_dimension must be at most {}, got {}",
            MAX_FAMILY - 1,
            opts.max_simplex_dimension
        )));
    }
    if !(opts.mir_tolerance > 0.0) {
        return Err(Error::Invalid(
            "ellipsoid_cech_complex: mir_tolerance must be positive".into(),
        ));
    }
    if opts.mir_max_iterations < 1 {
        return Err(Error::Invalid(
            "ellipsoid_cech_complex: mir_max_iterations must be positive".into(),
        ));
    }

    let pairs = rips_edges(points, dim, &opts.fit)?;
    let ellipsoids = pairs.ellipsoids;
    let n = ellipsoids.len();
    let budget = |count: usize| {
        if count > opts.max_simplices {
            Err(Error::Failed(format!(
                "ellipsoid_cech_complex: simplex budget exceeded ({}); reduce \
                 max_filtration/max_simplex_dimension or raise max_simplices",
                opts.max_simplices
            )))
        } else {
            Ok(())
        }
    };

    let mut out = CechSimplices {
        vertices: Vec::with_capacity(n + 2 * pairs.edges.len()),
        offsets: Vec::with_capacity(n + pairs.edges.len() + 1),
        values: Vec::with_capacity(n + pairs.edges.len()),
    };
    out.offsets.push(0);
    let push = |out: &mut CechSimplices, vertices: &[u32], value: f64| {
        out.vertices.extend_from_slice(vertices);
        out.offsets.push(out.vertices.len() as u32);
        out.values.push(value);
    };
    budget(n)?;
    for i in 0..n as u32 {
        push(&mut out, &[i], 0.0);
    }
    if opts.max_simplex_dimension == 0 {
        return Ok(out);
    }

    // 1-skeleton: the pairwise solver's edges verbatim.
    budget(out.values.len() + pairs.edges.len())?;
    let mut nbr: Vec<Vec<u32>> = vec![Vec::new(); n];
    let mut frontier: Vec<Frontier> = Vec::with_capacity(pairs.edges.len());
    for e in &pairs.edges {
        nbr[e.u as usize].push(e.v);
        push(&mut out, &[e.u, e.v], e.filtration);
        frontier.push(Frontier {
            vertices: vec![e.u, e.v],
            filtration: e.filtration,
            witness: [0.0; MAX_DIM],
            radius_upper: 0.0,
            has_witness: false,
        });
    }
    for list in &mut nbr {
        list.sort_unstable();
    }

    // Values of the frontier's level, for the repair against every facet.
    let mut facet_value: HashMap<Vec<u32>, f64> = frontier
        .iter()
        .map(|f| (f.vertices.clone(), f.filtration))
        .collect();
    let mut members: Vec<&Ellipsoid> = Vec::with_capacity(opts.max_simplex_dimension as usize + 1);
    let mut facet: Vec<u32> = Vec::new();
    let mut cand: Vec<u32> = Vec::new();
    let mut merged: Vec<u32> = Vec::new();
    let mut d = 2;
    while d <= opts.max_simplex_dimension && !frontier.is_empty() {
        let mut next: Vec<Frontier> = Vec::new();
        for parent in &frontier {
            // Common neighbours greater than the last vertex.
            cand.clear();
            cand.extend_from_slice(&nbr[*parent.vertices.last().unwrap() as usize]);
            let mut vi = 0;
            while vi + 1 < parent.vertices.len() && !cand.is_empty() {
                let list = &nbr[parent.vertices[vi] as usize];
                merged.clear();
                let (mut x, mut y) = (0, 0);
                while x < cand.len() && y < list.len() {
                    match cand[x].cmp(&list[y]) {
                        core::cmp::Ordering::Less => x += 1,
                        core::cmp::Ordering::Greater => y += 1,
                        core::cmp::Ordering::Equal => {
                            merged.push(cand[x]);
                            x += 1;
                            y += 1;
                        }
                    }
                }
                core::mem::swap(&mut cand, &mut merged);
                vi += 1;
            }

            for &v in &cand {
                let e_new = &ellipsoids[v as usize];
                let radius_lower;
                let radius_upper;
                let mut witness = [0.0; MAX_DIM];

                // LP-type locality: the parent's witness inside the new
                // ellipsoid at the parent's upper radius certifies the child.
                let mut inherited = false;
                if parent.has_witness {
                    let mut t = [0.0; MAX_DIM];
                    for a in 0..dim {
                        t[a] = parent.witness[a] - e_new.center[a];
                    }
                    let q_new = quad_form(&e_new.inverse_shape, &t, dim);
                    inherited = q_new <= parent.radius_upper * parent.radius_upper;
                }
                if inherited {
                    radius_lower = 0.5 * parent.filtration;
                    radius_upper = parent.radius_upper;
                    witness[..dim].copy_from_slice(&parent.witness[..dim]);
                } else {
                    members.clear();
                    for &u in &parent.vertices {
                        members.push(&ellipsoids[u as usize]);
                    }
                    members.push(e_new);
                    let cert = mir(&members, opts.mir_tolerance, opts.mir_max_iterations)?;
                    radius_lower = cert.radius_lower;
                    radius_upper = cert.radius_upper;
                    witness[..dim].copy_from_slice(&cert.witness[..dim]);
                }

                let mut child = parent.vertices.clone();
                child.push(v);

                let mut filtration = 2.0 * radius_lower;
                let mut faces = 0.0;
                let mut closed = true;
                for drop in 0..child.len() {
                    facet.clear();
                    for (a, &x) in child.iter().enumerate() {
                        if a != drop {
                            facet.push(x);
                        }
                    }
                    match facet_value.get(&facet) {
                        Some(&value) => faces = cmax(faces, value),
                        None => {
                            closed = false;
                            break;
                        }
                    }
                }
                if !closed {
                    continue; // cannot happen: kept as the header's guard
                }
                if filtration < faces {
                    filtration = faces;
                }
                if filtration > opts.fit.max_filtration {
                    continue;
                }
                next.push(Frontier {
                    vertices: child,
                    filtration,
                    witness,
                    radius_upper,
                    has_witness: true,
                });
                budget(out.values.len() + next.len())?;
            }
        }
        facet_value.clear();
        for f in &next {
            push(&mut out, &f.vertices, f.filtration);
            facet_value.insert(f.vertices.clone(), f.filtration);
        }
        frontier = next;
        d += 1;
    }
    Ok(out)
}

/// The ellipsoidal Čech complex of the module's entry point
/// (`buildEllipsoidCech`): the checks of the ellipsoid entry points with the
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
    let fit = entry_options(
        points,
        dimension,
        neighborhood_size,
        axes_ratio,
        if max_radius > 0.0 {
            2.0 * max_radius
        } else {
            max_radius
        },
    )?;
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
    let mut s = simplices(points, dimension as usize, &opts)?;
    for value in &mut s.values {
        *value /= 2.0;
    }
    let vertices: Vec<i32> = s.vertices.iter().map(|&v| v as i32).collect();
    Ok(Complex::from_flat_with(
        &vertices,
        &s.offsets,
        &s.values,
        Monotonicity::Keep,
    )?)
}

#[cfg(test)]
mod tests;
