//! The curvature-adaptive (q, theta)-wing complex of a planar point cloud
//! ([39](https://topolab.ai/tda/docs/references/#weng-and-zhao-2026)), a flag complex, not a nerve.
//!
//! The construction follows the paper:
//!
//! * every point gets a unit normal alpha (Eq. 3.1), supplied by the caller
//!   or estimated from its k nearest neighbours (a Kasa circle fit, with the
//!   PCA tangent as the fallback when the fit is singular or its radius past
//!   1e6 times the neighbourhood scale);
//! * the wing at scale eps is the concave hexagon of Eqs. 3.2-3.4, homothetic
//!   in eps, so two wings first meet at an eps found by 2x2 solves (vertex of
//!   one wing on an edge of the other), or by the ray formula of Eq. 3.10 at
//!   q = 0;
//! * the complex is the flag complex of those pair births (Eq. 3.8).
//!
//! `sin` and `cos` are the `libm` crate's. The neighbours are the k smallest
//! (squared distance, index) pairs in that order.

// `!(x > 0.0)` is true for NaN, where `x <= 0.0` is not.
#![allow(clippy::neg_cmp_op_on_partial_ord, clippy::manual_range_contains)]

#[cfg(test)]
mod tests;

use crate::complex::Complex;
use crate::Error;

use core::f64::consts::PI;
const INF: f64 = f64::INFINITY;

/// Relative |kappa| clamp: a fitted osculating radius above this times the
/// local kNN scale counts as zero curvature (the PCA fallback).
const CURVATURE_RADIUS_REL: f64 = 1.0e6;

/// Values of [`NormalFit::source`] (the header's `WingNormalSource`).
pub mod source {
    /// Supplied by the caller (normalised).
    pub const SUPPLIED: u8 = 0;
    /// Osculating-circle fit on the k nearest neighbours.
    pub const OSCULATING: u8 = 1;
    /// The fit was singular or clamped: the PCA tangent's normal.
    pub const TANGENT: u8 = 2;
    /// No neighbours at all: `+e_x`, a placeholder.
    pub const ISOLATED: u8 = 3;
}

/// One point's normal as the builder uses it (the header's `WingNormalFit`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct NormalFit {
    /// The sample point, copied through.
    pub x: f64,
    /// The sample point, copied through.
    pub y: f64,
    /// The unit normal alpha.
    pub nx: f64,
    /// The unit normal alpha.
    pub ny: f64,
    /// See [`source`].
    pub source: u8,
    /// `1 / |kappa|` of the fit; infinite without a usable fit.
    pub curvature_radius: f64,
    /// For fitted normals use the mean distance to the available k nearest other points plus 10⁻¹⁸. Use +∞ for supplied normals or an isolated point.
    pub neighborhood_scale: f64,
}

impl NormalFit {
    fn at(x: f64, y: f64) -> Self {
        NormalFit {
            x,
            y,
            nx: 0.0,
            ny: 0.0,
            source: source::SUPPLIED,
            curvature_radius: INF,
            neighborhood_scale: INF,
        }
    }
}

// ---- small vector algebra (detail_wing) -------------------------------------

#[derive(Clone, Copy, Debug, Default, PartialEq)]
struct V2 {
    x: f64,
    y: f64,
}

#[inline(always)]
const fn v2(x: f64, y: f64) -> V2 {
    V2 { x, y }
}
#[inline(always)]
fn add(a: V2, b: V2) -> V2 {
    v2(a.x + b.x, a.y + b.y)
}
#[inline(always)]
fn sub(a: V2, b: V2) -> V2 {
    v2(a.x - b.x, a.y - b.y)
}
#[inline(always)]
fn mul(s: f64, a: V2) -> V2 {
    v2(s * a.x, s * a.y)
}
#[inline(always)]
fn dot(a: V2, b: V2) -> f64 {
    a.x * b.x + a.y * b.y
}
#[inline(always)]
fn cross(a: V2, b: V2) -> f64 {
    a.x * b.y - a.y * b.x
}
#[inline(always)]
fn norm2(a: V2) -> f64 {
    dot(a, a)
}
#[inline(always)]
fn norm(a: V2) -> f64 {
    norm2(a).sqrt()
}

/// `std::max(a, b)`: `a` unless `a < b`.
#[inline(always)]
fn cmax(a: f64, b: f64) -> f64 {
    if a < b {
        b
    } else {
        a
    }
}

fn rot(v: V2, ang: f64) -> V2 {
    let c = libm::cos(ang);
    let s = libm::sin(ang);
    v2(v.x * c - v.y * s, v.x * s + v.y * c)
}

fn unit_or_zero(v: V2) -> V2 {
    let n = norm(v);
    if n < 1.0e-18 {
        return v2(0.0, 0.0);
    }
    v2(v.x / n, v.y / n)
}

fn require_wing_params(q: f64, theta: f64, who: &str) -> Result<(), Error> {
    if !(q >= 0.0 && q <= 1.0) || !q.is_finite() {
        return Err(Error::InvalidInput(format!("{who}: q must lie in [0, 1]")));
    }
    if !(theta > 0.0 && theta <= PI * 0.5) || !theta.is_finite() {
        return Err(Error::InvalidInput(format!(
            "{who}: theta must lie in (0, pi/2]"
        )));
    }
    Ok(())
}

fn require_unit_normal(nx: f64, ny: f64, who: &str) -> Result<(), Error> {
    let n2 = nx * nx + ny * ny;
    if !(n2 > 0.25 && n2 < 4.0) || !n2.is_finite() {
        return Err(Error::InvalidInput(format!(
            "{who}: normal must be a finite nonzero vector"
        )));
    }
    Ok(())
}

/// `(nx, ny) / |(nx, ny)|`.
fn normalized(nx: f64, ny: f64) -> (f64, f64) {
    let n = (nx * nx + ny * ny).sqrt();
    (nx / n, ny / n)
}

/// The unit-scale wing: offsets from the sample point (Eqs. 3.2-3.4).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
struct UnitWing {
    a: V2,
    d: V2,
    b: V2,
    c: V2,
    bp: V2,
    cp: V2,
    u: V2,
    up: V2,
}

fn unit_wing(alpha: V2, q: f64, theta: f64) -> UnitWing {
    let inward = v2(-alpha.x, -alpha.y);
    let u = rot(inward, theta);
    let up = rot(inward, -theta);
    let a = mul(q, alpha);
    let d = mul(-q, alpha);
    UnitWing {
        a,
        d,
        b: add(a, u),
        c: add(d, u),
        bp: add(a, up),
        cp: add(d, up),
        u,
        up,
    }
}

#[inline(always)]
fn consider_eps(best: &mut f64, eps: f64) {
    if eps >= 0.0 && eps < *best && eps.is_finite() {
        *best = eps;
    }
}

/// Vertex `x + eps v` on the edge `[y + eps e0, y + eps e1]`: the homothety
/// 2x2 solve, or vertex-vertex collinearity when it is ill-conditioned.
fn consider_vertex_edge(best: &mut f64, x: V2, v: V2, y: V2, e0: V2, e1: V2) {
    let d = sub(x, y);
    let w0 = sub(e0, v);
    let w1 = sub(e1, e0);
    let det = cross(w0, w1);
    let scale = (1.0 + norm(w0)) * (1.0 + norm(w1));
    if det.abs() > 1.0e-14 * scale {
        let eps = cross(d, w1) / det;
        let sig = cross(w0, d) / det;
        let tol = 1.0e-10 * cmax(1.0, eps.abs());
        if eps > 1.0e-15 && sig >= -tol && sig <= eps + tol {
            consider_eps(best, eps);
        }
        return;
    }
    let mut hit_vertex = |e: V2| {
        let w = sub(e, v);
        let w2 = norm2(w);
        if w2 < 1.0e-30 {
            if norm2(d) < 1.0e-28 {
                consider_eps(best, 0.0);
            }
            return;
        }
        let eps = dot(d, w) / w2;
        let err = sub(d, mul(eps, w));
        if eps > 1.0e-15 && norm2(err) <= 1.0e-20 * cmax(1.0, norm2(d)) {
            consider_eps(best, eps);
        }
    };
    hit_vertex(e0);
    hit_vertex(e1);
}

/// Whether `p` lies in the closed parallelogram `y + eps * quad` (slop `tol`).
fn vertex_in_parallelogram(p: V2, y: V2, verts: &[V2; 4], eps: f64, tol: f64) -> bool {
    if !(eps > 0.0) {
        return norm(sub(p, y)) <= tol;
    }
    let origin = add(y, mul(eps, verts[0]));
    let e1 = mul(eps, sub(verts[1], verts[0]));
    let e2 = mul(eps, sub(verts[3], verts[0]));
    let det = cross(e1, e2);
    if det.abs() < 1.0e-18 * eps * eps {
        // Degenerate to a segment: project onto the longest side.
        let a = add(y, mul(eps, verts[0]));
        let mut b = add(y, mul(eps, verts[1]));
        if norm2(sub(b, a)) < norm2(sub(add(y, mul(eps, verts[2])), a)) {
            b = add(y, mul(eps, verts[2]));
        }
        let ab = sub(b, a);
        let ab2 = norm2(ab);
        if ab2 < 1.0e-30 {
            return norm(sub(p, a)) <= tol;
        }
        let t = dot(sub(p, a), ab) / ab2;
        let proj = add(a, mul(t, ab));
        return t >= -tol && t <= 1.0 + tol && norm(sub(p, proj)) <= tol;
    }
    let rel = sub(p, origin);
    let s = cross(rel, e2) / det;
    let t = cross(e1, rel) / det;
    let slop = tol / cmax(eps, 1.0e-12);
    s >= -slop && s <= 1.0 + slop && t >= -slop && t <= 1.0 + slop
}

fn consider_vertex_against_quad(best: &mut f64, x: V2, v: V2, y: V2, quad: &[V2; 4]) {
    const EDGES: [[usize; 2]; 4] = [[0, 1], [1, 2], [2, 3], [3, 0]];
    for e in EDGES {
        let before = *best;
        consider_vertex_edge(best, x, v, y, quad[e[0]], quad[e[1]]);
        if *best < before {
            let p = add(x, mul(*best, v));
            // The header's numerical guard (1e-4 slop): a cheap filter for
            // clearly spurious 2x2 solutions.
            let tol = 1.0e-4 * cmax(1.0, *best);
            if !vertex_in_parallelogram(p, y, quad, *best, tol) {
                *best = before;
            }
        }
    }
}

fn pair_birth_general(wx: &UnitWing, x: V2, wy: &UnitWing, y: V2) -> f64 {
    let qxp = [[wx.a, wx.b, wx.c, wx.d], [wx.a, wx.bp, wx.cp, wx.d]];
    let qyp = [[wy.a, wy.b, wy.c, wy.d], [wy.a, wy.bp, wy.cp, wy.d]];
    let mut best = INF;
    for qx in &qxp {
        for vi in 0..4 {
            for qy in &qyp {
                consider_vertex_against_quad(&mut best, x, qx[vi], y, qy);
                consider_vertex_against_quad(&mut best, y, qy[vi], x, qx);
            }
        }
    }
    best
}

/// Eq. 3.10: the q = 0 wings are two rays; the birth is the least
/// `max(t, s)` over the forward ray pairs.
fn pair_birth_q0(wx: &UnitWing, x: V2, wy: &UnitWing, y: V2) -> f64 {
    let ux = [wx.u, wx.up];
    let uy = [wy.u, wy.up];
    let mut best = INF;
    let d = sub(y, x);
    for &u in &ux {
        for &v in &uy {
            let det = cross(u, v);
            if det.abs() > 1.0e-14 {
                let t = cross(d, v) / det;
                let s = cross(d, u) / det;
                if t >= -1.0e-12 && s >= -1.0e-12 {
                    consider_eps(&mut best, cmax(t, s));
                }
                continue;
            }
            // Parallel: +inf unless collinear and the rays cover the gap.
            if cross(d, u).abs() > 1.0e-12 * cmax(norm(d), 1.0) {
                continue;
            }
            let u2 = norm2(u);
            let v2_ = norm2(v);
            if u2 < 1.0e-30 || v2_ < 1.0e-30 {
                continue;
            }
            let t_y = dot(d, u) / u2;
            let s_x = dot(sub(x, y), v) / v2_;
            if dot(u, v) < 0.0 {
                if t_y > 1.0e-15 && s_x > 1.0e-15 {
                    consider_eps(&mut best, 0.5 * t_y);
                }
            } else {
                if t_y > 1.0e-15 {
                    consider_eps(&mut best, t_y);
                }
                if s_x > 1.0e-15 {
                    consider_eps(&mut best, s_x);
                }
            }
        }
    }
    best
}

/// A vertex as `detail_wing::pair_birth` sees it: its normal normalised
/// once more (the resolved normals already are; the header normalises them
/// again on every pair) and its unit wing. Both are functions of the vertex,
/// q and theta alone, so computing them once per vertex instead of once per
/// pair (as the header does: two normalisations and eight `sin`/`cos` a
/// pair) gives the same bits.
#[derive(Clone, Copy, Debug)]
struct PairVertex {
    x: V2,
    wing: UnitWing,
}

fn pair_vertex(f: &NormalFit, q: f64, theta: f64) -> PairVertex {
    let (nx, ny) = normalized(f.nx, f.ny);
    // The q = 0 formula builds its wings with q = 0.0 and reads only u and
    // u', which do not depend on q.
    let wq = if q <= 0.0 { 0.0 } else { q };
    PairVertex {
        x: v2(f.x, f.y),
        wing: unit_wing(v2(nx, ny), wq, theta),
    }
}

/// `detail_wing::pair_birth` on two prepared vertices: 0 for points closer
/// than 1e-14, then the q = 0 ray formula or the general solve.
fn pair_birth(a: &PairVertex, b: &PairVertex, q: f64) -> f64 {
    let dist = norm(sub(a.x, b.x));
    if dist < 1.0e-14 {
        return 0.0;
    }
    if q <= 0.0 {
        return pair_birth_q0(&a.wing, a.x, &b.wing, b.x);
    }
    pair_birth_general(&a.wing, a.x, &b.wing, b.x)
}

/// `wing_pair_birth`: the eps at which the wings of `a` and `b` (unit
/// normals) first meet; infinite when they never do.
pub fn wing_pair_birth(a: &NormalFit, b: &NormalFit, q: f64, theta: f64) -> Result<f64, Error> {
    require_wing_params(q, theta, "wing_pair_birth")?;
    require_unit_normal(a.nx, a.ny, "wing_pair_birth")?;
    require_unit_normal(b.nx, b.ny, "wing_pair_birth")?;
    Ok(pair_birth(
        &pair_vertex(a, q, theta),
        &pair_vertex(b, q, theta),
        q,
    ))
}

// ---- normals ----------------------------------------------------------------

/// Kasa circle fit: `Some((centre, radius))`, `None` on a singular or
/// degenerate fit.
fn fit_circle(pts: &[V2]) -> Option<(V2, f64)> {
    let n = pts.len();
    if n < 3 {
        return None;
    }
    let nf = n as f64;
    let (mut mx, mut my) = (0.0, 0.0);
    for p in pts {
        mx += p.x;
        my += p.y;
    }
    mx /= nf;
    my /= nf;
    let (mut suu, mut suv, mut svv, mut suuu, mut svvv, mut suvv, mut svuu) =
        (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
    for p in pts {
        let u = p.x - mx;
        let v = p.y - my;
        let uu = u * u;
        let vv = v * v;
        suu += uu;
        svv += vv;
        suv += u * v;
        suuu += uu * u;
        svvv += vv * v;
        suvv += u * vv;
        svuu += v * uu;
    }
    let det = suu * svv - suv * suv;
    if det.abs() < 1.0e-18 * (1.0 + suu) * (1.0 + svv) {
        return None;
    }
    let rhs_u = 0.5 * (suuu + suvv);
    let rhs_v = 0.5 * (svvv + svuu);
    let uc = (svv * rhs_u - suv * rhs_v) / det;
    let vc = (suu * rhs_v - suv * rhs_u) / det;
    let centre = v2(mx + uc, my + vc);
    let radius = (uc * uc + vc * vc + (suu + svv) / nf).sqrt();
    if centre.x.is_finite() && centre.y.is_finite() && radius.is_finite() && radius > 1.0e-18 {
        Some((centre, radius))
    } else {
        None
    }
}

/// The 90-degree rotation of the PCA tangent at `p` that points away from
/// the neighbours' centroid.
fn pca_normal(p: V2, nbrs: &[V2]) -> V2 {
    let (mut cxx, mut cxy, mut cyy) = (0.0, 0.0, 0.0);
    let mut mean = v2(0.0, 0.0);
    for &q in nbrs {
        mean = add(mean, sub(q, p));
        let d = sub(q, p);
        cxx += d.x * d.x;
        cxy += d.x * d.y;
        cyy += d.y * d.y;
    }
    let n = nbrs.len() as f64;
    mean = mul(1.0 / cmax(n, 1.0), mean);
    let tr = cxx + cyy;
    let disc = cmax(0.0, (cxx - cyy) * (cxx - cyy) + 4.0 * cxy * cxy).sqrt();
    let l1 = 0.5 * (tr + disc);
    let mut tangent;
    if cxy.abs() > 1.0e-18 || (cxx - l1).abs() > 1.0e-18 {
        tangent = v2(l1 - cyy, cxy);
        if tangent.x.abs() + tangent.y.abs() < 1.0e-18 {
            tangent = v2(cxy, l1 - cxx);
        }
    } else {
        tangent = v2(1.0, 0.0);
    }
    tangent = unit_or_zero(tangent);
    if norm2(tangent) < 0.5 {
        tangent = v2(1.0, 0.0);
    }
    let n_ccw = v2(-tangent.y, tangent.x);
    let n_cw = v2(tangent.y, -tangent.x);
    if norm2(mean) < 1.0e-20 {
        return n_ccw;
    }
    if dot(n_ccw, mean) < 0.0 {
        n_ccw
    } else {
        n_cw
    }
}

/// `estimate_wing_normal_fits`: the osculating-circle fit on the k nearest
/// neighbours (the k smallest (squared distance, index) pairs, ascending),
/// with the PCA fallback. `points` is flat 2D.
pub fn estimate_normal_fits(points: &[f64], k: i32) -> Result<Vec<NormalFit>, Error> {
    if points.len() % 2 != 0 {
        return Err(Error::InvalidInput(
            "estimate_wing_normals: points length must be even (2D)".into(),
        ));
    }
    let n = points.len() / 2;
    if n == 0 {
        return Ok(Vec::new());
    }
    if k < 2 {
        return Err(Error::InvalidInput(
            "estimate_wing_normals: k must be >= 2 (need 3 points for a circle)".into(),
        ));
    }
    Ok(fit_valid_cloud(points, k))
}

// The public entry points have checked a nonempty 2D cloud and k >= 2.
fn fit_valid_cloud(points: &[f64], k: i32) -> Vec<NormalFit> {
    let n = points.len() / 2;
    let kk = (k as usize).min(n - 1);
    let pts: Vec<V2> =
        memory_phase::capacity_collect!(points.chunks_exact(2).map(|c| v2(c[0], c[1])));
    let mut out = memory_phase::capacity_vec!(n, (n) as u64);
    let mut dist: Vec<(f64, usize)> =
        memory_phase::capacity_vec!(n.saturating_sub(1), (n.saturating_sub(1)) as u64);
    let mut nbrs: Vec<V2> = memory_phase::capacity_vec!(kk + 1, (kk) as u64 + 1u64);
    // Squared distances are >= +0 and never NaN (finite coordinates), so
    // (distance, index) is a total order with unique keys: the k smallest,
    // ascending, are what std::partial_sort leaves in front.
    let by_key = |a: &(f64, usize), b: &(f64, usize)| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1));
    for (i, &p) in pts.iter().enumerate() {
        let mut fit = NormalFit::at(p.x, p.y);
        dist.clear();
        for (j, &pj) in pts.iter().enumerate() {
            if j != i {
                dist.push((norm2(sub(pj, p)), j));
            }
        }
        let use_k = kk.min(dist.len());
        if use_k == 0 {
            fit.nx = 1.0;
            fit.ny = 0.0;
            fit.source = source::ISOLATED;
            out.push(fit);
            continue;
        }
        if use_k < dist.len() {
            dist.select_nth_unstable_by(use_k, by_key);
        }
        dist[..use_k].sort_unstable_by(by_key);
        nbrs.clear();
        nbrs.push(p);
        let mut scale = 0.0;
        for &(d2, j) in &dist[..use_k] {
            nbrs.push(pts[j]);
            scale += cmax(d2, 0.0).sqrt();
        }
        scale = (scale / use_k as f64) + 1.0e-18;
        fit.neighborhood_scale = scale;

        let mut nrm = v2(0.0, 0.0);
        let mut used_circle = false;
        let fitted = if use_k >= 2 { fit_circle(&nbrs) } else { None };
        if let Some((centre, radius)) = fitted {
            fit.curvature_radius = radius;
            if radius <= CURVATURE_RADIUS_REL * scale {
                // Eq. 3.1: alpha = (x - O) / |x - O|.
                let alpha = sub(p, centre);
                let an = norm(alpha);
                if an > 1.0e-18 {
                    nrm = v2(alpha.x / an, alpha.y / an);
                    used_circle = true;
                }
            }
        }
        if !used_circle {
            nrm = pca_normal(p, &nbrs[1..]);
        }
        fit.nx = nrm.x;
        fit.ny = nrm.y;
        fit.source = if used_circle {
            source::OSCULATING
        } else {
            source::TANGENT
        };
        out.push(fit);
    }
    out
}

/// `resolve_wing_normals`: `normals_or_k` of length 1 is k (estimation),
/// of length `points.len()` the supplied normals; either way checked and
/// normalised.
pub fn resolve_normals(points: &[f64], normals_or_k: &[f64]) -> Result<Vec<NormalFit>, Error> {
    const WHO: &str = "resolve_wing_normals";
    if points.len() % 2 != 0 || points.is_empty() {
        return Err(Error::InvalidInput(format!(
            "{WHO}: points2d must be a non-empty flat 2D cloud"
        )));
    }
    if points.iter().any(|c| !c.is_finite()) {
        return Err(Error::InvalidInput(format!(
            "{WHO}: points2d coordinates must be finite"
        )));
    }
    if normals_or_k.len() == 1 {
        let kd = normals_or_k[0];
        if !(kd >= 2.0) || !kd.is_finite() || kd.floor() != kd {
            return Err(Error::InvalidInput(format!(
                "{WHO}: k must be an integer >= 2"
            )));
        }
        // static_cast<int>: k is below 2^31 through the API.
        let mut fits = fit_valid_cloud(points, kd as i32);
        for fit in &mut fits {
            require_unit_normal(fit.nx, fit.ny, WHO)?;
            (fit.nx, fit.ny) = normalized(fit.nx, fit.ny);
        }
        return Ok(fits);
    }
    if normals_or_k.len() != points.len() {
        return Err(Error::InvalidInput(format!(
            "{WHO}: normals must be length 1 (k) or 2n (supplied unit normals)"
        )));
    }
    let mut out = memory_phase::capacity_vec!(points.len() / 2, (points.len()) as u64 / 2u64);
    for (p, nrm) in points.chunks_exact(2).zip(normals_or_k.chunks_exact(2)) {
        require_unit_normal(nrm[0], nrm[1], WHO)?;
        let mut fit = NormalFit::at(p[0], p[1]);
        (fit.nx, fit.ny) = normalized(nrm[0], nrm[1]);
        out.push(fit);
    }
    Ok(out)
}

/// The checks `wing_pair_birth` makes on every pair: (q, theta), then both
/// normals. Every pair sees the same parameters and every vertex is in a
/// pair (n >= 2), and all the normal refusals have one text, so checking
/// them once up front refuses the same inputs with the same message.
fn check_pairs(fits: &[NormalFit], q: f64, theta: f64) -> Result<(), Error> {
    if fits.len() < 2 {
        return Ok(());
    }
    require_wing_params(q, theta, "wing_pair_birth")?;
    for f in fits {
        require_unit_normal(f.nx, f.ny, "wing_pair_birth")?;
    }
    Ok(())
}

/// Maximum wing scale ε, inclusive.
/// `wing_edge_births`: every pair `i < j` with a finite birth `<= max_eps`,
/// in that order.
pub fn edge_births(
    fits: &[NormalFit],
    q: f64,
    theta: f64,
    max_eps: f64,
) -> Result<Vec<(u32, u32, f64)>, Error> {
    check_pairs(fits, q, theta)?;
    let verts: Vec<PairVertex> =
        memory_phase::capacity_collect!(fits.iter().map(|f| pair_vertex(f, q, theta)));
    let n = verts.len();
    let mut edges = Vec::new();
    for i in 0..n {
        for j in i + 1..n {
            let b = pair_birth(&verts[i], &verts[j], q);
            if b.is_finite() && b <= max_eps {
                if edges.len() == edges.capacity() {
                    reserve_edges(&mut edges, 1, n)?;
                }
                edges.push((i as u32, j as u32, b));
            }
        }
    }
    Ok(edges)
}

/// Room for `additional` more edges (amortised expansion), or
/// [`Error::TooLarge`] when the memory is not there; an infallible `Vec`
/// would abort the module.
pub(crate) fn reserve_edges(
    edges: &mut Vec<(u32, u32, f64)>,
    additional: usize,
    n: usize,
) -> Result<(), Error> {
    memory_phase::capacity_try_reserve!(edges, additional, (additional) as u64, try_reserve)
        .map_err(|_| {
            Error::TooLarge(format!(
                "wing_complex: the pair births of {n} points do not fit in memory \
             ({} kept so far); set maxEpsilon or use fewer points",
                edges.len()
            ))
        })
}

/// The checks of the module's wing entry points (`buildWing` and
/// `computeWingGeometry`), in their order.
fn entry_checks(points: &[f64]) -> Result<usize, Error> {
    if points.len() % 2 != 0 {
        return Err(Error::InvalidInput(format!(
            "Wing complex is 2D only: points2d length must be even, got {}",
            points.len()
        )));
    }
    if points.iter().any(|c| !c.is_finite()) {
        return Err(Error::InvalidInput(
            "Wing complex: points2d coordinates must be finite".into(),
        ));
    }
    let num_points = points.len() / 2;
    if num_points < 2 {
        return Err(Error::InvalidInput(format!(
            "Need at least 2 points for wing complex, got {num_points}"
        )));
    }
    Ok(num_points)
}

/// The wing complex (`buildWing`): the vertices at 0, the edges at their
/// births up to `max_eps`, every clique up to `max_simplex_dim` at its
/// largest edge. `normals_or_k` as for [`resolve_normals`].
pub fn complex(
    points: &[f64],
    q: f64,
    theta: f64,
    normals_or_k: &[f64],
    max_simplex_dim: i32,
    max_eps: f64,
) -> Result<Complex, Error> {
    let n = entry_checks(points)?;
    if max_simplex_dim < 0 {
        return Err(Error::InvalidInput(format!(
            "max_simplex_dimension must be non-negative, got {max_simplex_dim}"
        )));
    }
    if !(max_eps > 0.0) {
        return Err(Error::InvalidInput("max_eps must be positive".into()));
    }
    let fits = resolve_normals(points, normals_or_k)?;
    let edges = if max_simplex_dim >= 1 {
        edge_births(&fits, q, theta, max_eps)?
    } else {
        // Only the checks can change the outcome.
        check_pairs(&fits, q, theta)?;
        Vec::new()
    };
    Complex::flag_from_edges(n, &edges, max_simplex_dim as usize)
}

/// The persistence of the wing complex in one call, as the npm package's
/// `wingPersistence(points, { q, theta, normals | k, maxEps, maxSimplexDim,
/// coeff })`: [`complex`], then [`Complex::persistence`] over
/// Z/`coeff_field`. Homology up to `max_simplex_dim`. An empty complex has
/// an empty diagram (the field is still checked).
///
/// The npm options: `q` and `theta` (required); `normals_or_k` is `[k]` or
/// the normals, as for [`resolve_normals`] (one of the two required);
/// `maxEpsilon` is `max_eps` (default `f64::INFINITY`); `maxSimplexDim` is
/// `max_simplex_dim` (default 3); `coeff` is `coeff_field` (default 2);
/// `minPersistence` (default 0) is [`crate::min_persistence::keeps_pair`]
/// applied to the pairs; `complex: true` is the two steps called apart.
///
/// # Errors
///
/// Those of [`complex`] (no prefix), then those of [`Complex::persistence`].
pub fn persistence(
    points: &[f64],
    q: f64,
    theta: f64,
    normals_or_k: &[f64],
    max_simplex_dim: i32,
    max_eps: f64,
    coeff_field: i32,
) -> Result<Vec<crate::Pair>, Error> {
    let mut c = complex(points, q, theta, normals_or_k, max_simplex_dim, max_eps)?;
    Ok(c.persistence(coeff_field)?.to_pairs())
}

/// Doubles per point of [`geometry`].
pub const GEOMETRY_STRIDE: usize = 19;

/// The wings for drawing (`computeWingGeometry`): per point x, y, nx, ny,
/// the [`source`] code, the curvature radius, the neighbourhood scale and
/// the unit-scale outline A, B, C, D, C', B' (12 numbers).
pub fn geometry(
    points: &[f64],
    q: f64,
    theta: f64,
    normals_or_k: &[f64],
) -> Result<Vec<f64>, Error> {
    entry_checks(points)?;
    require_wing_params(q, theta, "wing_geometry")?;
    let fits = resolve_normals(points, normals_or_k)?;
    let mut out = memory_phase::capacity_vec!(
        fits.len() * GEOMETRY_STRIDE,
        (fits.len()) as u64 * (GEOMETRY_STRIDE) as u64
    );
    for f in &fits {
        let w = unit_wing(v2(f.nx, f.ny), q, theta);
        out.extend_from_slice(&[
            f.x,
            f.y,
            f.nx,
            f.ny,
            f64::from(f.source),
            f.curvature_radius,
            f.neighborhood_scale,
        ]);
        for p in [w.a, w.b, w.c, w.d, w.cp, w.bp] {
            out.push(p.x);
            out.push(p.y);
        }
    }
    Ok(out)
}

/// Eq. 4.3, the circle closed form (an oracle of the tests).
pub fn circle_closed_form(r: f64, phi: f64, q: f64, theta: f64) -> f64 {
    let s = libm::sin(0.5 * phi);
    let den = q * s + libm::sin(theta + 0.5 * phi);
    if !(den.abs() > 1.0e-18) {
        return INF;
    }
    let eps = r * s / den;
    if eps > 0.0 {
        eps
    } else {
        INF
    }
}

/// The sine the builder uses (`libm::sin`, musl's), for the native
/// differential's oracle build.
pub fn libm_sin(x: f64) -> f64 {
    libm::sin(x)
}

/// The cosine the builder uses (`libm::cos`, musl's).
pub fn libm_cos(x: f64) -> f64 {
    libm::cos(x)
}

#[cfg(test)]
mod wing_contracts {
    use super::*;

    #[test]
    fn a_collapsed_parallelogram_is_a_closed_segment_or_point() {
        let o = v2(0., 0.);
        let x = v2(1., 0.);
        let end = v2(2., 0.);
        for quad in [[o, x, end, x], [o, end, end, o]] {
            for (p, inside) in [
                (o, true),
                (x, true),
                (end, true),
                (v2(-1., 0.), false),
                (v2(3., 0.), false),
                (v2(1., 0.01), false),
            ] {
                assert_eq!(vertex_in_parallelogram(p, o, &quad, 1., 0.), inside);
                assert_eq!(vertex_in_parallelogram(p, o, &quad, 0., 0.), p == o);
            }
        }
        for p in [o, x] {
            assert_eq!(vertex_in_parallelogram(p, o, &[o; 4], 2., 0.), p == o);
            let mut best = INF;
            consider_vertex_edge(&mut best, p, x, o, x, x);
            assert_eq!(best, if p == o { 0. } else { INF });
        }
        let still = UnitWing::default();
        let rays = UnitWing {
            u: x,
            up: x,
            ..still
        };
        for (a, b) in [(&rays, &still), (&still, &rays)] {
            assert_eq!(pair_birth_q0(a, o, b, x), INF);
        }
    }

    #[test]
    fn local_fit_thresholds_and_bad_normals() {
        let o = v2(0., 0.);
        assert_eq!(unit_or_zero(v2(0., 1e-20)), o);
        assert!(fit_circle(&[o, v2(0., 1.)]).is_none());
        // The unnormalized PCA vector has l1 norm above 1e-18 but
        // Euclidean norm below it. Choose the axis pointing away.
        assert_eq!(pca_normal(o, &[v2(4.3e-10, 2e-9)]), v2(0., -1.));
        assert!(estimate_normal_fits(&[], 2).unwrap().is_empty());
        assert!(estimate_normal_fits(&[1.], 2)
            .unwrap_err()
            .to_string()
            .contains("even"));
        assert!(estimate_normal_fits(&[0., 0.], 1)
            .unwrap_err()
            .to_string()
            .contains("k must"));
        assert!(resolve_normals(&[], &[2.]).is_err());
        assert!(resolve_normals(&[0., 1., 0.], &[2.]).is_err());
        let a = NormalFit {
            nx: 1.,
            ..NormalFit::at(0., 0.)
        };
        let b = NormalFit::at(1., 0.);
        assert!(check_pairs(&[b], -1., 0.).is_ok());
        assert_eq!(
            check_pairs(&[a, b], 0., 1.).unwrap_err(),
            wing_pair_birth(&a, &b, 0., 1.).unwrap_err()
        );
        assert!(wing_pair_birth(&b, &a, 0., 1.).is_err());
    }

    #[test]
    fn two_vertices_and_an_edge_have_one_finite_and_one_infinite_h0_class() {
        let run = |q, p| {
            persistence(
                &[-1., 0., 1., 0.],
                q,
                PI / 4.,
                &[-1., 0., 1., 0.],
                1,
                INF,
                p,
            )
        };
        assert!(run(-1., 2).is_err());
        assert!(run(0., 4).is_err());
        for p in [2, 5] {
            let mut intervals = run(0., p).unwrap();
            intervals.sort_by(|a, b| a.death.total_cmp(&b.death));
            assert_eq!(intervals.len(), 2);
            assert!(intervals.iter().all(|b| b.dim == 0 && b.birth == 0.));
            assert!((intervals[0].death - 2f64.sqrt()).abs() < 1e-14);
            assert_eq!(intervals[1].death, INF);
        }
        assert_eq!(circle_closed_form(1., 0., 0., 0.), INF);
        assert_eq!(circle_closed_form(1., 0., 1., PI / 2.), INF);
        assert_eq!(libm_sin(0.), 0.);
        assert_eq!(libm_cos(0.), 1.);
        assert!((libm_sin(PI / 4.) - 0.5f64.sqrt()).abs() < 1e-15);
        assert!((libm_cos(PI / 4.) - 0.5f64.sqrt()).abs() < 1e-15);
    }
}
