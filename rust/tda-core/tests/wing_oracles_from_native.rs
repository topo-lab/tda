//! The independent oracles of the native wing suite
//! (`archive/cpp:test/native/test_wing.cpp`, base 9bbbef70, until
//! 2026-10-16), ported test for test onto the shipped Rust builder
//! (`tda_core::wing`), so that they outlive the C++.
//!
//! Weng and Zhao's wing complexes have no reference implementation, so the
//! oracles are independent of the builder's 2x2 birth solver:
//!
//! 1. the circle closed form (Eq. 4.3 re-derived, alpha := theta);
//! 2. Theorems 1-2: 16 two-point sign cases at q = 0 (with the paper's T2.1
//!    erratum, see that test);
//! 3. a brute-force convex-polygon intersection on an eps-bisection ladder
//!    (each wing = 2 parallelograms = 4 convex pair checks);
//! 4. Fig. 13's H1 births through the flag filtration.
//!
//! The C++ checked the C++ builder
//! (`archive/cpp:test/native/wing_complex.hpp`); the recorded fixtures
//! (`test/fixtures/wing_rust/*`, `wing_fixtures.rs`, `wing_differential.rs`)
//! show the Rust builder gives the C++'s bits on their inputs. These tests
//! check the Rust builder against the oracles directly, on the native suite's
//! own inputs. Only the entry points changed: the C++'s `WingVertex` is a
//! [`NormalFit`], `resolve_wing_vertices` is [`wing::resolve_normals`],
//! `wing_edge_births` is [`wing::edge_births`], `wing_complex` is
//! [`wing::complex`] (whose list is compared in the documented order), and
//! `wing_geometry` is [`wing::geometry`] (19 doubles a point; the one-point
//! case, which the Rust entry refuses, goes through [`wing::resolve_normals`]
//! as the C++ header's did). Inputs use the `libm` crate's sin and cos; every
//! comparison is the C++'s tolerance or exact.
//!
//! The C and C++ named here (`archive/cpp:test/native/…`,
//! `archive/cpp:benchmarks/…/*.cpp`, `archive/cpp:rust/tda-core-c`) left main
//! on 2026-10-16 and are on the branch `archive/cpp` (tag
//! `archive/cpp-2026-10-16`); main keeps the fixtures recorded from them,
//! which this file checks.

#![allow(
    clippy::needless_range_loop,
    clippy::neg_cmp_op_on_partial_ord,
    clippy::manual_range_contains
)]

use core::f64::consts::PI;

use tda_core::complex::Complex;
use tda_core::wing::{self, source, NormalFit, GEOMETRY_STRIDE};

const INF: f64 = f64::INFINITY;
const TOL: f64 = 1e-9;

#[track_caller]
fn close(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol, "{a:.17e} vs {b:.17e} (tol {tol:e})");
}

#[derive(Clone, Copy, Debug)]
struct V2 {
    x: f64,
    y: f64,
}

const fn v2(x: f64, y: f64) -> V2 {
    V2 { x, y }
}
fn add(a: V2, b: V2) -> V2 {
    v2(a.x + b.x, a.y + b.y)
}
fn sub(a: V2, b: V2) -> V2 {
    v2(a.x - b.x, a.y - b.y)
}
fn mul(s: f64, a: V2) -> V2 {
    v2(s * a.x, s * a.y)
}
fn vdot(a: V2, b: V2) -> f64 {
    a.x * b.x + a.y * b.y
}
fn vcross(a: V2, b: V2) -> f64 {
    a.x * b.y - a.y * b.x
}
fn vnorm(a: V2) -> f64 {
    vdot(a, a).sqrt()
}
fn vunit(a: V2) -> V2 {
    let n = vnorm(a);
    if n > 0.0 {
        mul(1.0 / n, a)
    } else {
        v2(0.0, 0.0)
    }
}
fn vrot(v: V2, ang: f64) -> V2 {
    let (c, s) = (libm::cos(ang), libm::sin(ang));
    v2(v.x * c - v.y * s, v.x * s + v.y * c)
}

/// The C++'s `wv(x, y, nx, ny)`: a vertex with a supplied normal (taken as
/// given, as the C++ `WingVertex` was).
fn wv(x: f64, y: f64, nx: f64, ny: f64) -> NormalFit {
    NormalFit {
        x,
        y,
        nx,
        ny,
        source: source::SUPPLIED,
        curvature_radius: INF,
        neighborhood_scale: INF,
    }
}

fn circle_points(n: usize, r: f64) -> Vec<f64> {
    let mut p = Vec::with_capacity(2 * n);
    for i in 0..n {
        let a = 2.0 * PI * i as f64 / n as f64;
        p.push(r * libm::cos(a));
        p.push(r * libm::sin(a));
    }
    p
}

fn circle_normals(n: usize) -> Vec<f64> {
    circle_points(n, 1.0)
}

fn birth(a: &NormalFit, b: &NormalFit, q: f64, theta: f64) -> f64 {
    wing::wing_pair_birth(a, b, q, theta).expect("wing_pair_birth")
}

fn closed(r: f64, phi: f64, q: f64, theta: f64) -> f64 {
    wing::circle_closed_form(r, phi, q, theta)
}

fn verts(points: &[f64], normals_or_k: &[f64]) -> Vec<NormalFit> {
    wing::resolve_normals(points, normals_or_k).expect("resolve_normals")
}

fn edges(fits: &[NormalFit], q: f64, theta: f64) -> Vec<(u32, u32, f64)> {
    wing::edge_births(fits, q, theta, INF).expect("edge_births")
}

/// The simplices of a complex in the documented order: (vertices, value).
fn simplices(mut c: Complex) -> Vec<(Vec<i32>, f64)> {
    c.prepare(true, false).unwrap();
    let (o, v) = (c.offsets(), c.vertices());
    (0..c.len())
        .map(|k| (v[o[k] as usize..o[k + 1] as usize].to_vec(), c.values()[k]))
        .collect()
}

fn complex(points: &[f64], q: f64, theta: f64, normals_or_k: &[f64], dim: i32) -> Complex {
    wing::complex(points, q, theta, normals_or_k, dim, INF).expect("wing::complex")
}

/// Bit-for-bit equality of two complexes: same order, vertices and value bits.
fn identical(a: Complex, b: Complex) -> bool {
    let (a, b) = (simplices(a), simplices(b));
    a.len() == b.len()
        && a.iter()
            .zip(&b)
            .all(|(x, y)| x.0 == y.0 && x.1.to_bits() == y.1.to_bits())
}

/// First H1 birth of a filtered graph: the first edge that closes a cycle.
fn h1_birth_from_edges(n: usize, edges: &[(u32, u32, f64)]) -> f64 {
    let mut sorted = edges.to_vec();
    // std::sort by birth; ties cannot change the first cycle's birth.
    sorted.sort_by(|a, b| a.2.total_cmp(&b.2));
    let mut parent: Vec<usize> = (0..n).collect();
    fn find(p: &mut [usize], x: usize) -> usize {
        if p[x] != x {
            p[x] = find(p, p[x]);
        }
        p[x]
    }
    for &(i, j, b) in &sorted {
        let a = find(&mut parent, i as usize);
        let c = find(&mut parent, j as usize);
        if a == c {
            return b;
        }
        parent[a] = c;
    }
    INF
}

// ---- independent oracle: convex-polygon SAT + segment intersection ---------
// Re-derives the wing vertices from Eqs. 3.2-3.4; does NOT use the 2x2 solver.

#[derive(Clone, Copy)]
struct Quad {
    v: [V2; 4],
    segment: bool, // q = 0, degenerate
}

fn project_min_max(q: &Quad, axis: V2) -> (f64, f64) {
    let mut mn = vdot(q.v[0], axis);
    let mut mx = mn;
    let n = if q.segment { 2 } else { 4 };
    for i in 1..n {
        let s = vdot(q.v[i], axis);
        mn = mn.min(s);
        mx = mx.max(s);
    }
    (mn, mx)
}

fn intervals_overlap(a0: f64, a1: f64, b0: f64, b1: f64, tol: f64) -> bool {
    a0 <= b1 + tol && b0 <= a1 + tol
}

fn segments_intersect(a: V2, b: V2, c: V2, d: V2, tol: f64) -> bool {
    let r = sub(b, a);
    let s = sub(d, c);
    let den = vcross(r, s);
    let ca = sub(c, a);
    if den.abs() < 1.0e-15 {
        if vcross(ca, r).abs() > tol * (1.0 + vnorm(r)) {
            return false;
        }
        let rr = vdot(r, r);
        if rr < 1.0e-30 {
            let ss = sub(d, c);
            let ss2 = vdot(ss, ss);
            if ss2 < 1.0e-30 {
                return vnorm(sub(a, c)) <= tol;
            }
            let t = vdot(sub(a, c), ss) / ss2;
            return t >= -1.0e-12 && t <= 1.0 + 1.0e-12 && vnorm(sub(a, add(c, mul(t, ss)))) <= tol;
        }
        let on = |p: V2| {
            let t = vdot(sub(p, a), r) / rr;
            t >= -1.0e-12 && t <= 1.0 + 1.0e-12
        };
        return on(c)
            || on(d)
            || (vdot(sub(c, a), r) >= 0.0 && vdot(sub(c, a), r) <= rr)
            || (vdot(sub(a, c), sub(d, c)) >= 0.0 && vdot(sub(b, c), sub(d, c)) >= 0.0);
    }
    let t = vcross(ca, s) / den;
    let u = vcross(ca, r) / den;
    t >= -1.0e-12 && t <= 1.0 + 1.0e-12 && u >= -1.0e-12 && u <= 1.0 + 1.0e-12
}

fn point_in_convex(p: V2, q: &Quad, tol: f64) -> bool {
    if q.segment {
        return segments_intersect(p, p, q.v[0], q.v[1], tol);
    }
    let (mut pos, mut neg) = (false, false);
    for i in 0..4 {
        let a = q.v[i];
        let b = q.v[(i + 1) % 4];
        let cr = vcross(sub(b, a), sub(p, a));
        if cr > tol {
            pos = true;
        }
        if cr < -tol {
            neg = true;
        }
    }
    !(pos && neg)
}

fn convex_quads_intersect(a: &Quad, b: &Quad, tol: f64) -> bool {
    if a.segment && b.segment {
        return segments_intersect(a.v[0], a.v[1], b.v[0], b.v[1], tol);
    }
    let axes_of = |q: &Quad| {
        let mut axes = Vec::new();
        let n = if q.segment { 1 } else { 4 };
        let m = if q.segment { 2 } else { 4 };
        for i in 0..n {
            let e = sub(q.v[(i + 1) % m], q.v[i]);
            let axis = v2(-e.y, e.x);
            let nn = vnorm(axis);
            if nn > 1.0e-18 {
                axes.push(mul(1.0 / nn, axis));
            }
        }
        axes
    };
    for axis in axes_of(a).into_iter().chain(axes_of(b)) {
        let (amn, amx) = project_min_max(a, axis);
        let (bmn, bmx) = project_min_max(b, axis);
        if !intervals_overlap(amn, amx, bmn, bmx, tol) {
            return false;
        }
    }
    if !a.segment && a.v.iter().any(|&p| point_in_convex(p, b, tol)) {
        return true;
    }
    if !b.segment && b.v.iter().any(|&p| point_in_convex(p, a, tol)) {
        return true;
    }
    // SAT overlap on all axes => the convex bodies intersect (boundary included).
    true
}

/// Wing parallelograms at scale eps, from Eqs. 3.2-3.4 independently of the
/// solver. AD = -2 q eps alpha; AB makes angle theta with AD toward either side.
fn wing_parallelograms(x: V2, alpha: V2, q: f64, theta: f64, eps: f64) -> [Quad; 2] {
    let alpha = vunit(alpha);
    let inward = v2(-alpha.x, -alpha.y);
    let u = vrot(inward, theta);
    let up = vrot(inward, -theta);
    let a = add(x, mul(q * eps, alpha));
    let d = sub(x, mul(q * eps, alpha));
    if q <= 1.0e-15 {
        return [
            Quad {
                v: [x, add(x, mul(eps, u)), x, x],
                segment: true,
            },
            Quad {
                v: [x, add(x, mul(eps, up)), x, x],
                segment: true,
            },
        ];
    }
    [
        Quad {
            v: [a, add(a, mul(eps, u)), add(d, mul(eps, u)), d],
            segment: false,
        },
        Quad {
            v: [a, add(a, mul(eps, up)), add(d, mul(eps, up)), d],
            segment: false,
        },
    ]
}

#[allow(clippy::too_many_arguments)]
fn wings_intersect(x: V2, ax: V2, y: V2, ay: V2, q: f64, theta: f64, eps: f64, tol: f64) -> bool {
    let wx = wing_parallelograms(x, ax, q, theta, eps);
    let wy = wing_parallelograms(y, ay, q, theta, eps);
    wx.iter()
        .any(|p| wy.iter().any(|r| convex_quads_intersect(p, r, tol)))
}

fn oracle_birth(x: V2, ax: V2, y: V2, ay: V2, q: f64, theta: f64) -> f64 {
    let dist = vnorm(sub(y, x));
    if dist < 1.0e-14 {
        return 0.0;
    }
    let mut hi = (8.0 * dist).max(1.0);
    let tol = 1.0e-12;
    let mut hit = false;
    for _ in 0..8 {
        if wings_intersect(x, ax, y, ay, q, theta, hi, tol) {
            hit = true;
            break;
        }
        hi *= 2.0;
    }
    if !hit {
        return INF;
    }
    let mut lo = 0.0;
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        if wings_intersect(x, ax, y, ay, q, theta, mid, tol) {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    hi
}

fn pos(f: &NormalFit) -> V2 {
    v2(f.x, f.y)
}
fn nrm(f: &NormalFit) -> V2 {
    v2(f.nx, f.ny)
}

// ---- closed form (Eq. 4.3, alpha := theta) ---------------------------------

#[test]
fn circle_closed_form_q0_theta_pi2_is_tangent_intersection() {
    // q = 0, theta = pi/2: eps = r tan(phi / 2), Eq. 3.9 on a circle.
    let r = 2.0;
    let phi = PI / 3.0;
    close(
        closed(r, phi, 0.0, PI / 2.0),
        r * libm::tan(0.5 * phi),
        1e-12,
    );
}

#[test]
fn circle_analytic_births_match_closed_form() {
    let n = 8;
    let r = 1.0;
    let pts = circle_points(n, r);
    let nrm = circle_normals(n);
    for q in [0.0, 0.2, 1.0 / 3.0] {
        for theta in [PI / 6.0, 19.0 * PI / 40.0, PI / 2.0] {
            let v = verts(&pts, &nrm);
            for k in 1..=n / 2 {
                let phi = 2.0 * PI * k as f64 / n as f64;
                let c = closed(r, phi, q, theta);
                let analytic = birth(&v[0], &v[k], q, theta);
                // Opposite points, q = 0, theta = pi/2: parallel tangents, both
                // infinite (Eq. 4.3's denominator vanishes).
                if !analytic.is_finite() || !c.is_finite() || c > 1.0e8 {
                    assert!(analytic.is_infinite() || analytic > 1.0e8);
                    continue;
                }
                assert!(c > 0.0);
                close(analytic, c, 1e-8);
            }
        }
    }
}

#[test]
fn circle_uniform_adjacent_edges_equal() {
    let n = 12;
    let pts = circle_points(n, 1.0);
    let nrm = circle_normals(n);
    let e = edges(&verts(&pts, &nrm), 0.25, 19.0 * PI / 40.0);
    let expect = closed(1.0, 2.0 * PI / n as f64, 0.25, 19.0 * PI / 40.0);
    let mut adjacent = 0;
    for &(i, j, b) in &e {
        let d = (j - i).min(n as u32 - (j - i));
        if d == 1 {
            close(b, expect, 1e-8);
            adjacent += 1;
        }
    }
    assert_eq!(adjacent, n);
}

// ---- degenerate handling ----------------------------------------------------

#[test]
fn coincident_points_birth_zero() {
    let a = wv(1.0, 2.0, 0.0, 1.0);
    close(birth(&a, &a, 0.3, PI / 4.0), 0.0, 1e-15);
}

#[test]
fn theta_pi2_rectangle_on_circle_matches_closed_form() {
    let x = wv(1.0, 0.0, 1.0, 0.0);
    let y = wv(0.0, 1.0, 0.0, 1.0); // phi = pi/2 on the unit circle
    let q = 0.3;
    close(
        birth(&x, &y, q, PI / 2.0),
        closed(1.0, PI / 2.0, q, PI / 2.0),
        1e-8,
    );
}

#[test]
fn parallel_wing_rays_collinear_vs_disjoint() {
    // Shared tangent: both normals vertical, the points on that tangent. At
    // theta = pi/2 the q = 0 wings are the tangent line; they meet at |xy|/2.
    let a = wv(0.0, 0.0, 0.0, 1.0);
    let b = wv(2.0, 0.0, 0.0, 1.0);
    close(birth(&a, &b, 0.0, PI / 2.0), 1.0, 1e-9);
    // Parallel distinct tangents: same normal, separated along the normal.
    // q = 0, theta = pi/2 wings are parallel lines and never meet.
    let c = wv(0.0, 0.0, 1.0, 0.0);
    let d = wv(3.0, 0.0, 1.0, 0.0);
    assert!(birth(&c, &d, 0.0, PI / 2.0).is_infinite());
}

#[test]
fn rejects_bad_parameters() {
    let a = wv(0.0, 0.0, 1.0, 0.0);
    let b = wv(1.0, 0.0, 1.0, 0.0);
    assert!(wing::wing_pair_birth(&a, &b, -0.1, PI / 4.0).is_err());
    assert!(wing::wing_pair_birth(&a, &b, 1.1, PI / 4.0).is_err());
    assert!(wing::wing_pair_birth(&a, &b, 0.2, 0.0).is_err());
    assert!(wing::wing_pair_birth(&a, &b, 0.2, PI).is_err());
    assert!(wing::wing_pair_birth(&wv(0.0, 0.0, 0.0, 0.0), &b, 0.2, PI / 4.0).is_err());
}

#[test]
fn rejects_non_finite_coordinates() {
    let nan = f64::NAN;
    let nrm = [1.0, 0.0, 1.0, 0.0];
    let refused = |p: &[f64]| wing::complex(p, 0.2, PI / 2.0, &nrm, 1, INF).is_err();
    assert!(refused(&[0.0, 0.0, nan, 0.0]));
    assert!(refused(&[0.0, 0.0, INF, 0.0]));
    assert!(refused(&[0.0, 0.0, 1.0, -INF]));
    assert!(wing::resolve_normals(&[nan, 0.0, 1.0, 0.0], &nrm).is_err());
}

// ---- Theorems 1-2: 16 sign cases at q = 0 -----------------------------------
//
// Paper erratum, T2.1 (case 1 of Theorem 2), recorded in the C++ test: in the
// paper's own box alpha_{x,y} < pi/2, phi_{x,y} in (0, alpha/2), theta in
// (0, phi), the wings never meet (eps_{0,theta} = +inf by Eq. 3.7, so the
// printed (3.12) is vacuous), the (5.1) chain has two of three inequalities
// backwards, and the sign of the line quantity is not constant over the box.
// Proposition 3 is unaffected. The unconditional invariant asserted is that
// the region birth (q = 0) is +inf throughout the sampled T2.1 box (phi <
// pi/6 at alpha = 0.7, where the tracked line-birth sign is opposite the
// printed inequality).

struct LineHit {
    t: f64,
    s: f64,
    ok: bool,
}

fn intersect_lines(x: V2, u: V2, y: V2, v: V2) -> LineHit {
    let d = sub(y, x);
    let den = vcross(u, v);
    if den.abs() < 1e-14 {
        return LineHit {
            t: INF,
            s: INF,
            ok: false,
        };
    }
    LineHit {
        t: vcross(d, v) / den,
        s: vcross(d, u) / den,
        ok: true,
    }
}

/// Eq. 3.10 as a line-line intersection: lock the (i, j) supporting-line pair
/// that realises z(pi/2) in the forward orthant, then evaluate the same pair
/// at theta (the continuous deformation the proofs in section 5 follow).
fn eq310_line_birth(a: &NormalFit, b: &NormalFit, theta: f64) -> f64 {
    let ax = vunit(nrm(a));
    let ay = vunit(nrm(b));
    let (x, y) = (pos(a), pos(b));
    let inx = v2(-ax.x, -ax.y);
    let iny = v2(-ay.x, -ay.y);
    let u0 = [vrot(inx, 0.5 * PI), vrot(inx, -0.5 * PI)];
    let w0 = [vrot(iny, 0.5 * PI), vrot(iny, -0.5 * PI)];
    let mut found = None;
    'outer: for i in 0..2 {
        for j in 0..2 {
            let h = intersect_lines(x, u0[i], y, w0[j]);
            if h.ok && h.t > 1e-12 && h.s > 1e-12 {
                found = Some((i, j));
                break 'outer;
            }
        }
    }
    let Some((ia, ja)) = found else {
        return INF;
    };
    let u = vrot(inx, if ia == 0 { theta } else { -theta });
    let w = vrot(iny, if ja == 0 { theta } else { -theta });
    let h = intersect_lines(x, u, y, w);
    if !h.ok {
        return INF;
    }
    h.t.abs().max(h.s.abs())
}

#[test]
fn theorems_1_and_2_sixteen_sign_cases() {
    // (name, want_less, alpha_lt, kind)
    let specs: [(&str, bool, bool, usize); 16] = [
        ("T1.1", true, true, 0),
        ("T1.2", true, true, 1),
        ("T1.3", true, true, 2),
        ("T1.4", true, true, 3),
        ("T1.5", true, true, 4),
        ("T1.6", true, false, 5),
        ("T1.7", true, false, 6),
        ("T1.8", true, false, 7),
        ("T2.1", false, true, 8),
        ("T2.2", false, true, 9),
        ("T2.3", false, true, 10),
        ("T2.4", false, true, 11),
        ("T2.5", false, true, 12),
        ("T2.6", false, false, 13),
        ("T2.7", false, false, 14),
        ("T2.8", false, false, 15),
    ];
    let phi_interval = |kind: usize, a: f64| -> (f64, f64) {
        match kind {
            0 => (0.5 * a, a),
            1 => (0.5 * PI, 0.5 * PI + a),
            2 => (PI, PI + 0.5 * a),
            3 => (PI + a, 1.5 * PI),
            4 => (1.5 * PI + a, 2.0 * PI),
            5 => (0.5 * a, 0.5 * PI),
            6 => (0.5 * PI, 0.5 * PI + a),
            7 => (0.5 * PI + a, PI + 0.5 * a),
            8 => (0.0, 0.5 * a),
            9 => (a, 0.5 * PI),
            10 => (0.5 * PI + a, PI),
            11 => (PI + 0.5 * a, PI + a),
            12 => (1.5 * PI, 1.5 * PI + a),
            13 => (a - 0.5 * PI, 0.5 * a),
            14 => (PI + 0.5 * a, 1.5 * PI),
            15 => (1.5 * PI, 1.5 * PI + a),
            _ => unreachable!(),
        }
    };
    let theta_cap = |kind: usize, phi: f64, a: f64| -> f64 {
        match kind {
            0 => phi - 0.5 * a,
            1 => a,
            2 => PI + 0.5 * a - phi,
            3 => 1.5 * PI - phi,
            4 => phi - 1.5 * PI - a,
            5 => phi - 0.5 * a,
            6 => a,
            7 => PI + 0.5 * a - phi,
            8 => phi,
            9 => phi - a,
            10 => PI - phi,
            11 => PI + a - phi,
            12 => 0.5 * PI - 0.5 * a,
            13 => 0.5 * PI + phi - a,
            14 => 1.5 * PI - phi,
            15 => 0.5 * PI - 0.5 * a,
            _ => 0.0,
        }
    };
    let (a_lt, a_gt) = (0.7, 2.2);
    let mut passed = 0;
    for &(name, want_less, alpha_lt, kind) in &specs {
        let a = if alpha_lt { a_lt } else { a_gt };
        let (lo, hi) = phi_interval(kind, a);
        assert!(hi > lo + 1e-4, "{name}");
        let x = wv(0.0, 0.0, 1.0, 0.0);
        let mut ok = false;
        if kind != 8 {
            'search: for frac in [0.25, 0.4, 0.5, 0.6, 0.75] {
                let phi = lo + frac * (hi - lo);
                let tmax = theta_cap(kind, phi, a);
                if !(tmax > 1e-3) {
                    continue;
                }
                for tfrac in [0.2, 0.35, 0.5, 0.7] {
                    let theta = (tfrac * tmax).min(0.45 * (0.5 * PI));
                    if !(theta > 0.02 && theta <= 0.5 * PI) {
                        continue;
                    }
                    for asig in [1.0, -1.0] {
                        let y = wv(
                            libm::cos(phi),
                            libm::sin(phi),
                            libm::cos(asig * a),
                            libm::sin(asig * a),
                        );
                        let e_theta = eq310_line_birth(&x, &y, theta);
                        let e_pi2 = eq310_line_birth(&x, &y, PI / 2.0);
                        if !e_theta.is_finite() || !e_pi2.is_finite() {
                            continue;
                        }
                        if if want_less {
                            e_theta < e_pi2 - 1e-8
                        } else {
                            e_theta > e_pi2 + 1e-8
                        } {
                            ok = true;
                            break 'search;
                        }
                    }
                }
            }
        } else {
            // T2.1 erratum: the region birth is +inf over the sampled box, and
            // the tracked line-birth sign is opposite the printed inequality.
            let mut samples = 0;
            for frac in [0.25, 0.4, 0.5, 0.6, 0.75] {
                let phi = lo + frac * (hi - lo);
                let tmax = theta_cap(kind, phi, a);
                if !(tmax > 1e-3) {
                    continue;
                }
                for tfrac in [0.2, 0.35, 0.5, 0.7] {
                    let theta = (tfrac * tmax).min(0.45 * (0.5 * PI));
                    if !(theta > 0.02 && theta <= 0.5 * PI) {
                        continue;
                    }
                    for asig in [1.0, -1.0] {
                        let y = wv(
                            libm::cos(phi),
                            libm::sin(phi),
                            libm::cos(asig * a),
                            libm::sin(asig * a),
                        );
                        assert!(birth(&x, &y, 0.0, theta).is_infinite(), "{name}");
                        let e_theta = eq310_line_birth(&x, &y, theta);
                        let e_pi2 = eq310_line_birth(&x, &y, PI / 2.0);
                        assert!(phi > 0.0 && phi < 0.5 * a);
                        assert!(phi < PI / 6.0);
                        assert!(a < 0.5 * PI);
                        if !e_theta.is_finite() || !e_pi2.is_finite() {
                            continue;
                        }
                        assert!(e_theta < e_pi2 - 1e-8, "{name}");
                        samples += 1;
                    }
                }
            }
            ok = samples > 0;
        }
        assert!(ok, "{name}");
        passed += 1;
    }
    assert_eq!(passed, 16);
}

// ---- independent polygon-intersection oracle --------------------------------

#[test]
fn oracle_agrees_with_analytic_on_circle_pairs() {
    let n = 7;
    let pts = circle_points(n, 1.25);
    let nrm_ = circle_normals(n);
    let v = verts(&pts, &nrm_);
    let mut compared = 0;
    for q in [0.0, 0.25, 0.8] {
        for theta in [0.4, 1.0, PI / 2.0] {
            for i in 0..n {
                for j in i + 1..n {
                    let (a, b) = (&v[i], &v[j]);
                    let analytic = birth(a, b, q, theta);
                    let brute = oracle_birth(pos(a), nrm(a), pos(b), nrm(b), q, theta);
                    compared += 1;
                    if analytic.is_infinite() && brute.is_infinite() {
                        continue;
                    }
                    close(analytic, brute, TOL);
                }
            }
        }
    }
    assert!(compared >= 3 * 3 * n * (n - 1) / 2);
}

#[test]
fn oracle_agrees_on_generic_two_point_cloud() {
    let cases = [
        (
            wv(0.0, 0.0, 0.0, 1.0),
            wv(1.2, 0.3, 0.2, 0.9797958971132712),
            0.0,
            0.6,
        ),
        (
            wv(0.0, 0.0, 0.0, 1.0),
            wv(1.2, 0.3, 0.2, 0.9797958971132712),
            0.4,
            0.9,
        ),
        (
            wv(-1.0, 0.5, 1.0, 0.0),
            wv(1.0, -0.4, 0.0, 1.0),
            0.15,
            PI / 2.0,
        ),
        (wv(0.0, 0.0, 0.6, 0.8), wv(0.5, 1.1, -0.8, 0.6), 1.0, 0.3),
    ];
    for (a, b, q, theta) in cases {
        let analytic = birth(&a, &b, q, theta);
        let brute = oracle_birth(pos(&a), nrm(&a), pos(&b), nrm(&b), q, theta);
        close(analytic, brute, TOL);
    }
}

#[test]
fn oracle_touching_at_analytic_eps_separated_just_before() {
    let a = wv(1.0, 0.0, 1.0, 0.0);
    let b = wv(
        libm::cos(0.7),
        libm::sin(0.7),
        libm::cos(0.7),
        libm::sin(0.7),
    );
    let q = 1.0 / 3.0;
    let theta = 19.0 * PI / 40.0;
    let eps = birth(&a, &b, q, theta);
    assert!(eps.is_finite() && eps > 1e-6);
    assert!(!wings_intersect(
        pos(&a),
        nrm(&a),
        pos(&b),
        nrm(&b),
        q,
        theta,
        eps * 0.999,
        1e-15
    ));
    assert!(wings_intersect(
        pos(&a),
        nrm(&a),
        pos(&b),
        nrm(&b),
        q,
        theta,
        eps * 1.001,
        1e-12
    ));
}

// ---- Fig. 13: H1 birth through the flag filtration --------------------------

#[test]
fn fig13_h1_births_unit_circle() {
    // Figure 13: unit circle, n = 10, q = 1/3, exact radial normals. H1 is born
    // when the last adjacent edge appears, the closed-form adjacent birth. The
    // barcode axis is 2 eps: 2 eps(19 pi/40) = 0.5747 vs printed 0.575, 2
    // eps(pi/2) = 0.5863 vs printed 0.587.
    let n = 10;
    let r = 1.0;
    let q = 1.0 / 3.0;
    let pts = circle_points(n, r);
    let nrm_ = circle_normals(n);
    let (tilt, rect) = (19.0 * PI / 40.0, PI / 2.0);
    let v = verts(&pts, &nrm_);
    let h1_tilt = h1_birth_from_edges(n, &edges(&v, q, tilt));
    let h1_rect = h1_birth_from_edges(n, &edges(&v, q, rect));
    close(h1_tilt, closed(r, 2.0 * PI / n as f64, q, tilt), 1e-8);
    close(h1_rect, closed(r, 2.0 * PI / n as f64, q, rect), 1e-8);
    assert!(h1_tilt < h1_rect);
    close(2.0 * h1_tilt, 0.575, 1e-3);
    close(2.0 * h1_rect, 0.587, 1e-3);

    let s = simplices(complex(&pts, q, tilt, &nrm_, 2));
    let edges_ = s.iter().filter(|x| x.0.len() == 2).count();
    let tris = s.iter().filter(|x| x.0.len() == 3).count();
    assert_eq!(edges_, n * (n - 1) / 2);
    assert!(tris > 0);
}

#[test]
fn flag_filtration_is_max_of_edges() {
    let pts = circle_points(6, 1.0);
    let nrm_ = circle_normals(6);
    let s = simplices(complex(&pts, 0.2, PI / 3.0, &nrm_, 2));
    let mut b = [[INF; 6]; 6];
    for (v, f) in &s {
        if v.len() == 2 {
            b[v[0] as usize][v[1] as usize] = *f;
            b[v[1] as usize][v[0] as usize] = *f;
        }
    }
    let mut tris = 0;
    for (v, f) in &s {
        if v.len() != 3 {
            continue;
        }
        let (x, y, z) = (v[0] as usize, v[1] as usize, v[2] as usize);
        close(*f, b[x][y].max(b[x][z]).max(b[y][z]), 1e-12);
        tris += 1;
    }
    assert!(tris > 0);
}

#[test]
fn max_simplex_dimension_zero_is_vertices_only() {
    let pts = circle_points(4, 1.0);
    let s = simplices(complex(&pts, 0.2, PI / 2.0, &circle_normals(4), 0));
    assert_eq!(s.len(), 4);
    assert!(s.iter().all(|x| x.0.len() == 1));
}

#[test]
fn max_eps_prunes_long_edges() {
    let pts = circle_points(6, 1.0);
    let adj = closed(1.0, 2.0 * PI / 6.0, 0.0, PI / 2.0);
    let c = wing::complex(&pts, 0.0, PI / 2.0, &circle_normals(6), 1, adj * 1.01).unwrap();
    let edges_ = simplices(c).iter().filter(|x| x.0.len() == 2).count();
    assert_eq!(edges_, 6); // only the cycle
}

// ---- normal estimation ------------------------------------------------------

fn flat_normals(fits: &[NormalFit]) -> Vec<f64> {
    fits.iter().flat_map(|f| [f.nx, f.ny]).collect()
}

#[test]
fn estimated_normals_on_a_circle_are_radial() {
    let n = 24;
    let pts = circle_points(n, 1.5);
    let fits = wing::estimate_normal_fits(&pts, 4).unwrap();
    let (mut outward, mut inward) = (0, 0);
    for i in 0..n {
        let (x, y) = (pts[2 * i], pts[2 * i + 1]);
        let (nx, ny) = (fits[i].nx, fits[i].ny);
        close(nx * nx + ny * ny, 1.0, 1e-9);
        let radial = (x * nx + y * ny) / (x * x + y * y).sqrt();
        assert!(radial.abs() > 0.95);
        if radial > 0.0 {
            outward += 1;
        } else {
            inward += 1;
        }
    }
    assert!(outward == n || inward == n);
}

#[test]
fn estimated_normals_break_distance_ties_by_lowest_index() {
    // The 3 x 3 grid, point i * 3 + j at (i, j); k = 2. The centre (4) has four
    // neighbours at distance 1 and point 5 three: the k nearest are the k
    // smallest (squared distance, index) pairs, so both normals are
    // (1, 1) / sqrt 2 and both radii sqrt(1/2).
    let mut pts = Vec::new();
    for i in 0..3 {
        for j in 0..3 {
            pts.extend_from_slice(&[f64::from(i), f64::from(j)]);
        }
    }
    let fits = wing::estimate_normal_fits(&pts, 2).unwrap();
    let h = 0.5f64.sqrt();
    for i in [4usize, 5] {
        assert_eq!(fits[i].source, source::OSCULATING);
        close(fits[i].nx, h, 1e-15);
        close(fits[i].ny, h, 1e-15);
        close(fits[i].curvature_radius, h, 1e-15);
    }
}

#[test]
fn estimated_normals_k_at_least_n_minus_1_is_full_neighborhood() {
    // k >= n - 1: every other point is a neighbour. n = 3, k = 8.
    let pts = [0.0, 0.0, 1.0, 0.0, 0.0, 1.0];
    let nrm8 = flat_normals(&wing::estimate_normal_fits(&pts, 8).unwrap());
    assert_eq!(nrm8.len(), 6);
    for i in 0..3 {
        close(
            nrm8[2 * i] * nrm8[2 * i] + nrm8[2 * i + 1] * nrm8[2 * i + 1],
            1.0,
            1e-9,
        );
    }
    let nrm2 = flat_normals(&wing::estimate_normal_fits(&pts, 2).unwrap());
    assert_eq!(nrm2.len(), 6);
    for i in 0..6 {
        close(nrm8[i], nrm2[i], 1e-12);
    }
}

#[test]
fn estimated_normals_pca_fallback_on_a_line() {
    // Zero curvature: no circle; the PCA tangent along the line, normal +-e_y.
    let pts: Vec<f64> = (0..10).flat_map(|i| [f64::from(i), 0.0]).collect();
    let fits = wing::estimate_normal_fits(&pts, 4).unwrap();
    for f in &fits[1..9] {
        close(f.nx * f.nx + f.ny * f.ny, 1.0, 1e-9);
        close(f.ny.abs(), 1.0, 1e-6);
    }
}

#[test]
fn wing_complex_accepts_k_as_normals_or_k() {
    let pts = circle_points(10, 1.0);
    let s = simplices(complex(&pts, 0.2, PI / 3.0, &[4.0], 1));
    assert_eq!(s.iter().filter(|x| x.0.len() == 1).count(), 10);
    assert_eq!(s.iter().filter(|x| x.0.len() == 2).count(), 10 * 9 / 2);
}

// ---- renderer readback (wing::geometry) -------------------------------------
// The normals the geometry returns are the builder's own, so passing them back
// in as supplied normals rebuilds the k-mode complex bit for bit.

/// One point's record of [`wing::geometry`].
struct Geo<'a>(&'a [f64]);
impl Geo<'_> {
    fn x(&self) -> f64 {
        self.0[0]
    }
    fn y(&self) -> f64 {
        self.0[1]
    }
    fn nx(&self) -> f64 {
        self.0[2]
    }
    fn ny(&self) -> f64 {
        self.0[3]
    }
    fn source(&self) -> u8 {
        self.0[4] as u8
    }
    fn curvature_radius(&self) -> f64 {
        self.0[5]
    }
    fn neighborhood_scale(&self) -> f64 {
        self.0[6]
    }
    fn outline(&self, v: usize) -> [f64; 2] {
        [self.0[7 + 2 * v], self.0[8 + 2 * v]]
    }
}

fn geometry(points: &[f64], q: f64, theta: f64, normals_or_k: &[f64]) -> Vec<f64> {
    wing::geometry(points, q, theta, normals_or_k).expect("wing::geometry")
}

fn records(g: &[f64]) -> Vec<Geo<'_>> {
    g.chunks_exact(GEOMETRY_STRIDE).map(Geo).collect()
}

fn geometry_normals(g: &[f64]) -> Vec<f64> {
    records(g).iter().flat_map(|r| [r.nx(), r.ny()]).collect()
}

/// The C++'s deterministic jitter (a 32-bit LCG), so the noisy cloud is the
/// native suite's.
fn lcg_unit(state: &mut u32) -> f64 {
    *state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
    f64::from(*state >> 8) / 16_777_216.0 - 0.5
}

fn noisy_circle(n: usize, r: f64, jitter: f64, seed: u32) -> Vec<f64> {
    let mut pts = Vec::with_capacity(2 * n);
    let mut state = seed;
    for i in 0..n {
        let a = 2.0 * PI * i as f64 / n as f64;
        // The C++ evaluated the two pushes in order: x's jitter first.
        let jx = lcg_unit(&mut state);
        pts.push((r + jitter * jx) * libm::cos(a));
        let jy = lcg_unit(&mut state);
        pts.push((r + jitter * jy) * libm::sin(a));
    }
    pts
}

fn dogbone(per_lobe: usize) -> Vec<f64> {
    let mut pts = Vec::new();
    for lobe in 0..2 {
        let cx = if lobe == 0 { -1.1 } else { 1.1 };
        for i in 0..per_lobe {
            let a = 2.0 * PI * i as f64 / per_lobe as f64;
            pts.push(cx + 0.8 * libm::cos(a));
            pts.push(0.75 * libm::sin(a));
        }
    }
    for i in 0..5 {
        let t = -0.4 + 0.2 * f64::from(i);
        pts.extend_from_slice(&[t, 0.12, t, -0.12]);
    }
    pts
}

#[test]
fn wing_geometry_normals_rebuild_the_k_mode_complex_bit_for_bit() {
    let line: Vec<f64> = (0..9).flat_map(|i| [f64::from(i) * 0.4, 0.0]).collect();
    let clouds = [
        ("circle", circle_points(12, 1.0)),
        ("noisy_circle", noisy_circle(40, 1.0, 0.18, 42)),
        ("dogbone", dogbone(14)),
        ("line", line),
    ];
    let mut checked = 0;
    let mut edges_seen = 0;
    for (name, pts) in &clouds {
        for k in [3.0, 6.0] {
            let flat = geometry_normals(&geometry(pts, 0.25, PI / 3.0, &[k]));
            assert_eq!(flat.len(), pts.len());
            for q in [0.0, 0.25, 1.0 / 3.0] {
                for theta in [PI / 6.0, 19.0 * PI / 40.0, PI / 2.0] {
                    let from_k = complex(pts, q, theta, &[k], 2);
                    let n_k = from_k.len();
                    let from_readback = complex(pts, q, theta, &flat, 2);
                    let dims: usize = {
                        let mut c = complex(pts, q, theta, &[k], 2);
                        c.prepare(false, false).unwrap();
                        c.dims().iter().filter(|&&d| d >= 1).count()
                    };
                    assert!(
                        identical(from_k, from_readback),
                        "{name} k {k} q {q} theta {theta}"
                    );
                    assert!(n_k >= pts.len() / 2); // vertices at least
                    edges_seen += dims;
                    checked += 1;
                }
            }
        }
    }
    assert_eq!(checked, 4 * 2 * 3 * 3);
    assert!(edges_seen > 0); // an all-vertices agreement would prove nothing
}

#[test]
fn wing_geometry_returns_unit_normals_one_record_per_point() {
    let pts = noisy_circle(30, 1.0, 0.15, 7);
    let g = geometry(&pts, 0.3, PI / 3.0, &[5.0]);
    let r = records(&g);
    assert_eq!(r.len(), pts.len() / 2);
    for (i, w) in r.iter().enumerate() {
        assert_eq!(w.x().to_bits(), pts[2 * i].to_bits());
        assert_eq!(w.y().to_bits(), pts[2 * i + 1].to_bits());
        // Unit to within double rounding, not to a loose tolerance.
        close(w.nx() * w.nx() + w.ny() * w.ny(), 1.0, 4e-16);
        assert!(w.source() == source::OSCULATING || w.source() == source::TANGENT);
    }
    assert_eq!(geometry_normals(&g).len(), pts.len());
}

#[test]
fn wing_geometry_supplied_normals_come_back_normalised() {
    let n = 6;
    let pts = circle_points(n, 1.0);
    let scaled: Vec<f64> = circle_normals(n).iter().map(|c| c * 1.5).collect();
    let g = geometry(&pts, 0.2, PI / 3.0, &scaled);
    let r = records(&g);
    assert_eq!(r.len(), n);
    let exact = circle_normals(n);
    for (i, w) in r.iter().enumerate() {
        assert_eq!(w.source(), source::SUPPLIED);
        assert!(w.curvature_radius().is_infinite());
        assert!(w.neighborhood_scale().is_infinite());
        close(w.nx(), exact[2 * i], 1e-15);
        close(w.ny(), exact[2 * i + 1], 1e-15);
    }
    // The reported normals rebuild the supplied-normal complex bit for bit.
    assert!(identical(
        complex(&pts, 0.2, PI / 3.0, &scaled, 2),
        complex(&pts, 0.2, PI / 3.0, &geometry_normals(&g), 2)
    ));
}

#[test]
fn wing_geometry_outline_is_the_hexagon_of_eqs_3_2_to_3_4() {
    let pts = noisy_circle(9, 1.0, 0.1, 11);
    for q in [0.0, 0.25, 1.0] {
        for theta in [0.4, 19.0 * PI / 40.0, PI / 2.0] {
            let g = geometry(&pts, q, theta, &[4.0]);
            for eps in [0.25, 1.0, 3.5] {
                for w in records(&g) {
                    // Independent re-derivation with the oracle's own rotations.
                    let x = v2(w.x(), w.y());
                    let alpha = v2(w.nx(), w.ny());
                    let inward = v2(-alpha.x, -alpha.y);
                    let u = vrot(inward, theta);
                    let up = vrot(inward, -theta);
                    let a = add(x, mul(q * eps, alpha));
                    let d = sub(x, mul(q * eps, alpha));
                    let want = [
                        a,
                        add(a, mul(eps, u)),
                        add(d, mul(eps, u)),
                        d,
                        add(d, mul(eps, up)),
                        add(a, mul(eps, up)),
                    ];
                    for (v, p) in want.iter().enumerate() {
                        let o = w.outline(v);
                        close(x.x + eps * o[0], p.x, 1e-14);
                        close(x.y + eps * o[1], p.y, 1e-14);
                    }
                }
            }
        }
    }
}

#[test]
fn wing_geometry_q0_outline_collapses_to_the_two_wing_segments() {
    let pts = circle_points(5, 1.0);
    let g = geometry(&pts, 0.0, PI / 3.0, &circle_normals(5));
    for w in records(&g) {
        // A == D == the sample point: the hexagon is the two segments the q = 0
        // birth formula (Eq. 3.10) intersects.
        assert!(w.outline(0) == [0.0, 0.0]);
        assert!(w.outline(3) == [0.0, 0.0]);
        assert!(w.outline(1) == w.outline(2));
        assert!(w.outline(4) == w.outline(5));
    }
}

#[test]
fn wing_geometry_reports_both_kappa_clamp_paths() {
    // Path 1: exactly collinear input; the circle fit is singular, so no
    // radius exists and the PCA tangent takes over.
    let line: Vec<f64> = (0..10).flat_map(|i| [f64::from(i), 0.0]).collect();
    let g = geometry(&line, 0.3, PI / 3.0, &[4.0]);
    for w in records(&g) {
        assert_eq!(w.source(), source::TANGENT);
        assert!(w.curvature_radius().is_infinite());
        assert!(w.neighborhood_scale().is_finite());
        close(w.ny().abs(), 1.0, 1e-6);
    }
    // Path 2: an arc of radius 1e7 sampled at spacing 1. The fit succeeds but
    // its radius exceeds 1e6 (the builder's relative clamp) times the kNN
    // scale, so the clamp fires and the reported radius shows why.
    let arc = |radius: f64, n: usize| -> Vec<f64> {
        let mut p = Vec::new();
        for i in 0..n {
            let a = (i as f64 - 0.5 * (n - 1) as f64) / radius;
            p.push(radius * libm::sin(a));
            p.push(radius * (libm::cos(a) - 1.0));
        }
        p
    };
    let g = geometry(&arc(1.0e7, 9), 0.3, PI / 3.0, &[4.0]);
    let r = records(&g);
    let mid = &r[4];
    assert_eq!(mid.source(), source::TANGENT);
    assert!(mid.curvature_radius().is_finite());
    assert!(mid.curvature_radius() > 1.0e6 * mid.neighborhood_scale());
    // A curved arc well inside the clamp keeps its osculating normal.
    let g = geometry(&circle_points(16, 2.0), 0.3, PI / 3.0, &[4.0]);
    for w in records(&g) {
        assert_eq!(w.source(), source::OSCULATING);
        close(w.curvature_radius(), 2.0, 1e-9);
    }
}

#[test]
fn wing_geometry_isolated_point_reports_the_placeholder_normal() {
    // One point: no neighbours, so nothing to estimate. The Rust entry points
    // refuse fewer than 2 points (as the module glue did before the C++
    // header was reached), so the header's one-point path is checked where it
    // lives in Rust: the normal resolution.
    let fits = wing::resolve_normals(&[0.5, -0.25], &[4.0]).unwrap();
    assert_eq!(fits.len(), 1);
    assert_eq!(fits[0].source, source::ISOLATED);
    assert_eq!(fits[0].nx, 1.0);
    assert_eq!(fits[0].ny, 0.0);
    assert!(fits[0].curvature_radius.is_infinite());
    assert!(fits[0].neighborhood_scale.is_infinite());
    assert!(wing::geometry(&[0.5, -0.25], 0.3, PI / 3.0, &[4.0]).is_err());
}

#[test]
fn wing_geometry_rejects_the_same_inputs_the_builder_rejects() {
    let pts = [0.0, 0.0, 1.0, 0.0];
    let nrm_ = [1.0, 0.0, 1.0, 0.0];
    let nan = f64::NAN;
    let refused = |p: &[f64], q: f64, t: f64, n: &[f64]| wing::geometry(p, q, t, n).is_err();
    assert!(refused(&pts, -0.1, PI / 4.0, &nrm_));
    assert!(refused(&pts, 1.1, PI / 4.0, &nrm_));
    assert!(refused(&pts, 0.2, 0.0, &nrm_));
    assert!(refused(&pts, 0.2, PI, &nrm_));
    assert!(refused(&[0.0, 0.0, nan, 0.0], 0.2, PI / 4.0, &nrm_));
    assert!(refused(&[0.0, 0.0, 1.0], 0.2, PI / 4.0, &nrm_));
    assert!(refused(&pts, 0.2, PI / 4.0, &[1.0])); // k < 2
    assert!(refused(&pts, 0.2, PI / 4.0, &[2.5])); // k not an integer
    assert!(refused(&pts, 0.2, PI / 4.0, &[1.0, 0.0, 1.0]));
    assert!(refused(&pts, 0.2, PI / 4.0, &[0.0, 0.0, 1.0, 0.0]));
}

#[test]
fn estimate_wing_normals_is_the_flat_projection_of_the_fits() {
    // The C++'s estimate_wing_normals flattened the fits; Rust has no separate
    // flat function: the k mode's normals are the fits', normalised again
    // (resolve_normals), and the geometry reports those.
    let pts = noisy_circle(20, 1.0, 0.2, 3);
    let fits = wing::estimate_normal_fits(&pts, 5).unwrap();
    let resolved = wing::resolve_normals(&pts, &[5.0]).unwrap();
    let g = geometry(&pts, 0.3, PI / 3.0, &[5.0]);
    let flat = geometry_normals(&g);
    assert_eq!(fits.len(), resolved.len());
    assert_eq!(flat.len(), fits.len() * 2);
    for i in 0..fits.len() {
        close(resolved[i].nx, fits[i].nx, 4e-16);
        close(resolved[i].ny, fits[i].ny, 4e-16);
        assert_eq!(flat[2 * i].to_bits(), resolved[i].nx.to_bits());
        assert_eq!(flat[2 * i + 1].to_bits(), resolved[i].ny.to_bits());
    }
}

#[test]
fn q0_fast_path_matches_circle_closed_form() {
    let a = wv(1.0, 0.0, 1.0, 0.0);
    let phi = 0.8;
    let b = wv(
        libm::cos(phi),
        libm::sin(phi),
        libm::cos(phi),
        libm::sin(phi),
    );
    for theta in [0.3, 0.9, PI / 2.0] {
        close(
            birth(&a, &b, 0.0, theta),
            closed(1.0, phi, 0.0, theta),
            1e-9,
        );
    }
}
