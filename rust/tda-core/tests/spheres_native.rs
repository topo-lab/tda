//! The Rust sphere primitives (`tda_core::geometry::ball`,
//! `tda_core::geometry::power_sphere`) against what the native tests of the
//! C++ they replaced checked, so that those checks outlive test/native:
//!
//! * `archive/cpp:test/native/test_spheres.cpp`, ported: the smallest
//!   enclosing ball and the power sphere on hand-computed cases (a single
//!   point, a diameter, an inner collinear point, the equilateral triangle,
//!   an obtuse triangle, the regular tetrahedron, duplicates, two points 1e-6
//!   apart, a cluster at 1e-6, a cluster of extent 1e-3 offset by 1e8, a
//!   sliver tetrahedron that CGAL gives r2 ~ 2.56e12) and on random input
//!   (containment and tightness, orthogonality in every dimension).
//! * `archive/cpp:test/native/test_power_sphere_fast.cpp`: the C++ power
//!   sphere on its 60,000 inputs (1 to 4 points; random, repeated, collinear,
//!   coplanar, nearly degenerate, lattice, weighted, far from the origin),
//!   recorded as one digest per count and kind by
//!   `archive/cpp:test/native/record_alpha_family.cpp` in
//!   `fixtures/alpha_native/cpp_alpha_native.tsv` (`psphere` lines; the
//!   recorder checked both C++ forms against the frozen copy of that test
//!   first). The Rust gave the same bits until 2026-10-17; since the power
//!   sphere's accuracy contract (report 33) 24 of the 32 lines were
//!   re-recorded deliberately (`# before` keeps the C++'s), and every
//!   squared radius is checked against the exact reference instead.
//!
//! The C and C++ named here (`archive/cpp:test/native/…`,
//! `archive/cpp:benchmarks/…/*.cpp`, `archive/cpp:rust/tda-core-c`) left main
//! on 2026-10-16 and are on the branch `archive/cpp` (tag
//! `archive/cpp-2026-10-16`); main keeps the fixtures recorded from them,
//! which this file checks.

mod alpha_native_common;
mod exact_reference;

use alpha_native_common::*;
use tda_core::geometry::ball::min_enclosing_ball;
use tda_core::geometry::power_sphere::{power_sphere, Sphere, WeightedPoint};

const FIXTURE: &str = include_str!("fixtures/alpha_native/cpp_alpha_native.tsv");

/// The `psphere` lines re-recorded on 2026-10-17 (report 33): the power
/// sphere is no longer the C++'s elimination; its squared radius is within
/// 2^-44 of the exact one ([`power_spheres_are_within_the_contract`]) and its
/// centre is the closed form's. Each new line follows the C++'s, kept as a
/// `# before` comment.
const DELIBERATE_PSPHERE_LINES: usize = 24;

fn meb(points: &[[f64; 3]]) -> ([f64; 3], f64) {
    let flat: Vec<f64> = points.iter().flatten().copied().collect();
    let mut c = [0.0; 3];
    let r2 = min_enclosing_ball(&flat, 3, &mut c);
    (c, r2)
}

fn close(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol, "{a:e} vs {b:e} (tol {tol:e})");
}

fn dist2(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    let (dx, dy, dz) = (a[0] - b[0], a[1] - b[1], a[2] - b[2]);
    dx * dx + dy * dy + dz * dz
}

fn wp(x: f64, y: f64, z: f64, w: f64) -> WeightedPoint {
    WeightedPoint { p: [x, y, z], w }
}

fn ps(w: &[WeightedPoint]) -> Sphere {
    power_sphere(w).unwrap()
}

fn orthogonal(s: &Sphere, wps: &[WeightedPoint], tol: f64) {
    for q in wps {
        close(dist2(&q.p, &s.center), s.r2 + q.w, tol);
    }
}

// ---- archive/cpp:test/native/test_spheres.cpp: the smallest enclosing ball -----------------------

#[test]
fn meb_single_point() {
    let (c, r2) = meb(&[[1.0, 2.0, 3.0]]);
    close(c[0], 1.0, 1e-12);
    close(c[1], 2.0, 1e-12);
    close(c[2], 3.0, 1e-12);
    close(r2, 0.0, 1e-12);
}

#[test]
fn meb_two_points_midpoint() {
    let (c, r2) = meb(&[[0., 0., 0.], [2., 0., 0.]]);
    close(c[0], 1.0, 1e-12);
    close(r2, 1.0, 1e-12);
}

#[test]
fn meb_collinear_inner_point_ignored() {
    let (c, r2) = meb(&[[0., 0., 0.], [1., 0., 0.], [4., 0., 0.]]);
    close(c[0], 2.0, 1e-12);
    close(r2, 4.0, 1e-12);
}

#[test]
fn meb_equilateral_triangle() {
    let (_, r2) = meb(&[[0., 0., 0.], [1., 0., 0.], [0.5, 0.8660254037844386, 0.]]);
    close(r2, 1.0 / 3.0, 1e-12);
}

#[test]
fn meb_obtuse_triangle_diameter_pair() {
    let (c, r2) = meb(&[[0., 0., 0.], [4., 0., 0.], [2., 0.1, 0.]]);
    close(c[0], 2.0, 1e-9);
    close(r2, 4.0, 1e-9);
}

#[test]
fn meb_regular_tetrahedron() {
    let (c, r2) = meb(&[[1., 1., 1.], [1., -1., -1.], [-1., 1., -1.], [-1., -1., 1.]]);
    close(c[0], 0.0, 1e-12);
    close(r2, 3.0, 1e-12);
}

#[test]
fn meb_random_contains_all_and_is_tight() {
    let mut rng = Xorshift(88172645463325252);
    for trial in 0..200 {
        let n = 1 + trial % 12;
        let pts: Vec<[f64; 3]> = (0..n)
            .map(|_| [rng.next(), rng.next(), rng.next()])
            .collect();
        let (c, r2) = meb(&pts);
        let max_d2 = pts.iter().map(|p| dist2(p, &c)).fold(0.0, f64::max);
        assert!(max_d2 <= r2 + 1e-9, "trial {trial}: contains all");
        assert!(max_d2 >= r2 - 1e-7, "trial {trial}: tight");
    }
}

#[test]
fn meb_duplicate_points() {
    let (_, r2) = meb(&[[1., 1., 1.], [1., 1., 1.], [1., 1., 1.]]);
    close(r2, 0.0, 1e-12);
}

#[test]
fn meb_two_close_points_not_swallowed() {
    let d = 1e-6;
    let (c, r2) = meb(&[[0., 0., 0.], [d, 0., 0.]]);
    close(c[0], d / 2.0, 1e-13);
    close(r2, d * d / 4.0, d * d / 4.0 * 1e-6);
}

#[test]
fn meb_small_scale_cluster() {
    let s = 1e-6;
    let (_, r2) = meb(&[[0., 0., 0.], [s, 0., 0.], [0., s, 0.], [0., 0., s]]);
    assert!(r2 > 0.1 * s * s);
    assert!(r2 < s * s);
}

#[test]
fn meb_far_from_origin_cluster() {
    let mut rng = Xorshift(88172645463325252);
    let pts: Vec<[f64; 3]> = (0..20)
        .map(|_| {
            let x = 1e8 + rng.next() * 1e-3;
            let y = 1e8 + rng.next() * 1e-3;
            let z = 1e8 + rng.next() * 1e-3;
            [x, y, z]
        })
        .collect();
    let (c, r2) = meb(&pts);
    assert!(r2 < 4e-6, "{r2:e}");
    for p in &pts {
        assert!(dist2(p, &c) <= r2 * (1.0 + 1e-3));
    }
}

// ---- archive/cpp:test/native/test_spheres.cpp: the power sphere ------------------------------------

#[test]
fn power_sphere_single_point() {
    let s = ps(&[wp(2., 0., 0., 0.25)]);
    close(s.center[0], 2.0, 1e-12);
    close(s.r2, -0.25, 1e-12);
}

#[test]
fn power_sphere_unweighted_tetra_is_circumsphere() {
    let w = [
        wp(1., 1., 1., 0.),
        wp(1., -1., -1., 0.),
        wp(-1., 1., -1., 0.),
        wp(-1., -1., 1., 0.),
    ];
    let s = ps(&w);
    for k in 0..3 {
        close(s.center[k], 0.0, 1e-12);
    }
    close(s.r2, 3.0, 1e-12);
    orthogonal(&s, &w, 1e-9);
}

#[test]
fn power_sphere_unweighted_edge_is_diametral() {
    let s = ps(&[wp(0., 0., 0., 0.), wp(2., 0., 0., 0.)]);
    close(s.center[0], 1.0, 1e-12);
    close(s.r2, 1.0, 1e-12);
}

#[test]
fn power_sphere_weighted_edge_shifts_center() {
    let w = [wp(0., 0., 0., 1.0), wp(2., 0., 0., 0.0)];
    let s = ps(&w);
    orthogonal(&s, &w, 1e-12);
    assert!(s.center[0] > 1.0);
}

#[test]
fn power_sphere_weighted_triangle_orthogonality() {
    let w = [
        wp(0., 0., 0., 0.1),
        wp(1., 0., 0., 0.2),
        wp(0.3, 0.9, 0., 0.05),
    ];
    let s = ps(&w);
    orthogonal(&s, &w, 1e-9);
    close(s.center[2], 0.0, 1e-12);
}

#[test]
fn power_sphere_random_orthogonality_all_dims() {
    let mut rng = Xorshift(88172645463325252);
    for trial in 0..200 {
        let k = 1 + trial % 4;
        let w: Vec<WeightedPoint> = (0..k)
            .map(|_| {
                let x = rng.next() * 3.0;
                let y = rng.next() * 3.0;
                let z = rng.next() * 3.0;
                let w = rng.next().abs() * 0.2;
                wp(x, y, z, w)
            })
            .collect();
        orthogonal(&ps(&w), &w, 1e-7);
    }
}

#[test]
fn power_sphere_dependent_first_points() {
    let s = ps(&[wp(0., 0., 0., 0.), wp(0., 0., 0., 0.), wp(2., 0., 0., 0.)]);
    close(s.center[0], 1.0, 1e-12);
    close(s.r2, 1.0, 1e-12);
}

#[test]
fn power_sphere_duplicate_at_ends() {
    let s = ps(&[wp(0., 0., 0., 0.), wp(2., 0., 0., 0.), wp(0., 0., 0., 0.)]);
    close(s.center[0], 1.0, 1e-12);
    close(s.r2, 1.0, 1e-12);
}

#[test]
fn power_sphere_sliver_tet_not_collapsed() {
    let h = 1e-7;
    let s = ps(&[
        wp(0., 0., 0., 0.),
        wp(1., 0., 0., 0.),
        wp(0., 1., 0., 0.),
        wp(0.2, 0.2, h, 0.),
    ]);
    assert!(s.r2 > 1e11);
    assert!((s.r2 - 2.56e12).abs() / 2.56e12 < 1e-2);
}

#[test]
fn power_sphere_refuses_no_point() {
    assert!(power_sphere(&[]).is_err());
}

// ---- archive/cpp:test/native/test_power_sphere_fast.cpp, recorded -----------------------------------

/// The 60,000 inputs of `archive/cpp:test/native/test_power_sphere_fast.cpp`
/// as `(count, kind, points)`.
fn psphere_trials() -> Vec<(usize, usize, Vec<WeightedPoint>)> {
    let mut out = Vec::with_capacity(60000);
    let mut rng = Mt64::new(20261005);
    for trial in 0..60000usize {
        let count = 1 + trial % 4;
        let kind = (trial / 4) % 8;
        let mut w: Vec<WeightedPoint> = Vec::with_capacity(count);
        for _ in 0..count {
            let x = rng.unit();
            let y = rng.unit();
            let z = rng.unit();
            let weight = if kind >= 6 { 0.01 * rng.unit() } else { 0.0 };
            w.push(wp(x, y, z, weight));
        }
        if kind == 1 && count >= 2 {
            w[count - 1].p = w[0].p;
        }
        if kind == 2 && count >= 3 {
            for i in 2..count {
                let t = 3.0 * rng.unit() - 1.0;
                for d in 0..3 {
                    w[i].p[d] = w[0].p[d] + t * (w[1].p[d] - w[0].p[d]);
                }
            }
        }
        if kind == 3 && count == 4 {
            let a = rng.unit();
            let b = rng.unit();
            for d in 0..3 {
                w[3].p[d] = w[0].p[d] + a * (w[1].p[d] - w[0].p[d]) + b * (w[2].p[d] - w[0].p[d]);
            }
        }
        if kind == 4 && count >= 3 {
            for d in 0..3 {
                w[count - 1].p[d] = 0.5 * (w[0].p[d] + w[1].p[d]) + 1e-13 * rng.unit();
            }
        }
        if kind == 5 {
            for q in &mut w {
                for x in &mut q.p {
                    *x = (4.0 * *x).floor() / 4.0;
                }
            }
        }
        if kind == 7 {
            for q in &mut w {
                for x in &mut q.p {
                    *x += 1e6;
                }
            }
        }
        out.push((count, kind, w));
    }
    out
}

/// `(inputs digest, outputs digest, count)` per `(count - 1) * 8 + kind`.
fn psphere_digests() -> Vec<(u64, u64, usize)> {
    let mut in_h: Vec<Fnv> = (0..32).map(|_| Fnv::new()).collect();
    let mut out_h: Vec<Fnv> = (0..32).map(|_| Fnv::new()).collect();
    let mut counts = [0usize; 32];
    for (count, kind, w) in psphere_trials() {
        let s = ps(&w);
        let b = (count - 1) * 8 + kind;
        for q in &w {
            for &x in &q.p {
                in_h[b].f64(x);
            }
            in_h[b].f64(q.w);
        }
        for &x in &s.center {
            out_h[b].f64(x);
        }
        out_h[b].f64(s.r2);
        counts[b] += 1;
    }
    (0..32)
        .map(|b| (in_h[b].0, out_h[b].0, counts[b]))
        .collect()
}

#[test]
fn power_spheres_are_the_recorded_cpp_bits() {
    let recorded: Vec<Vec<&str>> = rows(FIXTURE)
        .into_iter()
        .filter(|r| r[0] == "psphere")
        .collect();
    assert_eq!(recorded.len(), 32);
    let digests = psphere_digests();
    for r in &recorded {
        let count: usize = r[1].parse().unwrap();
        let kind: usize = r[2].parse().unwrap();
        let (in_h, out_h, n) = digests[(count - 1) * 8 + kind];
        assert_eq!(n, r[3].parse::<usize>().unwrap());
        assert_eq!(
            in_h,
            hex64(r[4]),
            "count {count} kind {kind}: the input generator drifted"
        );
        assert_eq!(
            out_h,
            hex64(r[5]),
            "count {count} kind {kind}: the power spheres differ"
        );
    }
    assert_eq!(
        FIXTURE
            .lines()
            .filter(|l| l.starts_with("# before psphere"))
            .count(),
        DELIBERATE_PSPHERE_LINES
    );
}

/// The evidence of the re-record: every squared radius of the 60,000 inputs
/// within the contract of the exact reference.
#[test]
fn power_spheres_are_within_the_contract() {
    for (count, kind, w) in psphere_trials() {
        let rows: Vec<[f64; 4]> = w.iter().map(|q| [q.p[0], q.p[1], q.p[2], q.w]).collect();
        let exact = exact_reference::squared_radius(&rows);
        let got = ps(&w).r2;
        assert!(
            exact_reference::within_contract(&exact, got),
            "count {count} kind {kind}: {got:e}, exact {:e}",
            exact.round()
        );
    }
}

/// Prints the `psphere` lines as the Rust computes them now (for the
/// deliberate re-record of 2026-10-17).
#[test]
#[ignore = "re-record helper: prints the psphere lines"]
fn print_psphere_lines() {
    let digests = psphere_digests();
    for count in 1..=4 {
        for kind in 0..8 {
            let (in_h, out_h, n) = digests[(count - 1) * 8 + kind];
            println!("psphere\t{count}\t{kind}\t{n}\t{in_h:016x}\t{out_h:016x}");
        }
    }
}
