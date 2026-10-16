//! `archive/cpp:test/native/test_delaunay.cpp`, ported: properties of the 3D
//! regular triangulation
//! (`tda_core::triangulation::regular_triangulation_3d`, the weighted alpha
//! path's options: non-negative weights, input index as priority), which that
//! native test checked through the C ABI and the C++ wrapper
//! `archive/cpp:test/native/regular_triangulation.hpp` (argument plumbing
//! only). No C++ reference: one tetrahedron, the cube's volume, heavy corners
//! hiding the centre (and not without weights), fewer than four points, the
//! empty power sphere of every tetrahedron against the power sphere
//! primitive, every triangle in at most two tetrahedra, and translation
//! invariance at an offset of 1e6. Same inputs (the native test's xorshift).
//!
//! The C and C++ named here (`archive/cpp:test/native/…`,
//! `archive/cpp:benchmarks/…/*.cpp`, `archive/cpp:rust/tda-core-c`) left main
//! on 2026-10-16 and are on the branch `archive/cpp` (tag
//! `archive/cpp-2026-10-16`); main keeps the fixtures recorded from them,
//! which this file checks.

mod alpha_native_common;

use std::collections::BTreeSet;

use alpha_native_common::Xorshift;
use tda_core::geometry::power_sphere::{power_sphere, WeightedPoint};
use tda_core::triangulation::{regular_triangulation_3d, Options3, RegularTriangulation3};

fn rt(coords: &[f64]) -> RegularTriangulation3 {
    regular_triangulation_3d(
        coords,
        Options3 {
            require_non_negative_weights: true,
            deterministic_order: false,
        },
    )
    .unwrap()
}

fn tet_volume(c: &[f64], t: &[u32; 4]) -> f64 {
    let mut m = [[0.0; 3]; 3];
    for i in 0..3 {
        for d in 0..3 {
            m[i][d] = c[4 * t[i + 1] as usize + d] - c[4 * t[0] as usize + d];
        }
    }
    let det = m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
    det.abs() / 6.0
}

#[test]
fn rt_single_unweighted_tet() {
    let r = rt(&[
        0., 0., 0., 0., 1., 0., 0., 0., 0., 1., 0., 0., 0., 0., 1., 0.,
    ]);
    assert_eq!(r.tets.len(), 1);
    let vs: BTreeSet<u32> = r.tets[0].iter().copied().collect();
    assert_eq!(vs, BTreeSet::from([0, 1, 2, 3]));
    assert!(r.hidden.iter().all(|&h| !h));
}

#[test]
fn rt_cube_partitions_volume() {
    let mut c = Vec::new();
    for x in 0..=1 {
        for y in 0..=1 {
            for z in 0..=1 {
                c.extend_from_slice(&[x as f64, y as f64, z as f64, 0.0]);
            }
        }
    }
    let r = rt(&c);
    assert!(r.tets.len() >= 5);
    let vol: f64 = r.tets.iter().map(|t| tet_volume(&c, t)).sum();
    assert!((vol - 1.0).abs() <= 1e-9, "{vol}");
    let used: BTreeSet<u32> = r.tets.iter().flatten().copied().collect();
    assert_eq!(used.len(), 8);
}

#[test]
fn rt_heavy_neighbors_hide_center() {
    let w = 4.0;
    let c = [
        1., 1., 1., w, 1., -1., -1., w, -1., 1., -1., w, -1., -1., 1., w, 0., 0., 0., 0.,
    ];
    let r = rt(&c);
    assert_eq!(r.hidden.len(), 5);
    assert!(r.hidden[4]);
    assert!(r.tets.iter().all(|t| !t.contains(&4)));
    assert_eq!(r.tets.len(), 1);
}

#[test]
fn rt_unhidden_center_without_weights() {
    let c = [
        1., 1., 1., 0., 1., -1., -1., 0., -1., 1., -1., 0., -1., -1., 1., 0., 0., 0., 0., 0.,
    ];
    let r = rt(&c);
    assert!(!r.hidden[4]);
    assert_eq!(r.tets.len(), 4);
}

#[test]
fn rt_fewer_than_four_points_gives_no_tets() {
    let r = rt(&[0., 0., 0., 0., 1., 0., 0., 0., 0., 1., 0., 0.]);
    assert!(r.tets.is_empty());
    assert_eq!(r.hidden.len(), 3);
}

#[test]
fn rt_empty_power_sphere_property_random() {
    let mut rng = Xorshift(424242424242);
    for trial in 0..20 {
        let n = 12 + trial;
        let mut c = Vec::new();
        for _ in 0..n {
            let x = rng.next() * 5.0;
            let y = rng.next() * 5.0;
            let z = rng.next() * 5.0;
            let w = rng.next().abs() * 0.3;
            c.extend_from_slice(&[x, y, z, w]);
        }
        let r = rt(&c);
        assert!(!r.tets.is_empty());
        for t in &r.tets {
            let wps: Vec<WeightedPoint> = t
                .iter()
                .map(|&v| {
                    let v = v as usize;
                    WeightedPoint {
                        p: [c[4 * v], c[4 * v + 1], c[4 * v + 2]],
                        w: c[4 * v + 3],
                    }
                })
                .collect();
            let s = power_sphere(&wps).unwrap();
            for j in 0..n {
                if r.hidden[j] || t.contains(&(j as u32)) {
                    continue;
                }
                let (dx, dy, dz) = (
                    c[4 * j] - s.center[0],
                    c[4 * j + 1] - s.center[1],
                    c[4 * j + 2] - s.center[2],
                );
                let pow = dx * dx + dy * dy + dz * dz - s.r2 - c[4 * j + 3];
                assert!(
                    pow >= -1e-7,
                    "trial {trial}: point {j} inside the power sphere of {t:?}: {pow:e}"
                );
            }
        }
    }
}

#[test]
fn rt_interior_faces_shared_by_two_tets() {
    let mut rng = Xorshift(424242424242);
    let mut c = Vec::new();
    for _ in 0..30 {
        let x = rng.next();
        let y = rng.next();
        let z = rng.next();
        let w = rng.next().abs() * 0.05;
        c.extend_from_slice(&[x, y, z, w]);
    }
    let r = rt(&c);
    let mut once = BTreeSet::new();
    let mut twice = BTreeSet::new();
    for t in &r.tets {
        for skip in 0..4 {
            let mut f: Vec<u32> = (0..4).filter(|&k| k != skip).map(|k| t[k]).collect();
            f.sort_unstable();
            assert!(
                !twice.contains(&f),
                "face {f:?} in more than two tetrahedra"
            );
            if !once.remove(&f) {
                once.insert(f);
            } else {
                twice.insert(f);
            }
        }
    }
}

#[test]
fn rt_translation_invariance() {
    let mut rng = Xorshift(424242424242);
    let (mut c, mut shifted) = (Vec::new(), Vec::new());
    for _ in 0..15 {
        let x = rng.next();
        let y = rng.next();
        let z = rng.next();
        let w = rng.next().abs() * 0.1;
        c.extend_from_slice(&[x, y, z, w]);
        shifted.extend_from_slice(&[x + 1e6, y + 1e6, z + 1e6, w]);
    }
    let key = |r: &RegularTriangulation3| -> BTreeSet<[u32; 4]> {
        r.tets
            .iter()
            .map(|t| {
                let mut t = *t;
                t.sort_unstable();
                t
            })
            .collect()
    };
    assert_eq!(key(&rt(&c)), key(&rt(&shifted)));
}
