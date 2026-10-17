//! Unit tests of the k-fold cover builder against its definitions. The
//! bit-for-bit equality with the C++ it replaced is checked against fixtures
//! recorded from it (`tests/kfold_cpp_builder.rs`,
//! `tests/kfold_native_ports.rs`, `test/kfold_port_oracle.test.mjs`); the C++
//! and its native differential are on the branch `archive/cpp`.

use super::sides::{circumcentre_side_value, dot_diff_sign};
use super::*;
use crate::triangulation::exact;
use std::collections::HashMap;

struct Rng(u64);
impl Rng {
    fn new(seed: u64) -> Self {
        Rng(seed.wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ 0x2545_f491_4f6c_dd1d)
    }
    fn uniform(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
    fn cloud(&mut self, n: usize) -> Vec<f64> {
        (0..3 * n).map(|_| self.uniform()).collect()
    }
}

fn simplices(c: &KFoldCover) -> Vec<(&[i32], f64)> {
    (0..c.len())
        .map(|s| {
            (
                &c.vertices[c.offsets[s] as usize..c.offsets[s + 1] as usize],
                c.values[s],
            )
        })
        .collect()
}

fn same_complex(a: &KFoldCover, b: &KFoldCover) -> bool {
    a.mosaic_vertices == b.mosaic_vertices
        && a.vertices == b.vertices
        && a.offsets == b.offsets
        && a.values
            .iter()
            .map(|x| x.to_bits())
            .eq(b.values.iter().map(|x| x.to_bits()))
}

fn sphere(m: usize) -> Vec<f64> {
    let mut out = Vec::new();
    for i in 0..m {
        let u = ((i * 37) % 101) as f64 / 25.0 - 2.0;
        let v = ((i * 59) % 103) as f64 / 26.0 - 2.0;
        let s = u * u + v * v + 1.0;
        out.extend_from_slice(&[2.0 * u / s, 2.0 * v / s, (u * u + v * v - 1.0) / s]);
    }
    out
}

fn cube() -> Vec<f64> {
    let mut out = Vec::new();
    for x in 0..2 {
        for y in 0..2 {
            for z in 0..2 {
                out.extend_from_slice(&[x as f64, y as f64, z as f64]);
            }
        }
    }
    out
}

#[test]
fn level_sweep_equals_the_exact_enumeration_in_general_position() {
    let mut r = Rng::new(1);
    let mut compared = 0;
    for _ in 0..40 {
        let n = 6 + (r.uniform() * 18.0) as usize;
        let p = r.cloud(n);
        for k in 1..=4i32 {
            if k as usize + 3 > n {
                continue;
            }
            let a = kfold_cover_complex_3d(&p, k, f64::INFINITY, 3).unwrap();
            let b = kfold_cover_complex_3d_brute_force(&p, k, f64::INFINITY, 3).unwrap();
            assert!(!a.diagnostics.used_exact_fallback);
            assert!(same_complex(&a, &b), "n {n} k {k}");
            assert_eq!(
                a.diagnostics.num_top_rhomboids,
                b.diagnostics.num_top_rhomboids
            );
            compared += a.len();
        }
    }
    assert!(compared > 50_000, "{compared}");
}

#[test]
fn the_complex_is_closed_monotone_and_made_of_k_subsets() {
    let mut r = Rng::new(2);
    for k in 1..=5i32 {
        let p = r.cloud(30);
        let c = kfold_cover_complex_3d(&p, k, f64::INFINITY, 3).unwrap();
        let k = k as usize;
        let d = &c.diagnostics;
        assert_eq!(c.mosaic_vertices.len(), k * d.num_mosaic_vertices);
        assert_eq!(
            (
                d.interval_anomalies,
                d.duplicate_simplices,
                d.hidden_level_vertices
            ),
            (0, 0, 0)
        );
        for row in c.mosaic_vertices.chunks_exact(k) {
            assert!(
                row.windows(2).all(|w| w[0] < w[1]) && row.iter().all(|&a| (0..30).contains(&a))
            );
        }
        assert!(c
            .mosaic_vertices
            .chunks_exact(k)
            .collect::<Vec<_>>()
            .windows(2)
            .all(|w| w[0] < w[1]));
        let all = simplices(&c);
        let index: HashMap<&[i32], f64> = all.iter().copied().collect();
        assert_eq!(index.len(), all.len(), "no simplex twice");
        // Ordered by size, then lexicographically.
        assert!(all
            .windows(2)
            .all(|w| (w[0].0.len(), w[0].0) < (w[1].0.len(), w[1].0)));
        for (s, v) in &all {
            assert!(s.windows(2).all(|w| w[0] < w[1]));
            for skip in 0..s.len() {
                if s.len() == 1 {
                    break;
                }
                let facet: Vec<i32> = s
                    .iter()
                    .enumerate()
                    .filter(|&(i, _)| i != skip)
                    .map(|(_, &x)| x)
                    .collect();
                let f = index.get(facet.as_slice()).expect("closed under faces");
                assert!(*f <= *v, "monotone");
            }
        }
        if k >= 2 {
            assert!(d.num_octahedra > 0);
        }
    }
}

#[test]
fn at_k_1_the_vertices_are_the_points_at_minus_zero() {
    let mut r = Rng::new(3);
    let p = r.cloud(25);
    let c = kfold_cover_complex_3d(&p, 1, f64::INFINITY, 3).unwrap();
    assert_eq!(c.mosaic_vertices, (0..25).collect::<Vec<i32>>());
    // A vertex's radius is the one-point power sphere's, max(-0.0, 0.0) in
    // C++'s std::max: -0.0, kept as the C++ kept it.
    for s in 0..25 {
        assert_eq!(c.values[s].to_bits(), (-0.0f64).to_bits());
    }
}

#[test]
fn cutoff_and_dimension_cap_select_from_the_full_complex() {
    let mut r = Rng::new(4);
    let p = r.cloud(30);
    let full = kfold_cover_complex_3d(&p, 3, f64::INFINITY, 3).unwrap();
    let all = simplices(&full);
    for cut in [0.0, 0.01, 0.05, 0.3] {
        let c = kfold_cover_complex_3d(&p, 3, cut, 3).unwrap();
        let want: Vec<_> = all.iter().filter(|(_, v)| *v <= cut).copied().collect();
        assert_eq!(simplices(&c), want);
        assert_eq!(
            c.diagnostics, full.diagnostics,
            "diagnostics count over all radii"
        );
    }
    for cap in [-1, 0, 1, 2] {
        let c = kfold_cover_complex_3d(&p, 3, f64::INFINITY, cap).unwrap();
        let want: Vec<_> = all
            .iter()
            .filter(|(s, _)| s.len() as i32 - 1 <= cap)
            .copied()
            .collect();
        assert_eq!(simplices(&c), want);
    }
}

#[test]
fn exactly_cospherical_input_is_refused_and_nearly_cospherical_input_is_exact() {
    let err = kfold_cover_complex_3d(&cube(), 2, f64::INFINITY, 3).unwrap_err();
    let Error::InvalidInput(m) = err else {
        panic!()
    };
    assert!(
        m.starts_with(
            "kfold_cover_complex_3d: degenerate input: 7 of 19 order-2 sites are redundant"
        ),
        "{m}"
    );
    let s = sphere(20);
    for k in 2..=4 {
        let c = kfold_cover_complex_3d(&s, k, f64::INFINITY, 3).unwrap();
        assert!(c.diagnostics.used_exact_fallback);
        assert!(c.diagnostics.hidden_level_vertices > 0);
        let b = kfold_cover_complex_3d_brute_force(&s, k, f64::INFINITY, 3).unwrap();
        assert!(
            same_complex(&c, &b),
            "the fallback is the exact enumeration"
        );
    }
    let Error::InvalidInput(m) =
        kfold_cover_complex_3d_with_cap(&s, 2, f64::INFINITY, 3, 10).unwrap_err()
    else {
        panic!()
    };
    assert!(
        m.contains("the exact fallback enumeration is limited to 10 points (got 20)"),
        "{m}"
    );
}

#[test]
fn refusals_come_in_the_entry_points_order() {
    let mut r = Rng::new(5);
    let p = r.cloud(12);
    let msg = |res: Result<KFoldCover, Error>| match res.unwrap_err() {
        Error::InvalidInput(m) => m,
        Error::TooLarge(m) => format!("too large: {m}"),
    };
    let mut ragged = p.clone();
    ragged.push(0.5);
    assert!(
        msg(kfold_cover(&ragged, 0, 0.0, -1)).starts_with("points length must be a multiple of 3")
    );
    assert_eq!(
        msg(kfold_cover(&p, 0, 0.0, -1)),
        "maxSimplexDim must be non-negative, got -1"
    );
    assert_eq!(
        msg(kfold_cover(&[], 1, 0.0, 3)),
        "kfold_cover_complex_3d: coords must be a non-empty [x,y,z] per point array"
    );
    let mut flat = p.clone();
    for i in (2..flat.len()).step_by(3) {
        flat[i] = 0.0;
    }
    assert_eq!(
        msg(kfold_cover(&flat, 0, 0.0, 3)),
        "kfold_cover_complex_3d: input must have full 3D affine rank (got rank 2); the order-k Delaunay mosaic is implemented for 3D only"
    );
    let mut twice = p.clone();
    twice.extend_from_slice(&p[6..9]);
    twice.extend_from_slice(&p[6..9]);
    assert!(msg(kfold_cover(&twice, 0, 0.0, 3)).contains("points 2 and 12 are identical"));
    assert_eq!(
        msg(kfold_cover(&p, 0, 0.0, 3)),
        "kfold_cover_complex_3d: k must be >= 1, got 0"
    );
    assert_eq!(
        msg(kfold_cover(&p, i32::MAX, 0.0, 3)),
        "kfold_cover_complex_3d: need at least k+3 points to build the order-k mosaic in 3D (k=2147483647, n=12)"
    );
    assert!(kfold_cover(&p, 9, 0.0, 3).is_ok());
    // Since #50 the range check after the centring comes before the rank.
    for bad in [f64::NAN, f64::INFINITY] {
        let mut q = p.clone();
        q[4] = bad;
        assert_eq!(
            msg(kfold_cover(&q, 1, 0.0, 3)),
            "kfold_cover_complex_3d: input outside the range of the exact predicates: a coordinate is not finite"
        );
    }
}

#[test]
fn a_non_positive_or_nan_cutoff_keeps_everything() {
    let mut r = Rng::new(6);
    let p = r.cloud(15);
    let all = kfold_cover(&p, 2, f64::INFINITY, 3).unwrap();
    for cut in [0.0, -1.0, f64::NAN] {
        assert_eq!(kfold_cover(&p, 2, cut, 3).unwrap(), all);
    }
}

#[test]
fn side_tests_agree_with_their_exact_signs_outside_the_guard() {
    let mut r = Rng::new(7);
    let mut pt = || [r.uniform(), r.uniform(), r.uniform()];
    for _ in 0..20_000 {
        let q = [pt(), pt(), pt(), pt()];
        let (v, sc) = circumcentre_side_value([&q[0], &q[1], &q[2], &q[3]]);
        if v.abs() > 1e-12 * sc {
            let e = exact::circumcentre_side_sign(&q[0], &q[1], &q[2], &q[3]);
            assert_eq!(if v > 0.0 { 1 } else { -1 }, e);
        }
        let e = exact::dot_diff_sign(&q[0], &q[1], &q[2]);
        assert_eq!(dot_diff_sign(&q[0], &q[1], &q[2]), e);
    }
    // On the guard: a right angle and a point on the circumsphere.
    assert_eq!(
        dot_diff_sign(&[0.0; 3], &[1.0, 0.0, 0.0], &[0.0, 1.0, 0.0]),
        0
    );
    let sq = [
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [-1.0, 0.0, 0.0],
        [0.0, 0.0, 1.0],
    ];
    let (v, _) = circumcentre_side_value([&sq[0], &sq[1], &sq[2], &sq[3]]);
    assert_eq!(
        exact::circumcentre_side_sign(&sq[0], &sq[1], &sq[2], &sq[3]),
        v.signum() as i32 * (v != 0.0) as i32
    );
}

#[test]
fn the_hash_index_finds_what_bisection_finds() {
    use super::table::{find, sort_unique, Index};
    let mut r = Rng::new(8);
    for stride in 1..=7usize {
        let mut data: Vec<i32> = (0..stride * 3000)
            .map(|_| (r.uniform() * 12.0) as i32 - 1)
            .collect();
        sort_unique(&mut data, stride);
        let index = Index::new(&data, stride);
        for _ in 0..5000 {
            let key: Vec<i32> = (0..stride)
                .map(|_| (r.uniform() * 12.0) as i32 - 1)
                .collect();
            assert_eq!(index.find(&data, stride, &key), find(&data, stride, &key));
        }
        for i in 0..data.len() / stride {
            assert_eq!(
                index.find(&data, stride, &data[i * stride..(i + 1) * stride]),
                Some(i)
            );
        }
    }
    assert_eq!(Index::new(&[], 3).find(&[], 3, &[1, 2, 3]), None);
}

#[test]
fn packed_and_record_sorts_give_the_same_table() {
    use super::table::{sort_unique, sort_unique_by_records};
    let mut r = Rng::new(9);
    // Strides and ranges on both sides of the 128-bit packing limit.
    for (stride, range) in [
        (1, 3),
        (3, 10),
        (5, 1000),
        (8, 65_000),
        (9, 70_000),
        (12, 1500),
        (16, 200),
        (4, i32::MAX as usize),
    ] {
        for _ in 0..4 {
            let count = 1 + (r.uniform() * 4000.0) as usize;
            let small = 1 + (r.uniform() * 6.0) as usize;
            let data: Vec<i32> = (0..stride * count)
                .map(|_| {
                    let x = if r.uniform() < 0.5 {
                        r.uniform() * small as f64
                    } else {
                        r.uniform() * range as f64
                    };
                    (x as i64 - 1).min(i32::MAX as i64 - 1) as i32
                })
                .collect();
            let (mut a, mut b) = (data.clone(), data);
            sort_unique(&mut a, stride);
            sort_unique_by_records(&mut b, stride);
            assert_eq!(a, b, "stride {stride} range {range}");
        }
    }
}

#[test]
fn the_quadruple_in_sphere_test_equals_side4_3d() {
    use super::insphere::side4;
    let mut r = Rng::new(10);
    let pt = |r: &mut Rng, kind: usize, s: f64| -> [f64; 3] {
        match kind {
            // Uniform.
            0 => [r.uniform() * s, r.uniform() * s, r.uniform() * s],
            // On the unit sphere up to rounding (rational parametrization).
            1 => {
                let (u, v) = (r.uniform() * 4.0 - 2.0, r.uniform() * 4.0 - 2.0);
                let q = u * u + v * v + 1.0;
                [
                    s * 2.0 * u / q,
                    s * 2.0 * v / q,
                    s * (u * u + v * v - 1.0) / q,
                ]
            }
            // A small integer lattice: exact zeros (cospherical, coplanar).
            _ => [
                (r.uniform() * 3.0).floor() * s,
                (r.uniform() * 3.0).floor() * s,
                (r.uniform() * 3.0).floor() * s,
            ],
        }
    };
    let mut zeros = 0;
    let mut compared = 0;
    for kind in 0..3 {
        for s in [1.0, 1e-150, 1e-30, 1e30, 1e150] {
            for _ in 0..300 {
                let q = [
                    pt(&mut r, kind, s),
                    pt(&mut r, kind, s),
                    pt(&mut r, kind, s),
                    pt(&mut r, kind, s),
                ];
                let mut cache = None;
                for _ in 0..20 {
                    // Points at the quadruple's scale, and some far away.
                    let x = if r.uniform() < 0.1 {
                        pt(&mut r, 0, s * 1e40)
                    } else {
                        pt(&mut r, kind, s)
                    };
                    let want = exact::side4_3d([&q[0], &q[1], &q[2], &q[3], &x]);
                    let got = side4([&q[0], &q[1], &q[2], &q[3]], &x, &mut cache);
                    assert_eq!(got, want, "kind {kind} scale {s}: {q:?} {x:?}");
                    zeros += (want == 0) as usize;
                    compared += 1;
                }
            }
        }
    }
    assert!(zeros > 1000, "{zeros} exact zeros of {compared}");
}

/// Mixed magnitudes, where expansion arithmetic underflows and the two
/// groupings of the polynomial can round differently (finding K1 of report
/// 17): the quadruple stage must still return `side4_3d`'s sign.
#[test]
fn the_quadruple_in_sphere_test_equals_side4_3d_at_mixed_magnitudes() {
    use super::insphere::side4;
    let check = |q: [[f64; 3]; 4], x: [f64; 3]| {
        let want = exact::side4_3d([&q[0], &q[1], &q[2], &q[3], &x]);
        let got = side4([&q[0], &q[1], &q[2], &q[3]], &x, &mut None);
        assert_eq!(got, want, "{q:?} {x:?}");
    };
    // The review's cases (scratch test of report 17: side4_3d 0, 0, 1, 1
    // and the quadruple stage 1, 1, -1, 0; the exact signs are 1, 1, 1, -1).
    let a = [
        [9.64811450673421e149, 0.0, 0.0],
        [2e-160, 0.010630266909912311, 0.0],
        [
            5.1272870696192614e19,
            -7.155411203254938e-21,
            0.05235096101367298,
        ],
        [-1e-20, 6.347415208223774e99, 2.963579594422235e99],
    ];
    check(a, [0.0825029589179036, 2e-200, -0.0]);
    check(a, [0.916322145729735, 0.0, 0.0]);
    check(
        [
            [
                -7.937196084129703e149,
                -5.3174589564068445e149,
                -6.9051456065704325e149,
            ],
            [0.0, -1.0, -3.834104183906868e19],
            [1.0, 0.5540605438078277, 2e-300],
            [1.0, -8.419817029618548e-21, -4.004385489465556e-202],
        ],
        [2e100, 1.3268617967655471e99, 9.16313954785633e19],
    );
    check(
        [
            [5.73721211898817e149, 0.0, -1.0],
            [1.0, 6.487356667230195e19, -2.0],
            [6.959776982759387e99, 2.0, 0.0],
            [-8.147677877543367e-101, 1.0, 0.0],
        ],
        [0.8145077820269379, -2e-300, -1.0],
    );
    // Quintuples the builder's exact fallback evaluated, before #50's range
    // check, on the clouds of `clouds_beyond_the_exact_range_are_refused_up_front`
    // (exact sign 1 each; the quadruple stage said -1, -1 and 0).
    check(
        [
            [1.9870000000000002e-159, 1.0, 7.0],
            [-1.9870000000000002e-159, -1.0, -7.0],
            [1.0, 2.087e-159, 7.0],
            [
                -0.10273031149876855,
                -0.041859320309911796,
                -0.7901942646416045,
            ],
        ],
        [-1.0, -2.087e-159, -7.0],
    );
    check(
        [
            [-8.77e-300, -1.0, 7.0],
            [8.77e-300, 1.0, -7.0],
            [5.0, 1.277e-299, 5.0],
            [
                -0.8371349063496085,
                -0.9712424658570333,
                0.16001201174060142,
            ],
        ],
        [-5.0, -1.277e-299, -5.0],
    );
    check(
        [
            [8.77e-300, 1.0, -7.0],
            [-8.77e-300, -1.0, 7.0],
            [5.0, 1.277e-299, 5.0],
            [0.8371349063496085, 0.9712424658570333, -0.16001201174060142],
        ],
        [-5.0, -1.277e-299, -5.0],
    );
    // The highest relative grain (lowest set bit 2^-348 of the largest
    // difference) at which a search of 3e7 tangentially moved sphere points
    // found the two groupings apart (quadruple stage -1, side4_3d 0). The
    // module's bound, -214, is the proven one; this pins a relaxation to
    // -348 or below.
    check(
        [
            [-3.5205511898449184e-76, -7.0, -1.0],
            [-5.0, -6.475410055387751e-99, -5.0],
            [1.6052882904327525e-85, -7.0, -1.0],
            [-5.0, -3.331940726442581e-77, -5.0],
        ],
        [-5.0, -8.049456699458466e-94, -5.0],
    );

    let mut r = Rng::new(17);
    let mut zeros = 0;
    let mut compared = 0;
    // Coordinates of every magnitude, as in the review's scratch test.
    let coord = |r: &mut Rng| -> f64 {
        let u = r.uniform();
        let sign = if r.uniform() < 0.5 { -1.0 } else { 1.0 };
        if u < 0.2 {
            0.0
        } else if u < 0.4 {
            sign * (r.uniform() * 3.0).floor()
        } else if u < 0.6 {
            sign * r.uniform()
        } else {
            let e = (r.uniform() * 1300.0) as i32 - 1000;
            sign * f64::powi(2.0, e) * (1.0 + (r.uniform() * 8.0).floor() / 8.0)
        }
    };
    for _ in 0..4000 {
        let q: [[f64; 3]; 4] = core::array::from_fn(|_| core::array::from_fn(|_| coord(&mut r)));
        let mut cache = None;
        for _ in 0..25 {
            let x: [f64; 3] = core::array::from_fn(|_| coord(&mut r));
            let want = exact::side4_3d([&q[0], &q[1], &q[2], &q[3], &x]);
            let got = side4([&q[0], &q[1], &q[2], &q[3]], &x, &mut cache);
            assert_eq!(got, want, "{q:?} {x:?}");
            zeros += (want == 0) as usize;
            compared += 1;
        }
    }
    // Integer points of the sphere |p|^2 = 50, moved tangentially (along a
    // zero coordinate) by 1e-100 .. 1e-320: the in-sphere value is a sum of
    // products of two such moves, below the double range from about 1e-160.
    let sphere: Vec<[f64; 3]> = (-8i32..=8)
        .flat_map(|x| (-8i32..=8).flat_map(move |y| (-8i32..=8).map(move |z| [x, y, z])))
        .filter(|p| p[0] * p[0] + p[1] * p[1] + p[2] * p[2] == 50 && p.contains(&0))
        .map(|p| p.map(f64::from))
        .collect();
    let moved = |r: &mut Rng| -> [f64; 3] {
        let mut p = sphere[(r.uniform() * sphere.len() as f64) as usize];
        let zero = (0..3).find(|&d| p[d] == 0.0).unwrap();
        let e = -100 - (r.uniform() * 220.0) as i32;
        p[zero] = f64::powi(10.0, e) * (1.0 + r.uniform());
        p
    };
    for _ in 0..4000 {
        let q: [[f64; 3]; 4] = core::array::from_fn(|_| moved(&mut r));
        let mut cache = None;
        for _ in 0..10 {
            let x = moved(&mut r);
            let want = exact::side4_3d([&q[0], &q[1], &q[2], &q[3], &x]);
            let got = side4([&q[0], &q[1], &q[2], &q[3]], &x, &mut cache);
            assert_eq!(got, want, "{q:?} {x:?}");
            zeros += (want == 0) as usize;
            compared += 1;
        }
    }
    assert!(zeros > 1000, "{zeros} zeros of {compared}");
}

/// Finding K2 of report 17 in the quadruple stage: differences below
/// 2^-996 made the old scale (2^-e clamped to 2^1000) overflow Dekker's
/// split, so the minors were NaN and a sign of NaN came out (a panic in
/// test builds, -1 in release). The stage now runs only for scale exponents
/// within +-900 and returns `side4_3d` otherwise; here `side4_3d` scales by
/// the query point's larger difference (2^950 to 2^990) and is exact. (Query
/// points as close as the quadruple would reach the same overflow inside
/// `side4_3d` itself until #50 lands.)
#[test]
fn the_quadruple_stage_takes_no_scale_beyond_its_range() {
    use super::insphere::side4;
    let h = f64::powi(2.0, -1000);
    let q = [[0.0, 0.0, 0.0], [h, 0.0, 0.0], [0.0, h, 0.0], [0.0, 0.0, h]];
    for x in [
        [f64::powi(2.0, -950), f64::powi(2.0, -951), 0.0],
        [f64::powi(2.0, -990), 0.0, f64::powi(2.0, -992)],
        [-f64::powi(2.0, -960), h, h],
    ] {
        let want = exact::side4_3d([&q[0], &q[1], &q[2], &q[3], &x]);
        assert_ne!(want, 0);
        assert_eq!(
            side4([&q[0], &q[1], &q[2], &q[3]], &x, &mut None),
            want,
            "{x:?}"
        );
    }
}

/// Clouds whose exact fallback met in-sphere signs below the double range
/// (finding K1 of report 17): integer points of the sphere |p|^2 = 50 (or two
/// spheres), each moved tangentially by about 1e-159 (or 1e-300), in
/// antipodal pairs so that the centring is exact, plus one inner antipodal
/// pair; and the 10-point cloud of finding K1b, which `side4_3d` refused as
/// exactly cospherical although no 5 of its points are (rational check of
/// all 252 five-subsets). Before #50 the C++ answered the first two with 125,
/// 147 and 167 simplices (the quadruple grouping gave 123, 143 and a
/// refusal). Since #50 the builder refuses all three before any sign is
/// computed: their finest bit lies more than 2^177 below their largest
/// coordinate (`exact::check_exact_range`), as the C++ builder does.
#[test]
fn clouds_beyond_the_exact_range_are_refused_up_front() {
    let six = [
        1.9870000000000002e-159,
        1.0,
        7.0,
        -1.9870000000000002e-159,
        -1.0,
        -7.0,
        1.0,
        2.087e-159,
        7.0,
        -1.0,
        -2.087e-159,
        -7.0,
        -0.10273031149876855,
        -0.041859320309911796,
        -0.7901942646416045,
        0.10273031149876855,
        0.041859320309911796,
        0.7901942646416045,
    ];
    let six300 = [
        8.77e-300,
        1.0,
        -7.0,
        -8.77e-300,
        -1.0,
        7.0,
        5.0,
        1.277e-299,
        5.0,
        -5.0,
        -1.277e-299,
        -5.0,
        -0.8371349063496085,
        -0.9712424658570333,
        0.16001201174060142,
        0.8371349063496085,
        0.9712424658570333,
        -0.16001201174060142,
    ];
    let k1b = [
        -5.0,
        -5.0,
        -3.6427936448805807e-90,
        5.0,
        5.0,
        3.6427936448805807e-90,
        -1.852515229899645e-118,
        5.0,
        5.0,
        1.852515229899645e-118,
        -5.0,
        -5.0,
        1.5183935075412306e-128,
        5.0,
        5.0,
        -1.5183935075412306e-128,
        -5.0,
        -5.0,
        -7.0,
        4.445953979611879e-143,
        -1.0,
        7.0,
        -4.445953979611879e-143,
        1.0,
        -7.0,
        1.9118137786985255e-126,
        -1.0,
        7.0,
        -1.9118137786985255e-126,
        1.0,
    ];
    let refused = |r: Result<KFoldCover, Error>| match r {
        Err(Error::InvalidInput(m)) => m.starts_with(
            "kfold_cover_complex_3d: input outside the range of the exact predicates: the \
             coordinates' lowest set bit",
        ),
        _ => false,
    };
    for k in 1..=3 {
        for coords in [&six[..], &six300[..], &k1b[..]] {
            assert!(refused(kfold_cover_complex_3d(coords, k, f64::INFINITY, 3)));
            assert!(refused(kfold_cover_complex_3d_brute_force(
                coords,
                k,
                f64::INFINITY,
                3
            )));
        }
    }
}

/// Since #50 the orientation of the exact enumeration scales the
/// differences like the other exact signs (`exact::orient3d`, as the C++'s
/// `tda_orient3d`), so a near-cospherical cloud scaled by 2^400 goes through
/// the fallback exactly as at scale 1: the same complex, every value times
/// 2^800 (the raw-coordinate orientation overflows there).
#[test]
fn the_exact_fallback_is_the_same_at_every_power_of_two_scale() {
    let s = sphere(20);
    for (e, k) in [(400, 2), (400, 3), (-300, 2)] {
        let f = f64::powi(2.0, e);
        let scaled: Vec<f64> = s.iter().map(|x| x * f).collect();
        let a = kfold_cover_complex_3d(&s, k, f64::INFINITY, 3).unwrap();
        let b = kfold_cover_complex_3d(&scaled, k, f64::INFINITY, 3).unwrap();
        assert!(a.diagnostics.used_exact_fallback && b.diagnostics.used_exact_fallback);
        assert_eq!(
            (&a.mosaic_vertices, &a.vertices, &a.offsets),
            (&b.mosaic_vertices, &b.vertices, &b.offsets),
            "2^{e}, k = {k}"
        );
        assert!(a
            .values
            .iter()
            .zip(&b.values)
            .all(|(x, y)| (x * f * f).to_bits() == y.to_bits()));
    }
}

/// 30 points of the 5^3 integer lattice (a seeded shuffle; the same input is
/// `lattice 5^3 xorshift subset k=1` of the recorded fixtures and a case of
/// archive/cpp:test/native/test_rust_kfold.cpp). Its mosaic at k = 1 has exactly zero
/// side signs of both kinds.
const TIE_LATTICE: [f64; 90] = [
    0.0, 0.0, 0.0, 2.0, 4.0, 1.0, 2.0, 2.0, 4.0, 3.0, 0.0, 3.0, 3.0, 0.0, 4.0, 4.0, 0.0, 3.0, 2.0,
    0.0, 3.0, 3.0, 0.0, 0.0, 2.0, 0.0, 0.0, 3.0, 3.0, 2.0, 2.0, 1.0, 0.0, 3.0, 4.0, 0.0, 0.0, 1.0,
    0.0, 4.0, 3.0, 1.0, 2.0, 1.0, 3.0, 3.0, 0.0, 2.0, 4.0, 2.0, 1.0, 3.0, 3.0, 0.0, 0.0, 0.0, 3.0,
    1.0, 1.0, 3.0, 3.0, 3.0, 3.0, 3.0, 3.0, 1.0, 4.0, 3.0, 3.0, 0.0, 0.0, 2.0, 3.0, 0.0, 1.0, 0.0,
    3.0, 1.0, 0.0, 3.0, 3.0, 0.0, 2.0, 4.0, 1.0, 2.0, 0.0, 0.0, 2.0, 3.0,
];

/// The side tests read an exactly zero sign as inclusion (`Ties::INCLUDE`).
/// Until 2026-10-17 the strict reading of |A_on| = 4 gave 4 mosaic vertices
/// of this lattice a positive value at k = 1 (where every vertex is at
/// radius 0) and 4 interval anomalies, which killed mutant M18 of report 13.
/// That came from the level sweep's triangulation, which the rounded lifted
/// heights made not regular for the input; with the exact heights (report
/// 34) both readings give this complex, here and on 6,000 lattice, FCC and
/// integer-sphere clouds at k = 1 to 3 (and on the perturbed exact
/// enumeration's rhomboids of this lattice and of `M1_ANOMALIES`): no input
/// is known that tells them apart on lattices; off them,
/// `side_test_ties_four_off_the_lattice` kills M18. For |A_on| = 3 it
/// assigns the same radius from another circumsphere through the same
/// points; until 2026-10-17 that moved 5 values here by up to 4 ulps (mutant
/// M19), and since the power sphere's accuracy contract (report 33) both
/// readings give the same values on this lattice (integer coordinates:
/// both computations round once). Off the lattices they need not:
/// `side_test_ties_three_off_the_lattice` kills M19.
#[test]
fn side_test_ties() {
    let full =
        |ties| kfold_cover_complex_3d_with_ties(&TIE_LATTICE, 1, f64::INFINITY, 3, ties).unwrap();
    let built = kfold_cover_complex_3d(&TIE_LATTICE, 1, f64::INFINITY, 3).unwrap();
    let include = full(Ties::INCLUDE);
    assert_eq!(built, include, "the builder's rule is inclusion");
    assert!(include.diagnostics.exact_sign_fallbacks > 0);
    let vertex_values = |c: &KFoldCover| -> Vec<f64> {
        (0..c.len())
            .filter(|&s| c.offsets[s + 1] - c.offsets[s] == 1)
            .map(|s| c.values[s])
            .collect()
    };
    // Every vertex of the k = 1 mosaic is a point, born at radius 0.
    assert!(vertex_values(&include)
        .iter()
        .all(|v| v.to_bits() == (-0.0f64).to_bits()));

    let strict4 = full(Ties {
        three: true,
        four: false,
    });
    let wrong: Vec<f64> = vertex_values(&strict4)
        .into_iter()
        .filter(|&v| v != 0.0)
        .collect();
    assert_eq!(
        wrong.len(),
        0,
        "strict |A_on| = 4 puts vertices above 0: {wrong:?}"
    );
    assert_eq!(include.diagnostics.interval_anomalies, 0);
    assert_eq!(strict4.diagnostics.interval_anomalies, 0);
    assert_eq!(strict4, include);

    let strict3 = full(Ties {
        three: false,
        four: true,
    });
    assert_eq!(
        (&strict3.vertices, &strict3.offsets),
        (&include.vertices, &include.offsets)
    );
    let moved: Vec<(f64, f64)> = include
        .values
        .iter()
        .zip(&strict3.values)
        .filter(|(a, b)| a.to_bits() != b.to_bits())
        .map(|(&a, &b)| (a, b))
        .collect();
    assert_eq!(moved.len(), 0, "{moved:?}");
}

/// Kills mutant M19 of report 13 (the `|A_on| = 3` side test made strict)
/// off the lattices (report 33). Points 1, 2 and 3 are point 0 moved along
/// the x, y and z axes, so each triangle 0ij has an exact right angle at 0
/// and the sign of `(p_i - p_0) . (p_j - p_0)` is exactly 0. Both readings
/// give the same mosaic and the same exact radii (the circumsphere of a
/// right triangle is the diametral sphere of its hypotenuse), but from
/// another sphere computation: the include reading takes edge ij's value
/// from the triangle 0ij, the strict one from the edge, and the doubles
/// differ by one ulp (both within the contract: the exact values round to
/// 0.4624212592526208, 0.3507575936535902 and 0.40800369064428077). The
/// recorded values are the include reading's, the builder's rule.
#[test]
fn side_test_ties_three_off_the_lattice() {
    let pts = [
        0.9941414234139935,
        0.11290774160688077,
        0.8545104687794864,
        1.89433602711025,
        0.11290774160688077,
        0.8545104687794864,
        0.9941414234139935,
        1.1323854081041036,
        0.8545104687794864,
        0.9941414234139935,
        0.11290774160688077,
        1.6243676309144506,
        0.6536916666326196,
        0.19665669634973137,
        0.268309853705049,
        1.4636906774689555,
        1.4175745404582378,
        0.9801358942234351,
    ];
    let built = kfold_cover_complex_3d(&pts, 1, f64::INFINITY, 3).unwrap();
    let strict3 = kfold_cover_complex_3d_with_ties(
        &pts,
        1,
        f64::INFINITY,
        3,
        Ties {
            three: false,
            four: true,
        },
    )
    .unwrap();
    assert_eq!(
        (&strict3.vertices, &strict3.offsets),
        (&built.vertices, &built.offsets)
    );
    let value = |c: &KFoldCover, e: [i32; 2]| {
        let s = (0..c.len())
            .find(|&s| c.vertices[c.offsets[s] as usize..c.offsets[s + 1] as usize] == e)
            .unwrap();
        c.values[s]
    };
    for (e, include, strict) in [
        ([1, 2], 0.4624212592526209, 0.46242125925262095),
        ([1, 3], 0.35075759365359027, 0.3507575936535903),
        ([2, 3], 0.4080036906442809, 0.408003690644281),
    ] {
        assert_eq!(value(&built, e).to_bits(), f64::to_bits(include), "{e:?}");
        assert_eq!(value(&strict3, e).to_bits(), f64::to_bits(strict), "{e:?}");
    }
    let moved = built
        .values
        .iter()
        .zip(&strict3.values)
        .filter(|(a, b)| a.to_bits() != b.to_bits())
        .count();
    assert_eq!(moved, 3);
}

/// Kills mutant M18 of report 13 (the `|A_on| = 4` side test made strict)
/// on exact triangulations (report 34). The points are `c + v`, `c - v`,
/// `c + (v_y, v_z, v_x)` and `c + (v_z, v_x, v_y)` for integers `c` and `v`
/// of 27 bits: all four lie on the sphere about `c` of squared radius `|v|^2`,
/// and `c` is the midpoint of points 0 and 1, so the circumcentre of the
/// tetrahedron lies exactly on the planes of faces 012 and 013 (the two
/// zero side signs, exact fallbacks). Both readings give the same complex
/// and the same exact values, but edge 01 takes its value from another
/// sphere computation: the include reading leaves it out of the
/// tetrahedron's interval, so it is a maximum of its own (its diametral
/// sphere, which gives the exact value 2624835332451330), the strict reading
/// puts it in the tetrahedron's interval (its four-point circumsphere,
/// 2624835332451330.5, one ulp above, as are the triangles 012 and 013 and
/// the tetrahedron under both readings). The recorded values are the include
/// reading's, the builder's rule.
const M18_RIGHT_ANGLES: [f64; 12] = [
    -10258948.0,
    -74611695.0,
    -29656176.0,
    -60072830.0,
    -6779831.0,
    -88109206.0,
    -69081821.0,
    -11469248.0,
    -33975750.0,
    -5939374.0,
    -15788822.0,
    -92798623.0,
];

#[test]
fn side_test_ties_four_off_the_lattice() {
    let p = |i: usize| -> [i64; 3] { [0, 1, 2].map(|d| M18_RIGHT_ANGLES[3 * i + d] as i64) };
    let c: [i64; 3] = [0, 1, 2].map(|d| (p(0)[d] + p(1)[d]) / 2);
    let r2 = |i: usize| -> i64 { (0..3).map(|d| (p(i)[d] - c[d]).pow(2)).sum() };
    assert!((0..3).all(|d| (p(0)[d] + p(1)[d]) % 2 == 0));
    assert!((1..4).all(|i| r2(i) == r2(0)) && r2(0) == 2624835332451330);

    let built = kfold_cover_complex_3d(&M18_RIGHT_ANGLES, 1, f64::INFINITY, 3).unwrap();
    assert_eq!(built.diagnostics.exact_sign_fallbacks, 2);
    assert_eq!(built.diagnostics.interval_anomalies, 0);
    let strict4 = kfold_cover_complex_3d_with_ties(
        &M18_RIGHT_ANGLES,
        1,
        f64::INFINITY,
        3,
        Ties {
            three: true,
            four: false,
        },
    )
    .unwrap();
    assert_eq!(
        (&strict4.vertices, &strict4.offsets),
        (&built.vertices, &built.offsets)
    );
    let value = |c: &KFoldCover, e: &[i32]| {
        let s = (0..c.len())
            .find(|&s| &c.vertices[c.offsets[s] as usize..c.offsets[s + 1] as usize] == e)
            .unwrap();
        c.values[s]
    };
    assert_eq!(value(&built, &[0, 1]), 2624835332451330.0);
    assert_eq!(value(&strict4, &[0, 1]), 2624835332451330.5);
    for s in [&[0, 1, 2][..], &[0, 1, 3], &[0, 1, 2, 3]] {
        assert_eq!(value(&built, s), 2624835332451330.5, "{s:?}");
    }
    let moved = built
        .values
        .iter()
        .zip(&strict4.values)
        .filter(|(a, b)| a.to_bits() != b.to_bits())
        .count();
    assert_eq!(moved, 1);
}

/// Seven points of the grid {0, 1, 2} x {0, 2, 4} x {0, 1, 2}. Points 1, 2,
/// 3, 4 and 5 are exactly cospherical with nothing inside, so since
/// 2026-10-16 the builder refuses this cloud at k = 2 (before, the level sweep
/// answered with a complex that is not the order-2 mosaic:
/// `tests/kfold_exact_reference.rs`). The interval sweep is pinned here on
/// the level sweep's rhomboids directly. With the builder's reading of zero
/// side signs they leave no interval anomaly. Until 2026-10-17, with the
/// test-only strict reading of |A_on| = 4, 20 of them (8 `m = 1` rhomboids
/// with a non-empty A_in) were left out of every interval, which killed
/// mutant M34 of report 13 (processing them as interval maxima); those
/// rhomboids came from level triangulations that the rounded lifted heights
/// made not regular. With the exact heights (report 34) the sweep's
/// rhomboids give no anomaly under either reading; M34 is killed by
/// `m1_rhomboids_reached_through_the_rounded_centring`.
const M1_ANOMALIES: [f64; 21] = [
    2.0, 4.0, 1.0, 2.0, 2.0, 0.0, 1.0, 4.0, 1.0, 0.0, 4.0, 2.0, 1.0, 0.0, 1.0, 2.0, 2.0, 2.0, 1.0,
    0.0, 2.0,
];

#[test]
fn m1_rhomboids_with_a_non_empty_a_in_are_never_maxima() {
    let Err(Error::InvalidInput(m)) = kfold_cover_complex_3d(&M1_ANOMALIES, 2, f64::INFINITY, 3)
    else {
        panic!("expected the refusal")
    };
    assert!(
        m.contains("point 3 lies on the sphere through points {1,2,4,5}"),
        "{m}"
    );
    let (pts, n, scale_exp) = prepare_points(&M1_ANOMALIES).unwrap();
    let mut diag = Diagnostics::default();
    let Ok(Ok(levels)) = sweep::top_rhomboids_by_levels(&pts, n, 2, &mut diag) else {
        panic!("the level sweep runs to the end")
    };
    assert!(levels.degenerate.is_some());
    let build = |ties| {
        build::from_top_rhomboids(
            &pts,
            &M1_ANOMALIES,
            n,
            2,
            &levels.tops,
            f64::INFINITY,
            3,
            diag.clone(),
            ties,
            2 * scale_exp,
        )
    };
    let built = build(Ties::INCLUDE);
    assert_eq!(built.diagnostics.interval_anomalies, 0);
    assert_eq!(built.len(), 176);
    let strict4 = build(Ties {
        three: true,
        four: false,
    });
    assert_eq!(strict4.diagnostics.interval_anomalies, 0);
    assert_eq!(
        (&strict4.vertices, &strict4.offsets),
        (&built.vertices, &built.offsets)
    );
}

/// 18 integer points (8 on the sphere |p|^2 = 81; points 10, 12, 16 and 17
/// on the plane x = -6) whose centroid, (-20, 3, -25) / 18, is not a double:
/// `prepare_points` centres them on the rounded centroid, and the centred
/// coordinates round. At k = 4 the level sweep reports a redundant site and
/// the exact enumeration answers, on those coordinates; its rhomboids leave
/// the `m = 1` rhomboid ({6, 16, 17}, {10}) out of every interval (one of 3
/// interval anomalies, with the builder's reading of zero side signs). The
/// anomaly pass gives every cell the smallest value of its cofaces. Mutant
/// M34 of report 13 (processing such rhomboids as interval maxima) gives the
/// rhomboid its one-point sphere, radius 0, and with it the mosaic vertex
/// {6, 10, 16, 17}: a value of -0 for 4 distinct points, which no k >= 2
/// complex can have (every simplex's sphere encloses k distinct points).
/// Mutant M22 (the anomaly pass taking the largest coface value) moves 5,047
/// values, among them two checked against the definition below.
///
/// The complex is not the order-4 mosaic of the input:
/// `tests/kfold_exact_reference.rs` finds 5 vertices that are not, 190
/// simplices outside every cell and 48 flat ones (the same on d95f2220,
/// whose level sweep fell back here too); at k = 3 (no anomaly), 12 outside
/// and 4 flat (28 and 9 on d95f2220).
/// That is the rounded centring (report 34, open risk 2), and the same
/// points times 9 (exact centring) build the exact mosaic at k = 1 to 4 with
/// no anomaly. So this pins only the anomaly pass's contract; when the
/// centring becomes exact, M34 needs another input. With exact centring no
/// input has reached the branch: 80,014 exactly centred builds of integer
/// shells and axis-aligned planes and lines at k = 2 to 5 (report 34), and
/// none since 2026-10-17 has reached the anomaly pass either.
const M34_ROUNDED_CENTRING: [f64; 54] = [
    -3.0, 6.0, -6.0, 4.0, 1.0, 8.0, -3.0, -6.0, 6.0, 4.0, -7.0, -4.0, 7.0, 4.0, -4.0, -4.0, 1.0,
    -8.0, -4.0, 8.0, -1.0, -1.0, -4.0, 8.0, 1.0, -4.0, 5.0, 1.0, 2.0, 3.0, -6.0, 4.0, -5.0, -3.0,
    -6.0, -5.0, -6.0, -11.0, -19.0, 13.0, -14.0, 4.0, -5.0, 6.0, -3.0, -3.0, 10.0, 1.0, -6.0, 6.0,
    -2.0, -6.0, 7.0, -3.0,
];

#[test]
fn m1_rhomboids_reached_through_the_rounded_centring() {
    let c = kfold_cover_complex_3d(&M34_ROUNDED_CENTRING, 4, f64::INFINITY, 3).unwrap();
    assert!(c.diagnostics.used_exact_fallback);
    assert_eq!(c.diagnostics.interval_anomalies, 3);
    let vertex = (0..c.num_mosaic_vertices())
        .find(|&v| c.mosaic_vertices[4 * v..4 * v + 4] == [6, 10, 16, 17])
        .unwrap() as i32;
    let s = (0..c.len())
        .find(|&s| c.vertices[c.offsets[s] as usize..c.offsets[s + 1] as usize] == [vertex])
        .unwrap();
    assert!(c.values[s] > 0.0, "{}", c.values[s]);
    let non_positive = c.values.iter().filter(|&&v| !(v > 0.0)).count();
    assert_eq!(non_positive, 0);
    // Two vertices of the input's mosaic, at the doubles nearest to their
    // exact R_4 (5401303/2888 and 254331/3364, from the definition): the
    // anomaly pass lowers values to the smallest coface's, and mutant M22
    // (the largest) raises these to 5065.95... and 4457.47...
    for (q, r) in [
        ([0, 1, 3, 4], 1870.2572714681442),
        ([0, 1, 4, 9], 75.60374554102259),
    ] {
        let v = (0..c.num_mosaic_vertices())
            .find(|&v| c.mosaic_vertices[4 * v..4 * v + 4] == q)
            .unwrap() as i32;
        let s = (0..c.len())
            .find(|&s| c.vertices[c.offsets[s] as usize..c.offsets[s + 1] as usize] == [v])
            .unwrap();
        assert_eq!(c.values[s], r, "{q:?}");
    }
}

/// 11 integer points inside the sphere |p|^2 = 81, then 5 integer points on
/// it with no 4 coplanar: 16 points, so the centring is exact and the five
/// stay exactly cospherical. Every quadruple of the five has the 11 inner
/// points (lower indices) strictly inside its sphere, so the exact
/// enumeration stops at k of them and never meets the fifth point's exact
/// zero, which lies on a sphere of depth >= k and cannot change the order-k
/// mosaic. Reading every point (mutant M9 of report 13) would refuse it.
/// Until 2026-10-17 the level sweep reported a redundant site at k = 3 and
/// the builder ran the enumeration; with the exact lifted heights (report
/// 34) the sweep certifies the mosaic itself, so the enumeration is called
/// here directly.
const ZERO_BEYOND_DEPTH: [f64; 48] = [
    0.0, -1.0, -2.0, -4.0, 4.0, -5.0, -6.0, 1.0, 3.0, 4.0, 6.0, -3.0, -4.0, 4.0, 4.0, -3.0, 2.0,
    0.0, -2.0, -3.0, 5.0, 5.0, 3.0, 4.0, 4.0, -5.0, 4.0, 6.0, -1.0, 1.0, -5.0, 3.0, 5.0, -3.0,
    -6.0, 6.0, 1.0, 8.0, -4.0, 3.0, 6.0, 6.0, -6.0, -3.0, 6.0, 4.0, 4.0, -7.0,
];

#[test]
fn the_exact_fallback_stops_at_depth_k() {
    let r2 = |i: usize| -> f64 { (0..3).map(|d| ZERO_BEYOND_DEPTH[3 * i + d].powi(2)).sum() };
    assert!((0..11).all(|i| r2(i) < 81.0) && (11..16).all(|i| r2(i) == 81.0));
    let (pts, n, _) = prepare_points(&ZERO_BEYOND_DEPTH).unwrap();
    let checked = sweep::top_rhomboids_brute_force(&pts, n, 3, true)
        .expect("the exact enumeration stops before the zero beyond depth k");
    let perturbed = sweep::top_rhomboids_brute_force(&pts, n, 3, false).unwrap();
    assert_eq!(checked.len(), perturbed.len());
    let c = kfold_cover_complex_3d(&ZERO_BEYOND_DEPTH, 3, f64::INFINITY, 3).unwrap();
    assert!(!c.diagnostics.used_exact_fallback);
    // The answer is the perturbed exact enumeration's, which reads every
    // point (and never refuses).
    let b = kfold_cover_complex_3d_brute_force(&ZERO_BEYOND_DEPTH, 3, f64::INFINITY, 3).unwrap();
    assert!(same_complex(&c, &b));
}

/// Ties in the affine-rank check. The farthest points (norm 5) tie, and the
/// off-plane point (1, 2, t) has large in-plane components, so which tied
/// point becomes the first axis decides the rank near the tolerance: with
/// the first of the tied points (the C++ rule, `norm2 > best`) the first
/// cloud has rank 3 and the second rank 2; with the last (mutant M3 of
/// report 13) the reverse.
#[test]
fn rank_ties_go_to_the_first_point() {
    let a = [
        5.0, 0.0, 0.0, 0.0, 5.0, 0.0, -4.0, -3.0, 0.0, -5.0, 0.0, 0.0, 1.0, 2.0, 7e-11,
    ];
    let c = [
        5.0, 0.0, 0.0, -4.0, -3.0, 0.0, 3.0, -4.0, 0.0, -5.0, 0.0, 0.0, 1.0, 2.0, 6.2e-11,
    ];
    assert_eq!(
        kfold_cover_complex_3d(&a, 1, f64::INFINITY, 3)
            .unwrap()
            .len(),
        23
    );
    let Err(Error::InvalidInput(m)) = kfold_cover_complex_3d(&c, 1, f64::INFINITY, 3) else {
        panic!("expected the rank refusal")
    };
    assert!(m.contains("(got rank 2)"), "{m}");
}

/// The rank-3 test is strict: an octahedron whose third axis has squared
/// half-length exactly the tolerance `1e-22 * extent^2` (extent 1 + 2^-20,
/// so both sides are the same double) is flat. Reading `>=` there (mutant N4
/// of report 13) builds it.
#[test]
fn rank_three_needs_a_residual_above_the_tolerance() {
    let a = 1.0 + f64::powi(2.0, -20);
    let c = 1.000_000_953_674_316_4e-11;
    assert_eq!(c * c, 1e-22 * (a * a));
    let pts = [
        a, 0.0, 0.0, -a, 0.0, 0.0, 0.0, 0.5, 0.0, 0.0, -0.5, 0.0, 0.0, 0.0, c, 0.0, 0.0, -c,
    ];
    let Err(Error::InvalidInput(m)) = kfold_cover_complex_3d(&pts, 1, f64::INFINITY, 3) else {
        panic!("expected the rank refusal")
    };
    assert!(m.contains("(got rank 2)"), "{m}");
    let mut taller = pts;
    taller[14] = f64::from_bits(c.to_bits() + 1);
    taller[17] = -taller[14];
    assert!(kfold_cover_complex_3d(&taller, 1, f64::INFINITY, 3).is_ok());
}

/// EO'20's radius is a constrained sphere minimum, not the radius zero of
/// a singleton A_on. Here a sphere through (0,0,0) enclosing (2,0,0)
/// has squared radius at least 1, attained by centre (1,0,0). Thus the
/// singleton cannot supply an interval maximum of radius zero (M34).
#[test]
fn singleton_contact_with_an_enclosed_point_cannot_supply_a_zero_maximum() {
    let coords = [0.0, 0.0, 0.0, 2.0, 0.0, 0.0];
    assert!(build::interval_maximum_radius(&coords, &[1], &[0], 0).is_none());
    let (r, _) = build::interval_maximum_radius(&coords, &[], &[0, 1], 0).unwrap();
    assert_eq!(r, 1.0); // the exact two-contact minimum
}

/// A missing face belongs to the earliest sublevel of any incident coface.
/// Three contact edges from the origin to (2,0,0), (0,4,0), (0,0,6)
/// have exact squared radii 1,4,9; the missing vertex enters at 1, in
/// either traversal order, rather than at 9 (M22).
#[test]
fn anomaly_repair_uses_the_first_incident_sublevel() {
    let coords = [0.0, 0.0, 0.0, 2.0, 0.0, 0.0, 0.0, 4.0, 0.0, 0.0, 0.0, 6.0];
    for order in [[1, 2, 3], [3, 2, 1]] {
        let mut radius = f64::NAN;
        for a in order {
            let (r, _) = build::interval_maximum_radius(&coords, &[], &[0, a], 0).unwrap();
            build::lower_to_coface(&mut radius, r);
        }
        assert_eq!(radius, 1.0);
    }
}
