//! The accuracy contract where it is hardest: values outside the normal
//! range (report 33). There the contract is the nearest double, so a value
//! rounded in one unit and then scaled into the subnormals (two roundings)
//! breaks it. Checked against the exact reference of `tests/exact_reference/`
//! for the power sphere, the weighted alpha filtration and the k-fold cover
//! at k = 1 (whose values on a Delaunay triangulation are the alpha values).

#![allow(clippy::needless_range_loop)]

mod exact_reference;

use exact_reference::*;
use std::collections::HashMap;
use tda_core::alpha::weighted::weighted_alpha_filtration;
use tda_core::geometry::power_sphere::{power_sphere, WeightedPoint};
use tda_core::kfold::kfold_cover_complex_3d;

/// splitmix64.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn unit(&mut self) -> f64 {
        (self.next() >> 11) as f64 / 9_007_199_254_740_992.0
    }
}

fn pow2(e: i32) -> f64 {
    let mut v = 1.0f64;
    let step = if e < 0 { 0.5 } else { 2.0 };
    for _ in 0..e.unsigned_abs() {
        v *= step;
    }
    v
}

/// The cloud of an external review of c757fd1a: the diametral sphere of edge
/// [0, 1] is empty, so its value is `|p1 - p0|^2 / 4 = (1/2 + 2^-56)
/// 2^-1074`, whose nearest double is 2^-1074. Rounding it at the cloud's
/// scale first (to `2^-1075` exactly in those units, a tie) and then
/// scaling gave 0.
fn review_cloud() -> Vec<f64> {
    let s = pow2(-537);
    vec![
        0.0,
        0.0,
        0.0,
        s,
        s,
        s * pow2(-27),
        0.0,
        4.0 * s,
        0.0,
        0.0,
        0.0,
        4.0 * s,
    ]
}

#[test]
fn a_k_fold_edge_just_above_half_the_smallest_subnormal_is_the_smallest_subnormal() {
    let c = kfold_cover_complex_3d(&review_cloud(), 1, f64::INFINITY, 3).unwrap();
    // k = 1: mosaic vertex i is point i.
    assert_eq!(c.mosaic_vertices, vec![0, 1, 2, 3]);
    let edge = (0..c.len())
        .find(|&s| c.vertices[c.offsets[s] as usize..c.offsets[s + 1] as usize] == [0, 1])
        .expect("edge [0, 1]");
    assert_eq!(c.values[edge].to_bits(), 1, "{:e}", c.values[edge]);
    // The same edge in the alpha filtration.
    let rows: Vec<f64> = review_cloud()
        .chunks(3)
        .flat_map(|p| [p[0], p[1], p[2], 0.0])
        .collect();
    let f = weighted_alpha_filtration(&rows).unwrap();
    let e = (0..f.count(1))
        .find(|&i| f.simplices[1][2 * i..2 * i + 2] == [0, 1])
        .unwrap();
    assert_eq!(f.values[1][e].to_bits(), 1, "{:e}", f.values[1][e]);
}

/// 1 to 4 weighted points at scales whose squared radii fall around the
/// subnormal range (and on both sides of its edges).
fn subnormal_spheres() -> Vec<(String, Vec<[f64; 4]>)> {
    let mut rng = Rng(1074);
    let mut out = Vec::new();
    for trial in 0..3000usize {
        let m = 2 + trial % 3;
        // Squared radii near 2^(2 e): e from -545 to -508.
        let e = -545 + (trial / 3 % 38) as i32;
        let s = pow2(e);
        let weighted = trial % 5 == 0;
        let rows: Vec<[f64; 4]> = (0..m)
            .map(|_| {
                let w = if weighted { s * s * rng.unit() } else { 0.0 };
                [s * rng.unit(), s * rng.unit(), s * rng.unit(), w]
            })
            .collect();
        out.push((format!("{m} points at 2^{e} #{trial}"), rows));
    }
    out
}

#[test]
fn power_spheres_in_the_subnormal_range_are_the_nearest_doubles() {
    let mut bad = Vec::new();
    let mut subnormal = 0;
    for (name, rows) in subnormal_spheres() {
        let wps: Vec<WeightedPoint> = rows
            .iter()
            .map(|r| WeightedPoint {
                p: [r[0], r[1], r[2]],
                w: r[3],
            })
            .collect();
        let got = power_sphere(&wps).unwrap().r2;
        let exact = squared_radius(&rows);
        let r = exact.round();
        subnormal += (r != 0.0 && r.abs() < f64::MIN_POSITIVE) as usize;
        if !within_contract(&exact, got) {
            bad.push(format!("{name}: {got:e}, nearest {r:e}"));
        }
    }
    assert!(subnormal > 500, "only {subnormal} subnormal radii");
    assert!(
        bad.is_empty(),
        "{} outside the contract, e.g.\n{}",
        bad.len(),
        bad[..bad.len().min(8)].join("\n")
    );
}

/// Clouds whose values straddle the subnormal range.
fn subnormal_clouds() -> Vec<(String, Vec<f64>)> {
    let mut rng = Rng(537);
    let mut out = Vec::new();
    for e in [-512, -520, -527, -531, -534, -537, -540] {
        for weighted in [false, true] {
            let s = pow2(e);
            let rows: Vec<f64> = (0..40)
                .flat_map(|_| {
                    let w = if weighted {
                        0.01 * s * s * rng.unit()
                    } else {
                        0.0
                    };
                    [s * rng.unit(), s * rng.unit(), s * rng.unit(), w]
                })
                .collect();
            out.push((
                format!(
                    "40 points at 2^{e}{}",
                    if weighted { ", weighted" } else { "" }
                ),
                rows,
            ));
        }
    }
    let rows: Vec<f64> = review_cloud()
        .chunks(3)
        .flat_map(|p| [p[0], p[1], p[2], 0.0])
        .collect();
    out.push(("the review's four points".into(), rows));
    out
}

fn complex_of(f: &tda_core::alpha::Filtration) -> Complex<'_> {
    Complex {
        top: f.dimension as usize,
        simplices: [
            &f.simplices[0],
            &f.simplices[1],
            &f.simplices[2],
            &f.simplices[3],
        ],
        facets: [&f.facets[0], &f.facets[1], &f.facets[2], &f.facets[3]],
    }
}

#[test]
fn alpha_and_k_fold_values_in_the_subnormal_range_are_the_nearest_doubles() {
    let mut failures = Vec::new();
    let mut subnormal = 0;
    for (name, rows) in subnormal_clouds() {
        let f = weighted_alpha_filtration(&rows).unwrap();
        let cx = complex_of(&f);
        let (exact, _) = alpha_values(&rows, &cx);
        let mut by_simplex: HashMap<Vec<u32>, usize> = HashMap::new();
        for d in 0..=cx.top {
            for i in 0..cx.count(d) {
                let r = exact[d][i].round();
                subnormal += (r != 0.0 && r.abs() < f64::MIN_POSITIVE) as usize;
                if !within_contract(&exact[d][i], f.values[d][i]) {
                    failures.push(format!(
                        "{name}: alpha dim {d} #{i}: {:e}, nearest {r:e}",
                        f.values[d][i]
                    ));
                }
                by_simplex.insert(f.simplices[d][(d + 1) * i..(d + 1) * (i + 1)].to_vec(), i);
            }
        }
        // k = 1 on the unweighted clouds: the mosaic is the Delaunay
        // triangulation (uniform points), valued by the smallest empty
        // sphere, which is the alpha value.
        if rows.chunks(4).all(|r| r[3] == 0.0) && is_delaunay(&rows, &cx) {
            let coords: Vec<f64> = rows.chunks(4).flat_map(|r| [r[0], r[1], r[2]]).collect();
            let c = kfold_cover_complex_3d(&coords, 1, f64::INFINITY, 3).unwrap();
            for s in 0..c.len() {
                let v: Vec<u32> = c.vertices[c.offsets[s] as usize..c.offsets[s + 1] as usize]
                    .iter()
                    .map(|&x| c.mosaic_vertices[x as usize] as u32)
                    .collect();
                let d = v.len() - 1;
                let Some(&i) = by_simplex.get(&v) else {
                    failures.push(format!(
                        "{name}: k-fold simplex {v:?} is not in the alpha complex"
                    ));
                    continue;
                };
                // Values beyond the builder's bound are +inf by design.
                let bound = c.diagnostics.squared_radius_bound;
                if c.values[s] == f64::INFINITY && exact[d][i].round() >= bound * (1.0 - 1e-9) {
                    continue;
                }
                if !within_contract(&exact[d][i], c.values[s]) {
                    failures.push(format!(
                        "{name}: k-fold {v:?}: {:e}, nearest {:e}",
                        c.values[s],
                        exact[d][i].round()
                    ));
                }
            }
        }
    }
    assert!(subnormal > 100, "only {subnormal} subnormal values");
    assert!(
        failures.is_empty(),
        "{} values outside the contract, e.g.\n{}",
        failures.len(),
        failures[..failures.len().min(10)].join("\n")
    );
}

/// No value is NaN, on any input the builders accept (report 33). Until
/// 2026-10-17 the power sphere's arithmetic overflowed to NaN on huge
/// weights or coordinates (weights near 2^1022, coordinates near 1e154),
/// and every alpha entry point refused such input; now each value is the
/// power sphere's (finite, or the nearest double: `+-inf` beyond the range,
/// `+inf` without a sphere), a vertex's `-w`, or a minimum, maximum or copy
/// of those. Checked over clouds from 2^-1000 to 2^1000 with weights up to
/// the largest doubles; a refusal (the triangulation's range checks) is
/// allowed, a NaN is not.
#[test]
fn no_value_is_nan_on_extreme_inputs() {
    let mut rng = Rng(0x0BAD_F00D);
    let (mut built, mut refused, mut infinite) = (0usize, 0usize, 0usize);
    for trial in 0..400usize {
        let e = -1000 + (trial % 41) as i32 * 50;
        let s = pow2(e);
        let n = 5 + trial % 20;
        let heavy = trial % 3;
        let rows: Vec<f64> = (0..n)
            .flat_map(|i| {
                let w = match heavy {
                    0 => 0.0,
                    1 => s * s * rng.unit(),
                    // One site with a weight near the largest double.
                    _ if i == 0 => f64::MAX * (0.25 + 0.75 * rng.unit()),
                    _ => 0.0,
                };
                [
                    s * rng.unit(),
                    s * rng.unit(),
                    s * rng.unit(),
                    if w.is_finite() { w } else { 0.0 },
                ]
            })
            .collect();
        match weighted_alpha_filtration(&rows) {
            Ok(f) => {
                built += 1;
                for d in 0..=f.dimension.max(0) as usize {
                    for &v in &f.values[d] {
                        assert!(!v.is_nan(), "trial {trial}: alpha value NaN");
                        infinite += v.is_infinite() as usize;
                    }
                }
            }
            Err(_) => refused += 1,
        }
        if heavy == 0 && n >= 6 {
            let coords: Vec<f64> = rows.chunks(4).flat_map(|r| [r[0], r[1], r[2]]).collect();
            for k in 1..=2 {
                if let Ok(c) = kfold_cover_complex_3d(&coords, k, f64::INFINITY, 3) {
                    assert!(
                        c.values.iter().all(|v| !v.is_nan()),
                        "trial {trial} k={k}: k-fold NaN"
                    );
                }
            }
        }
    }
    assert!(built > 300, "built {built}, refused {refused}");
    assert!(infinite > 0, "no value beyond the range was reached");
}
