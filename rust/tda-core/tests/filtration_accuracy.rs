//! The accuracy contract of the filtration values (rust-port-2026-10, report
//! 33), against the exact reference of `tests/exact_reference/`:
//!
//! * the power sphere's squared radius (`geometry::power_sphere`, which the
//!   weighted alpha and k-fold builders use) is within `2^-44` of the exact
//!   one, relatively (the nearest double where that is not a normal number),
//!   on clouds chosen to be hard for it: near-flat and
//!   near-collinear simplices, far from the origin, extreme scales,
//!   lattices, weights, exactly dependent points;
//! * every value of the weighted alpha filtration is within `2^-44` of the
//!   definition's exact value (exact Gabriel tests, exact radii), and the
//!   persistence pairs of the builder's order are those of the exact
//!   values' order, simplex for simplex.
//!
//! The k-fold cover's radii are checked against its own exact reference in
//! `tests/kfold_exact_reference.rs`. `survey` (ignored) prints the
//! comparison on the benchmark clouds of report 33.

#![allow(clippy::needless_range_loop)]

mod exact_reference;

use exact_reference::*;
use std::cmp::Ordering;
use tda_core::alpha::order::filtration_order;
use tda_core::alpha::weighted::weighted_alpha_filtration;
use tda_core::alpha::{Bulk, Filtration, FiltrationOrder};
use tda_core::geometry::power_sphere::{power_sphere, WeightedPoint};

/// The contract: `|value - exact| <= 2^-44 |exact|`.
const BOUND: f64 = 1.0 / 17_592_186_044_416.0;

/// splitmix64: the same doubles on every platform.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// Uniform in [0, 1) on the 2^-53 grid.
    fn unit(&mut self) -> f64 {
        (self.next() >> 11) as f64 / 9_007_199_254_740_992.0
    }
}

/// The contract: within `2^-44` of the exact value, relatively, when that
/// value's nearest double is a normal number; that nearest double
/// otherwise (zero of either sign, subnormal, `+-inf`, or `+inf` for no
/// sphere). A single point's `-w` is `-0` for `w = 0`.
fn within(exact: &Val, got: f64) -> bool {
    let r = exact.round();
    if r == 0.0 {
        return got == 0.0;
    }
    if r.is_infinite() || r.abs() < f64::MIN_POSITIVE {
        return got.to_bits() == r.to_bits();
    }
    exact.rel_err(got) <= BOUND
}

// ---- the power sphere ------------------------------------------------------

/// Weighted point sets of 1 to 4 points that stress the squared radius.
fn sphere_corpus() -> Vec<(String, Vec<[f64; 4]>)> {
    let mut rng = Rng(20261017);
    let mut out = Vec::new();
    let unit3 = |rng: &mut Rng| [rng.unit(), rng.unit(), rng.unit()];
    for trial in 0..4000usize {
        let m = 1 + trial % 4;
        let kind = (trial / 4) % 10;
        let mut p: Vec<[f64; 3]> = (0..m).map(|_| unit3(&mut rng)).collect();
        let mut w = vec![0.0f64; m];
        let name;
        match kind {
            0 => name = "uniform",
            1 => {
                // The last point near the hyperplane of the others (a
                // near-flat tetrahedron or a near-collinear triangle).
                name = "near-flat";
                if m >= 3 {
                    let (a, b) = (rng.unit(), rng.unit());
                    let h = f64::powi(2.0, -((10 + trial % 40) as i32));
                    for c in 0..3 {
                        let mut x = p[0][c] + a * (p[1][c] - p[0][c]);
                        if m == 4 {
                            x += b * (p[2][c] - p[0][c]);
                        }
                        p[m - 1][c] = x + h * (rng.unit() - 0.5);
                    }
                }
            }
            2 => {
                name = "far";
                for q in &mut p {
                    for x in q.iter_mut() {
                        *x += 1e6;
                    }
                }
            }
            3 => {
                name = "lattice";
                for q in &mut p {
                    for x in q.iter_mut() {
                        *x = (8.0 * *x).floor();
                    }
                }
            }
            4 => {
                name = "weighted";
                for x in &mut w {
                    *x = 0.01 * rng.unit();
                }
            }
            5 => {
                // Weights that put the sphere's squared radius near 0 or
                // below.
                name = "heavy";
                for x in &mut w {
                    *x = 0.5 * rng.unit();
                }
            }
            6 => {
                name = "tiny";
                for q in &mut p {
                    for x in q.iter_mut() {
                        *x *= f64::powi(2.0, -600);
                    }
                }
            }
            7 => {
                name = "huge";
                for q in &mut p {
                    for x in q.iter_mut() {
                        *x *= f64::powi(2.0, 500);
                    }
                }
            }
            8 => {
                // Exactly dependent: a repeated point or an exact midpoint.
                name = "dependent";
                if m >= 2 {
                    let mid = [0, 1, 2].map(|c| 0.5 * (p[0][c] + p[1][c]));
                    p[m - 1] = if trial % 8 < 4 { p[0] } else { mid };
                }
            }
            _ => {
                // Clustered: extent 1e-6 at 0.5.
                name = "cluster";
                for q in &mut p {
                    for x in q.iter_mut() {
                        *x = 0.5 + 1e-6 * *x;
                    }
                }
            }
        }
        let rows = p
            .iter()
            .zip(&w)
            .map(|(q, &w)| [q[0], q[1], q[2], w])
            .collect();
        out.push((format!("{name} {m} #{trial}"), rows));
    }
    out
}

#[test]
fn power_sphere_squared_radius_is_within_the_contract() {
    let mut bad = Vec::new();
    for (name, rows) in sphere_corpus() {
        let wps: Vec<WeightedPoint> = rows
            .iter()
            .map(|r| WeightedPoint {
                p: [r[0], r[1], r[2]],
                w: r[3],
            })
            .collect();
        let got = power_sphere(&wps).unwrap().r2;
        let exact = squared_radius(&rows);
        if !within(&exact, got) {
            bad.push(format!(
                "{name}: {got:e}, exact {:e} ({} ulps)",
                exact.round(),
                ulps(got, exact.round())
            ));
        }
    }
    assert!(
        bad.is_empty(),
        "{} squared radii outside 2^-44, e.g.\n{}",
        bad.len(),
        bad[..bad.len().min(8)].join("\n")
    );
}

// ---- the weighted alpha filtration ------------------------------------------

/// Clouds as `[x, y, z, w]` rows.
fn alpha_corpus() -> Vec<(&'static str, Vec<f64>)> {
    let mut rng = Rng(33);
    fn cloud(rng: &mut Rng, n: usize, f: &mut dyn FnMut(&mut Rng) -> [f64; 4]) -> Vec<f64> {
        (0..n).flat_map(|_| f(rng)).collect()
    }
    let mut out: Vec<(&'static str, Vec<f64>)> = Vec::new();
    out.push((
        "uniform 200",
        cloud(&mut rng, 200, &mut |r| [r.unit(), r.unit(), r.unit(), 0.0]),
    ));
    out.push((
        "near-flat sheet 300 (thickness 1e-6)",
        cloud(&mut rng, 300, &mut |r| {
            [r.unit(), r.unit(), 1e-6 * r.unit(), 0.0]
        }),
    ));
    out.push((
        "uniform 200 at 1e6",
        cloud(&mut rng, 200, &mut |r| {
            [1e6 + r.unit(), 1e6 + r.unit(), 1e6 + r.unit(), 0.0]
        }),
    ));
    out.push(("lattice 8^3 subset 100", {
        let mut ids: Vec<u64> = (0..512).collect();
        let mut picked = Vec::new();
        for _ in 0..100 {
            let k = (rng.next() % ids.len() as u64) as usize;
            let id = ids.swap_remove(k);
            picked.extend([(id % 8) as f64, (id / 8 % 8) as f64, (id / 64) as f64, 0.0]);
        }
        picked
    }));
    out.push(("face-centred cubic 3^3", {
        let mut v = Vec::new();
        for x in 0..3 {
            for y in 0..3 {
                for z in 0..3 {
                    for o in [
                        [0.0, 0.0, 0.0],
                        [0.5, 0.5, 0.0],
                        [0.5, 0.0, 0.5],
                        [0.0, 0.5, 0.5],
                    ] {
                        v.extend([x as f64 + o[0], y as f64 + o[1], z as f64 + o[2], 0.0]);
                    }
                }
            }
        }
        v
    }));
    out.push((
        "coplanar 150 (z = 0.25)",
        cloud(&mut rng, 150, &mut |r| [r.unit(), r.unit(), 0.25, 0.0]),
    ));
    out.push((
        "collinear 30, weighted",
        cloud(&mut rng, 30, &mut |r| {
            let t = r.unit();
            [t, 2.0 * t, 3.0 * t, 0.001 * r.unit()]
        }),
    ));
    out.push((
        "uniform 200, weights up to 1e-3",
        cloud(&mut rng, 200, &mut |r| {
            [r.unit(), r.unit(), r.unit(), 0.001 * r.unit()]
        }),
    ));
    out.push((
        "uniform 150 at 1e6, weights up to 1e-3",
        cloud(&mut rng, 150, &mut |r| {
            [
                1e6 + r.unit(),
                1e6 + r.unit(),
                1e6 + r.unit(),
                0.001 * r.unit(),
            ]
        }),
    ));
    out.push(("shell 300 (radius 1 to 1.01)", {
        let mut v = Vec::new();
        while v.len() < 4 * 300 {
            let p = [
                2.0 * rng.unit() - 1.0,
                2.0 * rng.unit() - 1.0,
                2.0 * rng.unit() - 1.0,
            ];
            let n2 = p[0] * p[0] + p[1] * p[1] + p[2] * p[2];
            if !(0.01..=1.0).contains(&n2) {
                continue;
            }
            let s = (1.0 + 0.01 * rng.unit()) / n2.sqrt();
            v.extend([s * p[0], s * p[1], s * p[2], 0.0]);
        }
        v
    }));
    out.push((
        "uniform 150 times 2^-600",
        cloud(&mut rng, 150, &mut |r| {
            let s = f64::powi(2.0, -600);
            [s * r.unit(), s * r.unit(), s * r.unit(), 0.0]
        }),
    ));
    out.push((
        "uniform 150 times 2^500",
        cloud(&mut rng, 150, &mut |r| {
            let s = f64::powi(2.0, 500);
            [s * r.unit(), s * r.unit(), s * r.unit(), 0.0]
        }),
    ));
    out
}

fn complex_of(f: &Filtration) -> Complex<'_> {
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

/// The order of the exact values (value, dimension, lexicographic).
fn exact_order(f: &Filtration, vals: &[Vec<Val>]) -> FiltrationOrder {
    let top = f.dimension as usize;
    let mut base = [0u32; 5];
    for d in 0..4 {
        base[d + 1] = base[d] + f.count(d) as u32;
    }
    let mut ids: Vec<u32> = (0..base[top + 1]).collect();
    let loc = |id: u32| FiltrationOrder::locate_in(&base, id);
    ids.sort_by(|&a, &b| {
        let ((da, ia), (db, ib)) = (loc(a), loc(b));
        vals[da][ia]
            .cmp(&vals[db][ib])
            .then(da.cmp(&db))
            .then(ia.cmp(&ib))
    });
    let mut rank = vec![FiltrationOrder::ABSENT; base[4] as usize];
    for (r, &id) in ids.iter().enumerate() {
        rank[id as usize] = r as u32;
    }
    FiltrationOrder {
        base,
        order: ids,
        rank,
    }
}

/// The pairs as `(dimension, birth simplex, death simplex)`.
fn pairs(b: &Bulk) -> Vec<(u32, u32, Option<u32>)> {
    let dg = b.persistence(2).unwrap();
    let mut out = Vec::new();
    for d in 0..dg.num_dimensions() {
        for p in dg.dimension(d) {
            out.push((
                p.dimension,
                b.order.order[p.birth_cell as usize],
                p.death_cell.map(|c| b.order.order[c as usize]),
            ));
        }
    }
    out.sort();
    out
}

#[test]
fn alpha_values_are_the_definitions_within_the_contract() {
    let mut failures = Vec::new();
    for (name, coords) in alpha_corpus() {
        let f = weighted_alpha_filtration(&coords).unwrap();
        let cx = complex_of(&f);
        let (exact, attached) = alpha_values(&coords, &cx);
        // The reference's two readings of "attached" agree here.
        let alt = alpha_values_min_over_cofaces(&cx, &exact, &attached);
        for d in 0..=cx.top {
            for i in 0..cx.count(d) {
                assert_eq!(
                    exact[d][i].cmp(&alt[d][i]),
                    Ordering::Equal,
                    "{name}: readings"
                );
            }
        }
        let mut worst = (0.0f64, 0usize, 0usize);
        let mut outside = 0usize;
        for d in 0..=cx.top {
            for i in 0..cx.count(d) {
                let got = f.values[d][i];
                if !within(&exact[d][i], got) {
                    outside += 1;
                }
                let r = exact[d][i].rel_err(got);
                if r > worst.0 {
                    worst = (r, d, i);
                }
            }
        }
        if outside > 0 {
            failures.push(format!(
                "{name}: {outside} values outside 2^-44, worst {:e} relative (dimension {}, value {:e}, exact {:e})",
                worst.0,
                worst.1,
                f.values[worst.1][worst.2],
                exact[worst.1][worst.2].round()
            ));
            continue;
        }
        // The pairs of the builder's order are the exact order's.
        let ours = Bulk {
            order: filtration_order(&f, f64::INFINITY, 3).unwrap(),
            filtration: f.clone(),
        };
        let theirs = Bulk {
            order: exact_order(&f, &exact),
            filtration: f.clone(),
        };
        if pairs(&ours) != pairs(&theirs) {
            failures.push(format!(
                "{name}: persistence pairs differ from the exact order's"
            ));
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

/// The comparison of report 33 on the benchmark clouds (`cube3d_*.bin`,
/// little-endian doubles `x y z` per point, from
/// `benchmarks/python_comparison/gen_inputs.py`), in the directory
/// `FA_INPUTS`; `FA_SIZES` (default `10000`) names the sizes.
#[test]
#[ignore = "survey: needs FA_INPUTS; prints the comparison"]
fn survey() {
    let dir = std::env::var("FA_INPUTS").expect("FA_INPUTS");
    let sizes = std::env::var("FA_SIZES").unwrap_or_else(|_| "10000".into());
    for n in sizes.split(',') {
        let bytes = std::fs::read(format!("{dir}/cube3d_{n}.bin")).unwrap();
        let pts: Vec<f64> = bytes
            .chunks_exact(8)
            .map(|c| f64::from_le_bytes(c.try_into().unwrap()))
            .collect();
        let coords: Vec<f64> = pts
            .chunks_exact(3)
            .flat_map(|p| [p[0], p[1], p[2], 0.0])
            .collect();
        let f = weighted_alpha_filtration(&coords).unwrap();
        let cx = complex_of(&f);
        let (exact, _) = alpha_values(&coords, &cx);
        let mut hist = std::collections::BTreeMap::<u32, usize>::new();
        let mut worst = 0.0f64;
        for d in 0..=cx.top {
            for i in 0..cx.count(d) {
                let u = ulps(f.values[d][i], exact[d][i].round());
                *hist.entry(64 - u.leading_zeros()).or_default() += 1;
                worst = worst.max(exact[d][i].rel_err(f.values[d][i]));
            }
        }
        let ours = Bulk {
            order: filtration_order(&f, f64::INFINITY, 3).unwrap(),
            filtration: f.clone(),
        };
        let theirs = Bulk {
            order: exact_order(&f, &exact),
            filtration: f.clone(),
        };
        let same_order = ours.order.order == theirs.order.order;
        let same_pairs = pairs(&ours) == pairs(&theirs);
        println!(
            "cube3d_{n}: {} simplices; ulps to the nearest double of the exact value, by bit length: {hist:?}; worst relative {worst:e}; same order as the exact values: {same_order}; same pairs: {same_pairs}",
            (0..=cx.top).map(|d| cx.count(d)).sum::<usize>()
        );
    }
}
