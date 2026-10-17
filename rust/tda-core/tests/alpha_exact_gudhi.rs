//! The weighted alpha complex against GUDHI's exact alpha complex on
//! degenerate and near-degenerate clouds (rust-port-2026-10, report 34).
//!
//! `fixtures/alpha_exact/gudhi_exact.tsv` was written by
//! `fixtures/alpha_exact/record_gudhi.py` with Python GUDHI 3.12.0,
//! `AlphaComplex(points, weights, precision='exact')`: CGAL's dD Delaunay
//! (regular) triangulation with exact predicates and CGAL's symbolic
//! perturbation, values computed exactly and converted to doubles. The
//! clouds: lattice subsets (integer, spaced 0.1, far from the origin,
//! weighted), face-centred cubic lattices, integer points on concentric
//! spheres, points on a sphere (rounded, so near-cospherical), sheets
//! 1e-6, 1e-9 and 1e-13 thick, a uniform cloud at 1e6 from the origin and
//! a weighted one, grids on a tilted plane and on z = 0 (exactly coplanar,
//! cocircular), decimal points on a tilted plane (not exactly coplanar),
//! weighted points on a line, and three lattices of
//! `fixtures/alpha_native/gudhi_alpha.tsv` (`cubic_5`, `fcc_6` and the
//! 6 x 6 grid). The points are stored in the fixture.
//!
//! Required per cloud:
//!
//! * the complex: the same simplices in every dimension (counts and a
//!   digest of each dimension's simplices in lexicographic order);
//! * the values: each within 2^-43 of GUDHI's, relatively (ours are within
//!   2^-44 of the exact value, report 33; GUDHI's conversion of the exact
//!   value to a double is within an ulp of it), zero and infinite values
//!   equal;
//! * the exact sweep on these simplices is monotone (the builder's
//!   monotonicity repair raises nothing; `tests/exact_reference/`);
//! * the persistence over Z/2: every pair of positive length matched to
//!   one of GUDHI's of the same dimension with birth and death within 2^-43,
//!   one to one. Pairs shorter than 2^-42 of their death are below what the
//!   values' accuracy resolves and may be on either side alone.

mod exact_reference;

use tda_core::alpha::order::filtration_order;
use tda_core::alpha::weighted::weighted_alpha_filtration;
use tda_core::alpha::Bulk;

const FIXTURE: &str = include_str!("fixtures/alpha_exact/gudhi_exact.tsv");

struct Cloud {
    name: String,
    coords: Vec<f64>,
    count: [usize; 4],
    digest: [String; 4],
    values: [Vec<f64>; 4],
    pairs: Vec<(u32, f64, f64)>,
}

fn clouds() -> Vec<Cloud> {
    let mut out: Vec<Cloud> = Vec::new();
    for line in FIXTURE.lines().filter(|l| !l.starts_with('#')) {
        let f: Vec<&str> = line.split(' ').collect();
        let num = |s: &str| s.parse::<f64>().unwrap();
        match f[0] {
            "cloud" => out.push(Cloud {
                name: f[1].to_string(),
                coords: Vec::new(),
                count: [0; 4],
                digest: Default::default(),
                values: Default::default(),
                pairs: Vec::new(),
            }),
            "p" => {
                let c = out.last_mut().unwrap();
                c.coords.extend(f[1..5].iter().map(|s| num(s)));
            }
            "count" => {
                let c = out.last_mut().unwrap();
                for d in 0..4 {
                    c.count[d] = f[1 + d].parse().unwrap();
                }
            }
            "digest" => {
                let c = out.last_mut().unwrap();
                for d in 0..4 {
                    c.digest[d] = f[1 + d].to_string();
                }
            }
            "values" => {
                let c = out.last_mut().unwrap();
                let d: usize = f[1].parse().unwrap();
                c.values[d] = f[2].split(',').map(num).collect();
            }
            "pair" => {
                let c = out.last_mut().unwrap();
                c.pairs.push((f[1].parse().unwrap(), num(f[2]), num(f[3])));
            }
            other => panic!("unknown fixture line {other}"),
        }
    }
    out
}

/// FNV-1a 64 of the vertex ids (little-endian u32), as the recorder.
fn fnv(ids: &[u32]) -> String {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for &v in ids {
        for b in v.to_le_bytes() {
            h ^= u64::from(b);
            h = h.wrapping_mul(0x0000_0100_0000_01b3);
        }
    }
    format!("{h:016x}")
}

/// Within 2^-43 relatively, or both equal (zeros, infinities).
fn close(a: f64, b: f64) -> bool {
    a == b || (a - b).abs() <= (b.abs() * (1.0 / 8_796_093_022_208.0))
}

#[test]
fn the_fixture_has_every_cloud() {
    let c = clouds();
    assert_eq!(c.len(), 27);
    for cloud in &c {
        let n = cloud.coords.len() / 4;
        assert_eq!(cloud.count[0], n, "{}", cloud.name);
        assert_eq!(cloud.values[3].len(), cloud.count[3], "{}", cloud.name);
    }
}

#[test]
fn the_complex_is_gudhis_exact_alpha_complex() {
    let mut differ = Vec::new();
    for c in clouds() {
        let f = weighted_alpha_filtration(&c.coords).unwrap();
        let top = (0..4).rev().find(|&d| c.count[d] > 0).unwrap();
        if f.dimension as usize != top {
            differ.push(format!(
                "{}: dimension {}, GUDHI {top}",
                c.name, f.dimension
            ));
            continue;
        }
        for d in 0..=top {
            let got = f.simplices[d].len() / (d + 1);
            if got != c.count[d] || fnv(&f.simplices[d]) != c.digest[d] {
                differ.push(format!(
                    "{}: dimension {d}: {got} simplices, GUDHI {}",
                    c.name, c.count[d]
                ));
            }
        }
    }
    assert!(differ.is_empty(), "{}", differ.join("\n"));
}

#[test]
fn the_values_are_gudhis_exact_values() {
    let mut differ = Vec::new();
    for c in clouds() {
        let f = weighted_alpha_filtration(&c.coords).unwrap();
        let mut bad = 0usize;
        let mut first = String::new();
        for d in 0..4 {
            if f.values[d].len() != c.values[d].len() {
                if bad == 0 {
                    first = format!(
                        "dimension {d}: {} values, GUDHI {}",
                        f.values[d].len(),
                        c.values[d].len()
                    );
                }
                bad += 1;
                continue;
            }
            for (i, (&g, &w)) in f.values[d].iter().zip(&c.values[d]).enumerate() {
                if !close(g, w) {
                    if bad == 0 {
                        first = format!("dimension {d} simplex {i}: {g:e}, GUDHI {w:e}");
                    }
                    bad += 1;
                }
            }
        }
        if bad > 0 {
            differ.push(format!("{}: {bad} values differ, first {first}", c.name));
        }
    }
    assert!(differ.is_empty(), "{}", differ.join("\n"));
}

#[test]
fn the_exact_sweep_needs_no_repair() {
    let mut repaired = Vec::new();
    for c in clouds() {
        let f = weighted_alpha_filtration(&c.coords).unwrap();
        let cx = exact_reference::Complex {
            top: f.dimension as usize,
            simplices: [
                &f.simplices[0],
                &f.simplices[1],
                &f.simplices[2],
                &f.simplices[3],
            ],
            facets: [&f.facets[0], &f.facets[1], &f.facets[2], &f.facets[3]],
        };
        let r = exact_reference::check_alpha_values(
            &c.coords,
            &cx,
            [&f.values[0], &f.values[1], &f.values[2], &f.values[3]],
        )
        .unwrap_or_else(|e| panic!("{}: {e}", c.name));
        if r > 0 {
            repaired.push(format!("{}: {r} values raised", c.name));
        }
    }
    assert!(repaired.is_empty(), "{}", repaired.join("\n"));
}

#[test]
fn the_persistence_is_gudhis() {
    // Shorter than this (relative to the death), a pair is below what the
    // values' accuracy resolves (2^-44 here, about 2^-52 in GUDHI's
    // conversion): it may be on either side alone.
    let short = |p: &(u32, f64, f64)| p.2 - p.1 <= p.2.abs() / 4_398_046_511_104.0;
    let mut differ = Vec::new();
    for c in clouds() {
        let filtration = weighted_alpha_filtration(&c.coords).unwrap();
        let order = filtration_order(&filtration, f64::INFINITY, 3).unwrap();
        let dg = Bulk { filtration, order }.persistence(2).unwrap();
        let ours: Vec<(u32, f64, f64)> = dg
            .pairs()
            .iter()
            .map(|p| (p.dimension, p.birth, p.death))
            .filter(|&(_, b, d)| d > b)
            .collect();
        let mut used = vec![false; ours.len()];
        let mut unmatched = Vec::new();
        for w in &c.pairs {
            let hit = (0..ours.len()).find(|&i| {
                !used[i] && ours[i].0 == w.0 && close(ours[i].1, w.1) && close(ours[i].2, w.2)
            });
            match hit {
                Some(i) => used[i] = true,
                None if short(w) => {}
                None => unmatched.push(format!("GUDHI's {w:?}")),
            }
        }
        for (i, o) in ours.iter().enumerate() {
            if !used[i] && !short(o) {
                unmatched.push(format!("our {o:?}"));
            }
        }
        if !unmatched.is_empty() {
            differ.push(format!(
                "{}: {} pairs of positive length, GUDHI {}; unmatched {}",
                c.name,
                ours.len(),
                c.pairs.len(),
                unmatched.join(", ")
            ));
        }
    }
    assert!(differ.is_empty(), "{}", differ.join("\n"));
}
