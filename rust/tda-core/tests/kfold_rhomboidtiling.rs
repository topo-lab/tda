//! The Rust k-fold cover builder against an oracle independent of every
//! builder in this repository: the order-k Delaunay mosaics of
//! geoo89/rhomboidtiling (CGAL, exact arithmetic), recorded as
//! `fixtures/kfold/rhomboidtiling.txt`. That file is a byte-for-byte copy of
//! `archive/cpp:test/native/kfold_fixture.txt` (written by
//! `archive/cpp:test/native/gen_kfold_fixture.py` from the oracle's CLI with
//! 17 significant digits; rhomboidtiling is used as a fixture generator only,
//! never vendored), so that the checks of
//! `archive/cpp:test/native/test_kfold.cpp` that used it outlive the C++
//! suite:
//!
//! * `kfold_matches_the_rhomboidtiling_oracle`: 15 FULL cases (the reference
//!   example, uniform clouds of 20 and 50 points, jittered FCC and HCP close
//!   packings of 48 points; k = 1 to 4): every cell below the case's cutoff,
//!   by its k-subsets, with its squared radius (relative 1e-11, 1e-7 on the
//!   lattices, as measured on the C++), and the mosaic's cell counts per
//!   dimension over all radii;
//! * `kfold_cell_counts_match_the_oracle_at_scale`: 10 SUMMARY cases (200
//!   uniform points, FCC/HCP at 128 and 512 points; k = 2 to 4), cell counts;
//! * `kfold_reproduces_the_fcc_hcp_discrimination`: the H0 signature of
//!   Osang–Edelsbrunner–Saadatfar (Soft Matter 17, 2021) that tells FCC from
//!   HCP in the 4-fold cover of the n = 512 packings.
//!
//! (`kfold_cpp_builder.rs` pins the Rust builder's bits on the same clouds to
//! the C++ builder's; this file keeps the independent oracle.)
//!
//! The C and C++ named here (`archive/cpp:test/native/…`,
//! `archive/cpp:benchmarks/…/*.cpp`, `archive/cpp:rust/tda-core-c`) left main
//! on 2026-10-16 and are on the branch `archive/cpp` (tag
//! `archive/cpp-2026-10-16`); main keeps the fixtures recorded from them,
//! which this file checks.

use std::collections::BTreeMap;

use tda_core::kfold::{kfold_cover_complex_3d, KFoldCover};

struct Cell {
    a_in: Vec<i32>,
    a_on: Vec<i32>,
    radius: f64,
}

struct Case {
    name: String,
    k: i32,
    cutoff: f64,
    points: Vec<f64>,
    dim_counts: [usize; 4],
    cells: Vec<Cell>,
}

struct Fixture {
    full: Vec<Case>,
    summary: Vec<Case>,
}

fn fixture() -> Fixture {
    let path = format!(
        "{}/tests/fixtures/kfold/rhomboidtiling.txt",
        env!("CARGO_MANIFEST_DIR")
    );
    let text = std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{path}: {e}"));
    let mut lines = text
        .lines()
        .filter(|l| !l.is_empty() && !l.starts_with('#'));
    let nums = |s: &str| -> Vec<f64> {
        s.split_whitespace()
            .map(|t| t.parse().unwrap_or_else(|e| panic!("{t}: {e}")))
            .collect()
    };
    let mut fx = Fixture {
        full: Vec::new(),
        summary: Vec::new(),
    };
    let (mut n_full, mut n_summary) = (0, 0);
    while let Some(line) = lines.next() {
        let f: Vec<&str> = line.split_whitespace().collect();
        match f[0] {
            "CASES" => {
                n_full = f[1].parse().unwrap();
                n_summary = f[2].parse().unwrap();
            }
            "FULL" => {
                let n_points: usize = f[4].parse().unwrap();
                let n_cells: usize = f[5].parse().unwrap();
                let points = nums(lines.next().unwrap());
                assert_eq!(points.len(), 3 * n_points, "{line}");
                let cells = (0..n_cells)
                    .map(|_| {
                        let v: Vec<&str> = lines.next().unwrap().split_whitespace().collect();
                        let n_in: usize = v[0].parse().unwrap();
                        let n_on: usize = v[1].parse().unwrap();
                        let ids = |r: std::ops::Range<usize>| -> Vec<i32> {
                            v[r].iter().map(|t| t.parse().unwrap()).collect()
                        };
                        assert_eq!(v.len(), 3 + n_in + n_on);
                        Cell {
                            a_in: ids(2..2 + n_in),
                            a_on: ids(2 + n_in..2 + n_in + n_on),
                            radius: v[2 + n_in + n_on].parse().unwrap(),
                        }
                    })
                    .collect();
                fx.full.push(Case {
                    name: f[1].to_string(),
                    k: f[2].parse().unwrap(),
                    cutoff: f[3].parse().unwrap(),
                    points,
                    dim_counts: [6, 7, 8, 9].map(|i| f[i].parse().unwrap()),
                    cells,
                });
            }
            "SUMMARY" => {
                let n_points: usize = f[3].parse().unwrap();
                let points = nums(lines.next().unwrap());
                assert_eq!(points.len(), 3 * n_points, "{line}");
                fx.summary.push(Case {
                    name: f[1].to_string(),
                    k: f[2].parse().unwrap(),
                    cutoff: f64::INFINITY,
                    points,
                    dim_counts: [4, 5, 6, 7].map(|i| f[i].parse().unwrap()),
                    cells: Vec::new(),
                });
            }
            other => panic!("unexpected record {other}"),
        }
    }
    assert_eq!((fx.full.len(), fx.summary.len()), (n_full, n_summary));
    fx
}

type Label = Vec<Vec<i32>>;

fn label(c: &KFoldCover, v: i32) -> Vec<i32> {
    let k = c.diagnostics.k;
    c.mosaic_vertices[v as usize * k..(v as usize + 1) * k].to_vec()
}

/// Each simplex as its sorted list of k-subsets (the smallest value when two
/// simplices share one).
fn labelled(c: &KFoldCover) -> BTreeMap<Label, f64> {
    let mut out: BTreeMap<Label, f64> = BTreeMap::new();
    for s in 0..c.len() {
        let ids = &c.vertices[c.offsets[s] as usize..c.offsets[s + 1] as usize];
        let mut key: Label = ids.iter().map(|&x| label(c, x)).collect();
        key.sort();
        let v = c.values[s];
        out.entry(key).and_modify(|w| *w = w.min(v)).or_insert(v);
    }
    out
}

/// archive/cpp:test/native/test_kfold.cpp's `expand_oracle_cell`: the
/// generation-g slice { A_in ∪ Q : Q ⊆ A_on, |Q| = g } of a rhomboid, the
/// generation-2 octahedron of a 4-rhomboid split along the main diagonal as
/// the builder splits it.
fn expand(cell: &Cell, k: i32, out: &mut BTreeMap<Label, f64>) {
    let m = cell.a_on.len();
    let g = k as usize - cell.a_in.len();
    let vertex = |mask: usize| -> Vec<i32> {
        let mut v = cell.a_in.clone();
        for (b, &p) in cell.a_on.iter().enumerate() {
            if (mask >> b) & 1 == 1 {
                v.push(p);
            }
        }
        v.sort();
        v
    };
    let mut add = |mut key: Label| {
        key.sort();
        out.entry(key)
            .and_modify(|w| *w = w.min(cell.radius))
            .or_insert(cell.radius);
    };
    if m == 0 || g == 0 || g == m {
        add(vec![vertex(if g == m { (1 << m) - 1 } else { 0 })]);
        return;
    }
    if m == 4 && g == 2 {
        let (d0, d1) = (vertex(0b0011), vertex(0b1100));
        let eq = [0b0101, 0b1001, 0b1010, 0b0110].map(vertex);
        add(vec![d0.clone(), d1.clone()]);
        for t in 0..4 {
            add(vec![d0.clone(), d1.clone(), eq[t].clone()]);
            add(vec![
                d0.clone(),
                d1.clone(),
                eq[t].clone(),
                eq[(t + 1) % 4].clone(),
            ]);
        }
        return;
    }
    add((0..1usize << m)
        .filter(|mask| mask.count_ones() as usize == g)
        .map(vertex)
        .collect());
}

/// (only ours, only the oracle's, worst relative difference), ignoring
/// values above `cutoff` on either side.
fn compare(a: &BTreeMap<Label, f64>, b: &BTreeMap<Label, f64>, cutoff: f64) -> (usize, usize, f64) {
    let (mut only_a, mut only_b, mut worst) = (0, 0, 0.0f64);
    for (key, &va) in a {
        if va > cutoff || va.is_nan() {
            continue;
        }
        match b.get(key) {
            Some(&vb) if vb <= cutoff => {
                let scale = va.abs().max(vb.abs()).max(1e-12);
                worst = worst.max((va - vb).abs() / scale);
            }
            _ => only_a += 1,
        }
    }
    for (key, &vb) in b {
        if vb <= cutoff && !a.get(key).is_some_and(|&va| va <= cutoff) {
            only_b += 1;
        }
    }
    (only_a, only_b, worst)
}

#[test]
fn kfold_matches_the_rhomboidtiling_oracle() {
    let fx = fixture();
    assert_eq!(fx.full.len(), 15);
    let mut failures = Vec::new();
    for c in &fx.full {
        let built = kfold_cover_complex_3d(&c.points, c.k, f64::INFINITY, 3)
            .unwrap_or_else(|e| panic!("{}: {e:?}", c.name));
        let mut oracle = BTreeMap::new();
        for cell in &c.cells {
            expand(cell, c.k, &mut oracle);
        }
        let (only_a, only_b, worst) = compare(&labelled(&built), &oracle, c.cutoff);
        let lattice = c.name.starts_with("fcc") || c.name.starts_with("hcp");
        let tol = if lattice { 1e-7 } else { 1e-11 };
        let counts = built.diagnostics.mosaic_cells_by_dim;
        if only_a != 0
            || only_b != 0
            || worst >= tol
            || worst.is_nan()
            || counts != c.dim_counts
            || built.diagnostics.interval_anomalies != 0
        {
            failures.push(format!(
                "{} (k={}): only ours {only_a}, only oracle {only_b}, worst rel {worst:.3e} (tol {tol:e}); \
                 dims ours {counts:?} vs oracle {:?}; anomalies {}",
                c.name, c.k, c.dim_counts, built.diagnostics.interval_anomalies
            ));
        }
    }
    assert!(failures.is_empty(), "{failures:#?}");
}

#[test]
fn kfold_cell_counts_match_the_oracle_at_scale() {
    let fx = fixture();
    assert_eq!(fx.summary.len(), 10);
    let mut failures = Vec::new();
    for c in &fx.summary {
        let built = kfold_cover_complex_3d(&c.points, c.k, f64::INFINITY, 3)
            .unwrap_or_else(|e| panic!("{}: {e:?}", c.name));
        let counts = built.diagnostics.mosaic_cells_by_dim;
        if counts != c.dim_counts || built.diagnostics.interval_anomalies != 0 {
            failures.push(format!(
                "{} (k={}): ours {counts:?} vs oracle {:?}, anomalies {}",
                c.name, c.k, c.dim_counts, built.diagnostics.interval_anomalies
            ));
        }
    }
    assert!(failures.is_empty(), "{failures:#?}");
}

/// H0 persistence of the filtration by union-find with the elder rule
/// (archive/cpp:test/native/test_kfold.cpp's `h0_persistence`).
fn h0_persistence(c: &KFoldCover) -> Vec<(f64, f64)> {
    let nv = c.diagnostics.num_mosaic_vertices;
    let mut birth = vec![0.0; nv];
    let mut parent: Vec<usize> = (0..nv).collect();
    fn find(parent: &mut [usize], mut x: usize) -> usize {
        while parent[x] != x {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        x
    }
    let mut edges = Vec::new();
    for s in 0..c.len() {
        let ids = &c.vertices[c.offsets[s] as usize..c.offsets[s + 1] as usize];
        match ids.len() {
            1 => birth[ids[0] as usize] = c.values[s],
            2 => edges.push((c.values[s], ids[0] as usize, ids[1] as usize)),
            _ => {}
        }
    }
    edges.sort_by(|x, y| x.0.partial_cmp(&y.0).unwrap());
    let mut features = Vec::new();
    for (f, a, b) in edges {
        let (mut ra, mut rb) = (find(&mut parent, a), find(&mut parent, b));
        if ra == rb {
            continue;
        }
        if birth[ra] <= birth[rb] {
            std::mem::swap(&mut ra, &mut rb);
        }
        parent[ra] = rb; // the younger component dies
        features.push((birth[ra], f));
    }
    features
}

fn density(features: &[(f64, f64)], birth: f64, death: f64, n: usize) -> f64 {
    let hits = features
        .iter()
        .filter(|(b, d)| (b - birth).abs() < 0.01 && (d - death).abs() < 0.01)
        .count();
    hits as f64 / n as f64
}

#[test]
fn kfold_reproduces_the_fcc_hcp_discrimination() {
    // In squared-radius coordinates: A = (6/16, 4/6) present in HCP and absent
    // in FCC; B = (6/16, 3/4) about twice as frequent in FCC. Measured through
    // the C++ builder: A = 0.000 (FCC) / 0.574 (HCP), B = 1.338 / 0.764.
    let fx = fixture();
    let (mut a, mut b) = ([-1.0f64; 2], [-1.0f64; 2]);
    for c in &fx.summary {
        let slot = if c.name.starts_with("fcc512") {
            0
        } else if c.name.starts_with("hcp512") {
            1
        } else {
            continue;
        };
        let n = c.points.len() / 3;
        let built = kfold_cover_complex_3d(&c.points, c.k, 4.0, 3).unwrap();
        let features = h0_persistence(&built);
        a[slot] = density(&features, 0.375, 2.0 / 3.0, n);
        b[slot] = density(&features, 0.375, 0.75, n);
    }
    let report = format!(
        "FCC A={:.3} B={:.3} | HCP A={:.3} B={:.3}",
        a[0], b[0], a[1], b[1]
    );
    assert!(a[0] >= 0.0 && a[1] >= 0.0, "both clouds found: {report}");
    assert_eq!(a[0], 0.0, "A absent in FCC: {report}");
    assert!(a[1] > 0.5, "A present in HCP: {report}");
    assert!(b[0] > 1.2, "B frequent in FCC: {report}");
    assert!(b[1] < 0.9, "B rarer in HCP: {report}");
    let ratio = b[0] / b[1];
    assert!(ratio > 1.6 && ratio < 1.9, "B ratio {ratio}: {report}");
}
