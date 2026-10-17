//! The Rust triangulations and exact signs against what the vendored Geogram
//! PSM computed before it was removed (2026-10-15).
//!
//! `fixtures/triangulation/geogram_triangulations.tsv` and
//! `geogram_kfold_signs.tsv` were written from Geogram's code by `historical
//! benchmarks/triangulation/record_geogram.cpp`, through the old C++ wrapper
//! (`historical test/native/geogram_oracle.hpp`); both went with the PSM and
//! are in the history of the commit "Record Geogram's outputs as fixtures for
//! the Rust triangulation tests". This file regenerates the same inputs (the
//! generators of the removed `historical
//! test/native/triangulation_families.hpp`, integer and IEEE-double
//! arithmetic only, so every platform gets the same bits) and requires the
//! same digests:
//!
//! * 900 3D inputs of nine families (lattice subsets with and without
//!   weights, jittered lattices, uniform clouds with hidden sites, the k-fold
//!   cover's order-2 sites, repeated points on the merged path) through the
//!   entry point each family names, and 400 planar inputs in general
//!   position: the set of cells and the hidden flags;
//! * about 280,000 signs of the k-fold cover's exact predicates on random,
//!   lattice and near-spherical points.
//!
//! Before the removal the same comparison ran against Geogram's code itself,
//! at 180,000 3D inputs and 80,000 planar ones (report 09 of the Topolab
//! research notes, "rust-port-2026-10").

use std::collections::HashMap;

#[path = "exact_reference/mod.rs"]
mod exact_reference;

use tda_core::triangulation::exact::{
    circumcentre_side_sign, dot_diff_sign, in_sphere_3d_sos, side4_3d,
};
use tda_core::triangulation::predicates::orient3d;
use tda_core::triangulation::{
    regular_triangulation_2d, regular_triangulation_3d, Options2, Options3,
};

// ---- the generators (of the removed historical test/native/triangulation_families.hpp) --

pub(crate) struct Rng(u64);

impl Rng {
    pub(crate) fn new(seed: u64) -> Self {
        Rng(if seed == 0 {
            0x9e37_79b9_7f4a_7c15
        } else {
            seed
        })
    }
    pub(crate) fn next(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
    pub(crate) fn below(&mut self, n: i32) -> i32 {
        ((self.next() * n as f64) as i32) % n
    }
}

pub(crate) fn fnv1a(s: &str) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for b in s.bytes() {
        h ^= u64::from(b);
        h = h.wrapping_mul(0x0000_0100_0000_01b3);
    }
    h
}

fn uniform(rng: &mut Rng, n: i32, wmax: f64) -> Vec<f64> {
    let mut c = Vec::new();
    for _ in 0..n {
        let x = rng.next();
        let y = rng.next();
        let z = rng.next();
        let w = wmax * rng.next();
        c.extend_from_slice(&[x, y, z, w]);
    }
    c
}

fn lattice_subset(
    rng: &mut Rng,
    side: i32,
    n: i32,
    weighted: bool,
    jitter: f64,
    repeats: i32,
) -> Vec<f64> {
    let cells = side * side * side;
    let mut idx: Vec<i32> = (0..cells).collect();
    for i in (1..cells).rev() {
        let j = rng.below(i + 1);
        idx.swap(i as usize, j as usize);
    }
    let mut c = Vec::new();
    for k in 0..n.min(cells) {
        let q = idx[k as usize];
        let mut p = [
            f64::from(q % side),
            f64::from((q / side) % side),
            f64::from(q / (side * side)),
        ];
        for x in &mut p {
            *x += jitter * (rng.next() - 0.5);
        }
        let w = if weighted {
            0.25 * f64::from(rng.below(4))
        } else {
            0.0
        };
        c.extend_from_slice(&[p[0], p[1], p[2], w]);
    }
    let base = (c.len() / 4) as i32;
    for _ in 0..repeats {
        let i = rng.below(base) as usize;
        let row = [c[4 * i], c[4 * i + 1], c[4 * i + 2], c[4 * i + 3]];
        c.extend_from_slice(&row);
    }
    c
}

fn order2_sites(rng: &mut Rng, m: i32) -> Vec<f64> {
    let base = uniform(rng, m, 0.0);
    let mut out = Vec::new();
    let m = m as usize;
    for a in 0..m {
        for b in a + 1..m {
            let mut loc = [0.0f64; 3];
            let mut sq = 0.0f64;
            let mut lsq = 0.0f64;
            for d in 0..3 {
                loc[d] = (base[4 * a + d] + base[4 * b + d]) / 2.0;
                sq += base[4 * a + d] * base[4 * a + d] + base[4 * b + d] * base[4 * b + d];
            }
            for x in loc {
                lsq += x * x;
            }
            out.extend_from_slice(&[loc[0], loc[1], loc[2], lsq - sq / 2.0]);
        }
    }
    out
}

type Gen = fn(&mut Rng) -> Vec<f64>;

/// The families of `run_families`, in its order: (name, count, det, merge).
pub(crate) fn families(per: i32) -> Vec<(&'static str, i32, bool, bool, Gen)> {
    let mut v: Vec<(&'static str, i32, bool, bool, Gen)> = Vec::new();
    for det in [true, false] {
        v.push(("lattice 4^3 subsets, unweighted", per, det, det, |r| {
            let n = 4 + r.below(61);
            lattice_subset(r, 4, n, false, 0.0, 0)
        }));
        v.push((
            "lattice 4^3 subsets, weights {0,1/4,1/2,3/4}",
            per,
            det,
            det,
            |r| {
                let n = 4 + r.below(61);
                lattice_subset(r, 4, n, true, 0.0, 0)
            },
        ));
        v.push((
            "lattice 7^3 subsets (<= 300), unweighted",
            per / 4,
            det,
            det,
            |r| {
                let n = 50 + r.below(250);
                lattice_subset(r, 7, n, false, 0.0, 0)
            },
        ));
        v.push((
            "lattice 7^3 subsets (<= 300), weighted",
            per / 4,
            det,
            det,
            |r| {
                let n = 50 + r.below(250);
                lattice_subset(r, 7, n, true, 0.0, 0)
            },
        ));
        v.push(("lattice 5^3 + 1e-13 jitter", per / 2, det, det, |r| {
            let n = 20 + r.below(106);
            lattice_subset(r, 5, n, false, 1e-13, 0)
        }));
        v.push((
            "uniform n <= 400, weights in [0, 0.02]",
            per / 2,
            det,
            det,
            |r| {
                let n = 4 + r.below(397);
                let wmax = 0.02 * r.next();
                uniform(r, n, wmax)
            },
        ));
        v.push((
            "order-2 sites of 8..20 points (weights <= 0)",
            per / 4,
            det,
            false,
            |r| {
                let m = 8 + r.below(13);
                order2_sites(r, m)
            },
        ));
    }
    v.push((
        "lattice 4^3 subsets + repeats (merged)",
        per,
        true,
        true,
        |r| {
            let n = 4 + r.below(40);
            let repeats = 1 + r.below(20);
            lattice_subset(r, 4, n, false, 0.0, repeats)
        },
    ));
    v.push(("uniform + repeats (merged)", per / 2, true, true, |r| {
        let n0 = 10 + r.below(200);
        let mut c = uniform(r, n0, 0.0);
        let n = (c.len() / 4) as i32;
        for _ in 0..30 {
            let i = r.below(n) as usize;
            let row = [c[4 * i], c[4 * i + 1], c[4 * i + 2], 0.0];
            c.extend_from_slice(&row);
        }
        c
    }));
    v
}

// ---- digests ------------------------------------------------------------------

struct Fnv(u64);

impl Fnv {
    fn new() -> Self {
        Fnv(0xcbf2_9ce4_8422_2325)
    }
    fn byte(&mut self, b: u8) {
        self.0 ^= u64::from(b);
        self.0 = self.0.wrapping_mul(0x0000_0100_0000_01b3);
    }
    fn u32(&mut self, v: u32) {
        for b in v.to_le_bytes() {
            self.byte(b);
        }
    }
}

fn digest<const A: usize>(cells: &[[u32; A]], hidden: &[bool]) -> u64 {
    let mut cells = cells.to_vec();
    for c in &mut cells {
        c.sort_unstable();
    }
    cells.sort_unstable();
    let mut f = Fnv::new();
    for c in &cells {
        for &v in c {
            f.u32(v);
        }
    }
    for &h in hidden {
        f.byte(u8::from(h));
    }
    f.0
}

fn has_repeats(c: &[f64], stride: usize, dim: usize) -> bool {
    let n = c.len() / stride;
    (0..n).any(|i| (i + 1..n).any(|j| (0..dim).all(|d| c[i * stride + d] == c[j * stride + d])))
}

fn fixture(name: &str) -> String {
    let path = format!(
        "{}/tests/fixtures/triangulation/{name}",
        env!("CARGO_MANIFEST_DIR")
    );
    std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{path}: {e}"))
}

/// The lines re-recorded deliberately on 2026-10-17 (report 34; each after
/// its Geogram line kept as a `# before` comment): the triangulations of
/// lattice, jittered-lattice and order-2 inputs whose ties Geogram broke by
/// the rounding of the centred coordinates and lifted heights (and, on the
/// alpha path, by the input index), now broken by the symbolic perturbation
/// of the exact input (on the alpha path CGAL's rule). The evidence, checked
/// live: each re-recorded triangulation is a regular triangulation of its
/// input in exact rational arithmetic (`exact_reference::check_regular`).
const DELIBERATE_LINES: usize = 585;

/// Every recorded input through the entry point its family names, with its
/// key and the triangulation's (cells, hidden) as the fixture records them.
fn run_corpus(
    mut visit: impl FnMut((String, String, usize), &[f64], usize, &[[u32; 4]], &[bool], &[[u32; 3]]),
) {
    for (name, count, det, merge, gen) in families(100) {
        let mut rng = Rng::new(0x9e37_79b9_7f4a_7c15 ^ fnv1a(name) ^ if det { 1 } else { 2 });
        for i in 0..count as usize {
            let c = gen(&mut rng);
            if !merge && has_repeats(&c, 4, 3) {
                continue;
            }
            let negative = c.iter().skip(3).step_by(4).any(|&w| w < 0.0);
            let (path, opts) = match (det, merge, negative) {
                (true, true, _) => (
                    "dcech",
                    Options3 {
                        require_non_negative_weights: true,
                        deterministic_order: true,
                    },
                ),
                (true, false, _) => (
                    "kfold",
                    Options3 {
                        require_non_negative_weights: false,
                        deterministic_order: true,
                    },
                ),
                (false, _, true) => (
                    "real",
                    Options3 {
                        require_non_negative_weights: false,
                        deterministic_order: false,
                    },
                ),
                (false, _, false) => (
                    "alpha",
                    Options3 {
                        require_non_negative_weights: true,
                        deterministic_order: false,
                    },
                ),
            };
            let t = regular_triangulation_3d(&c, opts).unwrap();
            let key = (name.to_string(), path.to_string(), i);
            visit(key, &c, 3, &t.tets, &t.hidden, &[]);
        }
    }
    let mut rng = Rng::new(0x2d0f_1e1d);
    for i in 0..400 {
        let n = 3 + rng.below(300);
        let wmax = if i % 2 == 1 { 0.02 * rng.next() } else { 0.0 };
        let mut uvw = Vec::new();
        for _ in 0..n {
            let u = rng.next();
            let v = rng.next();
            let w = wmax * rng.next();
            uvw.extend_from_slice(&[u, v, w]);
        }
        let det = i % 4 < 2;
        let t = regular_triangulation_2d(
            &uvw,
            Options2 {
                deterministic_order: det,
            },
        )
        .unwrap();
        let key = (
            "planar general position".to_string(),
            if det { "dcech2" } else { "alpha2" }.to_string(),
            i,
        );
        visit(key, &uvw, 2, &[], &t.hidden, &t.tris);
    }
}

fn recorded(text: &str, before: bool) -> HashMap<(String, String, usize), (usize, usize, u64)> {
    let mut want = HashMap::new();
    for line in text.lines() {
        let line = match (line.strip_prefix("# before "), before) {
            (Some(l), true) => l,
            (None, false) if !line.starts_with('#') => line,
            _ => continue,
        };
        let f: Vec<&str> = line.split('\t').collect();
        want.insert(
            (f[0].to_string(), f[1].to_string(), f[2].parse().unwrap()),
            (
                f[3].parse().unwrap(),
                f[4].parse().unwrap(),
                u64::from_str_radix(f[5], 16).unwrap(),
            ),
        );
    }
    want
}

#[test]
fn triangulations_are_the_ones_geogram_computed() {
    let text = fixture("geogram_triangulations.tsv");
    let want = recorded(&text, false);
    let before = recorded(&text, true);
    assert_eq!(before.len(), DELIBERATE_LINES);
    let mut checked = 0;
    let mut differ: Vec<(String, String, usize)> = Vec::new();
    let mut irregular = Vec::new();
    run_corpus(|key, c, dim, tets, hidden, tris| {
        let (sites, cells, d) = want[&key];
        assert_eq!(
            sites,
            c.len() / (dim + 1),
            "{key:?}: not the recorded input"
        );
        let (n, got) = if dim == 3 {
            (tets.len(), digest(tets, hidden))
        } else {
            (tris.len(), digest(tris, hidden))
        };
        if n != cells || got != d {
            differ.push(key.clone());
        }
        if before.contains_key(&key) {
            let flat: Vec<u32> = if dim == 3 {
                tets.iter().flatten().copied().collect()
            } else {
                tris.iter().flatten().copied().collect()
            };
            if let Err(e) = exact_reference::check_regular(c, dim, &flat, hidden) {
                irregular.push(format!("{key:?}: {e}"));
            }
        }
        checked += 1;
    });
    assert_eq!(checked, want.len(), "every recorded line was checked");
    let mut by_family: Vec<(String, usize)> = Vec::new();
    for k in &differ {
        match by_family.iter_mut().find(|(f, _)| *f == k.0) {
            Some(e) => e.1 += 1,
            None => by_family.push((k.0.clone(), 1)),
        }
    }
    assert!(
        differ.is_empty(),
        "{} of {checked} differ ({by_family:?}): {:?}",
        differ.len(),
        &differ[..differ.len().min(5)]
    );
    assert!(irregular.is_empty(), "{}", irregular.join("\n"));
}

/// Prints the fixture's lines with the current triangulations (for a
/// deliberate re-record).
#[test]
#[ignore = "re-record helper: prints the triangulation lines"]
fn print_triangulation_lines() {
    run_corpus(|key, c, dim, tets, hidden, tris| {
        let (n, d) = if dim == 3 {
            (tets.len(), digest(tets, hidden))
        } else {
            (tris.len(), digest(tris, hidden))
        };
        println!(
            "{}\t{}\t{}\t{}\t{}\t{:016x}",
            key.0,
            key.1,
            key.2,
            c.len() / (dim + 1),
            n,
            d
        );
    });
}

// ---- the k-fold cover's exact signs -------------------------------------------

struct KfoldRng(u64);

impl KfoldRng {
    fn bits(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
    fn next(&mut self) -> f64 {
        (self.bits() >> 11) as f64 / (1u64 << 53) as f64
    }
}

fn kfold_points(rng: &mut KfoldRng, kind: usize) -> Vec<[f64; 3]> {
    (0..8)
        .map(|_| match kind {
            0 => {
                let x = rng.next();
                let y = rng.next();
                let z = rng.next();
                [x, y, z]
            }
            1 => {
                let x = (rng.bits() % 4) as f64;
                let y = (rng.bits() % 4) as f64;
                let z = (rng.bits() % 4) as f64;
                [x, y, z]
            }
            _ => {
                let u = 4.0 * rng.next() - 2.0;
                let v = 4.0 * rng.next() - 2.0;
                let s = u * u + v * v + 1.0;
                [2.0 * u / s, 2.0 * v / s, (u * u + v * v - 1.0) / s]
            }
        })
        .collect()
}

#[test]
fn kfold_signs_are_the_ones_geogram_computed() {
    let text = fixture("geogram_kfold_signs.tsv");
    let mut want: HashMap<(String, String), (u64, u64)> = HashMap::new();
    for line in text.lines().filter(|l| !l.starts_with('#')) {
        let f: Vec<&str> = line.split('\t').collect();
        want.insert(
            (f[0].to_string(), f[1].to_string()),
            (
                f[2].parse().unwrap(),
                u64::from_str_radix(f[3], 16).unwrap(),
            ),
        );
    }
    let kinds = ["random", "lattice", "sphere"];
    let names = [
        "orient3d",
        "side4_3d",
        "in_sphere_3d_sos",
        "dot_diff_sign",
        "circumcentre_side_sign",
    ];
    let mut total = 0;
    for (kind, kind_name) in kinds.iter().enumerate() {
        let mut rng = KfoldRng(0x00c0_ffee + kind as u64);
        let mut f: Vec<Fnv> = (0..5).map(|_| Fnv::new()).collect();
        let mut cnt = [0u64; 5];
        for _ in 0..20_000 {
            let pts = kfold_points(&mut rng, kind);
            let mut q = [(rng.bits() % 8) as usize, 0, 0, 0, 0];
            for k in 1..5 {
                q[k] = (q[k - 1] + 1 + (rng.bits() % 2) as usize) % 8;
            }
            let distinct = (0..5).all(|a| (a + 1..5).all(|b| q[a] != q[b]));
            if !distinct {
                continue;
            }
            let same_point = (0..5).any(|a| (a + 1..5).any(|b| pts[q[a]] == pts[q[b]]));
            let p = |i: usize| &pts[i];
            let o = orient3d(p(q[0]), p(q[1]), p(q[2]), p(q[3]));
            f[0].byte(o as i8 as u8);
            cnt[0] += 1;
            if o != 0 && !same_point {
                if o < 0 {
                    q.swap(0, 1);
                }
                let five = [p(q[0]), p(q[1]), p(q[2]), p(q[3]), p(q[4])];
                f[1].byte(side4_3d(five) as i8 as u8);
                cnt[1] += 1;
                let idx = [
                    q[0] as u32,
                    q[1] as u32,
                    q[2] as u32,
                    q[3] as u32,
                    q[4] as u32,
                ];
                f[2].byte(in_sphere_3d_sos(five, idx) as i8 as u8);
                cnt[2] += 1;
            }
            f[3].byte(dot_diff_sign(p(q[0]), p(q[1]), p(q[2])) as i8 as u8);
            cnt[3] += 1;
            f[4].byte(circumcentre_side_sign(p(q[0]), p(q[1]), p(q[2]), p(q[3])) as i8 as u8);
            cnt[4] += 1;
        }
        for k in 0..5 {
            let key = (kind_name.to_string(), names[k].to_string());
            assert_eq!((cnt[k], f[k].0), want[&key], "{key:?}");
            total += cnt[k];
        }
    }
    assert!(total > 250_000, "{total} signs");
}
