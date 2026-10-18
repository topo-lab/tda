//! The Rust geometry and witness complex against what the C++ they replaced
//! (2026-10-15) computed, so that the comparison outlives the C++ (main keeps
//! Rust only from 2026-10-16; the C++ is on the branch `archive/cpp`).
//!
//! The three files of `fixtures/geometry_witness/` were written by
//! `archive/cpp:test/native/record_geometry_witness.cpp` (on `archive/cpp`)
//! from the C++ of `test/native` (`archive/cpp:test/native/spheres_nd.hpp`,
//! `archive/cpp:test/native/cech_complex.hpp`,
//! `archive/cpp:test/native/spheres.hpp`,
//! `archive/cpp:test/native/sampling.hpp`,
//! `archive/cpp:test/native/kdtree.hpp`,
//! `archive/cpp:test/native/witness_complex.hpp`,
//! `archive/cpp:test/native/witness_reference.hpp`,
//! `archive/cpp:test/native/witness_fixture.hpp`), compiled with
//! `-ffp-contract=off`. This file regenerates the same seeded inputs (the
//! generators below mirror the recorder's statement for statement: xorshift,
//! `+ - * /`, `sqrt`, `floor`, `round` and exact powers of two only, so every
//! platform draws the same bits; each section's input digest is checked
//! first) and requires the same output bits:
//!
//! * `differential.txt`, the native differential
//!   `archive/cpp:test/native/test_rust_geometry.cpp`: A the smallest
//!   enclosing ball (dimensions 1 to 12, ten kinds of point sets, both Rust
//!   forms); B `ball_of_support` on degenerate supports; C whole Čech
//!   complexes in emission order with the budget and the refusals (since
//!   2026-10-17, report 35, the values in dimensions 1 to 4 are this
//!   package's smallest-ball radii within 2^-44 of the exact ones, the
//!   replaced C++ digests kept as `# before` lines); D the
//!   value rule `simplex_ball` with given facet balls; E the power sphere of
//!   1 to 4 weighted points; F farthest-point sampling from any start; G
//!   kd-tree k nearest and range queries (grids with ties); H whole witness
//!   complexes in the builder's order and its refusals.
//! * `witness_cgal.txt`, `archive/cpp:test/native/test_witness.cpp`'s oracle:
//!   the 20 witness complexes of the CGAL-backed build
//!   (`archive/cpp:test/native/witness_fixture.hpp`), simplices and values
//!   within 1e-9; on the three inputs where the recorded build broke an exact
//!   farthest-point tie by GUDHI's slot order, the Rust complex relabeled
//!   through the coordinates of the recorded landmarks.
//! * `witness_reference.txt`,
//!   `archive/cpp:test/native/test_witness_fast.cpp`: the frozen pre-rewrite
//!   builder and sampler (`archive/cpp:test/native/witness_reference.hpp`) on
//!   190 complexes (relaxation, dimension and landmark sweeps, ties,
//!   degenerate, rounding, large and 150 random inputs), the sampler on
//!   clouds without ties (and with them: the rules part), the
//!   nearest-landmark tables, and the refusal texts.
//!
//! A digest is FNV-1a over 64-bit words in little-endian bytes, NaN hashed
//! as one bit pattern (arm64 and x86-64 produce different NaNs).

// The generators mirror the recorder's C++ loops statement for statement
// (index loops), and `!(a < 0.5)` is the C++ test's NaN-inclusive test.
#![allow(clippy::needless_range_loop, clippy::neg_cmp_op_on_partial_ord)]

mod exact_reference;

use std::collections::HashMap;

use tda_core::geometry::kdtree::{KdTree, Neighbor};
use tda_core::geometry::power_sphere::{power_sphere, WeightedPoint};
use tda_core::geometry::sampling::{choose_n_farthest_points, nearest_landmark_table};
use tda_core::geometry::witness::{witness_complex, WitnessComplex};
use tda_core::geometry::{ball, cech};
use tda_core::Error;

/// Section E lines re-recorded on 2026-10-17 (report 33): the power sphere's
/// squared radius now has the accuracy contract
/// ([`e_power_spheres_are_within_the_contract`]) and its centre is the closed
/// form's, so the digests of the C++'s elimination changed; each new line
/// follows the C++'s, kept as a `# before` comment. Five more (205, 565,
/// 1466, 3698, 3986) changed again the same day, the line before kept as
/// one more `# before`: their squared radii (9.2e307 to 1.7e308) are at or
/// above 2^1023, which tiers 1 and 2 no longer return; the exact tier
/// rounds them once, and gives the exact centre.
const E_DELIBERATE_LINES: usize = 2794;

const DIR: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/tests/fixtures/geometry_witness/"
);

fn read(name: &str) -> Vec<String> {
    std::fs::read_to_string(format!("{DIR}{name}"))
        .unwrap_or_else(|e| panic!("{name}: {e}"))
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(str::to_string)
        .collect()
}

// ---------------------------------------------------------------------------
// Digests and generators (the recorder's, statement for statement)
// ---------------------------------------------------------------------------

#[derive(Clone, Copy)]
struct Fnv(u64);

impl Fnv {
    fn new() -> Self {
        Fnv(0xcbf29ce484222325)
    }
    fn u64(&mut self, v: u64) {
        for i in 0..8 {
            self.0 ^= (v >> (8 * i)) & 0xff;
            self.0 = self.0.wrapping_mul(0x100000001b3);
        }
    }
    fn f64(&mut self, x: f64) {
        self.u64(if x.is_nan() {
            0x7ff8000000000000
        } else {
            x.to_bits()
        });
    }
    fn all(&mut self, v: &[f64]) {
        self.u64(v.len() as u64);
        for &x in v {
            self.f64(x);
        }
    }
    fn hex(self) -> String {
        format!("{:016x}", self.0)
    }
}

struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
    fn u(&mut self) -> f64 {
        (self.next() >> 11) as f64 / 9007199254740992.0
    }
}

/// `2^e` exactly (the recorder's `ldexp`), for `e` in the normal range.
fn pow2(e: i32) -> f64 {
    f64::from_bits(((1023 + e) as u64) << 52)
}

fn big_scale(u: &mut Rng) -> f64 {
    let m = 1.0 + u.u();
    let e = 500 + (33.0 * u.u()) as i32;
    m * pow2(e)
}

fn small_eps(u: &mut Rng) -> f64 {
    let e = 10 + (37.0 * u.u()) as i32;
    pow2(-e)
}

/// The recorded lines of one section: tag -> (rest of line) by index.
struct Section {
    items: Vec<String>,
    inputs: String,
    count: usize,
}

fn section(lines: &[String], tag: &str) -> Section {
    let mut items = Vec::new();
    let mut inputs = String::new();
    let mut count = 0;
    let head = format!("{tag} ");
    let tail = format!("{tag}-inputs ");
    for l in lines {
        if let Some(rest) = l.strip_prefix(&tail) {
            let mut it = rest.split(' ');
            count = it.next().unwrap().parse().unwrap();
            inputs = it.next().unwrap().to_string();
        } else if let Some(rest) = l.strip_prefix(&head) {
            let (idx, rest) = rest.split_once(' ').unwrap();
            assert_eq!(
                idx.parse::<usize>().unwrap(),
                items.len(),
                "{tag}: index order"
            );
            items.push(rest.to_string());
        }
    }
    Section {
        items,
        inputs,
        count,
    }
}

/// Compares `got` with the recorded items; reports the first differences.
fn compare(tag: &str, rec: &Section, got: &[String], inputs: Fnv) {
    assert_eq!(
        inputs.hex(),
        rec.inputs,
        "{tag}: the inputs differ from the recorder's (generator drift)"
    );
    assert_eq!(got.len(), rec.count, "{tag}: item count");
    assert_eq!(got.len(), rec.items.len(), "{tag}: item count");
    let bad: Vec<String> = got
        .iter()
        .zip(&rec.items)
        .enumerate()
        .filter(|(_, (g, w))| g != w)
        .map(|(i, (g, w))| format!("{tag} {i}: got '{g}', recorded '{w}'"))
        .collect();
    assert!(
        bad.is_empty(),
        "{} of {} differ:\n{}",
        bad.len(),
        got.len(),
        bad.iter().take(8).cloned().collect::<Vec<_>>().join("\n")
    );
}

fn err_text(e: Error) -> String {
    match e {
        Error::Allocation(a) => panic!("unexpected allocation failure: {a:?}"),
        Error::InvalidInput(m) | Error::TooLarge(m) => m,
    }
}

// ---------------------------------------------------------------------------
// differential.txt
// ---------------------------------------------------------------------------

fn point_set(u: &mut Rng, dim: usize, n: usize, kind: u32) -> Vec<f64> {
    let mut pts = vec![0.0f64; n * dim];
    let sc = if kind == 4 {
        1e-9
    } else if kind == 9 {
        big_scale(u)
    } else {
        1.0
    };
    let offset = if kind == 3 { 1e6 } else { 0.0 };
    for i in 0..n {
        for d in 0..dim {
            let mut x = u.u();
            if kind == 1 {
                x = (4.0 * x).floor() / 4.0;
            }
            if kind == 6 {
                x = if x < 0.5 { 0.0 } else { 1.0 };
            }
            pts[i * dim + d] = offset + sc * x;
        }
        if kind == 2 {
            pts[i * dim + dim - 1] = 0.5 * pts[i * dim];
        }
        if kind == 5 && i > 0 && u.u() < 0.4 {
            let from = (u.u() * i as f64) as usize;
            for d in 0..dim {
                pts[i * dim + d] = pts[from * dim + d];
            }
        }
        if kind == 7 && i >= 2 {
            let t = 3.0 * u.u() - 1.0;
            for d in 0..dim {
                pts[i * dim + d] = pts[d] + t * (pts[dim + d] - pts[d]);
            }
        }
        if kind == 8 {
            let mut r2 = 0.0;
            for d in 0..dim {
                let x = 2.0 * pts[i * dim + d] - 1.0;
                pts[i * dim + d] = x;
                r2 += x * x;
            }
            let r = r2.sqrt();
            for d in 0..dim {
                pts[i * dim + d] /= r;
            }
        }
    }
    pts
}

fn ball_digest(r2: f64, center: &[f64]) -> String {
    let mut h = Fnv::new();
    h.f64(r2);
    for &c in center {
        h.f64(c);
    }
    h.hex()
}

#[test]
fn a_enclosing_ball_same_bits_as_the_cpp() {
    let lines = read("differential.txt");
    let rec = section(&lines, "A");
    let mut u = Rng(20261015);
    let mut inputs = Fnv::new();
    let mut got = Vec::new();
    for trial in 0..5000usize {
        let dim = 1 + trial % 12;
        let n = 1 + (trial / 12) % 16;
        let kind = ((trial / (12 * 16)) % 10) as u32;
        let pts = point_set(&mut u, dim, n, kind);
        inputs.all(&pts);
        let mut c = vec![0.0; dim];
        let mut g = vec![0.0; dim];
        let r2 = ball::min_enclosing_ball(&pts, dim, &mut c);
        let r2g = ball::min_enclosing_ball_generic(&pts, dim, &mut g);
        let (a, b) = (ball_digest(r2, &c), ball_digest(r2g, &g));
        // Both forms must give the recorded ball.
        got.push(if a == b {
            a
        } else {
            format!("{a} (vector form {b})")
        });
    }
    compare("A", &rec, &got, inputs);
}

#[test]
fn b_ball_of_support_same_bits_as_the_cpp() {
    let lines = read("differential.txt");
    let rec = section(&lines, "B");
    let mut u = Rng(99);
    let mut inputs = Fnv::new();
    let mut got = Vec::new();
    for trial in 0..2000usize {
        let dim = 1 + trial % 8;
        let count = 1 + (trial / 8) % (dim + 1);
        let kind = (trial / 72) % 5;
        let mut pts: Vec<f64> = (0..count * dim).map(|_| u.u()).collect();
        if kind == 1 && count >= 2 {
            let j = 1 + (u.u() * (count - 1) as f64) as usize;
            for d in 0..dim {
                pts[j * dim + d] = pts[d];
            }
        }
        if kind == 2 && count >= 3 {
            for i in 2..count {
                let t = u.u() * 3.0 - 1.0;
                for d in 0..dim {
                    pts[i * dim + d] = pts[d] + t * (pts[dim + d] - pts[d]);
                }
            }
        }
        if kind == 3 && count >= 4 {
            for i in 3..count {
                let a = u.u();
                let b = u.u();
                for d in 0..dim {
                    pts[i * dim + d] =
                        pts[d] + a * (pts[dim + d] - pts[d]) + b * (pts[2 * dim + d] - pts[d]);
                }
            }
        }
        if kind == 4 && count >= 3 {
            for i in 2..count {
                let t = u.u();
                for d in 0..dim {
                    let e = u.u();
                    pts[i * dim + d] = pts[d] + t * (pts[dim + d] - pts[d]) + 1e-13 * e;
                }
            }
        }
        inputs.all(&pts);
        let mut c = vec![0.0; dim];
        let mut g = vec![0.0; dim];
        let r2 = ball::ball_of_support(&pts, dim, false, &mut c);
        let r2g = ball::ball_of_support(&pts, dim, true, &mut g);
        let (a, b) = (ball_digest(r2, &c), ball_digest(r2g, &g));
        got.push(if a == b {
            a
        } else {
            format!("{a} (vector form {b})")
        });
    }
    compare("B", &rec, &got, inputs);
}

/// A complex's record: `count digest` of (width, vertices, value) per
/// simplex in the given order, or `ERR message`.
fn complex_record<'a>(
    r: Result<impl Iterator<Item = (usize, &'a [u32], &'a [f64])>, Error>,
) -> String {
    match r {
        Err(e) => format!("ERR {}", err_text(e)),
        Ok(levels) => {
            let mut h = Fnv::new();
            let mut count = 0usize;
            for (width, rows, values) in levels {
                for (row, &v) in rows.chunks_exact(width).zip(values) {
                    h.u64(width as u64);
                    for &x in row {
                        h.u64(u64::from(x));
                    }
                    h.f64(v);
                    count += 1;
                }
            }
            format!("{count} {}", h.hex())
        }
    }
}

struct Recorder {
    got: Vec<String>,
    inputs: Fnv,
}

impl Recorder {
    fn new() -> Self {
        Recorder {
            got: Vec::new(),
            inputs: Fnv::new(),
        }
    }

    fn cech(&mut self, pts: &[f64], dim: i32, max_radius: f64, max_dim: i32, budget: usize) {
        self.inputs.all(pts);
        self.inputs.u64(i64::from(dim) as u64);
        self.inputs.f64(max_radius);
        self.inputs.u64(i64::from(max_dim) as u64);
        self.inputs.u64(budget as u64);
        let r = cech::cech_complex(pts, dim.max(0) as usize, max_radius, max_dim, budget);
        let rec = match &r {
            Ok(n) => complex_record(Ok(n
                .levels
                .iter()
                .map(|l| (l.width, l.vertices.as_slice(), l.values.as_slice())))),
            Err(e) => format!("ERR {}", err_text(e.clone())),
        };
        self.got.push(rec);
    }

    fn witness(&mut self, pts: &[f64], dim: i32, nl: i32, a: f64, max_dim: i32) {
        self.inputs.all(pts);
        self.inputs.u64(i64::from(dim) as u64);
        self.inputs.u64(i64::from(nl) as u64);
        self.inputs.f64(a);
        self.inputs.u64(i64::from(max_dim) as u64);
        let r = witness_complex(pts, dim.max(0) as usize, nl, a, max_dim, usize::MAX);
        self.got.push(witness_record(&r));
    }
}

fn witness_record(r: &Result<WitnessComplex, Error>) -> String {
    match r {
        Ok(c) => complex_record(Ok(c
            .vertices
            .iter()
            .zip(&c.values)
            .enumerate()
            .map(|(k, (rows, v))| (k + 1, rows.as_slice(), v.as_slice())))),
        Err(e) => format!("ERR {}", err_text(e.clone())),
    }
}

fn embed(p2: &[f64], dim: usize) -> Vec<f64> {
    let mut out = Vec::new();
    for p in p2.chunks_exact(2) {
        let (x, y) = (p[0], p[1]);
        for d in 0..dim {
            out.push(match d {
                0 => 0.6 * x - 0.8 * y,
                1 => 0.8 * x + 0.6 * y,
                2 => 0.25 * x,
                _ => 0.0,
            });
        }
    }
    out
}

fn circle_point(t: f64) -> (f64, f64) {
    let q = 1.0 + t * t;
    ((1.0 - t * t) / q, 2.0 * t / q)
}

const BUDGET: usize = 3_000_000;

#[test]
fn c_cech_complex_same_simplices_and_bits_as_the_cpp() {
    let lines = read("differential.txt");
    let rec = section(&lines, "C");
    let mut r = Recorder::new();
    let mut u = Rng(4242);
    for dim in 1..=8i32 {
        for _ in 0..2 {
            let n = 10 + (u.u() * 30.0) as i32;
            let pts: Vec<f64> = (0..n * dim).map(|_| u.u()).collect();
            let spacing = 1.0 / (1.0 + f64::from(n) / f64::from(4 * dim));
            let radius = (0.4 + 0.8 * u.u()) * spacing * f64::from(dim).sqrt() * 0.5;
            r.cech(&pts, dim, radius, (dim + 1).min(4), BUDGET);
        }
    }
    let mut grid = Vec::new();
    for i in 0..9 {
        for j in 0..9 {
            grid.extend_from_slice(&[0.1 * f64::from(i), 0.1 * f64::from(j)]);
        }
    }
    let mut circle = Vec::new();
    for i in 0..24 {
        let (x, y) = circle_point(f64::from(i - 12) / 4.0);
        circle.extend_from_slice(&[x, y]);
    }
    let mut grid3 = Vec::new();
    for i in 0..5 {
        for j in 0..5 {
            for k in 0..5 {
                grid3.extend_from_slice(&[
                    0.1 * f64::from(i),
                    0.1 * f64::from(j),
                    0.1 * f64::from(k),
                ]);
            }
        }
    }
    let mut c12 = Vec::new();
    for i in 0..12 {
        let (x, y) = circle_point(f64::from(i - 6) / 2.0);
        c12.extend_from_slice(&[x, y]);
    }
    let mut c8 = Vec::new();
    for i in 0..8 {
        let (x, y) = circle_point(f64::from(i - 4) / 2.0);
        c8.extend_from_slice(&[0.3 + 0.7 * x, 0.1 + 0.7 * y]);
    }
    let rot: Vec<f64> = grid
        .chunks_exact(2)
        .flat_map(|p| [0.8 * p[0] - 0.6 * p[1], 0.6 * p[0] + 0.8 * p[1]])
        .collect();
    r.cech(&grid, 2, 0.12, 3, BUDGET);
    r.cech(&circle, 2, 0.6, 3, BUDGET);
    r.cech(&grid3, 3, 0.12, 3, BUDGET);
    for dim in 3..=8usize {
        r.cech(&embed(&grid, dim), dim as i32, 0.12, 3, BUDGET);
        r.cech(&embed(&circle, dim), dim as i32, 0.6, 3, BUDGET);
    }
    r.cech(&c12, 2, 1.01, 5, BUDGET);
    r.cech(&c8, 2, 0.71, 6, BUDGET);
    r.cech(&embed(&c12, 5), 5, 1.01, 5, BUDGET);
    r.cech(&grid, 2, 0.075, 5, BUDGET);
    r.cech(&grid3, 3, 0.09, 5, BUDGET);
    r.cech(&rot, 2, 0.075, 5, BUDGET);
    let mut rep = Vec::new();
    for _ in 0..20 {
        let x = u.u();
        let y = u.u();
        let z = u.u();
        rep.extend_from_slice(&[x, y, z, x, y, z]);
    }
    let mut line = Vec::new();
    for _ in 0..30 {
        let t = (u.u() * 64.0).round() / 64.0;
        line.extend_from_slice(&[t, 2.0 * t, 3.0 * t, -t]);
    }
    let mut lat = Vec::new();
    for i in 0..4 {
        for j in 0..4 {
            for k in 0..4 {
                lat.extend_from_slice(&[f64::from(i), f64::from(j), f64::from(k)]);
            }
        }
    }
    let big: Vec<f64> = (0..24).map(|_| 1e200 * u.u()).collect();
    let mid: Vec<f64> = (0..24).map(|_| 1e154 * u.u()).collect();
    let inf = f64::INFINITY;
    r.cech(&rep, 3, 0.3, 3, BUDGET);
    r.cech(&line, 4, 0.4, 4, BUDGET);
    r.cech(&lat, 3, 1.0, 3, BUDGET);
    r.cech(&[0.25; 60], 5, 1.0, 4, BUDGET);
    r.cech(&big, 3, inf, 3, BUDGET);
    r.cech(&mid, 3, inf, 3, BUDGET);
    for t in 0..50usize {
        let dim = 2 + t % 4;
        let n = 6 + t % 5;
        let sc = big_scale(&mut u);
        let huge: Vec<f64> = (0..n * dim).map(|_| sc * u.u()).collect();
        r.cech(&huge, dim as i32, inf, 4, BUDGET);
    }
    let size = cech::cech_complex(&grid3, 3, 0.12, 3, usize::MAX)
        .unwrap()
        .len();
    r.cech(&grid3, 3, 0.12, 3, size);
    r.cech(&grid3, 3, 0.12, 3, size - 1);
    r.cech(&grid3, 3, 0.5, 3, BUDGET);
    r.cech(&grid3, 3, 0.5, 3, 100);
    r.cech(&grid3, 3, 0.5, 3, 130);
    r.cech(&grid, 2, 0.0, 2, BUDGET);
    r.cech(&grid, 2, f64::NAN, 2, BUDGET);
    r.cech(&grid, 2, 0.1, -1, BUDGET);
    r.cech(&grid, 2, 0.1, 0, BUDGET);
    r.cech(&grid, 0, 0.1, 2, BUDGET);
    r.cech(&[0.0; 7], 2, 0.1, 2, BUDGET);
    compare("C", &rec, &r.got, r.inputs);
}

#[test]
fn d_simplex_ball_same_bits_as_the_cpp() {
    let lines = read("differential.txt");
    let rec = section(&lines, "D");
    let mut u = Rng(777);
    let mut inputs = Fnv::new();
    let mut got = Vec::new();
    let mut scratch = cech::BallScratch::default();
    for trial in 0..2000usize {
        let dim = 1 + trial % 8;
        let m = 3 + (trial / 8) % 4;
        let n = m + 3;
        let kind = (trial / 32) % 3;
        let mut pts: Vec<f64> = (0..n * dim)
            .map(|_| {
                if kind == 1 {
                    (3.0 * u.u()).floor() / 3.0
                } else {
                    u.u()
                }
            })
            .collect();
        if kind == 2 {
            for d in 0..dim {
                pts[dim + d] = pts[d];
            }
        }
        let mut s: Vec<u32> = (0..n as u32).collect();
        for i in (1..n).rev() {
            let j = (u.u() * (i + 1) as f64) as usize;
            s.swap(i, j);
        }
        s.truncate(m);
        s.sort_unstable();
        let mut fc = vec![0.0; m * dim];
        let mut fr = vec![0.0; m];
        let mut fp = vec![0u8; m];
        let none = trial % 5 == 0;
        for j in 0..m {
            let mut facet = Vec::new();
            for (t, &v) in s.iter().enumerate() {
                if t != j {
                    facet.extend_from_slice(&pts[v as usize * dim..(v as usize + 1) * dim]);
                }
            }
            let mut center = vec![0.0; dim];
            let mut r2 = ball::min_enclosing_ball(&facet, dim, &mut center);
            if u.u() < 0.5 {
                r2 *= 4.0;
            }
            fc[j * dim..(j + 1) * dim].copy_from_slice(&center);
            fr[j] = r2;
            fp[j] = if none {
                0
            } else if u.u() < 0.85 {
                1
            } else {
                0
            };
        }
        inputs.all(&pts);
        for &v in &s {
            inputs.u64(u64::from(v));
        }
        inputs.all(&fc);
        inputs.all(&fr);
        for &p in &fp {
            inputs.u64(u64::from(p));
        }
        let mut center = vec![0.0; dim];
        let (radius, r2) = cech::simplex_ball(
            &pts,
            dim,
            &s,
            |j| (fp[j] != 0).then(|| (&fc[j * dim..(j + 1) * dim], fr[j])),
            &mut center,
            &mut scratch,
        );
        let mut h = Fnv::new();
        h.f64(radius);
        h.f64(r2);
        for &c in &center {
            h.f64(c);
        }
        got.push(h.hex());
    }
    compare("D", &rec, &got, inputs);
}

/// The 4,000 inputs of section E (the recorder's generator) and their
/// digest.
fn e_trials() -> (Vec<Vec<WeightedPoint>>, Fnv) {
    let mut trials = Vec::new();
    let mut u = Rng(31337);
    let mut inputs = Fnv::new();
    for trial in 0..4000usize {
        let count = 1 + trial % 4;
        let kind = (trial / 4) % 9;
        let big = if kind == 6 { big_scale(&mut u) } else { 1.0 };
        let eps = if kind == 7 || kind == 8 {
            small_eps(&mut u)
        } else {
            0.0
        };
        let mut wp = [WeightedPoint::default(); 4];
        for i in 0..count {
            let mut p = [0.0f64; 3];
            for x in &mut p {
                *x = big * u.u();
            }
            let mut w = if kind == 0 {
                0.0
            } else {
                0.1 * big * big * u.u()
            };
            if kind == 2 && i >= 2 {
                let t = 3.0 * u.u() - 1.0;
                for d in 0..3 {
                    p[d] = wp[0].p[d] + t * (wp[1].p[d] - wp[0].p[d]);
                }
            }
            if kind == 3 && i >= 3 {
                let a = u.u();
                let b = u.u();
                for d in 0..3 {
                    p[d] =
                        wp[0].p[d] + a * (wp[1].p[d] - wp[0].p[d]) + b * (wp[2].p[d] - wp[0].p[d]);
                }
            }
            if kind == 4 && i >= 1 && u.u() < 0.5 {
                p = wp[0].p;
            }
            if kind == 7 && i >= 2 && i + 1 == count {
                let a = u.u();
                let b = if i >= 3 { u.u() } else { 0.0 };
                for d in 0..3 {
                    let e = u.u();
                    p[d] = wp[0].p[d]
                        + a * (wp[1].p[d] - wp[0].p[d])
                        + b * (wp[2].p[d] - wp[0].p[d])
                        + eps * (e - 0.5);
                }
                w = if u.u() < 0.3 {
                    0.0
                } else {
                    pow2(-(7 + (40.0 * u.u()) as i32))
                };
            }
            if kind == 8 && i >= 1 && i + 1 == count {
                let j = (u.u() * i as f64) as usize;
                for d in 0..3 {
                    let e = u.u();
                    p[d] = wp[j].p[d] + eps * (e - 0.5);
                }
                w = if u.u() < 0.5 {
                    wp[j].w
                } else {
                    let e = u.u();
                    wp[j].w * (1.0 + eps * (e - 0.5))
                };
            }
            if kind == 5 && i == 3 {
                for d in 0..3 {
                    let e = u.u();
                    p[d] = 0.5 * (wp[0].p[d] + wp[1].p[d]) + 1e-9 * e;
                }
            }
            wp[i] = WeightedPoint { p, w };
            for &x in &p {
                inputs.f64(x);
            }
            inputs.f64(w);
        }
        trials.push(wp[..count].to_vec());
    }
    (trials, inputs)
}

#[test]
fn e_power_sphere_same_bits_as_the_cpp() {
    let lines = read("differential.txt");
    let rec = section(&lines, "E");
    let (trials, inputs) = e_trials();
    let got: Vec<String> = trials
        .iter()
        .map(|wp| {
            let s = power_sphere(wp).expect("1 to 4 points");
            ball_digest(s.r2, &s.center)
        })
        .collect();
    assert!(power_sphere(&[]).is_err());
    compare("E", &rec, &got, inputs);
    let text = std::fs::read_to_string(format!("{DIR}differential.txt")).unwrap();
    assert_eq!(
        text.lines()
            .filter(|l| l.starts_with("# before E "))
            .count(),
        E_DELIBERATE_LINES
    );
}

/// The evidence of the re-record of section E: every squared radius of the
/// 4,000 inputs within the contract of the exact reference.
#[test]
fn e_power_spheres_are_within_the_contract() {
    for (t, wp) in e_trials().0.iter().enumerate() {
        let rows: Vec<[f64; 4]> = wp.iter().map(|q| [q.p[0], q.p[1], q.p[2], q.w]).collect();
        let exact = exact_reference::squared_radius(&rows);
        let got = power_sphere(wp).unwrap().r2;
        assert!(
            exact_reference::within_contract(&exact, got),
            "trial {t}: {got:e}, exact {:e}",
            exact.round()
        );
    }
}

/// Prints section E as the Rust computes it now (for the deliberate
/// re-record of 2026-10-17).
#[test]
#[ignore = "re-record helper: prints section E"]
fn print_e_lines() {
    for (t, wp) in e_trials().0.iter().enumerate() {
        let s = power_sphere(wp).unwrap();
        println!("E {t} {}", ball_digest(s.r2, &s.center));
    }
}

#[test]
fn f_farthest_point_sampling_same_landmarks_as_the_cpp() {
    let lines = read("differential.txt");
    let rec = section(&lines, "F");
    let mut u = Rng(5150);
    let mut inputs = Fnv::new();
    let mut got = Vec::new();
    for trial in 0..200usize {
        let dim = 1 + trial % 8;
        let kind = (trial / 8) % 4;
        let n = 1 + (u.u() * 300.0) as usize;
        let mut pts: Vec<f64> = (0..n * dim).map(|_| u.u()).collect();
        if kind == 1 {
            for x in &mut pts {
                *x = (5.0 * *x).floor();
            }
        }
        if kind == 2 {
            for i in 1..n {
                if u.u() < 0.3 {
                    let from = (u.u() * i as f64) as usize;
                    for d in 0..dim {
                        pts[i * dim + d] = pts[from * dim + d];
                    }
                }
            }
        }
        if kind == 3 {
            pts.iter_mut().for_each(|x| *x = 0.5);
        }
        let k = 1 + (u.u() * 1.2 * n as f64) as usize;
        let start = (u.u() * n as f64) as usize;
        inputs.all(&pts);
        inputs.u64(k as u64);
        inputs.u64(start as u64);
        let l = choose_n_farthest_points(&pts, dim, k, start).unwrap();
        got.push(format!("{} {}", l.len(), landmarks_digest(&l)));
    }
    compare("F", &rec, &got, inputs);
}

fn landmarks_digest(l: &[u32]) -> String {
    let mut h = Fnv::new();
    h.u64(l.len() as u64);
    for &v in l {
        h.u64(u64::from(v));
    }
    h.hex()
}

fn hits_digest(h: &[Neighbor]) -> String {
    let mut f = Fnv::new();
    f.u64(h.len() as u64);
    for x in h {
        f.u64(x.index as u64);
        f.f64(x.dist2);
    }
    f.hex()
}

#[test]
fn g_kdtree_same_neighbours_as_the_cpp() {
    let lines = read("differential.txt");
    let mut u = Rng(8080);
    let mut inputs = Fnv::new();
    let mut got = Vec::new();
    for trial in 0..20usize {
        let dim = 2 + trial % 2;
        let kind = (trial / 2) % 3;
        let mut pts = Vec::new();
        if kind == 0 {
            let side = if dim == 2 { 12 } else { 6 };
            let total = side * side * if dim == 3 { side } else { 1 };
            let mut rows: Vec<Vec<f64>> = (0..total)
                .map(|i| {
                    let mut r = i;
                    (0..dim)
                        .map(|_| {
                            let c = (r % side) as f64;
                            r /= side;
                            c
                        })
                        .collect()
                })
                .collect();
            for i in (1..rows.len()).rev() {
                let j = (u.u() * (i + 1) as f64) as usize;
                rows.swap(i, j);
            }
            for p in rows {
                pts.extend(p);
            }
        } else {
            let n = 50 + (u.u() * 300.0) as usize;
            for _ in 0..n * dim {
                pts.push(if kind == 1 {
                    u.u()
                } else {
                    (4.0 * u.u()).floor()
                });
            }
        }
        let n = pts.len() / dim;
        inputs.all(&pts);
        let tree = KdTree::new(&pts, n, dim).unwrap();
        for q in 0..30usize {
            let query: Vec<f64> = (0..dim)
                .map(|_| {
                    if kind == 0 {
                        (u.u() * 13.0).floor() - 0.5 * (q % 2) as f64
                    } else {
                        u.u() * if kind == 2 { 4.0 } else { 1.0 }
                    }
                })
                .collect();
            let k = 1 + (u.u() * n as f64) as usize;
            let r = u.u() * if kind == 0 { 3.0 } else { 0.4 };
            inputs.all(&query);
            inputs.u64(k as u64);
            inputs.f64(r);
            let a = hits_digest(&tree.knn(&query, k).unwrap());
            let b = hits_digest(&tree.range(&query, r).unwrap());
            got.push(format!("{q} {a} {b}"));
        }
    }
    // The recorded lines are "G <trial> <q> <knn> <range>" (one per query).
    let items: Vec<String> = lines
        .iter()
        .filter_map(|l| l.strip_prefix("G "))
        .map(|l| l.split_once(' ').unwrap().1.to_string())
        .collect();
    let (count, digest) = lines
        .iter()
        .find_map(|l| l.strip_prefix("G-inputs "))
        .and_then(|l| l.split_once(' '))
        .unwrap();
    let rec = Section {
        items,
        inputs: digest.to_string(),
        count: count.parse().unwrap(),
    };
    compare("G", &rec, &got, inputs);
}

fn cgal_cases() -> Vec<CgalCase> {
    let lines = read("witness_cgal.txt");
    let mut out: Vec<CgalCase> = Vec::new();
    let mut it = lines.iter();
    while let Some(l) = it.next() {
        if let Some(rest) = l.strip_prefix("case ") {
            let f: Vec<&str> = rest.split(' ').collect();
            let points = it.next().unwrap();
            let landmarks = it.next().unwrap();
            let simplices = it.next().unwrap();
            let count: usize = simplices
                .strip_prefix("simplices ")
                .unwrap()
                .parse()
                .unwrap();
            let mut cgal = Vec::new();
            for _ in 0..count {
                let (v, x) = it.next().unwrap().split_once(' ').unwrap();
                let v: Vec<u32> = v.split(',').map(|s| s.parse().unwrap()).collect();
                cgal.push((v, f64::from_bits(u64::from_str_radix(x, 16).unwrap())));
            }
            let words = |s: &str, tag: &str| -> Vec<String> {
                let mut w = s.strip_prefix(tag).unwrap().split(' ');
                let n: usize = w.next().unwrap().parse().unwrap();
                let v: Vec<String> = w.map(str::to_string).collect();
                assert_eq!(v.len(), n);
                v
            };
            out.push(CgalCase {
                name: f[0].to_string(),
                dim: f[1].parse().unwrap(),
                landmarks: f[2].parse().unwrap(),
                alpha2: f64::from_bits(u64::from_str_radix(f[3], 16).unwrap()),
                max_dim: f[4].parse().unwrap(),
                points: words(points, "points ")
                    .iter()
                    .map(|x| f64::from_bits(u64::from_str_radix(x, 16).unwrap()))
                    .collect(),
                recorded_landmarks: words(landmarks, "recorded_landmarks ")
                    .iter()
                    .map(|x| x.parse().unwrap())
                    .collect(),
                cgal,
            });
        }
    }
    assert_eq!(out.len(), 20);
    out
}

struct CgalCase {
    name: String,
    dim: usize,
    landmarks: i32,
    alpha2: f64,
    max_dim: i32,
    points: Vec<f64>,
    recorded_landmarks: Vec<u32>,
    cgal: Vec<(Vec<u32>, f64)>,
}

#[test]
fn h_witness_complex_same_records_as_the_cpp() {
    let lines = read("differential.txt");
    let rec = section(&lines, "H");
    let mut r = Recorder::new();
    for c in cgal_cases() {
        r.witness(&c.points, c.dim as i32, c.landmarks, c.alpha2, c.max_dim);
    }
    let mut u = Rng(5151);
    let (nan, inf) = (f64::NAN, f64::INFINITY);
    for trial in 0..40usize {
        let dim = 1 + trial % 8;
        let kind = (trial / 8) % 5;
        let n = 1 + (u.u() * if trial % 3 == 0 { 400.0 } else { 120.0 }) as usize;
        let mut pts: Vec<f64> = (0..n * dim).map(|_| u.u()).collect();
        if kind == 1 {
            pts.iter_mut().for_each(|x| *x = (5.0 * *x).floor());
        }
        if kind == 2 {
            for i in 1..n {
                if u.u() < 0.3 {
                    let from = (u.u() * i as f64) as usize;
                    for d in 0..dim {
                        pts[i * dim + d] = pts[from * dim + d];
                    }
                }
            }
        }
        if kind == 3 {
            pts.iter_mut().for_each(|x| *x = 0.5);
        }
        if kind == 4 {
            pts.iter_mut().for_each(|x| *x = 1e6 + 1e-3 * *x);
        }
        let pick = u.u();
        let v = u.u();
        let mut nl = 1 + (v * if pick < 0.5 { 20.0 } else { 150.0 }) as i32;
        let rr = u.u();
        let s2 = match kind {
            1 => 25.0,
            4 => 1e-6,
            _ => 1.0,
        };
        let a = if rr < 0.1 {
            0.0
        } else if rr < 0.15 {
            inf
        } else if rr < 0.18 {
            nan
        } else {
            s2 * 0.02 * u.u()
        };
        let mut max_dim = (u.u() * 5.0) as i32;
        if !(a < 0.5) || kind == 1 || kind == 3 {
            nl = nl.min(if kind == 1 && a < 0.5 { 30 } else { 14 });
            max_dim = max_dim.min(3);
        }
        r.witness(&pts, dim as i32, nl, a, max_dim);
    }
    for side in 9..=10i32 {
        let mut g2 = Vec::new();
        let mut g3 = Vec::new();
        let mut doubled = Vec::new();
        for i in 0..side {
            for j in 0..side {
                g2.extend_from_slice(&[f64::from(i), f64::from(j)]);
            }
        }
        for i in 0..side / 2 {
            for j in 0..side / 2 {
                for k in 0..side {
                    g3.extend_from_slice(&[f64::from(i), f64::from(j), f64::from(k)]);
                }
            }
        }
        for p in g2.chunks_exact(2) {
            doubled.extend_from_slice(&[p[0], p[1], p[0], p[1]]);
        }
        for a in [0.0, 0.5, 1.0] {
            r.witness(&g2, 2, 65 + 3 * side, a, 2);
            r.witness(&g3, 3, 65 + 2 * side, a, 2);
            r.witness(&doubled, 2, 70 + 2 * side, a, 2);
        }
    }
    let p = [0.0, 1.0, 2.0, 3.0];
    r.witness(&p, 0, 2, 0.1, 2);
    r.witness(&[0.0, 1.0, 2.0], 2, 2, 0.1, 2);
    r.witness(&p, 2, 0, 0.1, 2);
    r.witness(&[], 2, 2, 0.1, 2);
    r.witness(&p, 2, 2, -0.1, 2);
    r.witness(&p, 2, 2, 0.1, -1);
    r.witness(&[0.0, nan, 1.0, 1.0], 2, 2, 0.1, 2);
    r.witness(&[0.0, inf, 1.0, 1.0], 2, 2, 0.1, 2);
    compare("H", &rec, &r.got, r.inputs);
}

// ---------------------------------------------------------------------------
// witness_cgal.txt: archive/cpp:test/native/test_witness.cpp,
// witness_matches_cgal_oracle_fixture
// ---------------------------------------------------------------------------

/// Simplices (vertices ascending), sorted by (size, vertices).
fn canonical(c: &WitnessComplex) -> Vec<(Vec<u32>, f64)> {
    let mut s = Vec::new();
    for (k, (rows, vals)) in c.vertices.iter().zip(&c.values).enumerate() {
        for (row, &v) in rows.chunks_exact(k + 1).zip(vals) {
            let mut row = row.to_vec();
            row.sort_unstable();
            s.push((row, v));
        }
    }
    s.sort_by(|a, b| a.0.len().cmp(&b.0.len()).then_with(|| a.0.cmp(&b.0)));
    s
}

#[test]
fn witness_matches_the_cgal_backed_build() {
    let mut on_recorded_landmarks = 0;
    for c in cgal_cases() {
        let ours = choose_n_farthest_points(&c.points, c.dim, c.landmarks as usize, 0).unwrap();
        let built = witness_complex(
            &c.points,
            c.dim,
            c.landmarks,
            c.alpha2,
            c.max_dim,
            usize::MAX,
        )
        .unwrap();
        let mut got = canonical(&built);
        if ours != c.recorded_landmarks {
            // An exact tie the recorded build broke by GUDHI's slot order:
            // our landmarks are its landmarks up to coincident points; relabel
            // through the coordinates and expect the recording.
            on_recorded_landmarks += 1;
            let coords = |i: u32| &c.points[i as usize * c.dim..(i as usize + 1) * c.dim];
            let mut taken = vec![false; c.recorded_landmarks.len()];
            let to_recorded: Vec<u32> = ours
                .iter()
                .map(|&o| {
                    let j = (0..c.recorded_landmarks.len())
                        .find(|&j| !taken[j] && coords(o) == coords(c.recorded_landmarks[j]))
                        .unwrap_or_else(|| panic!("{}: landmark {o} has no recorded twin", c.name));
                    taken[j] = true;
                    j as u32
                })
                .collect();
            for s in &mut got {
                for v in &mut s.0 {
                    *v = to_recorded[*v as usize];
                }
                s.0.sort_unstable();
            }
            got.sort_by(|a, b| a.0.len().cmp(&b.0.len()).then_with(|| a.0.cmp(&b.0)));
        }
        assert_eq!(got.len(), c.cgal.len(), "{}: simplex count", c.name);
        for (i, (g, w)) in got.iter().zip(&c.cgal).enumerate() {
            assert_eq!(g.0, w.0, "{}: simplex {i}", c.name);
            assert!(
                (g.1 - w.1).abs() <= 1e-9,
                "{}: simplex {i} value {} vs {}",
                c.name,
                g.1,
                w.1
            );
        }
    }
    // Exactly the three exact-tie inputs take other landmarks now.
    assert_eq!(on_recorded_landmarks, 3);
}

// ---------------------------------------------------------------------------
// witness_reference.txt: archive/cpp:test/native/test_witness_fast.cpp
// ---------------------------------------------------------------------------

fn cloud(n: usize, dim: usize, seed: u64, scale: f64, offset: f64) -> Vec<f64> {
    let mut r = Rng(seed
        .wrapping_mul(0x9E3779B97F4A7C15)
        .wrapping_add(0x632BE59BD9B4E019));
    (0..n * dim).map(|_| offset + scale * r.u()).collect()
}

fn unit_cloud(n: usize, dim: usize, seed: u64) -> Vec<f64> {
    cloud(n, dim, seed, 1.0, 0.0)
}

fn grid(k: usize, dim: usize) -> Vec<f64> {
    let total = k.pow(dim as u32);
    let mut p = Vec::with_capacity(total * dim);
    for i in 0..total {
        let mut r = i;
        for _ in 0..dim {
            p.push((r % k) as f64);
            r /= k;
        }
    }
    p
}

fn doubled(p: &[f64], dim: usize) -> Vec<f64> {
    p.chunks_exact(dim)
        .flat_map(|x| [x, x])
        .flatten()
        .copied()
        .collect()
}

#[test]
fn sampling_matches_the_frozen_reference_without_ties() {
    let lines = read("witness_reference.txt");
    let fps: HashMap<(usize, usize, usize), String> = lines
        .iter()
        .filter_map(|l| l.strip_prefix("fps "))
        .map(|l| {
            let f: Vec<&str> = l.split(' ').collect();
            (
                (
                    f[0].parse().unwrap(),
                    f[1].parse().unwrap(),
                    f[2].parse().unwrap(),
                ),
                f[3].to_string(),
            )
        })
        .collect();
    let clouds = [
        (unit_cloud(300, 3, 1), 3usize),
        (unit_cloud(500, 2, 2), 2),
        (unit_cloud(80, 1, 3), 1),
        (unit_cloud(120, 4, 4), 4),
        (unit_cloud(60, 7, 5), 7),
        (cloud(200, 3, 7, 1.0, 1e6), 3),
    ];
    let mut checked = 0;
    for (ci, (pts, dim)) in clouds.iter().enumerate() {
        let n = pts.len() / dim;
        for k in [1, 2, 7, n / 3 + 1, n, n + 5] {
            for start in [0, n / 2, n - 1] {
                let l = choose_n_farthest_points(pts, *dim, k, start).unwrap();
                assert_eq!(
                    Some(&landmarks_digest(&l)),
                    fps.get(&(ci, k, start)),
                    "cloud {ci} k {k} start {start}"
                );
                checked += 1;
            }
        }
    }
    assert_eq!(checked, fps.len());
    // With exact ties the two rules part on at least one cloud; ours is the
    // landmark list the current C++ sampler recorded.
    let ties = [
        (grid(7, 2), 2usize),
        (grid(4, 3), 3),
        (doubled(&unit_cloud(40, 3, 6), 3), 3),
    ];
    let recorded: Vec<(String, String)> = lines
        .iter()
        .filter_map(|l| l.strip_prefix("fpstie "))
        .map(|l| {
            let f: Vec<&str> = l.split(' ').collect();
            (f[1].to_string(), f[2].to_string())
        })
        .collect();
    assert_eq!(recorded.len(), ties.len());
    let mut parted = 0;
    for ((pts, dim), (reference, current)) in ties.iter().zip(&recorded) {
        let n = pts.len() / dim;
        let l = landmarks_digest(&choose_n_farthest_points(pts, *dim, n, 0).unwrap());
        assert_eq!(&l, current);
        if &l != reference {
            parted += 1;
        }
    }
    assert!(parted >= 1);
}

#[test]
fn nearest_landmark_tables_match_the_cpp() {
    let lines = read("witness_reference.txt");
    let recorded: Vec<Vec<String>> = lines
        .iter()
        .filter_map(|l| l.strip_prefix("nlt "))
        .map(|l| l.split(' ').map(str::to_string).collect())
        .collect();
    let clouds = [
        (unit_cloud(400, 3, 11), 3usize, 40usize),
        (unit_cloud(400, 2, 12), 2, 37),
        (unit_cloud(100, 1, 13), 1, 9),
        (unit_cloud(150, 5, 14), 5, 20),
        (grid(8, 2), 2, 16),
        (grid(5, 3), 3, 30),
        (doubled(&unit_cloud(60, 3, 15), 3), 3, 50),
        (vec![0.0; 30], 3, 4),
        (cloud(300, 3, 16, 1e-6, 0.0), 3, 25),
        (cloud(300, 3, 17, 1.0, 1e6), 3, 25),
    ];
    assert_eq!(recorded.len(), clouds.len());
    for (ci, ((pts, dim, nl), rec)) in clouds.iter().zip(&recorded).enumerate() {
        let landmarks = choose_n_farthest_points(pts, *dim, *nl, 0).unwrap();
        assert_eq!(
            landmarks_digest(&landmarks),
            rec[1],
            "cloud {ci}: landmarks"
        );
        let table = nearest_landmark_table(pts, *dim, &landmarks).unwrap();
        let mut h = Fnv::new();
        for row in &table {
            h.u64(row.len() as u64);
            for &(id, d2) in row {
                h.u64(u64::from(id));
                h.f64(d2);
            }
        }
        assert_eq!(h.hex(), rec[2], "cloud {ci}: table");
    }
}

fn canonical_digest(s: &[(Vec<u32>, f64)]) -> String {
    let mut h = Fnv::new();
    for (v, x) in s {
        h.u64(v.len() as u64);
        for &i in v {
            h.u64(u64::from(i));
        }
        h.f64(*x);
    }
    h.hex()
}

#[test]
fn witness_matches_the_frozen_reference_builder() {
    let lines = read("witness_reference.txt");
    let recorded: Vec<Vec<String>> = lines
        .iter()
        .filter_map(|l| l.strip_prefix("cx "))
        .map(|l| l.split(' ').map(str::to_string).collect())
        .collect();
    let c300 = unit_cloud(300, 3, 300);
    let c200 = unit_cloud(200, 3, 200);
    let (inf, nan) = (f64::INFINITY, f64::NAN);
    let mut cases: Vec<(String, Vec<f64>, usize, i32, f64, i32)> = vec![
        ("bench_S".into(), c300, 3, 30, 0.05, 3),
        ("a0".into(), c200.clone(), 3, 20, 0.0, 3),
        ("a001".into(), c200.clone(), 3, 20, 0.01, 3),
        ("a01".into(), c200.clone(), 3, 20, 0.1, 3),
        ("a1".into(), c200.clone(), 3, 16, 1.0, 3),
        ("ainf".into(), c200.clone(), 3, 10, inf, 3),
        ("anan".into(), c200.clone(), 3, 10, nan, 3),
        ("d0".into(), c200.clone(), 3, 12, 0.2, 0),
        ("d1".into(), c200.clone(), 3, 12, 0.2, 1),
        ("d5".into(), c200.clone(), 3, 12, 0.2, 5),
        ("d9_few_landmarks".into(), c200.clone(), 3, 6, 0.5, 9),
        ("L1".into(), c200.clone(), 3, 1, 0.5, 3),
        ("L2".into(), c200, 3, 2, 0.5, 3),
        ("all_landmarks".into(), unit_cloud(40, 3, 41), 3, 40, 0.3, 3),
        (
            "more_landmarks_than_points".into(),
            unit_cloud(12, 3, 42),
            3,
            50,
            0.3,
            3,
        ),
        ("line_1d".into(), unit_cloud(80, 1, 43), 1, 12, 0.002, 2),
        ("square_2d".into(), unit_cloud(400, 2, 44), 2, 40, 0.01, 2),
        ("cube_4d".into(), unit_cloud(300, 4, 45), 4, 25, 0.05, 3),
        ("cube_5d".into(), unit_cloud(200, 5, 46), 5, 20, 0.1, 3),
        ("cube_8d".into(), unit_cloud(150, 8, 47), 8, 15, 0.2, 3),
        ("grid2d_a0".into(), grid(7, 2), 2, 10, 0.0, 2),
        ("grid2d_a1".into(), grid(7, 2), 2, 10, 1.0, 2),
        ("grid2d_a2_d3".into(), grid(7, 2), 2, 10, 2.0, 3),
        ("grid3d".into(), grid(4, 3), 3, 12, 1.0, 3),
        ("grid3d_all".into(), grid(3, 3), 3, 27, 1.0, 3),
        ("grid4d".into(), grid(3, 4), 4, 9, 1.0, 3),
        (
            "doubled".into(),
            doubled(&unit_cloud(50, 3, 48), 3),
            3,
            15,
            0.1,
            3,
        ),
        (
            "doubled_all".into(),
            doubled(&unit_cloud(10, 2, 49), 2),
            2,
            20,
            0.2,
            3,
        ),
        ("one_point".into(), vec![0.5, 0.25, 0.125], 3, 1, 1.0, 3),
        (
            "two_points".into(),
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            3,
            2,
            4.0,
            3,
        ),
        ("identical_a0".into(), vec![2.0; 60], 3, 5, 0.0, 3),
        ("identical_a1".into(), vec![2.0; 60], 3, 5, 1.0, 3),
        (
            "offset_1e6".into(),
            cloud(300, 3, 50, 1.0, 1e6),
            3,
            25,
            0.05,
            3,
        ),
        ("tiny".into(), cloud(200, 3, 51, 1e-6, 0.0), 3, 20, 1e-14, 3),
        (
            "negative_2d".into(),
            cloud(400, 2, 52, 10.0, -5.0),
            2,
            40,
            0.5,
            2,
        ),
        ("small_relaxed".into(), unit_cloud(60, 3, 53), 3, 8, 3.0, 3),
        (
            "relaxed_2d_d4".into(),
            unit_cloud(100, 2, 54),
            2,
            12,
            0.3,
            4,
        ),
        ("dense_d4".into(), unit_cloud(2000, 3, 60), 3, 100, 0.02, 4),
        (
            "many_simplices".into(),
            unit_cloud(32, 3, 61),
            3,
            32,
            0.3,
            3,
        ),
        (
            "large_kd_tree".into(),
            unit_cloud(4000, 3, 62),
            3,
            200,
            0.008,
            3,
        ),
    ];
    let mut rng = Rng(2026);
    for trial in 0..150 {
        let dim = 1 + (rng.next() % 6) as usize;
        let n = 1 + (rng.next() % 160) as usize;
        let seed = rng.next();
        let lm = 1 + (rng.next() % 30) as i32;
        let a = rng.u();
        let alpha2 = a * a * 0.15;
        let md = (rng.next() % 5) as i32;
        let mut pts = unit_cloud(n, dim, seed);
        if trial % 7 == 0 {
            pts = doubled(&pts, dim);
        }
        cases.push((format!("random_{trial}"), pts, dim, lm, alpha2, md));
    }
    assert_eq!(recorded.len(), cases.len());
    let mut bad = Vec::new();
    for ((name, pts, dim, lm, a, md), rec) in cases.iter().zip(&recorded) {
        assert_eq!(name, &rec[0]);
        let mut input = Fnv::new();
        input.all(pts);
        assert_eq!(
            (
                dim.to_string(),
                lm.to_string(),
                format!("{:016x}", a.to_bits()),
                md.to_string(),
                input.hex()
            ),
            (
                rec[1].clone(),
                rec[2].clone(),
                rec[3].clone(),
                rec[4].clone(),
                rec[5].clone()
            ),
            "{name}: the inputs differ from the recorder's"
        );
        let c = canonical(&witness_complex(pts, *dim, *lm, *a, *md, usize::MAX).unwrap());
        let got = format!("{} {}", c.len(), canonical_digest(&c));
        let want = format!("{} {}", rec[6], rec[7]);
        if got != want {
            bad.push(format!("{name}: got {got}, recorded {want}"));
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

#[test]
fn witness_refusals_match_the_frozen_reference() {
    let lines = read("witness_reference.txt");
    let recorded: Vec<String> = lines
        .iter()
        .filter_map(|l| l.strip_prefix("err "))
        .map(|l| l.split_once(' ').unwrap().1.to_string())
        .collect();
    let pts = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    // (points, dim, landmarks, relaxation, dimension cap); a negative
    // dimension has no Rust form (`usize`): the module's callers check it
    // first, and the C++ refused -1 as it refused 0, so -1 is passed as 0.
    let bad: [(&[f64], i32, i32, f64, i32); 7] = [
        (&pts, 0, 2, 1.0, 2),
        (&pts, -1, 2, 1.0, 2),
        (&[0.0, 0.0, 0.0, 1.0, 1.0], 3, 2, 1.0, 2),
        (&pts, 3, 0, 1.0, 2),
        (&pts, 3, 2, -1.0, 2),
        (&pts, 3, 2, 1.0, -1),
        (&[], 3, 2, 1.0, 2),
    ];
    assert_eq!(recorded.len(), bad.len());
    for (i, ((p, dim, lm, a, md), want)) in bad.iter().zip(&recorded).enumerate() {
        let got = match witness_complex(p, (*dim).max(0) as usize, *lm, *a, *md, usize::MAX) {
            Err(e) => err_text(e),
            Ok(_) => "accepted".into(),
        };
        assert_eq!(&got, want, "refusal {i}");
    }
}
