//! The enclosing ball, the power sphere, the full Čech complex and the
//! Delaunay–Čech filtration against what their C++ oracles computed, so that
//! the native tests `archive/cpp:test/native/test_cech.cpp`,
//! `archive/cpp:test/native/test_delaunay_cech.cpp` and
//! `archive/cpp:test/native/test_edge_cases.cpp` outlive the C++ (main keeps
//! Rust only; the C++ is on the archive branch).
//!
//! `fixtures/cech_dcech/cpp_oracle.txt` was written on 2026-10-16 (base
//! commit 9bbbef70) by `archive/cpp:test/native/record_cech_dcech.cpp`,
//! compiled with `clang++ -std=c++17 -O1 -ffp-contract=off`, from
//! `archive/cpp:test/native/spheres_nd.hpp`,
//! `archive/cpp:test/native/spheres.hpp`,
//! `archive/cpp:test/native/cech_complex.hpp`,
//! `archive/cpp:test/native/cech_reference.hpp` (the frozen builder before
//! the facet-reuse value rule) and
//! `archive/cpp:test/native/delaunay_cech.hpp`, and holds the CGAL-backed
//! values of `archive/cpp:test/native/cech_fixture.hpp` unchanged. Doubles
//! are IEEE bits in hex. Every comparison with the C++ is on the bits; the
//! CGAL values are compared at the native test's tolerance (1e-9 relative).
//!
//! Re-recorded on 2026-10-17 for the accuracy contract of report 35
//! (rust-port-2026-10): the full Čech values in dimensions 1 to 4 and the
//! Delaunay–Čech values are smallest enclosing ball radii within 2^-44 of
//! the exact ones, no longer the C++ bits. Every replaced line is kept above
//! its replacement as a `# before` comment; the frozen builder's
//! differences (`moved`) were carried over to the new values, so the frozen
//! values and `refdigest` are unchanged. Re-recorded once more the same day
//! for the radii's refinement (each replaced line kept as one more `#
//! before`, the deltas carried over again). `rerecord_for_the_accuracy_contract`
//! (ignored) wrote it; `recorded_values_are_within_the_contract_of_the_exact_radii`
//! checks every value against the exact radii.
//!
//! Besides the recorded outputs, this file runs the property checks of those
//! native tests on the Rust (they ran on the C++ before): the Delaunay–Čech
//! filtration is a Delaunay triangulation (empty spheres, closed, Euler
//! characteristic 1), its values are the full Čech builder's bit for bit, the
//! cutoff is a closed value filter with a dimension cap, the output needs no
//! repair in general position, duplicates merge onto their first copy, calls
//! repeat, translation and scale keep the complex, and the refusals.
//!
//! The C and C++ named here (`archive/cpp:test/native/…`,
//! `archive/cpp:benchmarks/…/*.cpp`, `archive/cpp:rust/tda-core-c`) left main
//! on 2026-10-16 and are on the branch `archive/cpp` (tag
//! `archive/cpp-2026-10-16`); main keeps the fixtures recorded from them,
//! which this file checks.

mod exact_ball;
mod exact_reference;

use std::collections::{BTreeMap, BTreeSet, HashMap};

use tda_core::alpha::delaunay_cech::{
    delaunay_cech_filtration, validate_cutoff, DelaunayCechFiltration,
};
use tda_core::alpha::{delaunay_cech_bulk, Filtration};
use tda_core::geometry::ball::{ball_of_support, min_enclosing_ball, min_enclosing_ball_generic};
use tda_core::geometry::cech::cech_complex;
use tda_core::geometry::power_sphere::{power_sphere, WeightedPoint};
use tda_core::geometry::sampling::{choose_n_farthest_points, nearest_landmark_table};
use tda_core::triangulation::{regular_triangulation_3d, Options3};
use tda_core::Error;

const FIXTURE: &str = include_str!("fixtures/cech_dcech/cpp_oracle.txt");

// ---- reading the fixture ----------------------------------------------------------

fn hex(s: &str) -> f64 {
    f64::from_bits(u64::from_str_radix(s, 16).unwrap_or_else(|_| panic!("bad hex {s}")))
}

fn points_of(line: &str) -> Vec<f64> {
    let mut it = line.split_whitespace();
    assert_eq!(it.next(), Some("p"), "expected a points line: {line}");
    it.map(hex).collect()
}

fn key_of(s: &str) -> Vec<u32> {
    s.split(',').map(|v| v.parse().unwrap()).collect()
}

/// The fixture's lines without comments, as an iterator the readers consume.
fn lines() -> impl Iterator<Item = &'static str> {
    FIXTURE
        .lines()
        .filter(|l| !l.starts_with('#') && !l.is_empty())
}

struct Fnv(u64);

impl Fnv {
    fn new() -> Self {
        Fnv(0xcbf2_9ce4_8422_2325)
    }
    fn u64(&mut self, v: u64) {
        for k in 0..8 {
            self.0 = (self.0 ^ ((v >> (8 * k)) & 0xff)).wrapping_mul(0x0100_0000_01b3);
        }
    }
    fn f64(&mut self, x: f64) {
        self.u64(if x.is_nan() {
            0x7ff8_0000_0000_0000
        } else {
            x.to_bits()
        });
    }
    fn hex(&self) -> String {
        format!("{:016x}", self.0)
    }
}

// ---- the seeded generators of the recorder ------------------------------------------

/// archive/cpp:test/native/test_cech.cpp's Rng: xorshift64, signed, divided
/// by INT64_MAX.
struct SignedXorshift(u64);

impl SignedXorshift {
    fn next(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 as i64) as f64 / i64::MAX as f64
    }
}

/// archive/cpp:test/native/test_cech.cpp's uniform(): xorshift64, the top 53
/// bits.
struct Xorshift53(u64);

impl Xorshift53 {
    fn next(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / 9007199254740992.0
    }
}

/// splitmix64, the top 53 bits.
struct SplitMix(u64);

impl SplitMix {
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        ((z ^ (z >> 31)) >> 11) as f64 / 9007199254740992.0
    }
}

fn sm_cloud(n: usize, dim: usize, seed: u64, scale: f64, offset: f64) -> Vec<f64> {
    let mut u = SplitMix(seed);
    (0..n * dim).map(|_| offset + scale * u.next()).collect()
}

fn cloud(n: usize, dim: usize, seed: u64) -> Vec<f64> {
    sm_cloud(n, dim, seed, 1.0, 0.0)
}

fn with_copies_every(mut p: Vec<f64>, dim: usize, first: usize, step: usize, n: usize) -> Vec<f64> {
    let mut i = first;
    while i < n {
        let row: Vec<f64> = p[i * dim..(i + 1) * dim].to_vec();
        p.extend_from_slice(&row);
        i += step;
    }
    p
}

fn grid2(k: usize, step: f64, offset: f64) -> Vec<f64> {
    let mut g = Vec::new();
    for i in 0..k {
        for j in 0..k {
            g.extend([step * i as f64, step * j as f64 + offset]);
        }
    }
    g
}

fn grid3(k: usize, step: f64) -> Vec<f64> {
    let mut g = Vec::new();
    for i in 0..k {
        for j in 0..k {
            for l in 0..k {
                g.extend([step * i as f64, step * j as f64, step * l as f64]);
            }
        }
    }
    g
}

// ---- 1. the enclosing ball ------------------------------------------------------------

fn rust_ball(points: &[f64], dim: usize, generic: bool) -> (Vec<f64>, f64) {
    let mut c = vec![0.0; dim];
    let r2 = if generic {
        min_enclosing_ball_generic(points, dim, &mut c)
    } else {
        min_enclosing_ball(points, dim, &mut c)
    };
    (c, r2)
}

fn max_dist2(points: &[f64], dim: usize, c: &[f64]) -> f64 {
    points
        .chunks_exact(dim)
        .map(|p| p.iter().zip(c).map(|(a, b)| (a - b) * (a - b)).sum::<f64>())
        .fold(0.0, f64::max)
}

/// Every named ball of the fixture: the stack form and the vector form give
/// the C++ min_enclosing_ball_nd's bits; and the checks
/// archive/cpp:test/native/test_cech.cpp and
/// archive/cpp:test/native/test_edge_cases.cpp made on them hold.
#[test]
fn enclosing_balls_are_the_cpp_bits() {
    let mut it = lines();
    let mut seen = 0;
    while let Some(line) = it.next() {
        let f: Vec<&str> = line.split_whitespace().collect();
        if f[0] != "meb" {
            continue;
        }
        let (name, dim): (&str, usize) = (f[1], f[2].parse().unwrap());
        let pts = points_of(it.next().unwrap());
        let ball: Vec<f64> = it
            .next()
            .unwrap()
            .split_whitespace()
            .skip(1)
            .map(hex)
            .collect();
        let (want_c, want_r2) = (&ball[..dim], ball[dim]);
        for generic in [false, true] {
            let (c, r2) = rust_ball(&pts, dim, generic);
            assert_eq!(
                r2.to_bits(),
                want_r2.to_bits(),
                "{name} (generic {generic}): r2 {r2} vs {want_r2}"
            );
            for d in 0..dim {
                assert_eq!(
                    c[d].to_bits(),
                    want_c[d].to_bits(),
                    "{name} (generic {generic}): center {d}"
                );
            }
        }
        let (c, r2) = rust_ball(&pts, dim, false);
        let close = |a: f64, b: f64, tol: f64| (a - b).abs() <= tol;
        match name {
            "regular_tetrahedron" => assert!(close(r2, 3.0, 1e-12)),
            "obtuse_triangle" => assert!(close(c[0], 2.0, 1e-9) && close(r2, 4.0, 1e-9)),
            "cross_polytope_4d" => {
                assert!(close(r2, 1.0, 1e-9));
                assert!(c.iter().all(|&x| close(x, 0.0, 1e-9)));
            }
            "two_close_points" => {
                let d = 1e-6;
                assert!(close(c[0], d / 2.0, 1e-13));
                assert!(close(r2, d * d / 4.0, d * d / 4.0 * 1e-6));
            }
            "far_from_origin_cluster" => {
                assert!(r2 < 4e-6);
                assert!(max_dist2(&pts, dim, &c) <= r2 * (1.0 + 1e-3));
            }
            "many_collinear" => assert!(close(c[0], 5.0, 1e-9) && close(r2, 25.0, 1e-9)),
            _ if name.starts_with("random_") => {
                let m = max_dist2(&pts, dim, &c);
                assert!(m <= r2 + 1e-9 && m >= r2 - 1e-7, "{name}: {m} vs {r2}");
            }
            _ => {}
        }
        seen += 1;
    }
    assert_eq!(seen, 3 + 100 + 3 + 3 + 3);
    // The 100 random inputs are archive/cpp:test/native/test_cech.cpp's
    // (generator agreement).
    let mut rng = SignedXorshift(777_777_777);
    let mut it = lines();
    for trial in 0..100 {
        let dim = 2 + trial % 4;
        let n = 1 + trial % 9;
        let want: Vec<f64> = (0..n * dim).map(|_| rng.next()).collect();
        let at = it
            .by_ref()
            .find(|l| l.starts_with(&format!("meb random_{trial} ")))
            .unwrap();
        assert!(at.ends_with(&format!(" {dim}")));
        let got = points_of(it.next().unwrap());
        assert_eq!(
            got.iter().map(|x| x.to_bits()).collect::<Vec<_>>(),
            want.iter().map(|x| x.to_bits()).collect::<Vec<_>>()
        );
    }
}

/// meb_small_is_the_generic_ball_bit_for_bit's 14,400 inputs (dimension 1 to
/// 3, 1 to 16 points, random, lattice, flat, offset, tiny and repeated): one
/// digest per dimension and count of the C++ ball, for both Rust forms.
#[test]
fn enclosing_ball_sweep_is_the_cpp_bits() {
    let want: HashMap<(usize, usize), &str> = lines()
        .filter(|l| l.starts_with("mebsweep "))
        .map(|l| {
            let f: Vec<&str> = l.split_whitespace().collect();
            ((f[1].parse().unwrap(), f[2].parse().unwrap()), f[3])
        })
        .collect();
    assert_eq!(want.len(), 48);
    let mut u = Xorshift53(20261005);
    for dim in 1..=3usize {
        for n in 1..=16usize {
            let mut stack = Fnv::new();
            let mut vector = Fnv::new();
            for trial in 0..300 {
                let mut pts = vec![0.0; n * dim];
                let kind = trial % 6;
                let scale = if kind == 4 { 1e-9 } else { 1.0 };
                let offset = if kind == 3 { 1e6 } else { 0.0 };
                for i in 0..n {
                    for d in 0..dim {
                        let mut x = u.next();
                        if kind == 1 {
                            x = (4.0 * x).floor() / 4.0;
                        }
                        pts[i * dim + d] = offset + scale * x;
                    }
                    if kind == 2 && dim >= 2 {
                        let at = i * dim;
                        pts[at + dim - 1] = 0.5 * pts[at];
                    }
                    if kind == 5 && i > 0 && u.next() < 0.4 {
                        let from = (u.next() * i as f64) as usize;
                        for d in 0..dim {
                            pts[i * dim + d] = pts[from * dim + d];
                        }
                    }
                }
                for (h, generic) in [(&mut stack, false), (&mut vector, true)] {
                    let (c, r2) = rust_ball(&pts, dim, generic);
                    for x in c {
                        h.f64(x);
                    }
                    h.f64(r2);
                }
            }
            assert_eq!(
                stack.hex(),
                want[&(dim, n)],
                "stack form, dim {dim}, {n} points"
            );
            assert_eq!(
                vector.hex(),
                want[&(dim, n)],
                "vector form, dim {dim}, {n} points"
            );
        }
    }
}

/// meb_small_support_branches_bit_for_bit's 20,000 supports (repeated,
/// collinear, coplanar and nearly collinear ones, which take the dropped-point
/// test, the second solve and the subset search): the C++ generic
/// ball_of_support's bits per dimension and kind, for both Rust forms.
#[test]
fn ball_of_support_sweep_is_the_cpp_bits() {
    let want: HashMap<(usize, usize), (usize, &str)> = lines()
        .filter(|l| l.starts_with("support "))
        .map(|l| {
            let f: Vec<&str> = l.split_whitespace().collect();
            (
                (f[1].parse().unwrap(), f[2].parse().unwrap()),
                (f[3].parse().unwrap(), f[4]),
            )
        })
        .collect();
    assert_eq!(want.len(), 15);
    let mut v = Xorshift53(99);
    let mut got: BTreeMap<(usize, usize), (usize, Fnv, Fnv)> = BTreeMap::new();
    for trial in 0..20000usize {
        let dim = 1 + trial % 3;
        let cnt = 1 + (trial / 3) % (dim + 1);
        let kind = (trial / 12) % 5;
        let mut pts: Vec<f64> = (0..cnt * dim).map(|_| v.next()).collect();
        let ix = |i: usize, d: usize| i * dim + d;
        if kind == 1 && cnt >= 2 {
            let j = 1 + (v.next() * (cnt - 1) as f64) as usize;
            for d in 0..dim {
                pts[ix(j, d)] = pts[ix(0, d)];
            }
        }
        if kind == 2 && cnt >= 3 {
            for i in 2..cnt {
                let t = v.next() * 3.0 - 1.0;
                for d in 0..dim {
                    pts[ix(i, d)] = pts[ix(0, d)] + t * (pts[ix(1, d)] - pts[ix(0, d)]);
                }
            }
        }
        if kind == 3 && cnt >= 4 && dim == 3 {
            for i in 3..cnt {
                let a = v.next();
                let b = v.next();
                for d in 0..3 {
                    pts[ix(i, d)] = pts[ix(0, d)]
                        + a * (pts[ix(1, d)] - pts[ix(0, d)])
                        + b * (pts[ix(2, d)] - pts[ix(0, d)]);
                }
            }
        }
        if kind == 4 && cnt >= 3 {
            for i in 2..cnt {
                let t = v.next();
                for d in 0..dim {
                    pts[ix(i, d)] =
                        pts[ix(0, d)] + t * (pts[ix(1, d)] - pts[ix(0, d)]) + 1e-13 * v.next();
                }
            }
        }
        let e = got
            .entry((dim, kind))
            .or_insert_with(|| (0, Fnv::new(), Fnv::new()));
        e.0 += 1;
        for (generic, h) in [(false, &mut e.1), (true, &mut e.2)] {
            let mut c = vec![0.0; dim];
            let r2 = ball_of_support(&pts, dim, generic, &mut c);
            for x in c {
                h.f64(x);
            }
            h.f64(r2);
        }
    }
    for (key, (count, stack, vector)) in &got {
        let (wc, wd) = want[key];
        assert_eq!(*count, wc, "{key:?}");
        assert_eq!(stack.hex(), wd, "stack form, (dim, kind) {key:?}");
        assert_eq!(vector.hex(), wd, "vector form, (dim, kind) {key:?}");
    }
    assert_eq!(got.len(), want.len());
}

/// circumsphere_nd_degenerate_support_falls_back: the dependent support
/// {0,0}, {2,0}, {1,0}. The C++ circumsphere and ball_of_support both gave the
/// midpoint ball; the Rust ball_of_support (the circumsphere itself is
/// private to the crate) gives the C++ ball_of_support's bits.
#[test]
fn degenerate_support_falls_back_as_in_cpp() {
    let mut it = lines().skip_while(|l| !l.starts_with("supportball collinear_triple 2"));
    it.next().unwrap();
    let pts = points_of(it.next().unwrap());
    let circ: Vec<f64> = it
        .next()
        .unwrap()
        .split_whitespace()
        .skip(1)
        .map(hex)
        .collect();
    let ball: Vec<f64> = it
        .next()
        .unwrap()
        .split_whitespace()
        .skip(1)
        .map(hex)
        .collect();
    assert_eq!(circ, vec![1.0, 0.0, 1.0]);
    for generic in [false, true] {
        let mut c = vec![0.0; 2];
        let r2 = ball_of_support(&pts, 2, generic, &mut c);
        assert_eq!(
            [c[0].to_bits(), c[1].to_bits(), r2.to_bits()],
            [ball[0].to_bits(), ball[1].to_bits(), ball[2].to_bits()]
        );
        assert!((c[0] - 1.0).abs() <= 1e-12 && (r2 - 1.0).abs() <= 1e-12);
    }
}

/// validation_spheres_nd: the Rust ball asserts its input (its callers check
/// it): dimension 0, no point, a length that is not a multiple.
#[test]
fn enclosing_ball_refuses_bad_input() {
    let quiet = std::panic::take_hook();
    std::panic::set_hook(Box::new(|_| {}));
    for (pts, dim) in [
        (vec![1.0, 2.0, 3.0], 0usize),
        (vec![], 3),
        (vec![1.0, 2.0, 3.0, 4.0], 3),
    ] {
        for generic in [false, true] {
            let r = std::panic::catch_unwind(|| {
                let mut c = vec![0.0; dim];
                rust_ball_into(&pts, dim, generic, &mut c)
            });
            assert!(r.is_err(), "{pts:?} in dimension {dim} accepted");
        }
    }
    std::panic::set_hook(quiet);
}

fn rust_ball_into(pts: &[f64], dim: usize, generic: bool, c: &mut [f64]) -> f64 {
    if generic {
        min_enclosing_ball_generic(pts, dim, c)
    } else {
        min_enclosing_ball(pts, dim, c)
    }
}

// ---- 2. the power sphere --------------------------------------------------------------

/// archive/cpp:test/native/test_edge_cases.cpp's power spheres of affinely
/// dependent sets (collinear, three copies, four coplanar points): the C++
/// bits, and its checks.
///
/// **Deliberate re-record (2026-10-17, report 33).** `collinear_triple`
/// ((0,0,0), (2,0,0), (1,0,0), weights 0) has no orthogonal sphere centred on
/// its line: the C++ dropped the midpoint as "dependent" and returned the
/// edge's sphere (centre 1, r2 1), which the midpoint is not on (power
/// distance -1). Since the power sphere's accuracy contract the squared
/// radius is the exact definition's, `+inf` (centre the first point); the
/// `sphere` line was re-recorded, the C++'s kept as `# before`. The other two
/// sets are consistent (three equal copies; four cocircular points) and
/// unchanged.
#[test]
fn power_spheres_of_dependent_sets_are_the_cpp_bits() {
    let mut it = lines();
    let mut seen = 0;
    while let Some(line) = it.next() {
        let f: Vec<&str> = line.split_whitespace().collect();
        if f[0] != "power" {
            continue;
        }
        let name = f[1];
        let raw = points_of(it.next().unwrap());
        let wps: Vec<WeightedPoint> = raw
            .chunks_exact(4)
            .map(|c| WeightedPoint {
                p: [c[0], c[1], c[2]],
                w: c[3],
            })
            .collect();
        let want: Vec<f64> = it
            .next()
            .unwrap()
            .split_whitespace()
            .skip(1)
            .map(hex)
            .collect();
        let s = power_sphere(&wps).unwrap();
        let got = [s.center[0], s.center[1], s.center[2], s.r2];
        for k in 0..4 {
            assert_eq!(got[k].to_bits(), want[k].to_bits(), "{name}: component {k}");
        }
        match name {
            "collinear_triple" => assert_eq!(s.r2, f64::INFINITY),
            "three_copies" => {
                assert!((s.center[0] - 1.0).abs() <= 1e-12 && (s.r2 + 0.1).abs() <= 1e-12)
            }
            "coplanar_four" => assert!(s.r2.is_finite() && s.center[2].abs() <= 1e-12),
            other => panic!("unknown case {other}"),
        }
        seen += 1;
    }
    assert_eq!(seen, 3);
    assert_eq!(
        FIXTURE
            .lines()
            .filter(|l| l.starts_with("# before sphere "))
            .count(),
        1
    );
    // validation_spheres: no point.
    assert!(power_sphere(&[]).is_err());
}

// ---- 3. the full Čech complex -----------------------------------------------------------

type SimplexMap = BTreeMap<Vec<u32>, f64>;

fn rust_cech(pts: &[f64], dim: usize, r: f64, k: i32, budget: usize) -> Result<SimplexMap, Error> {
    let nerve = cech_complex(pts, dim, r, k, budget)?;
    let mut m = BTreeMap::new();
    for level in &nerve.levels {
        for (row, &v) in level.vertices.chunks_exact(level.width).zip(&level.values) {
            let mut key = row.to_vec();
            key.sort_unstable();
            m.insert(key, v);
        }
    }
    Ok(m)
}

fn digest_of(m: &SimplexMap) -> String {
    let mut h = Fnv::new();
    for (k, &v) in m {
        h.u64(k.len() as u64);
        for &x in k {
            h.u64(u64::from(x));
        }
        h.f64(v);
    }
    h.hex()
}

fn facets(key: &[u32]) -> impl Iterator<Item = Vec<u32>> + '_ {
    (0..key.len()).map(move |skip| {
        key.iter()
            .enumerate()
            .filter(|&(j, _)| j != skip)
            .map(|(_, &v)| v)
            .collect()
    })
}

fn inversions(m: &SimplexMap) -> usize {
    let mut bad = 0;
    for (k, &v) in m {
        if k.len() < 2 {
            continue;
        }
        for f in facets(k) {
            if let Some(&fv) = m.get(&f) {
                if fv > v {
                    bad += 1;
                }
            }
        }
    }
    bad
}

/// Every recorded full Čech complex (the monotone-test cloud, the budget
/// refusals, the vertex-only cap, the CGAL inputs and the twelve libc++
/// clouds of full_cech_keeps_its_simplices_and_values_move_by_rounding_only):
/// the same simplices and value bits as
/// archive/cpp:test/native/cech_complex.hpp (or its refusal text), and within
/// 1e-13 relative of the frozen builder
/// archive/cpp:test/native/cech_reference.hpp.
#[test]
fn full_cech_complexes_are_the_cpp_bits() {
    let mut it = lines();
    let mut cases = 0;
    let mut moved_total = 0usize;
    while let Some(line) = it.next() {
        let f: Vec<&str> = line.split_whitespace().collect();
        if f[0] != "cech" {
            continue;
        }
        let name = f[1];
        let dim: usize = f[2].parse().unwrap();
        let r = hex(f[3]);
        let k: i32 = f[4].parse().unwrap();
        let budget = match f[5].parse::<usize>().unwrap() {
            0 => usize::MAX,
            b => b,
        };
        let reference = f[6] == "1";
        let pts = points_of(it.next().unwrap());
        let got = rust_cech(&pts, dim, r, k, budget);
        let mut want: SimplexMap = BTreeMap::new();
        let mut frozen: Vec<(Vec<u32>, f64)> = Vec::new();
        let mut digest: Option<(usize, String)> = None;
        let mut refdigest: Option<String> = None;
        let mut moved: HashMap<Vec<u32>, i64> = HashMap::new();
        for l in it.by_ref() {
            let g: Vec<&str> = l.splitn(2, ' ').collect();
            match g[0] {
                "end" => break,
                "err" => {
                    let msg = match &got {
                        Err(Error::Allocation(a)) => panic!("unexpected allocation failure: {a:?}"),
                        Err(Error::InvalidInput(m)) | Err(Error::TooLarge(m)) => m.clone(),
                        Ok(m) => panic!(
                            "{name}: Rust built {} simplices, the C++ refused: {}",
                            m.len(),
                            g[1]
                        ),
                    };
                    assert_eq!(msg, g[1], "{name}");
                }
                "s" => {
                    let h: Vec<&str> = g[1].split(' ').collect();
                    want.insert(key_of(h[0]), hex(h[1]));
                    if reference {
                        frozen.push((key_of(h[0]), hex(h[2])));
                    }
                }
                "digest" => {
                    let h: Vec<&str> = g[1].split(' ').collect();
                    digest = Some((h[0].parse().unwrap(), h[1].to_string()));
                }
                "refdigest" => refdigest = Some(g[1].to_string()),
                "moved" => {
                    let h: Vec<&str> = g[1].split(' ').collect();
                    moved.insert(key_of(h[0]), h[1].parse().unwrap());
                }
                other => panic!("{name}: unexpected line {other}"),
            }
        }
        cases += 1;
        let Ok(got) = got else {
            continue; // a refusal, checked above
        };
        if let Some((count, d)) = digest {
            assert_eq!(got.len(), count, "{name}: simplex count");
            assert_eq!(digest_of(&got), d, "{name}: simplices and value bits");
            if reference {
                // The frozen builder's values: the current ones, moved by the
                // recorded differences of bits.
                let mut before = BTreeMap::new();
                for (key, &v) in &got {
                    let b = match moved.get(key) {
                        Some(&delta) => f64::from_bits((v.to_bits() as i64 + delta) as u64),
                        None => v,
                    };
                    before.insert(key.clone(), b);
                }
                assert_eq!(
                    Some(digest_of(&before)),
                    refdigest,
                    "{name}: the frozen complex"
                );
                moved_total += moved.len();
                for (key, b) in &before {
                    let rel = (got[key] - b).abs() / b.max(1e-300);
                    assert!(rel <= 1e-13, "{name} {key:?}: {} vs frozen {b}", got[key]);
                }
            }
        } else {
            assert_eq!(got.len(), want.len(), "{name}: simplex count");
            for (key, v) in &want {
                let g = got
                    .get(key)
                    .unwrap_or_else(|| panic!("{name}: {key:?} missing"));
                assert_eq!(g.to_bits(), v.to_bits(), "{name} {key:?}: {g} vs {v}");
            }
            for (key, b) in &frozen {
                let rel = (got[key] - b).abs() / b.max(1e-300);
                assert!(rel <= 1e-13, "{name} {key:?}: {} vs frozen {b}", got[key]);
            }
        }
        // The properties the native tests checked on these complexes.
        match name {
            "monotone_18_3d" => {
                assert!(!got.is_empty());
                for (key, &v) in &got {
                    assert!(v <= r + 1e-12);
                    if key.len() >= 2 {
                        for f in facets(key) {
                            let fv = got
                                .get(&f)
                                .unwrap_or_else(|| panic!("{key:?}: facet {f:?} missing"));
                            assert!(*fv <= v + 1e-12);
                        }
                    }
                }
            }
            "max_dim_zero" => {
                assert_eq!(got.len(), 2);
                assert!(got.keys().all(|k| k.len() == 1));
            }
            _ => {}
        }
    }
    assert_eq!(cases, 4 + 4 + 12);
    assert!(
        moved_total > 0,
        "the frozen builder's differences were read"
    );
}

/// cech_matches_cgal_oracle: the CGAL-backed values of
/// archive/cpp:test/native/cech_fixture.hpp (gen_cech_fixture.mjs), the same
/// simplex list and every value within 1e-9 relative.
#[test]
fn full_cech_matches_the_cgal_values() {
    let mut it = lines();
    let mut cases = 0;
    while let Some(line) = it.next() {
        let f: Vec<&str> = line.split_whitespace().collect();
        if f[0] != "cgal" {
            continue;
        }
        let name = f[1];
        let dim: usize = f[2].parse().unwrap();
        let r = hex(f[3]);
        let k: i32 = f[4].parse().unwrap();
        let pts = points_of(it.next().unwrap());
        let mut want = BTreeMap::new();
        for l in it.by_ref() {
            if l == "end" {
                break;
            }
            let h: Vec<&str> = l.split(' ').collect();
            want.insert(key_of(h[1]), hex(h[2]));
        }
        let got = rust_cech(&pts, dim, r, k, usize::MAX).unwrap();
        assert_eq!(got.len(), want.len(), "{name}: simplex count");
        let mut bad = 0;
        for (key, &v) in &want {
            match got.get(key) {
                Some(&g) if (g - v).abs() <= 1e-9 * (1.0 + v.abs()) => {}
                _ => bad += 1,
            }
        }
        assert_eq!(bad, 0, "{name}: {bad} mismatches against CGAL");
        cases += 1;
    }
    assert_eq!(cases, 4);
}

/// cech_simplex_budget_throws, full_cech_messages_and_budget_are_unchanged,
/// validation_cech: the refusals.
#[test]
fn full_cech_refusals() {
    let msg = |r: Result<SimplexMap, Error>| match r {
        Err(Error::Allocation(a)) => panic!("unexpected allocation failure: {a:?}"),
        Err(Error::InvalidInput(m)) => format!("invalid {m}"),
        Err(Error::TooLarge(m)) => format!("large {m}"),
        Ok(m) => format!("ok {}", m.len()),
    };
    let pts = [0.0, 0.0, 0.0, 1.0, 0.0, 0.0];
    assert_eq!(
        msg(rust_cech(&pts, 0, 1.0, 3, usize::MAX)),
        "invalid cech_complex: dim must be positive"
    );
    assert_eq!(
        msg(rust_cech(&[1.0, 2.0, 3.0, 4.0], 3, 1.0, 3, usize::MAX)),
        "invalid cech_complex: points length must be a multiple of dim"
    );
    assert_eq!(
        msg(rust_cech(&pts, 3, 0.0, 3, usize::MAX)),
        "invalid cech_complex: max_radius must be positive"
    );
    assert_eq!(
        msg(rust_cech(&pts, 3, 1.0, -1, usize::MAX)),
        "invalid cech_complex: max_simplex_dimension must be non-negative"
    );
    let mut rng = SignedXorshift(777_777_777);
    let dense: Vec<f64> = (0..12 * 3).map(|_| rng.next() * 0.01).collect();
    assert!(msg(rust_cech(&dense, 3, 1.0, 4, 50)).contains("simplex budget exceeded (50)"));
}

// ---- 4. the Delaunay–Čech filtration ------------------------------------------------------

/// The inputs of the recorder's Delaunay–Čech section, by name.
fn dc_inputs() -> HashMap<String, (Vec<f64>, usize)> {
    let mut m = HashMap::new();
    let mut put = |name: String, p: Vec<f64>, dim: usize| {
        m.insert(name, (p, dim));
    };
    for seed in 1..=6u64 {
        put(format!("d1_2d_s{seed}"), cloud(150, 2, seed), 2);
        put(format!("d1_3d_s{seed}"), cloud(90, 3, 100 + seed), 3);
    }
    put("d1_1d".into(), cloud(40, 1, 7), 1);
    put("d1_3d_offset".into(), sm_cloud(80, 3, 8, 1e-3, 1e6), 3);
    for dim in 2..=3usize {
        for slant in 0..=1u64 {
            let mut u = SplitMix(31 + dim as u64 + 2 * slant);
            let mut p = Vec::new();
            for _ in 0..25 {
                let t = u.next();
                p.push(t);
                p.push(if slant == 1 { 0.3 * t - 0.2 } else { 0.0 });
                if dim == 3 {
                    p.push(if slant == 1 { -0.7 * t + 0.1 } else { 0.0 });
                }
            }
            put(format!("line_{dim}d_slant{slant}"), p, dim);
        }
    }
    {
        let mut u = SplitMix(41);
        let mut p = Vec::new();
        for _ in 0..60 {
            let a = u.next();
            let b = u.next();
            p.extend([a, b, 0.3 * a - 0.2 * b + 0.5]);
        }
        put("tilted_plane".into(), p, 3);
    }
    put("all_equal".into(), [0.25, -3.0].repeat(7), 2);
    put("one_point".into(), vec![1.0, 2.0, 3.0], 3);
    for dim in 1..=3usize {
        for seed in 1..=5u64 {
            let n = [60, 70, 40][dim - 1];
            put(
                format!("d2_{dim}d_s{seed}"),
                cloud(n, dim, 1000 * dim as u64 + seed),
                dim,
            );
        }
    }
    put("grid_7x7".into(), grid2(7, 1.0, 0.0), 2);
    put("grid_4cubed".into(), grid3(4, 1.0), 3);
    {
        let mut bcc = Vec::new();
        for i in 0..3 {
            for j in 0..3 {
                for l in 0..3 {
                    let (x, y, z) = (i as f64, j as f64, l as f64);
                    bcc.extend([x, y, z, x + 0.5, y + 0.5, z + 0.5]);
                }
            }
        }
        put("bcc_3".into(), bcc, 3);
    }
    put("dyadic_8x8".into(), grid2(8, 0.125, -3.0), 2);
    put(
        "copies_40_10".into(),
        with_copies_every(cloud(40, 3, 77), 3, 0, 4, 40),
        3,
    );
    put("d4_2d".into(), cloud(120, 2, 502), 2);
    put("d4_3d".into(), cloud(60, 3, 503), 3);
    for dim in 2..=3usize {
        for seed in 1..=8u64 {
            let n = if dim == 2 { 300 } else { 150 };
            put(
                format!("d5_{dim}d_s{seed}"),
                cloud(n, dim, 9000 + 10 * dim as u64 + seed),
                dim,
            );
        }
    }
    for dim in 1..=3usize {
        put(
            format!("d7_copies_{dim}d"),
            with_copies_every(cloud(30, dim, 600 + dim as u64), dim, 3, 4, 30),
            dim,
        );
    }
    for seed in 1..=4u64 {
        put(
            format!("d7_runaway_s{seed}"),
            with_copies_every(cloud(200, 3, 4200 + seed), 3, 0, 5, 200),
            3,
        );
    }
    put("cospherical_grid_12x12".into(), grid2(12, 0.1, 0.0), 2);
    put("cospherical_grid_5cubed".into(), grid3(5, 1.0), 3);
    {
        let mut circle = Vec::new();
        for i in 0..24 {
            let t = (i as f64 - 12.0) / 6.0;
            circle.extend([(1.0 - t * t) / (1.0 + t * t), 2.0 * t / (1.0 + t * t)]);
        }
        put("cospherical_circle_24".into(), circle, 2);
        let mut sphere = Vec::new();
        for i in 0..8 {
            let s = |b: i32| if i & b != 0 { 1.0 } else { -1.0 };
            sphere.extend([s(1), s(2), s(4)]);
        }
        for a in [-1.0f64, 1.0] {
            for ax in 0..3 {
                let mut p = [0.0; 3];
                p[ax] = a * 3.0f64.sqrt();
                sphere.extend(p);
            }
        }
        put("cospherical_sphere_14".into(), sphere, 3);
    }
    for k in [4usize, 9, 12] {
        put(format!("d8_grid_{k}"), grid2(k, 1.0, 0.0), 2);
    }
    put("d8_tenth_5cubed".into(), grid3(5, 0.1), 3);
    put(
        "d8_copies_60_12".into(),
        with_copies_every(cloud(60, 3, 818), 3, 0, 1, 12),
        3,
    );
    for dim in 2..=3usize {
        let base = cloud(80, dim, 3300 + dim as u64);
        for (t, (s, o)) in [(1.0, 1e6), (1e-6, 0.0), (1e-3, -1e5)]
            .into_iter()
            .enumerate()
        {
            put(
                format!("d9_{dim}d_t{t}"),
                base.iter().map(|&x| o + s * x).collect(),
                dim,
            );
        }
        put(format!("d9_{dim}d_base"), base, dim);
    }
    put("refuse_dim_4".into(), vec![0.0; 4], 4);
    put("refuse_dim_0".into(), vec![0.0, 0.0, 1.0, 1.0], 0);
    put("refuse_length".into(), vec![0.0, 0.0, 1.0], 2);
    put("refuse_empty".into(), vec![], 2);
    put("refuse_nan".into(), vec![0.0, f64::NAN, 1.0, 1.0], 2);
    put("refuse_inf".into(), vec![0.0, 0.0, f64::INFINITY, 1.0], 2);
    m
}

fn dc_digest(dc: &DelaunayCechFiltration) -> String {
    let f = &dc.filtration;
    let mut h = Fnv::new();
    h.u64(i64::from(f.dimension) as u64);
    for d in 0..4 {
        h.u64(f.simplices[d].len() as u64);
        for &v in &f.simplices[d] {
            h.u64(u64::from(v));
        }
        h.u64(f.facets[d].len() as u64);
        for &x in &f.facets[d] {
            h.u64(u64::from(x));
        }
        h.u64(f.values[d].len() as u64);
        for &x in &f.values[d] {
            h.f64(x);
        }
    }
    h.u64(dc.repairs as u64);
    h.u64(dc.merged_points as u64);
    h.hex()
}

fn input_digest(p: &[f64], dim: usize) -> String {
    let mut h = Fnv::new();
    h.u64(dim as u64);
    h.u64(p.len() as u64);
    for &x in p {
        h.f64(x);
    }
    h.hex()
}

fn dc(p: &[f64], dim: usize) -> DelaunayCechFiltration {
    delaunay_cech_filtration(p, dim).unwrap()
}

/// Every simplex of a filtration, with its value.
fn all_simplices(f: &Filtration) -> SimplexMap {
    let mut m = BTreeMap::new();
    if f.dimension < 0 {
        return m;
    }
    for d in 0..=f.dimension as usize {
        for i in 0..f.count(d) {
            m.insert(
                f.simplices[d][i * (d + 1)..(i + 1) * (d + 1)].to_vec(),
                f.values[d][i],
            );
        }
    }
    m
}

fn euler(m: &SimplexMap) -> i64 {
    m.keys()
        .map(|k| if k.len() % 2 == 1 { 1 } else { -1 })
        .sum()
}

/// The `dc` lines re-recorded deliberately on 2026-10-17 (report 34), each
/// after the C++'s line kept as `# before`: the slanted lines and the
/// tilted plane, which are not exactly flat (rounded coefficients) and are
/// built at their exact rank since, and the 2D grids, the cospherical
/// circle and the lattice spaced 0.1, whose ties the exact input breaks
/// now. Evidence: [`delaunay_cech_cells_are_regular`].
// After rebasing report 34 onto report 35: 121 earlier re-records,
// then 11 changed lines with exact input triangulations. Both the regular
// cells and the smallest enclosing radii are checked live below.
const DELIBERATE_DC_LINES: usize = 121 + 11;

/// The evidence of the `dc` re-record: every recorded input's Delaunay
/// cells, at its exact rank, are a regular triangulation of it in exact
/// arithmetic (`exact_reference::check_regular_in`).
#[test]
fn delaunay_cech_cells_are_regular() {
    use tda_core::alpha::delaunay_cech::delaunay_cells;
    use tda_core::alpha::frame::{exact_frame, exact_frame_x_axis};
    let inputs = dc_inputs();
    let mut checked = 0;
    for line in lines().filter(|l| l.starts_with("dc ")) {
        let f: Vec<&str> = line.splitn(6, ' ').collect();
        let (p, _) = &inputs[f[1]];
        let dim: usize = f[2].parse().unwrap();
        if !(1..=3).contains(&dim)
            || p.is_empty()
            || p.len() % dim != 0
            || p.iter().any(|x| !x.is_finite())
        {
            continue;
        }
        let coords: Vec<f64> = p
            .chunks_exact(dim)
            .flat_map(|q| {
                let mut r = [0.0; 4];
                r[..dim].copy_from_slice(q);
                r
            })
            .collect();
        let Ok(cells) = delaunay_cells(&coords, dim) else {
            continue;
        };
        let frame = if dim == 1 {
            exact_frame_x_axis(&coords)
        } else {
            exact_frame(&coords)
        };
        let axes: Vec<usize> = match cells.rank {
            0 => continue,
            3 => vec![0, 1, 2],
            2 => frame.axes.to_vec(),
            _ => vec![frame.axes[0]],
        };
        exact_reference::check_regular_in(&coords, &axes, &cells.cells, &cells.hidden)
            .unwrap_or_else(|e| panic!("{}: {e}", f[1]));
        checked += 1;
    }
    assert!(checked > 70, "{checked}");
    assert_eq!(
        FIXTURE
            .lines()
            .filter(|l| l.starts_with("# before dc "))
            .count(),
        DELIBERATE_DC_LINES
    );
}

/// Every Delaunay–Čech filtration of the recorder: the C++ builder's bits
/// (simplices, facet tables, values, repairs, merged points) or its refusal.
#[test]
fn delaunay_cech_filtrations_are_the_cpp_bits() {
    let inputs = dc_inputs();
    let mut seen = 0;
    for line in lines().filter(|l| l.starts_with("dc ")) {
        let f: Vec<&str> = line.splitn(6, ' ').collect();
        let name = f[1];
        let dim: usize = f[2].parse().unwrap();
        let (p, d) = inputs
            .get(name)
            .unwrap_or_else(|| panic!("no input {name}"));
        assert_eq!(*d, dim, "{name}");
        assert_eq!(
            input_digest(p, dim),
            f[3],
            "{name}: the generators disagree"
        );
        let got = delaunay_cech_filtration(p, dim);
        match f[4] {
            "ok" => {
                let rest: Vec<&str> = f[5].split(' ').collect();
                let g = got.unwrap_or_else(|e| panic!("{name}: {e:?}"));
                assert_eq!(dc_digest(&g), rest[0], "{name}: the filtration");
                assert_eq!(g.filtration.dimension.to_string(), rest[1], "{name}");
                assert_eq!(g.repairs.to_string(), rest[2], "{name}");
                assert_eq!(g.merged_points.to_string(), rest[3], "{name}");
            }
            "err" => match got {
                Err(Error::Allocation(a)) => panic!("unexpected allocation failure: {a:?}"),
                Err(Error::InvalidInput(m)) => assert_eq!(m, f[5], "{name}"),
                other => panic!("{name}: {other:?}, the C++ refused: {}", f[5]),
            },
            other => panic!("{other}"),
        }
        seen += 1;
    }
    assert_eq!(seen, inputs.len());
    let mut cutoffs = 0;
    for line in lines().filter(|l| l.starts_with("cutoff ")) {
        let f: Vec<&str> = line.splitn(5, ' ').collect();
        let r = hex(f[1]);
        let k: i32 = f[2].parse().unwrap();
        match (validate_cutoff(r, k), f[3]) {
            (Ok(()), "ok") => {}
            (Err(Error::InvalidInput(m)), "err") => assert_eq!(m, f[4]),
            (other, _) => panic!("cutoff {r} {k}: {other:?} vs {line}"),
        }
        cutoffs += 1;
    }
    assert_eq!(cutoffs, 4);
}

/// The circumsphere (center in the affine hull) of the rows `ids` of `p`.
fn circumsphere(p: &[f64], dim: usize, ids: &[u32]) -> (Vec<f64>, f64) {
    let p0 = &p[ids[0] as usize * dim..(ids[0] as usize + 1) * dim];
    let m = ids.len() - 1;
    let rows: Vec<Vec<f64>> = ids[1..]
        .iter()
        .map(|&i| (0..dim).map(|d| p[i as usize * dim + d] - p0[d]).collect())
        .collect();
    let mut a = vec![vec![0.0; m + 1]; m];
    for j in 0..m {
        for k in 0..m {
            a[j][k] = rows[j].iter().zip(&rows[k]).map(|(x, y)| x * y).sum();
        }
        a[j][m] = 0.5 * rows[j].iter().map(|x| x * x).sum::<f64>();
    }
    for col in 0..m {
        let piv = (col..m)
            .max_by(|&x, &y| a[x][col].abs().total_cmp(&a[y][col].abs()))
            .unwrap();
        a.swap(col, piv);
        for r in 0..m {
            if r != col {
                let t = a[r][col] / a[col][col];
                let pivot_row = a[col].clone();
                for (x, &y) in a[r][col..].iter_mut().zip(&pivot_row[col..]) {
                    *x -= t * y;
                }
            }
        }
    }
    let lambda: Vec<f64> = (0..m).map(|j| a[j][m] / a[j][j]).collect();
    let center: Vec<f64> = (0..dim)
        .map(|d| p0[d] + (0..m).map(|j| lambda[j] * rows[j][d]).sum::<f64>())
        .collect();
    let r2 = (0..dim).map(|d| (center[d] - p0[d]).powi(2)).sum();
    (center, r2)
}

/// D1 (faces_are_those_of_an_empty_sphere_triangulation): the top cells have
/// empty circumspheres, every face of a top cell is present, nothing else is,
/// and the complex is a ball (Euler characteristic 1).
fn check_is_delaunay(p: &[f64], dim: usize, what: &str) {
    let g = dc(p, dim);
    let all = all_simplices(&g.filtration);
    let top = g.filtration.dimension as usize;
    let n = p.len() / dim;
    let mut implied = BTreeSet::new();
    let mut nonempty = 0;
    for i in 0..g.filtration.count(top) {
        let cell = &g.filtration.simplices[top][i * (top + 1)..(i + 1) * (top + 1)];
        for mask in 1u32..(1 << cell.len()) {
            implied.insert(
                (0..cell.len())
                    .filter(|j| mask & (1 << j) != 0)
                    .map(|j| cell[j])
                    .collect::<Vec<u32>>(),
            );
        }
        if top == 0 {
            continue;
        }
        let (c, r2) = circumsphere(p, dim, cell);
        for q in 0..n {
            if cell.contains(&(q as u32)) {
                continue;
            }
            let d2: f64 = (0..dim).map(|d| (p[q * dim + d] - c[d]).powi(2)).sum();
            if d2 < r2 * (1.0 - 1e-9) {
                nonempty += 1;
            }
        }
    }
    assert_eq!(
        nonempty, 0,
        "{what}: points strictly inside a top cell's circumsphere"
    );
    let keys: BTreeSet<Vec<u32>> = all.keys().cloned().collect();
    assert_eq!(keys, implied, "{what}: the faces of the top cells");
    assert_eq!(euler(&all), 1, "{what}");
}

#[test]
fn delaunay_cech_is_an_empty_sphere_triangulation() {
    for seed in 1..=6u64 {
        check_is_delaunay(&cloud(150, 2, seed), 2, &format!("2D seed {seed}"));
        check_is_delaunay(&cloud(90, 3, 100 + seed), 3, &format!("3D seed {seed}"));
    }
    check_is_delaunay(&cloud(40, 1, 7), 1, "1D");
    check_is_delaunay(
        &sm_cloud(80, 3, 8, 1e-3, 1e6),
        3,
        "3D offset 1e6 scale 1e-3",
    );
}

/// D1 lower_rank_inputs_take_the_lower_rank_paths.
#[test]
fn lower_rank_inputs_take_the_lower_rank_paths() {
    use tda_core::alpha::frame::exact_affine_rank;
    let inputs = dc_inputs();
    let rows4 = |p: &[f64], dim: usize| -> Vec<f64> {
        p.chunks_exact(dim)
            .flat_map(|q| {
                let mut r = [0.0; 4];
                r[..dim].copy_from_slice(q);
                r
            })
            .collect()
    };
    for dim in 2..=3usize {
        for slant in 0..=1 {
            let (p, _) = &inputs[&format!("line_{dim}d_slant{slant}")];
            let n = p.len() / dim;
            // The slanted lines are rounded (0.3 t - 0.2, -0.7 t + 0.1), so
            // not exactly collinear: since 2026-10-17 the rank is exact and
            // they are triangulated at it (report 34).
            let rank = exact_affine_rank(&rows4(p, dim));
            if rank > 1 {
                assert_eq!(slant, 1);
                let g = dc(p, dim);
                assert_eq!(g.filtration.dimension as u32, rank, "slanted line {dim}D");
                assert_eq!(euler(&all_simplices(&g.filtration)), 1);
                continue;
            }
            let mut order: Vec<(f64, u32)> = (0..n).map(|i| (p[i * dim], i as u32)).collect();
            order.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
            let mut expect: BTreeSet<Vec<u32>> = (0..n as u32).map(|i| vec![i]).collect();
            for w in order.windows(2) {
                let mut e = vec![w[0].1, w[1].1];
                e.sort_unstable();
                expect.insert(e);
            }
            let got: BTreeSet<Vec<u32>> =
                all_simplices(&dc(p, dim).filtration).into_keys().collect();
            assert_eq!(got, expect, "collinear {dim}D slant {slant}");
        }
    }
    // 0.3 a - 0.2 b + 0.5, rounded: not exactly coplanar, so full rank.
    let (p, _) = &inputs["tilted_plane"];
    let g = dc(p, 3);
    assert_eq!(exact_affine_rank(&rows4(p, 3)), 3);
    assert_eq!(g.filtration.dimension, 3);
    assert_eq!(euler(&all_simplices(&g.filtration)), 1);
    let all = all_simplices(&dc(&inputs["all_equal"].0, 2).filtration);
    assert_eq!(all.len(), 1);
    assert!(all.contains_key(&vec![0]));
    assert_eq!(all_simplices(&dc(&[1.0, 2.0, 3.0], 3).filtration).len(), 1);
}

/// The Delaunay–Čech complex at a cutoff and cap, as the filter of the whole
/// filtration (the native test's delaunay_cech_complex).
fn dc_kept(all: &SimplexMap, r: f64, k: usize) -> SimplexMap {
    all.iter()
        .filter(|(key, &v)| key.len() - 1 <= k && v <= r)
        .map(|(key, &v)| (key.clone(), v))
        .collect()
}

/// D2, D3 values_are_the_full_cech_values_bit_for_bit: every kept
/// Delaunay–Čech simplex is in the full Čech complex with the same value bits,
/// and every Delaunay simplex the full complex keeps is kept.
fn compare_with_full(
    p: &[f64],
    dim: usize,
    r: f64,
    k: usize,
    every: &SimplexMap,
    what: &str,
) -> usize {
    let del = dc_kept(every, r, k);
    let full = rust_cech(p, dim, r, k as i32, usize::MAX).unwrap();
    for (key, v) in &del {
        let f = full
            .get(key)
            .unwrap_or_else(|| panic!("{what}: {key:?} not in the full Čech complex"));
        assert_eq!(f.to_bits(), v.to_bits(), "{what}: {key:?}");
    }
    for key in full.keys() {
        if every.contains_key(key) {
            assert!(
                del.contains_key(key),
                "{what}: Delaunay simplex {key:?} of the full complex dropped"
            );
        }
    }
    del.len()
}

#[test]
fn values_are_the_full_cech_values_bit_for_bit() {
    let mut checked = 0;
    for dim in 1..=3usize {
        let n = [60, 70, 40][dim - 1];
        let radii: [f64; 3] = if dim == 3 {
            [0.12, 0.25, 0.4]
        } else {
            [0.05, 0.12, 0.3]
        };
        for seed in 1..=5u64 {
            let p = cloud(n, dim, 1000 * dim as u64 + seed);
            let every = all_simplices(&dc(&p, dim).filtration);
            for r in radii {
                for k in 1..=dim + 1 {
                    checked += compare_with_full(
                        &p,
                        dim,
                        r,
                        k,
                        &every,
                        &format!("dim {dim} seed {seed} r {r} k {k}"),
                    );
                }
            }
        }
    }
    assert!(checked > 10_000, "{checked}");
}

#[test]
fn values_are_the_full_cech_values_on_lattices_and_duplicates() {
    let inputs = dc_inputs();
    for (name, scale) in [
        ("grid_7x7", 1.0),
        ("grid_4cubed", 1.0),
        ("bcc_3", 1.0),
        ("dyadic_8x8", 0.125),
        ("copies_40_10", 0.25),
    ] {
        let (p, dim) = &inputs[name];
        let every = all_simplices(&dc(p, *dim).filtration);
        for r in [0.4, 0.75, 1.3] {
            let del = dc_kept(&every, r * scale, *dim);
            let full = rust_cech(p, *dim, r * scale, *dim as i32, usize::MAX).unwrap();
            for (key, v) in &del {
                let f = full
                    .get(key)
                    .unwrap_or_else(|| panic!("{name} r {r}: {key:?} not in the full complex"));
                assert_eq!(f.to_bits(), v.to_bits(), "{name} r {r}: {key:?}");
            }
        }
    }
}

/// D4 cutoff_is_a_closed_value_filter_with_a_dimension_cap, through the
/// builder's own cutoff (delaunay_cech_bulk, what the module returns).
#[test]
fn cutoff_is_a_closed_value_filter_with_a_dimension_cap() {
    for dim in 2..=3usize {
        let p = cloud(if dim == 2 { 120 } else { 60 }, dim, 500 + dim as u64);
        let every = all_simplices(&dc(&p, dim).filtration);
        for r in [0.03, 0.1, 0.2, 0.5, f64::INFINITY] {
            for k in 0..=4usize {
                let bulk = delaunay_cech_bulk(&p, dim as i32, r, k as i32, false).unwrap();
                let f = &bulk.filtration;
                let mut kept = BTreeMap::new();
                for &id in &bulk.order.order {
                    let (d, i) = bulk.order.locate(id);
                    kept.insert(
                        f.simplices[d][i * (d + 1)..(i + 1) * (d + 1)].to_vec(),
                        f.values[d][i],
                    );
                }
                let expected = every
                    .iter()
                    .filter(|(key, &v)| key.len() - 1 <= k && v <= r)
                    .count();
                assert_eq!(kept.len(), expected, "dim {dim} r {r} k {k}");
                for (key, &v) in &kept {
                    assert!(v <= r && key.len() - 1 <= k);
                    assert_eq!(every[key].to_bits(), v.to_bits());
                    if key.len() > 1 {
                        for f in facets(key) {
                            assert!(
                                kept.contains_key(&f),
                                "dim {dim} r {r} k {k}: facet {f:?} of {key:?}"
                            );
                        }
                    }
                }
                if r == f64::INFINITY && k >= dim {
                    assert_eq!(kept.len(), every.len());
                }
            }
        }
    }
}

/// D5 output_is_a_filtration_and_general_position_needs_no_repair (and the
/// full Čech builder has no inversion there either).
#[test]
fn output_is_a_filtration_and_general_position_needs_no_repair() {
    let inputs = dc_inputs();
    for dim in 2..=3usize {
        for seed in 1..=8u64 {
            let (p, _) = &inputs[&format!("d5_{dim}d_s{seed}")];
            let g = dc(p, dim);
            assert_eq!(g.repairs, 0, "dim {dim} seed {seed}");
            assert_eq!(inversions(&all_simplices(&g.filtration)), 0);
            let r = if dim == 2 { 0.08 } else { 0.15 };
            let full = rust_cech(p, dim, r, dim as i32 + 1, usize::MAX).unwrap();
            assert_eq!(inversions(&full), 0, "full Čech dim {dim} seed {seed}");
        }
    }
}

/// D7 duplicates_keep_one_vertex_the_smallest_index and
/// duplicates_never_reach_the_triangulation (200 points and 40 copies, the
/// input that made Geogram's walk run away).
#[test]
fn duplicates_keep_one_vertex_the_smallest_index() {
    let inputs = dc_inputs();
    for dim in 1..=3usize {
        let (p, _) = &inputs[&format!("d7_copies_{dim}d")];
        let g = dc(p, dim);
        assert_eq!(g.merged_points, 7);
        let vertices: BTreeSet<u32> = g.filtration.simplices[0].iter().copied().collect();
        assert_eq!(vertices.len(), 30);
        assert_eq!(*vertices.iter().next_back().unwrap(), 29);
    }
    for seed in 1..=4u64 {
        let (p, _) = &inputs[&format!("d7_runaway_s{seed}")];
        let t0 = std::time::Instant::now();
        let g = dc(p, 3);
        assert_eq!(g.merged_points, 40);
        assert!(t0.elapsed().as_secs_f64() < 20.0);
    }
}

/// cospherical_lattices_triangulate: a triangulation of the convex hull.
#[test]
fn cospherical_lattices_triangulate() {
    let inputs = dc_inputs();
    for name in [
        "cospherical_grid_12x12",
        "cospherical_grid_5cubed",
        "cospherical_circle_24",
        "cospherical_sphere_14",
    ] {
        let (p, dim) = &inputs[name];
        let all = all_simplices(&dc(p, *dim).filtration);
        assert_eq!(euler(&all), 1, "{name}");
        assert_eq!(
            all.keys().filter(|k| k.len() == 1).count(),
            p.len() / dim,
            "{name}"
        );
    }
}

/// D8 two_calls_give_the_same_complex.
#[test]
fn two_calls_give_the_same_complex() {
    let inputs = dc_inputs();
    for name in [
        "d8_grid_4",
        "d8_grid_9",
        "d8_grid_12",
        "d8_tenth_5cubed",
        "d8_copies_60_12",
    ] {
        let (p, dim) = &inputs[name];
        let first = dc(p, *dim);
        for _ in 0..10 {
            assert_eq!(dc(p, *dim), first, "{name}");
        }
    }
}

/// D9 translation_and_scale_keep_the_complex.
#[test]
fn translation_and_scale_keep_the_complex() {
    let inputs = dc_inputs();
    for dim in 2..=3usize {
        let reference: BTreeSet<Vec<u32>> =
            all_simplices(&dc(&inputs[&format!("d9_{dim}d_base")].0, dim).filtration)
                .into_keys()
                .collect();
        for t in 0..3 {
            let all = all_simplices(&dc(&inputs[&format!("d9_{dim}d_t{t}")].0, dim).filtration);
            assert!(all.values().all(|v| v.is_finite()));
            let keys: BTreeSet<Vec<u32>> = all.into_keys().collect();
            assert_eq!(keys, reference, "dim {dim} transform {t}");
        }
    }
}

/// D10 invalid_input_is_refused (the filtration's own refusals are compared
/// with the C++ texts in delaunay_cech_filtrations_are_the_cpp_bits; here the
/// cutoff through the builder).
#[test]
fn invalid_cutoffs_are_refused() {
    let p = [0.0, 0.0, 1.0, 1.0];
    for (r, k) in [(0.0, 2), (-1.0, 2), (f64::NAN, 2), (1.0, -1)] {
        assert!(
            matches!(
                delaunay_cech_bulk(&p, 2, r, k, false),
                Err(Error::InvalidInput(_))
            ),
            "{r} {k}"
        );
        assert!(validate_cutoff(r, k).is_err());
    }
}

// ---- 5. the other refusals of archive/cpp:test/native/test_edge_cases.cpp -------------------------------------------

/// validation_regular_triangulation (the C++ wrapper called the Rust
/// triangulation): a length that is not [x,y,z,w] per point, a negative
/// weight where weights must be non-negative.
#[test]
fn regular_triangulation_refusals() {
    let opts = Options3 {
        require_non_negative_weights: true,
        deterministic_order: false,
    };
    assert!(matches!(
        regular_triangulation_3d(&[1.0, 2.0, 3.0], opts),
        Err(Error::InvalidInput(_))
    ));
    let negative = [
        0.0, 0.0, 0.0, -1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0,
    ];
    assert!(matches!(
        regular_triangulation_3d(&negative, opts),
        Err(Error::InvalidInput(_))
    ));
}

/// validation_sampling and fps_single_landmark_early_return.
#[test]
fn farthest_point_sampling_refusals_and_one_landmark() {
    assert!(choose_n_farthest_points(&[1.0, 2.0, 3.0, 4.0], 3, 2, 0).is_err());
    assert!(choose_n_farthest_points(&[0.0, 0.0, 0.0, 1.0, 0.0, 0.0], 3, 2, 5).is_err());
    assert!(nearest_landmark_table(&[1.0, 2.0, 3.0, 4.0], 3, &[0]).is_err());
    assert_eq!(
        choose_n_farthest_points(&[0.0, 0.0, 0.0, 1.0, 0.0, 0.0], 3, 1, 1).unwrap(),
        vec![1]
    );
}

/// Every recorded full Čech complex and Delaunay–Čech filtration has values
/// within the accuracy contract of report 35 (2^-44 of the exact smallest
/// enclosing ball radius, its nearest double outside [2^-1021, 2^1023)),
/// against the exact reference of `tests/exact_ball/`.
#[test]
fn recorded_values_are_within_the_contract_of_the_exact_radii() {
    let mut checked = 0;
    let mut it = lines();
    while let Some(line) = it.next() {
        let f: Vec<&str> = line.split_whitespace().collect();
        if f[0] != "cech" {
            continue;
        }
        let dim: usize = f[2].parse().unwrap();
        let budget = match f[5].parse::<usize>().unwrap() {
            0 => usize::MAX,
            b => b,
        };
        let pts = points_of(it.next().unwrap());
        if let Ok(got) = rust_cech(&pts, dim, hex(f[3]), f[4].parse().unwrap(), budget) {
            let (n, outside, _) = against_exact(&pts, dim, &got);
            assert_eq!(outside, 0, "{}: {outside} of {n} values outside", f[1]);
            checked += n;
        }
    }
    for (name, (p, dim)) in dc_inputs() {
        if let Ok(g) = delaunay_cech_filtration(&p, dim) {
            let (n, outside, _) = against_exact(&p, dim, &all_simplices(&g.filtration));
            assert_eq!(outside, 0, "{name}: {outside} of {n} values outside");
            checked += n;
        }
    }
    assert!(checked > 100_000, "{checked}");
}

// ---- re-recording (rust-port-2026-10, report 35) ------------------------------------------

/// How a builder's values compare with the exact smallest enclosing ball
/// radii: `(values, outside the contract, largest distance in ulps to the
/// exact radius's nearest double)`.
fn against_exact(p: &[f64], dim: usize, m: &SimplexMap) -> (usize, usize, u64) {
    let (mut outside, mut worst) = (0, 0);
    for (key, &v) in m {
        let q = exact_ball::simplex_r2(p, dim, key);
        if !exact_ball::radius_within_contract(&q, v) {
            outside += 1;
        }
        worst = worst.max(exact_reference::ulps(v, exact_ball::round_sqrt(&q)));
    }
    (m.len(), outside, worst)
}

/// Writes the fixture re-recorded for the values of report 35 to
/// `CECH_RERECORD_OUT`: every changed value, digest and Delaunay–Čech line
/// takes this build's result, with the replaced line kept above it as a
/// `# before` comment; the frozen builder's differences (`moved`) are
/// carried over to the new values, so the frozen values (and `refdigest`)
/// stay what they were. The C++ values of the digest-only blocks are read
/// from `CECH_RERECORD_OLD` (`name key hex` per simplex, printed by the
/// d95f2220 builder, which gave the C++ bits). Prints the comparison of the
/// old and new values with the exact radii.
#[test]
#[ignore = "re-records tests/fixtures/cech_dcech/cpp_oracle.txt (report 35)"]
fn rerecord_for_the_accuracy_contract() {
    let out_path = std::env::var("CECH_RERECORD_OUT").expect("CECH_RERECORD_OUT");
    let old_path = std::env::var("CECH_RERECORD_OLD").expect("CECH_RERECORD_OLD");
    let mut old: HashMap<String, SimplexMap> = HashMap::new();
    for l in std::fs::read_to_string(old_path).unwrap().lines() {
        let f: Vec<&str> = l.split(' ').collect();
        old.entry(f[0].to_string())
            .or_default()
            .insert(key_of(f[1]), hex(f[2]));
    }
    let inputs = dc_inputs();
    let all: Vec<&str> = FIXTURE.lines().collect();
    let mut out: Vec<String> = Vec::new();
    let mut i = 0;
    while i < all.len() {
        let line = all[i];
        i += 1;
        if line.starts_with("dc ") {
            let f: Vec<&str> = line.splitn(6, ' ').collect();
            let (p, dim) = &inputs[f[1]];
            if f[4] == "ok" {
                let g = dc(p, *dim);
                let rest: Vec<&str> = f[5].split(' ').collect();
                let new = format!(
                    "dc {} {} {} ok {} {} {} {}",
                    f[1],
                    f[2],
                    f[3],
                    dc_digest(&g),
                    g.filtration.dimension,
                    g.repairs,
                    g.merged_points
                );
                let (n, outside, worst) = against_exact(p, *dim, &all_simplices(&g.filtration));
                println!(
                    "dc {}: {n} values, {outside} outside the contract, worst {worst} ulps; repairs {} -> {}",
                    f[1], rest[2], g.repairs
                );
                if new != line {
                    out.push(format!("# before {line}"));
                }
                out.push(new);
            } else {
                out.push(line.to_string());
            }
            continue;
        }
        if !line.starts_with("cech ") {
            out.push(line.to_string());
            continue;
        }
        // A full Čech block: header, points, records up to "end".
        out.push(line.to_string());
        let f: Vec<&str> = line.split_whitespace().collect();
        let name = f[1];
        let dim: usize = f[2].parse().unwrap();
        let r = hex(f[3]);
        let k: i32 = f[4].parse().unwrap();
        let budget = match f[5].parse::<usize>().unwrap() {
            0 => usize::MAX,
            b => b,
        };
        let pts = points_of(all[i]);
        out.push(all[i].to_string());
        i += 1;
        let got = rust_cech(&pts, dim, r, k, budget);
        let mut block: Vec<&str> = Vec::new();
        while !all[i].starts_with("end") {
            block.push(all[i]);
            i += 1;
        }
        let end = all[i];
        i += 1;
        let Ok(got) = got else {
            out.extend(block.iter().map(|l| l.to_string()));
            out.push(end.to_string());
            continue;
        };
        let (n, outside, worst) = against_exact(&pts, dim, &got);
        let mut changed = 0usize;
        let has_digest = block.iter().any(|l| l.starts_with("digest "));
        if has_digest {
            let cpp = &old[name];
            assert_eq!(cpp.len(), got.len(), "{name}: the simplices changed");
            let (_, old_outside, old_worst) = against_exact(&pts, dim, cpp);
            // The frozen values: the C++ values moved by the recorded deltas.
            let mut moved: HashMap<Vec<u32>, i64> = HashMap::new();
            for l in block.iter().filter(|l| l.starts_with("moved ")) {
                let h: Vec<&str> = l[6..].split(' ').collect();
                moved.insert(key_of(h[0]), h[1].parse().unwrap());
            }
            for l in &block {
                if l.starts_with("digest ") {
                    let new = format!("digest {} {}", got.len(), digest_of(&got));
                    if new != *l {
                        out.push(format!("# before {l}"));
                    }
                    out.push(new);
                } else if l.starts_with("refdigest ") {
                    out.push(l.to_string());
                }
            }
            for (key, &v) in &got {
                let c = cpp[key];
                if c.to_bits() != v.to_bits() {
                    changed += 1;
                }
                let frozen = (c.to_bits() as i64 + moved.get(key).copied().unwrap_or(0)) as u64;
                let delta = frozen as i64 - v.to_bits() as i64;
                if delta != 0 {
                    let ks: Vec<String> = key.iter().map(|x| x.to_string()).collect();
                    out.push(format!("moved {} {delta}", ks.join(",")));
                }
            }
            println!(
                "cech {name}: {n} values, {changed} changed; before: {old_outside} outside the contract, worst {old_worst} ulps; after: {outside} outside, worst {worst} ulps"
            );
        } else {
            let mut old_map = SimplexMap::new();
            for l in &block {
                if let Some(rest) = l.strip_prefix("s ") {
                    let h: Vec<&str> = rest.split(' ').collect();
                    let key = key_of(h[0]);
                    let v = got[&key];
                    old_map.insert(key.clone(), hex(h[1]));
                    let mut new = format!("s {} {:016x}", h[0], v.to_bits());
                    for extra in &h[2..] {
                        new.push(' ');
                        new.push_str(extra);
                    }
                    if new != *l {
                        changed += 1;
                        out.push(format!("# before {l}"));
                    }
                    out.push(new);
                } else {
                    out.push(l.to_string());
                }
            }
            assert_eq!(old_map.len(), got.len(), "{name}: the simplices changed");
            let (_, old_outside, old_worst) = against_exact(&pts, dim, &old_map);
            println!(
                "cech {name}: {n} values, {changed} changed; before: {old_outside} outside the contract, worst {old_worst} ulps; after: {outside} outside, worst {worst} ulps"
            );
        }
        out.push(end.to_string());
    }
    let mut text = out.join("\n");
    text.push('\n');
    std::fs::write(out_path, text).unwrap();
}

/// Prints every `dc` line with the Rust's outcome now (for a deliberate
/// re-record).
#[test]
#[ignore = "re-record helper: prints the dc lines"]
fn print_dc_lines() {
    let inputs = dc_inputs();
    for line in lines().filter(|l| l.starts_with("dc ")) {
        let f: Vec<&str> = line.splitn(6, ' ').collect();
        let (p, _) = &inputs[f[1]];
        let dim: usize = f[2].parse().unwrap();
        match delaunay_cech_filtration(p, dim) {
            Ok(g) => println!(
                "dc {} {} {} ok {} {} {} {}",
                f[1],
                f[2],
                f[3],
                dc_digest(&g),
                g.filtration.dimension,
                g.repairs,
                g.merged_points
            ),
            Err(Error::Allocation(a)) => panic!("unexpected allocation failure: {a:?}"),
            Err(Error::InvalidInput(m)) => println!("dc {} {} {} err {m}", f[1], f[2], f[3]),
            Err(e) => panic!("{e:?}"),
        }
    }
}
