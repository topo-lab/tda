//! The Rust weighted alpha and Delaunay–Čech builders against what the C++
//! builders they replaced (2026-10-15) computed, so that the comparison
//! outlives the C++.
//!
//! `fixtures/alpha_dcech/cpp_oracle.tsv` was written by
//! `archive/cpp:benchmarks/alpha_dcech/record_cpp.cpp` (`run.sh record`) from
//! `archive/cpp:test/native/alpha_complex.hpp` and
//! `archive/cpp:test/native/delaunay_cech.hpp`, with the C++ power sphere,
//! the C++ Čech value rule and the C++ reducer
//! (`archive/cpp:test/native/twist_persistence.hpp`), compiled with
//! `-ffp-contract=off`. This file regenerates the same seeded inputs (the
//! generators below mirror the recorder's line for line: integer arithmetic
//! and + - * /, floor and ldexp on doubles only, one draw per statement, so
//! every platform gets the same bits) and requires, per case:
//!
//! * the input's digest (the generators agree);
//! * for a result: the digest of the whole filtration before the cutoff
//!   (dimension, every simplex, facet index and value bit), the order of
//!   what the cutoff and the dimension cap keep (bases, ids, ranks) and, for
//!   Delaunay–Čech, the repair and merge counters; the digest of the diagram
//!   over Z/2, and over Z/3 for every third case;
//! * for a refusal: its kind (1 for an invalid input, 2 otherwise) and its
//!   text.
//!
//! 1,700 alpha inputs of 17 kinds (uniform, weighted, lattices, repeated
//! positions, coplanar, collinear, coincident, extreme scales, offsets,
//! near-degenerate, near-spherical, non-finite, a dominant weight, a
//! negative weight, decimal lattices, one weight up to 2^1022) and 1,650
//! Delaunay–Čech inputs of 11 kinds in dimension 1 to 3, with cutoffs and
//! dimension caps. NaN is hashed as one bit pattern.
//!
//! Since 2026-10-16 the Rust measures the affine rank about a point where the
//! C++'s rounded centroid overestimated it (far from the origin; CHANGELOG
//! "rank far from the origin"). 17 recorded cases changed for that reason and
//! are listed in [`RANK_FIXED`]: for them the Rust output must differ from the
//! recording, with a top dimension equal to the exact affine rank of the input
//! (`exact_affine_rank`, exact predicates), the recording being the C++'s
//! "(unexpected)" refusal or another filtration. The fixture is unchanged.
//!
//! **Deliberate re-record (2026-10-17, report 33).** The C++ power sphere
//! solved the Gram system by elimination and its Gabriel tests were plain
//! doubles; the alpha values carried that error (up to 3e-5 relatively on
//! near-flat hull tetrahedra of uniform clouds, more on near-flat input).
//! Since the power sphere's accuracy contract the alpha rows whose outcome
//! changed were re-recorded from the Rust ([`DELIBERATE_ALPHA_ROWS`] of
//! them): each new line follows its old one, kept as a `# before` comment.
//! The evidence is checked here, live: every value of every alpha case is
//! within the contract of the exact reference (`tests/exact_reference/`,
//! the definition's sweep in exact arithmetic on the builder's simplices,
//! then the builder's repair). The rank-fixed cases keep their C++ lines.
//!
//! **Second deliberate re-record (2026-10-17, report 33, after Codex's
//! review of c757fd1a).** 41 alpha rows changed again, each keeping the
//! line before it as one more `# before` comment: 28 coplanar clouds (kind
//! 5) and 2 lattice subsets (kind 2) where the 2D path's zero-area border
//! triangles and their long edges, valued `+inf`, are now left out (they
//! are not in the alpha complex; `tests/alpha_coplanar_gudhi.rs`), and 11
//! clouds at extreme scales (kind 8) with values in [2^-1022, 2^-1021) or
//! [2^1023, max]: tiers 1 and 2 no longer return those, and the exact tier
//! rounds them once. Same evidence, checked live.
//!
//! **Delaunay–Čech re-record (2026-10-17, report 35).** The Delaunay–Čech
//! values are now smallest enclosing ball radii within 2^-44 of the exact
//! ones (`geometry::circumball`): exact containment tests and the
//! circumscribed ball by minors, where the C++ rule had a relative slack of
//! 1e-10 and solved the Gram system by elimination. The
//! [`DELIBERATE_DCECH_ROWS`] dcech rows whose outcome changed were
//! re-recorded from the Rust, each after its old line kept as a `# before`
//! comment. Evidence, checked live: every value of every dcech case is
//! within the contract of the exact radius (`tests/exact_ball/`). The
//! rank-fixed cases keep their C++ lines. Re-recorded once more the same day
//! for the radii's refinement (563 rows, each keeping the line it replaces
//! as one more `# before`).
//! **Third deliberate re-record (2026-10-17, report 34).** The
//! triangulations take the input exactly (exact lifted heights, no rounded
//! centring; an exact affine rank and exact projections below full rank;
//! CGAL's tie rule on the alpha path). 680 alpha rows (kinds 2, 4, 5, 6, 10,
//! 11, 15 and 16: lattices, planes, lines, near-degenerate, near-spherical
//! and offset clouds) and 378 Delaunay–Čech rows (kinds 1, 3, 4, 8, 9 and
//! 10) changed, each keeping the line before it as one more `# before`; the
//! general-position kinds are unchanged. Evidence, checked live: the alpha
//! values within the contract of the exact reference with no value raised
//! by the repair ([`ALPHA_CASES_REPAIRED`] is 0, was 179), and every
//! builder's cells, alpha and Delaunay–Čech at every rank, a regular
//! triangulation of the input in exact arithmetic
//! (`alpha_corpus_triangulations_are_regular`,
//! `delaunay_cech_corpus_triangulations_are_regular`). 322 alpha inputs
//! (planes and lines with decimal coefficients, kinds 4, 5 and 6, and 32
//! near-degenerate ones, kind 10) are not exactly flat: the rank's
//! tolerance built them in 2D or 1D, now they are built at their exact rank
//! (3, or 2 for 11 lines), as GUDHI's exact alpha complex does.
//!
//! The C and C++ named here (`archive/cpp:test/native/…`,
//! `archive/cpp:benchmarks/…/*.cpp`, `archive/cpp:rust/tda-core-c`) left main
//! on 2026-10-16 and are on the branch `archive/cpp` (tag
//! `archive/cpp-2026-10-16`); main keeps the fixtures recorded from them,
//! which this file checks.

mod exact_ball;
mod exact_reference;

use std::collections::HashMap;

use tda_core::alpha::delaunay_cech::{delaunay_cech_filtration, validate_cutoff};
use tda_core::alpha::frame::exact_affine_rank;
use tda_core::alpha::order::filtration_order;
use tda_core::alpha::weighted::weighted_alpha_filtration;
use tda_core::alpha::{Bulk, Filtration, FiltrationOrder};
use tda_core::Error;

/// The recorded cases the rank fix of 2026-10-16 changes (see the module
/// documentation), by family.
const RANK_FIXED: [(&str, &[usize]); 2] = [
    ("alpha", &[230, 292, 468, 570, 774, 887, 995, 1097, 1284]),
    ("dcech", &[206, 469, 798, 847, 946, 1111, 1145, 1177]),
];

/// The alpha lines re-recorded on 2026-10-17 (see the module
/// documentation): every `# before alpha` line of the fixture (1,330 for
/// report 33, 680 more after rebasing report 34 onto report 35).
const DELIBERATE_ALPHA_ROWS: usize = 2010;

/// The Delaunay–Čech lines re-recorded on 2026-10-17 for the smallest-ball
/// accuracy contract (report 35), then for the radii's refinement: every
/// `# before dcech` line of the fixture.
const DELIBERATE_DCECH_ROWS: usize = 608 + 563 + 378;

/// Alpha cases whose exact sweep is not monotone, so that the repair raises
/// exact values. 179 until the triangulation took the input exactly
/// (report 34: the triangulation was not the regular triangulation of the
/// input on near-cospherical, near-degenerate and coplanar clouds); on a
/// regular triangulation the sweep is monotone.
const ALPHA_CASES_REPAIRED: usize = 0;

fn rank_fixed(family: &str, case: usize) -> bool {
    RANK_FIXED
        .iter()
        .any(|(f, ids)| *f == family && ids.contains(&case))
}

/// A case of [`RANK_FIXED`]: the Rust's top dimension is the exact rank, and
/// the recording is the C++'s "(unexpected)" refusal or another filtration.
fn check_rank_fixed(
    family: &str,
    case: usize,
    rows4: &[f64],
    got_dimension: Option<i32>,
    recorded: &str,
) {
    let exact = exact_affine_rank(rows4) as i32;
    assert_eq!(
        got_dimension,
        Some(exact),
        "{family} case {case}: the rank fix must give the exact rank"
    );
    assert!(
        recorded.starts_with("ok ") || recorded.contains("(unexpected)"),
        "{family} case {case}: recorded {recorded}"
    );
}

// ---- the generators (mirrors of archive/cpp:benchmarks/alpha_dcech/record_cpp.cpp) ----

struct Rng(u64);

impl Rng {
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        ((z ^ (z >> 31)) >> 11) as f64 / 9007199254740992.0
    }
    fn below(&mut self, n: usize) -> usize {
        ((self.next() * n as f64) as usize) % n
    }
}

const INF: f64 = f64::INFINITY;

fn uniform(u: &mut Rng, n: usize, dim: usize, s: f64, off: f64) -> Vec<f64> {
    (0..n * dim).map(|_| off + s * u.next()).collect()
}

fn lattice(u: &mut Rng, side: usize, dim: usize, n: usize, step: f64) -> Vec<f64> {
    let cells = side.pow(dim as u32);
    let mut id: Vec<usize> = (0..cells).collect();
    let mut i = cells;
    while i > 1 {
        let j = u.below(i);
        id.swap(i - 1, j);
        i -= 1;
    }
    let n = n.min(cells);
    let mut p = Vec::new();
    for &cell in &id[..n] {
        let mut q = cell;
        for _ in 0..dim {
            p.push(step * (q % side) as f64);
            q /= side;
        }
    }
    p
}

fn plane(u: &mut Rng, n: usize, grid: bool) -> Vec<f64> {
    let (o, a, b) = ([0.3, -0.2, 0.5], [0.6, 0.48, 0.0], [-0.36, 0.48, 0.8]);
    let mut side = 1;
    while side * side < n {
        side += 1;
    }
    let mut p = Vec::new();
    for i in 0..n {
        let (s, t) = if grid {
            ((i % side) as f64, (i / side) as f64)
        } else {
            let s = u.next();
            (s, u.next())
        };
        for d in 0..3 {
            p.push(o[d] + s * a[d] + t * b[d]);
        }
    }
    p
}

fn line(u: &mut Rng, n: usize, dim: usize, integer: bool) -> Vec<f64> {
    let (o, a) = ([0.1, 0.2, -0.3], [0.48, 0.6, 0.64]);
    let mut p = Vec::new();
    for _ in 0..n {
        let t = if integer {
            (u.next() * 8.0).floor()
        } else {
            u.next()
        };
        for d in 0..dim {
            p.push(o[d] + t * a[d]);
        }
    }
    p
}

fn sphere(m: usize) -> Vec<f64> {
    let mut p = Vec::new();
    for i in 0..m {
        let uu = ((i * 37) % 101) as f64 / 25.0 - 2.0;
        let vv = ((i * 59) % 103) as f64 / 26.0 - 2.0;
        let s = uu * uu + vv * vv + 1.0;
        p.extend([2.0 * uu / s, 2.0 * vv / s, (uu * uu + vv * vv - 1.0) / s]);
    }
    p
}

fn with_copies(u: &mut Rng, mut p: Vec<f64>, dim: usize, copies: usize) -> Vec<f64> {
    let n = p.len() / dim;
    if n == 0 {
        return p;
    }
    for _ in 0..copies {
        let i = u.below(n);
        for d in 0..dim {
            p.push(p[i * dim + d]);
        }
    }
    p
}

const ALPHA_KINDS: usize = 17;

fn alpha_input(u: &mut Rng, kind: usize) -> (Vec<f64>, f64) {
    const WMAXES: [f64; 4] = [1e-3, 1e-2, 0.1, 1.0];
    const SCALES: [f64; 7] = [1e-150, 1e-60, 1e60, 1e150, 3e153, 1e154, 1e200];
    const EPS: [f64; 4] = [1e-14, 1e-12, 1e-10, 1e-8];
    const STEPS: [f64; 4] = [0.1, 0.3, 0.7, 1.1];
    const CUTOFFS: [f64; 5] = [1e-4, 1e-3, 1e-2, 0.1, 1.0];
    let small = u.next() < 0.2;
    let n = 1 + u.below(if small { 6 } else { 120 });
    let mut p: Vec<f64> = Vec::new();
    let mut w: Vec<f64> = Vec::new();
    let weights = |u: &mut Rng, w: &mut Vec<f64>, m: usize, wmax: f64| {
        w.clear();
        w.resize(m, 0.0);
        for x in w.iter_mut() {
            *x = wmax * u.next();
        }
    };
    match kind {
        0 => p = uniform(u, n, 3, 1.0, 0.0),
        1 => {
            p = uniform(u, n, 3, 1.0, 0.0);
            let wmax = WMAXES[u.below(4)];
            weights(u, &mut w, n, wmax);
        }
        2 => {
            let side = 2 + u.below(5);
            let count = 4 + u.below(120);
            p = lattice(u, side, 3, count, 1.0);
            if u.next() < 0.5 {
                weights(u, &mut w, p.len() / 3, 1.0);
                for x in w.iter_mut() {
                    *x = (4.0 * *x).floor() / 4.0;
                }
            }
        }
        3 => {
            let base = uniform(u, n, 3, 1.0, 0.0);
            let copies = 1 + u.below(12);
            p = with_copies(u, base, 3, copies);
            let mode = u.below(3);
            w = vec![0.0; p.len() / 3];
            for x in w.iter_mut() {
                *x = if mode == 0 {
                    0.0
                } else {
                    0.01 * (3.0 * u.next()).floor()
                };
            }
        }
        4 => {
            p = plane(u, 3 + n / 2, false);
            if u.next() < 0.5 {
                weights(u, &mut w, p.len() / 3, 0.02);
            }
        }
        5 => {
            let m = 4 + u.below(60);
            p = plane(u, m, true);
            if u.next() < 0.3 {
                weights(u, &mut w, p.len() / 3, 0.1);
            }
        }
        6 => {
            let integer = u.next() < 0.5;
            p = line(u, 2 + n / 3, 3, integer);
            let mode = u.below(3);
            if mode == 1 {
                weights(u, &mut w, p.len() / 3, 0.05);
            }
            if mode == 2 {
                weights(u, &mut w, p.len() / 3, 1.0);
                for x in w.iter_mut() {
                    *x = (2.0 * *x).floor() / 4.0;
                }
            }
        }
        7 => {
            let m = 1 + u.below(8);
            for _ in 0..m {
                p.extend([0.25, -1.0, 3.0]);
            }
            if u.next() < 0.7 {
                weights(u, &mut w, m, 1.0);
                for x in w.iter_mut() {
                    *x = (4.0 * *x).floor() / 4.0;
                }
            }
        }
        8 => {
            let s = SCALES[u.below(7)];
            let m = 4 + u.below(40);
            p = uniform(u, m, 3, s, 0.0);
            if u.next() < 0.3 {
                weights(u, &mut w, p.len() / 3, s * s);
            }
        }
        9 => {
            let off = 1e6 * (1.0 + 99.0 * u.next()).floor();
            p = uniform(u, n, 3, 1.0, off);
            if u.next() < 0.5 {
                weights(u, &mut w, n, 1e-3);
            }
        }
        10 => {
            let mode = u.below(3);
            let e = EPS[u.below(4)];
            if mode == 0 {
                let side = 3 + u.below(3);
                p = lattice(u, side, 3, 200, 1.0);
                for x in p.iter_mut() {
                    *x += (u.next() - 0.5) * e;
                }
            } else if mode == 1 {
                p = uniform(u, n + 4, 3, 1.0, 0.0);
                for i in (2..p.len()).step_by(3) {
                    p[i] *= e;
                }
            } else {
                p = plane(u, 10 + n / 4, false);
                for x in p.iter_mut() {
                    *x += (u.next() - 0.5) * e;
                }
            }
        }
        11 => {
            let m = 4 + u.below(150);
            p = sphere(m);
        }
        12 => {
            let m = 3 + u.below(20);
            p = uniform(u, m, 3, 1.0, 0.0);
            weights(u, &mut w, p.len() / 3, 0.01);
            if u.next() < 0.5 {
                let v = [f64::NAN, INF][u.below(2)];
                let i = u.below(w.len());
                w[i] = v;
            } else {
                let v = [f64::NAN, INF, -INF][u.below(3)];
                let i = u.below(p.len());
                p[i] = v;
            }
        }
        13 => {
            p = uniform(u, 10 + n / 2, 3, 1.0, 0.0);
            weights(u, &mut w, p.len() / 3, 0.01);
            let v = 0.5 + 2.0 * u.next();
            let i = u.below(w.len());
            w[i] = v;
        }
        14 => {
            let m = 2 + u.below(10);
            p = uniform(u, m, 3, 1.0, 0.0);
            weights(u, &mut w, p.len() / 3, 0.01);
            let v = -0.5 * u.next() - 1e-300;
            let i = u.below(w.len());
            w[i] = v;
        }
        15 => {
            let step = STEPS[u.below(4)];
            let off = 0.37 + 10.0 * (10.0 * u.next()).floor();
            let side = 2 + u.below(4);
            let count = 8 + u.below(60);
            p = lattice(u, side, 3, count, step);
            for x in p.iter_mut() {
                *x += off;
            }
            if u.next() < 0.4 {
                weights(u, &mut w, p.len() / 3, 1.0);
                for x in w.iter_mut() {
                    *x = step * step * (4.0 * *x).floor() / 8.0;
                }
            }
        }
        _ => {
            let side = 2 + u.below(3);
            let count = 8 + u.below(56);
            p = lattice(u, side, 3, count, 1.0);
            if u.next() < 0.5 {
                for x in p.iter_mut() {
                    *x = *x / 8.0 + 0.25;
                }
            }
            w = vec![0.0; p.len() / 3];
            let heavy = u.below(w.len());
            p[3 * heavy] += 0.125 * (8.0 * u.next()).floor();
            p[3 * heavy + 1] += 0.375;
            let c = 1.0 + 3.0 * u.next();
            let e = 2 * (32 + u.below(480)) as i32;
            w[heavy] = c * 2f64.powi(e);
        }
    }
    let max_value = if u.next() < 0.5 {
        INF
    } else {
        CUTOFFS[u.below(5)]
    };
    let m = p.len() / 3;
    let mut c = vec![0.0; 4 * m];
    for i in 0..m {
        c[4 * i..4 * i + 3].copy_from_slice(&p[3 * i..3 * i + 3]);
        c[4 * i + 3] = if w.is_empty() { 0.0 } else { w[i] };
    }
    (c, max_value)
}

const DCECH_KINDS: usize = 11;

fn dcech_input(u: &mut Rng, kind: usize, dim: usize) -> (Vec<f64>, f64, i32) {
    const SCALES: [f64; 8] = [1e-150, 1e-60, 1e60, 1e150, 1e154, 1.3e154, 2e154, 1e200];
    const EPS: [f64; 4] = [1e-14, 1e-12, 1e-10, 1e-8];
    const STEPS: [f64; 3] = [0.1, 0.3, 0.7];
    const RADII: [f64; 6] = [1e-3, 1e-2, 0.05, 0.1, 0.3, 1.0];
    let small = u.next() < 0.2;
    let n = 1 + u.below(if small { 6 } else { 150 });
    let p = match kind {
        0 => uniform(u, n, dim, 1.0, 0.0),
        1 => {
            let side = 2 + u.below(match dim {
                1 => 30,
                2 => 10,
                _ => 5,
            });
            let count = 2 + u.below(150);
            let step = if u.next() < 0.5 { 1.0 } else { 0.1 };
            lattice(u, side, dim, count, step)
        }
        2 => {
            let base = uniform(u, n, dim, 1.0, 0.0);
            let copies = 1 + u.below(20);
            with_copies(u, base, dim, copies)
        }
        3 => {
            let integer = u.next() < 0.5;
            line(u, 2 + n / 3, dim, integer)
        }
        4 => {
            if dim == 3 {
                let grid = u.next() < 0.5;
                plane(u, 3 + n / 2, grid)
            } else {
                let count = 2 + u.below(60);
                lattice(u, 8, dim, count, 0.125)
            }
        }
        5 => {
            let m = 1 + u.below(6);
            let mut p = Vec::new();
            for _ in 0..m {
                for d in 0..dim {
                    p.push(0.5 + d as f64);
                }
            }
            p
        }
        6 => {
            let m = 2 + u.below(30);
            let s = SCALES[u.below(8)];
            uniform(u, m, dim, s, 0.0)
        }
        7 => {
            let off = 1e6 * (1.0 + 99.0 * u.next()).floor();
            uniform(u, n, dim, 1.0, off)
        }
        8 => {
            let mut p = lattice(u, 4, dim, 60, 1.0);
            let e = EPS[u.below(4)];
            for x in p.iter_mut() {
                *x += (u.next() - 0.5) * e;
            }
            p
        }
        9 => {
            if dim == 3 {
                let m = 4 + u.below(100);
                sphere(m)
            } else {
                let mut p = uniform(u, n, dim, 1.0, 0.0);
                if !p.is_empty() {
                    let v = if u.next() < 0.5 { f64::NAN } else { INF };
                    let i = u.below(p.len());
                    p[i] = v;
                }
                p
            }
        }
        _ => {
            let side = 3 + u.below(if dim == 1 { 20 } else { 5 });
            let count = 6 + u.below(80);
            let step = STEPS[u.below(3)];
            let mut p = lattice(u, side, dim, count, step);
            let off = 0.37 + 10.0 * (10.0 * u.next()).floor();
            for x in p.iter_mut() {
                *x += off;
            }
            p
        }
    };
    let r = u.next();
    let max_radius = if r < 0.4 {
        INF
    } else if r < 0.45 {
        0.0
    } else {
        RADII[u.below(6)]
    };
    let max_dim = if r < 0.6 {
        3
    } else {
        let mut k = u.below(6) as i32;
        if u.next() < 0.1 {
            k -= 1;
        }
        k
    };
    (p, max_radius, max_dim)
}

// ---- digests -------------------------------------------------------------------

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
}

fn input_digest(p: &[f64], dim: u64, cutoff: f64, max_dim: i64) -> String {
    let mut h = Fnv::new();
    h.u64(dim);
    h.u64(p.len() as u64);
    for &x in p {
        h.f64(x);
    }
    h.f64(cutoff);
    h.u64(max_dim as u64);
    format!("{:016x}", h.0)
}

fn filtration_digest(f: &Filtration, o: &FiltrationOrder, repairs: usize, merged: usize) -> String {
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
    for &b in &o.base {
        h.u64(u64::from(b));
    }
    h.u64(o.order.len() as u64);
    for &x in &o.order {
        h.u64(u64::from(x));
    }
    h.u64(o.rank.len() as u64);
    for &x in &o.rank {
        h.u64(u64::from(x));
    }
    h.u64(repairs as u64);
    h.u64(merged as u64);
    format!("{:016x}", h.0)
}

fn pairs_digest(b: &Bulk, field: i32) -> String {
    let dg = b
        .persistence(field)
        .expect("the reducer accepts a builder's complex");
    let mut h = Fnv::new();
    h.u64(dg.len() as u64);
    for p in dg.pairs() {
        h.u64(u64::from(p.dimension));
        h.f64(p.birth);
        h.f64(p.death);
    }
    format!("{:016x}", h.0)
}

/// The rest of a fixture line after the input digest.
fn outcome(r: Result<(Bulk, usize, usize), Error>, case: usize) -> String {
    match r {
        Ok((b, repairs, merged)) => {
            let f = filtration_digest(&b.filtration, &b.order, repairs, merged);
            let z3 = if case % 3 == 0 {
                pairs_digest(&b, 3)
            } else {
                "-".to_string()
            };
            format!("ok {f} {} {z3}", pairs_digest(&b, 2))
        }
        Err(Error::Allocation(a)) => panic!("unexpected allocation failure: {a:?}"),
        Err(Error::InvalidInput(m)) => format!("err 1 {m}"),
        Err(Error::TooLarge(m)) => format!("err 2 {m}"),
    }
}

fn oracle() -> HashMap<(String, usize), (usize, String, String)> {
    let text = include_str!("fixtures/alpha_dcech/cpp_oracle.tsv");
    let mut out = HashMap::new();
    for l in text.lines().filter(|l| !l.starts_with('#')) {
        let mut it = l.splitn(5, ' ');
        let family = it.next().unwrap().to_string();
        let case: usize = it.next().unwrap().parse().unwrap();
        let kind: usize = it.next().unwrap().parse().unwrap();
        let input = it.next().unwrap().to_string();
        let rest = it.next().unwrap().to_string();
        out.insert((family, case), (kind, input, rest));
    }
    out
}

#[test]
fn alpha_is_the_cpp_builders_output_on_the_recorded_corpus() {
    let want = oracle();
    let mut u = Rng(0xa1fa_0f1c5);
    let (mut cases, mut differ, mut fixed, mut repaired) = (0, Vec::new(), 0, 0);
    for case in 0.. {
        let Some((kind, input, rest)) = want.get(&("alpha".to_string(), case)) else {
            break;
        };
        assert_eq!(*kind, case % ALPHA_KINDS);
        let (coords, max_value) = alpha_input(&mut u, *kind);
        assert_eq!(
            &input_digest(&coords, 4, max_value, 3),
            input,
            "alpha case {case}: the generator drifted"
        );
        let built = weighted_alpha_filtration(&coords).and_then(|filtration| {
            let order = filtration_order(&filtration, max_value, 3)?;
            Ok((Bulk { filtration, order }, 0, 0))
        });
        let dimension = built.as_ref().ok().map(|b| b.0.filtration.dimension);
        if let Ok((b, _, _)) = &built {
            let f = &b.filtration;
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
            match exact_reference::check_alpha_values(
                &coords,
                &cx,
                [&f.values[0], &f.values[1], &f.values[2], &f.values[3]],
            ) {
                Ok(r) => repaired += (r > 0) as usize,
                Err(e) => differ.push(format!("alpha case {case}: exact reference: {e}")),
            }
        }
        let got = outcome(built, case);
        if rank_fixed("alpha", case) {
            assert_ne!(
                &got, rest,
                "alpha case {case} is listed as changed by the rank fix"
            );
            check_rank_fixed("alpha", case, &coords, dimension, rest);
            fixed += 1;
        } else if &got != rest {
            differ.push(format!(
                "alpha case {case} (kind {kind}): {got} | recorded {rest}"
            ));
        }
        cases += 1;
    }
    assert_eq!(cases, 1700);
    assert_eq!(fixed, 9);
    let text = include_str!("fixtures/alpha_dcech/cpp_oracle.tsv");
    assert_eq!(
        text.lines()
            .filter(|l| l.starts_with("# before alpha "))
            .count(),
        DELIBERATE_ALPHA_ROWS
    );
    assert_eq!(repaired, ALPHA_CASES_REPAIRED);
    assert!(
        differ.is_empty(),
        "{} of {cases} differ:\n{}",
        differ.len(),
        differ.join("\n")
    );
}

/// Every value of a Delaunay–Čech filtration against the exact smallest
/// enclosing ball radius of its simplex (`tests/exact_ball/`): `Err` naming
/// the number outside the contract of report 35.
fn check_dcech_values(p: &[f64], dim: usize, f: &Filtration) -> Result<(), String> {
    let mut outside = 0;
    for d in 1..=f.dimension.max(0) as usize {
        for i in 0..f.count(d) {
            let s = &f.simplices[d][i * (d + 1)..(i + 1) * (d + 1)];
            let q = exact_ball::simplex_r2(p, dim, s);
            if !exact_ball::radius_within_contract(&q, f.values[d][i]) {
                outside += 1;
            }
        }
    }
    if outside == 0 {
        Ok(())
    } else {
        Err(format!("{outside} values outside the contract"))
    }
}

/// The builders' cells, at every affine rank, are regular triangulations
/// of the input in exact arithmetic (`exact_reference::check_regular_in`:
/// in 3D the tetrahedra; a coplanar or collinear cloud triangulated in the
/// coordinates its exact frame names, with the points' heights in space).
/// Until 2026-10-17 the predicates read coordinates centred on a rounded
/// centroid and heights rounded to doubles, and flat clouds were projected
/// onto rounded directions (with a tolerance on the rank), so degenerate
/// inputs were triangulated for slightly different sites (report 34).
/// Refused inputs are left out. Returns (checked, failures).
fn cells_are_regular(
    family: &str,
    case: usize,
    coords: &[f64],
    cells: Result<tda_core::alpha::faces::Cells, Error>,
    dim: usize,
) -> Option<Result<(), String>> {
    use tda_core::alpha::frame::{exact_frame, exact_frame_x_axis};
    let cells = cells.ok()?;
    let frame = if dim == 1 {
        exact_frame_x_axis(coords)
    } else {
        exact_frame(coords)
    };
    assert_eq!(frame.rank, cells.rank, "{family} case {case}: the rank");
    let axes: Vec<usize> = match cells.rank {
        0 => return None,
        3 => vec![0, 1, 2],
        2 => frame.axes.to_vec(),
        _ => vec![frame.axes[0]],
    };
    Some(
        exact_reference::check_regular_in(coords, &axes, &cells.cells, &cells.hidden)
            .map_err(|e| format!("{family} case {case} (rank {}): {e}", cells.rank)),
    )
}

#[test]
fn alpha_corpus_triangulations_are_regular() {
    use tda_core::alpha::weighted::alpha_cells;
    let want = oracle();
    let mut u = Rng(0xa1fa_0f1c5);
    let (mut checked, mut irregular) = (0usize, Vec::new());
    for case in 0.. {
        let Some((kind, _, _)) = want.get(&("alpha".to_string(), case)) else {
            break;
        };
        let (coords, _) = alpha_input(&mut u, *kind);
        if let Some(r) = cells_are_regular("alpha", case, &coords, alpha_cells(&coords), 3) {
            checked += 1;
            if let Err(e) = r {
                irregular.push(e);
            }
        }
    }
    assert!(checked > 1300, "{checked} triangulations checked");
    assert!(
        irregular.is_empty(),
        "{} of {checked} are not regular:\n{}",
        irregular.len(),
        irregular.join("\n")
    );
}

#[test]
fn delaunay_cech_corpus_triangulations_are_regular() {
    use tda_core::alpha::delaunay_cech::delaunay_cells;
    let want = oracle();
    let mut u = Rng(0xdcec_0f1c5);
    let (mut checked, mut irregular) = (0usize, Vec::new());
    for case in 0.. {
        let Some((kind, _, _)) = want.get(&("dcech".to_string(), case)) else {
            break;
        };
        let dim = 1 + case % 3;
        let (p, _, _) = dcech_input(&mut u, *kind, dim);
        if p.iter().any(|x| !x.is_finite()) || p.is_empty() {
            continue;
        }
        let n = p.len() / dim;
        let mut coords = vec![0.0; 4 * n];
        for i in 0..n {
            coords[4 * i..4 * i + dim].copy_from_slice(&p[i * dim..(i + 1) * dim]);
        }
        if let Some(r) =
            cells_are_regular("dcech", case, &coords, delaunay_cells(&coords, dim), dim)
        {
            checked += 1;
            if let Err(e) = r {
                irregular.push(e);
            }
        }
    }
    assert!(checked > 1000, "{checked} triangulations checked");
    assert!(
        irregular.is_empty(),
        "{} of {checked} are not regular:\n{}",
        irregular.len(),
        irregular.join("\n")
    );
}

#[test]
fn delaunay_cech_is_the_cpp_builders_output_on_the_recorded_corpus() {
    let want = oracle();
    let mut u = Rng(0xdcec_0f1c5);
    let (mut cases, mut differ, mut fixed) = (0, Vec::new(), 0);
    for case in 0.. {
        let Some((kind, input, rest)) = want.get(&("dcech".to_string(), case)) else {
            break;
        };
        let dim = 1 + case % 3;
        assert_eq!(*kind, (case / 3) % DCECH_KINDS);
        let (p, max_radius, max_dim) = dcech_input(&mut u, *kind, dim);
        assert_eq!(
            &input_digest(&p, dim as u64, max_radius, i64::from(max_dim)),
            input,
            "dcech case {case}: the generator drifted"
        );
        let dimension = delaunay_cech_filtration(&p, dim)
            .ok()
            .map(|dc| dc.filtration.dimension);
        if let Ok(dc) = delaunay_cech_filtration(&p, dim) {
            if let Err(e) = check_dcech_values(&p, dim, &dc.filtration) {
                differ.push(format!("dcech case {case}: exact reference: {e}"));
            }
        }
        let got = outcome(
            delaunay_cech_filtration(&p, dim).and_then(|dc| {
                validate_cutoff(max_radius, max_dim)?;
                let order = filtration_order(&dc.filtration, max_radius, max_dim as usize)?;
                Ok((
                    Bulk {
                        filtration: dc.filtration,
                        order,
                    },
                    dc.repairs,
                    dc.merged_points,
                ))
            }),
            case,
        );
        if rank_fixed("dcech", case) {
            assert_ne!(
                &got, rest,
                "dcech case {case} is listed as changed by the rank fix"
            );
            let mut rows4 = vec![0.0; 4 * (p.len() / dim)];
            for i in 0..p.len() / dim {
                rows4[4 * i..4 * i + dim].copy_from_slice(&p[i * dim..(i + 1) * dim]);
            }
            check_rank_fixed("dcech", case, &rows4, dimension, rest);
            fixed += 1;
        } else if &got != rest {
            differ.push(format!(
                "dcech case {case} (kind {kind}): {got} | recorded {rest}"
            ));
        }
        cases += 1;
    }
    assert_eq!(cases, 1650);
    assert_eq!(fixed, 8);
    let text = include_str!("fixtures/alpha_dcech/cpp_oracle.tsv");
    assert_eq!(
        text.lines()
            .filter(|l| l.starts_with("# before dcech "))
            .count(),
        DELIBERATE_DCECH_ROWS
    );
    assert!(
        differ.is_empty(),
        "{} of {cases} differ:\n{}",
        differ.len(),
        differ.join("\n")
    );
}

/// Prints the alpha outcomes in the fixture's format (for a deliberate
/// re-record) and checks every value against the exact reference.
#[test]
#[ignore = "re-record helper: prints the alpha lines"]
fn print_alpha_outcomes() {
    let want = oracle();
    let mut u = Rng(0xa1fa_0f1c5);
    for case in 0.. {
        let Some((kind, input, _)) = want.get(&("alpha".to_string(), case)) else {
            break;
        };
        let (coords, max_value) = alpha_input(&mut u, *kind);
        if let Ok(dir) = std::env::var("DUMP_ALPHA_CASES") {
            let bytes: Vec<u8> = coords.iter().flat_map(|x| x.to_le_bytes()).collect();
            std::fs::write(format!("{dir}/alpha_case_{case}.bin"), bytes).unwrap();
        }
        let built = weighted_alpha_filtration(&coords).and_then(|filtration| {
            let order = filtration_order(&filtration, max_value, 3)?;
            Ok((Bulk { filtration, order }, 0, 0))
        });
        if let Ok((b, _, _)) = &built {
            let f = &b.filtration;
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
            match exact_reference::check_alpha_values(
                &coords,
                &cx,
                [&f.values[0], &f.values[1], &f.values[2], &f.values[3]],
            ) {
                Err(e) => println!("EXACT case {case}: {e}"),
                Ok(0) => {}
                Ok(r) => println!("REPAIRED case {case}: {r}"),
            }
        }
        println!("alpha {case} {kind} {input} {}", outcome(built, case));
    }
}

/// Prints the Delaunay–Čech outcomes in the fixture's format (for a
/// deliberate re-record, report 35) and checks every value against the
/// exact smallest enclosing ball radii.
#[test]
#[ignore = "re-record helper: prints the dcech lines"]
fn print_dcech_outcomes() {
    let want = oracle();
    let mut u = Rng(0xdcec_0f1c5);
    for case in 0.. {
        let Some((kind, input, _)) = want.get(&("dcech".to_string(), case)) else {
            break;
        };
        let dim = 1 + case % 3;
        let (p, max_radius, max_dim) = dcech_input(&mut u, *kind, dim);
        let built = delaunay_cech_filtration(&p, dim);
        if let Ok(dc) = &built {
            if let Err(e) = check_dcech_values(&p, dim, &dc.filtration) {
                println!("EXACT case {case}: {e}");
            }
        }
        let got = outcome(
            built.and_then(|dc| {
                validate_cutoff(max_radius, max_dim)?;
                let order = filtration_order(&dc.filtration, max_radius, max_dim as usize)?;
                Ok((
                    Bulk {
                        filtration: dc.filtration,
                        order,
                    },
                    dc.repairs,
                    dc.merged_points,
                ))
            }),
            case,
        );
        println!("dcech {case} {kind} {input} {got}");
    }
}
