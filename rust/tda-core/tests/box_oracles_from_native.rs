//! The independent oracles of the native box-filtration suite
//! (`archive/cpp:test/native/test_box.cpp`, base 9bbbef70, until 2026-10-16),
//! ported test for test onto the shipped Rust builder
//! ([`tda_core::boxes::box_filtration`]), so that they outlive the C++. The
//! four tests of the growth solver itself
//! (`expansion_matches_brute_force_vertex_enumeration`,
//! `expansion_is_not_beaten_by_random_probes_3d`,
//! `growth_does_not_separate_per_axis`,
//! `flat_objective_takes_the_largest_optimal_expansion`) need the solver,
//! which is private: they are in `src/boxes/native_oracles.rs`.
//!
//! The paper's reference implementation is gone, so the oracles are built
//! from the definitions and are independent of the shipped algorithm:
//!
//! 1. `brute_force_expansion`: the growth objective minimised by enumerating
//!    the vertices of the hyperplane arrangement its kinks induce, widest
//!    minimiser first (no convexity argument; the builder uses
//!    L-natural-convex steepest descent);
//! 2. the closed forms at alpha = 0 (no growth) and alpha = 1 (l-infinity
//!    balls), in 2D and 3D;
//! 3. `brute_force_filtration`: the whole construction re-derived (pivot
//!    boxes, open neighbourhoods, expansions by (1)) with the nerve by an
//!    explicit all-subset common-point test, compared simplex for simplex;
//! 4. Helly (Lemma 2.24) on random box families.
//!
//! The pseudo-random inputs are the C++'s (its 64-bit LCG and its draw
//! order), so the cases are the native suite's.
//!
//! The C and C++ named here (`archive/cpp:test/native/…`,
//! `archive/cpp:benchmarks/…/*.cpp`, `archive/cpp:rust/tda-core-c`) left main
//! on 2026-10-16 and are on the branch `archive/cpp` (tag
//! `archive/cpp-2026-10-16`); main keeps the fixtures recorded from them,
//! which this file checks.

#![allow(
    clippy::needless_range_loop,
    clippy::neg_cmp_op_on_partial_ord,
    clippy::manual_range_contains
)]

use std::collections::BTreeMap;

use tda_core::boxes::{box_filtration, BoxFiltration, Error};

/// The C++ suite's deterministic 64-bit LCG.
struct Rng(u64);

impl Rng {
    fn new(seed: u64) -> Self {
        Rng(seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1))
    }
    fn next(&mut self) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        self.0 >> 11
    }
    /// Uniform in [lo, hi).
    fn uniform(&mut self, lo: f64, hi: f64) -> f64 {
        let u = (self.next() % 1_000_000_007) as f64 / 1_000_000_007.0;
        lo + (hi - lo) * u
    }
}

fn random_cloud(rng: &mut Rng, count: usize, dimension: usize, extent: f64) -> Vec<f64> {
    (0..count * dimension)
        .map(|_| rng.uniform(-extent, extent))
        .collect()
}

fn build(
    points: &[f64],
    dimension: i32,
    step: f64,
    alpha: f64,
    max_steps: i32,
    max_dim: i32,
) -> BoxFiltration {
    box_filtration(points, dimension, step, alpha, max_steps, max_dim, true)
        .expect("box_filtration")
}

/// The simplices in the documented order: (increasing vertices, value).
fn simplices(r: &mut BoxFiltration) -> Vec<(Vec<i32>, f64)> {
    let c = &mut r.complex;
    c.prepare(true, false).unwrap();
    let (o, v) = (c.offsets(), c.vertices());
    (0..c.len())
        .map(|k| (v[o[k] as usize..o[k + 1] as usize].to_vec(), c.values()[k]))
        .collect()
}

fn keyed(s: &[(Vec<i32>, f64)]) -> BTreeMap<Vec<i32>, f64> {
    s.iter().map(|(v, f)| (v.clone(), *f)).collect()
}

fn extent_offset(r: &BoxFiltration, step: usize, b: usize) -> usize {
    let stride = 2 * r.dimension as usize;
    step * stride * r.num_boxes as usize + b * stride
}

/// Do all `members` boxes share a point? (explicit interval intersection)
fn boxes_share_point(members: &[usize], lower: &[f64], upper: &[f64], dim: usize) -> bool {
    if members.is_empty() {
        return false;
    }
    for i in 0..dim {
        let (mut lo, mut hi) = (f64::NEG_INFINITY, f64::INFINITY);
        for &b in members {
            if lower[b * dim + i] > lo {
                lo = lower[b * dim + i];
            }
            if upper[b * dim + i] < hi {
                hi = upper[b * dim + i];
            }
        }
        if !(lo <= hi) {
            return false;
        }
    }
    true
}

fn boxes_intersect(a: usize, b: usize, lower: &[f64], upper: &[f64], dim: usize) -> bool {
    boxes_share_point(&[a, b], lower, upper, dim)
}

/// The boxes of `step`, split into lower and upper corners.
fn boxes_at(r: &BoxFiltration, step: usize) -> (Vec<f64>, Vec<f64>) {
    let dim = r.dimension as usize;
    let n = r.num_boxes as usize;
    let (mut lower, mut upper) = (vec![0.0; n * dim], vec![0.0; n * dim]);
    for b in 0..n {
        let at = extent_offset(r, step, b);
        for i in 0..dim {
            lower[b * dim + i] = r.box_extents[at + i];
            upper[b * dim + i] = r.box_extents[at + dim + i];
        }
    }
    (lower, upper)
}

/// The C++'s `box_nerve_equals_flag`: every simplex's boxes share a point at
/// its value, all its pairs meet there, and one step earlier they do not.
fn nerve_equals_flag(r: &mut BoxFiltration) -> bool {
    let dim = r.dimension as usize;
    let list = simplices(r);
    for (v, f) in &list {
        if v.len() < 2 {
            continue;
        }
        let members: Vec<usize> = v.iter().map(|&x| x as usize).collect();
        let step = (f / r.step_size).round() as usize;
        let (lower, upper) = boxes_at(r, step);
        if !boxes_share_point(&members, &lower, &upper, dim) {
            return false;
        }
        for i in 0..members.len() {
            for j in i + 1..members.len() {
                if !boxes_intersect(members[i], members[j], &lower, &upper, dim) {
                    return false;
                }
            }
        }
        if step > 0 {
            let (pl, pu) = boxes_at(r, step - 1);
            if boxes_share_point(&members, &pl, &pu, dim) {
                return false;
            }
        }
    }
    true
}

// ---- oracle 1: vertex enumeration of the growth objective's arrangement ----

const MAX_VARS: usize = 6;
type Growth = [f64; MAX_VARS];

struct Problem {
    num_vars: usize,
    cap: Growth,
    excess: Vec<Growth>,
}

/// Eq. (2a) with w_x eliminated (the C++ `box_expansion_cost`, re-written here
/// so that the oracle uses nothing of the builder).
fn cost(p: &Problem, alpha: f64, z: &Growth) -> f64 {
    let mut coverage = 0.0;
    for r in &p.excess {
        let mut worst = 0.0;
        for k in 0..p.num_vars {
            let slack = r[k] - z[k];
            if slack > worst {
                worst = slack;
            }
        }
        coverage += worst;
    }
    let width: f64 = z[..p.num_vars].iter().sum();
    alpha * coverage + (1.0 - alpha) * width
}

struct Plane {
    normal: Growth,
    offset: f64,
}

/// Every hyperplane on which the objective can kink, plus the box faces
/// (see the C++ suite for why the r = 0 branches are dropped).
fn arrangement_planes(p: &Problem) -> Vec<Plane> {
    let mut planes = Vec::new();
    for k in 0..p.num_vars {
        let mut low = [0.0; MAX_VARS];
        low[k] = 1.0;
        planes.push(Plane {
            normal: low,
            offset: 0.0,
        });
        planes.push(Plane {
            normal: low,
            offset: p.cap[k],
        });
        for excess in &p.excess {
            let here = excess[k];
            if !(here > 0.0) {
                continue;
            }
            planes.push(Plane {
                normal: low,
                offset: here,
            });
            for j in k + 1..p.num_vars {
                let there = excess[j];
                if !(there > 0.0) {
                    continue;
                }
                let mut swap = [0.0; MAX_VARS];
                swap[k] = 1.0;
                swap[j] = -1.0;
                planes.push(Plane {
                    normal: swap,
                    offset: here - there,
                });
            }
        }
    }
    planes
}

/// Dense Gaussian elimination with partial pivoting, n <= 6.
fn solve_dense(mut m: [Growth; MAX_VARS], mut rhs: Growth, n: usize) -> Option<Growth> {
    for col in 0..n {
        let mut pivot = col;
        for row in col + 1..n {
            if m[row][col].abs() > m[pivot][col].abs() {
                pivot = row;
            }
        }
        if m[pivot][col].abs() < 1.0e-12 {
            return None;
        }
        m.swap(col, pivot);
        rhs.swap(col, pivot);
        for row in 0..n {
            if row == col {
                continue;
            }
            let factor = m[row][col] / m[col][col];
            if factor == 0.0 {
                continue;
            }
            for c in col..n {
                m[row][c] -= factor * m[col][c];
            }
            rhs[row] -= factor * rhs[col];
        }
    }
    let mut out = [0.0; MAX_VARS];
    for i in 0..n {
        out[i] = rhs[i] / m[i][i];
    }
    Some(out)
}

/// Widest minimiser of the growth objective by arrangement-vertex enumeration.
fn brute_force_expansion(p: &Problem, alpha: f64) -> Growth {
    let planes = arrangement_planes(p);
    let vars = p.num_vars;
    let total = planes.len();
    let mut best = [0.0; MAX_VARS];
    let mut best_cost = cost(p, alpha, &best);
    let mut best_width = 0.0;
    if total < vars {
        return best;
    }
    let mut pick: Vec<usize> = (0..vars).collect();
    loop {
        let mut m = [[0.0; MAX_VARS]; MAX_VARS];
        let mut rhs = [0.0; MAX_VARS];
        for row in 0..vars {
            m[row] = planes[pick[row]].normal;
            rhs[row] = planes[pick[row]].offset;
        }
        if let Some(z) = solve_dense(m, rhs, vars) {
            let mut feasible = true;
            let mut cand = [0.0; MAX_VARS];
            for k in 0..vars {
                if !feasible {
                    break;
                }
                if z[k] < -1.0e-9 || z[k] > p.cap[k] + 1.0e-9 {
                    feasible = false;
                }
                cand[k] = z[k].max(0.0).min(p.cap[k]);
            }
            if feasible {
                let c = cost(p, alpha, &cand);
                let width: f64 = cand[..vars].iter().sum();
                if c < best_cost - 1.0e-11
                    || (c < best_cost + 1.0e-11 && width > best_width + 1.0e-11)
                {
                    if c < best_cost {
                        best_cost = c;
                    }
                    best = cand;
                    best_width = width;
                }
            }
        }
        // Next vars-subset in lexicographic order.
        let mut at = vars;
        let mut advanced = false;
        while at > 0 {
            at -= 1;
            if pick[at] + (vars - at) < total {
                pick[at] += 1;
                for j in at + 1..vars {
                    pick[j] = pick[j - 1] + 1;
                }
                advanced = true;
                break;
            }
        }
        if !advanced {
            break;
        }
    }
    best
}

// ---- oracle 2: the whole filtration, re-derived, with an explicit nerve ----

/// Section 2.1.1 and 2.2 from the definitions, oracle 1 for the expansions,
/// every subset tested for a common point (no Helly shortcut). 2D only.
fn brute_force_filtration(
    points: &[f64],
    step_size: f64,
    alpha: f64,
    steps: usize,
    max_dim: usize,
) -> Vec<(Vec<i32>, f64)> {
    let dim = 2;
    let count = points.len() / dim;
    let mut lower = points.to_vec();
    let mut upper = points.to_vec();
    let mut lower_by_step = vec![lower.clone()];
    let mut upper_by_step = vec![upper.clone()];
    for step in 1..=steps {
        let reach = step as f64 * step_size;
        let mut next_lower = lower.clone();
        let mut next_upper = upper.clone();
        for b in 0..count {
            let base = b * dim;
            let mut p = Problem {
                num_vars: 2 * dim,
                cap: [0.0; MAX_VARS],
                excess: Vec::new(),
            };
            for i in 0..dim {
                p.cap[2 * i] = (lower[base + i] - (points[base + i] - reach)).max(0.0);
                p.cap[2 * i + 1] = ((points[base + i] + reach) - upper[base + i]).max(0.0);
            }
            for q in 0..count {
                let at = q * dim;
                let inside = (0..dim).all(|i| (points[at + i] - points[base + i]).abs() < reach);
                if !inside {
                    continue;
                }
                let mut excess = [0.0; MAX_VARS];
                for i in 0..dim {
                    excess[2 * i] = (lower[base + i] - points[at + i]).max(0.0);
                    excess[2 * i + 1] = (points[at + i] - upper[base + i]).max(0.0);
                }
                p.excess.push(excess);
            }
            let g = brute_force_expansion(&p, alpha);
            for i in 0..dim {
                next_lower[base + i] = if g[2 * i] >= p.cap[2 * i] {
                    points[base + i] - reach
                } else {
                    lower[base + i] - g[2 * i]
                };
                next_upper[base + i] = if g[2 * i + 1] >= p.cap[2 * i + 1] {
                    points[base + i] + reach
                } else {
                    upper[base + i] + g[2 * i + 1]
                };
            }
        }
        lower = next_lower;
        upper = next_upper;
        lower_by_step.push(lower.clone());
        upper_by_step.push(upper.clone());
    }
    let mut out = Vec::new();
    let limit = max_dim.min(count - 1);
    for mask in 1u32..(1 << count) {
        let members: Vec<usize> = (0..count).filter(|&b| (mask >> b) & 1 == 1).collect();
        if members.len() > limit + 1 {
            continue;
        }
        for step in 0..=steps {
            if boxes_share_point(&members, &lower_by_step[step], &upper_by_step[step], dim) {
                out.push((
                    members.iter().map(|&m| m as i32).collect(),
                    step as f64 * step_size,
                ));
                break;
            }
        }
    }
    out
}

// ---- Helly (Lemma 2.24) -----------------------------------------------------

#[test]
fn helly_pairwise_implies_common_point() {
    for dimension in 2..=3usize {
        let mut rng = Rng::new(9001 + dimension as u64);
        let mut pairwise_families = 0;
        for _ in 0..4000 {
            let family = 3 + (rng.next() % 2) as usize;
            let mut lower = vec![0.0; family * dimension];
            let mut upper = vec![0.0; family * dimension];
            for b in 0..family {
                for i in 0..dimension {
                    let at = b * dimension + i;
                    let a = rng.uniform(-0.5, 0.5);
                    let width = rng.uniform(0.0, 1.4);
                    lower[at] = a;
                    upper[at] = a + width;
                }
            }
            let mut pairwise = true;
            for a in 0..family {
                for b in a + 1..family {
                    if pairwise {
                        pairwise = boxes_intersect(a, b, &lower, &upper, dimension);
                    }
                }
            }
            if !pairwise {
                continue;
            }
            pairwise_families += 1;
            let all: Vec<usize> = (0..family).collect();
            assert!(boxes_share_point(&all, &lower, &upper, dimension));
            for i in 0..dimension {
                let (mut lo, mut hi) = (-1.0e300f64, 1.0e300f64);
                for b in 0..family {
                    lo = lo.max(lower[b * dimension + i]);
                    hi = hi.min(upper[b * dimension + i]);
                }
                assert!(lo <= hi);
            }
        }
        assert!(pairwise_families > 200, "{pairwise_families}");
    }
}

// The emitted complex equals the flag complex of its own 1-skeleton, and every
// simplex is a genuine first-common-intersection of its boxes.
#[test]
fn emitted_complex_is_the_flag_complex_and_the_nerve() {
    for dimension in 2..=3 {
        let mut rng = Rng::new(4242 + dimension as u64);
        for _ in 0..6 {
            let points = random_cloud(&mut rng, 12, dimension, 1.0);
            let mut r = build(&points, dimension as i32, 0.25, 0.6, 8, 3);
            assert!(nerve_equals_flag(&mut r));
            assert_eq!(r.num_iteration_cap_hits, 0);
            let emitted = keyed(&simplices(&mut r));
            for (v, f) in &emitted {
                if v.len() < 2 {
                    continue;
                }
                let mut worst = 0.0f64;
                for i in 0..v.len() {
                    for j in i + 1..v.len() {
                        let e = emitted.get(&vec![v[i], v[j]]).expect("edge of a simplex");
                        worst = worst.max(*e);
                    }
                }
                assert_eq!(*f, worst);
            }
        }
    }
}

// ---- closed-form parameter extremes ----------------------------------------

#[test]
fn alpha_zero_never_grows() {
    for dimension in 2..=3usize {
        let mut rng = Rng::new(31 + dimension as u64);
        let mut points = random_cloud(&mut rng, 10, dimension, 1.0);
        // Point 9 duplicates point 0: exactly one zero-length edge.
        for i in 0..dimension {
            points[9 * dimension + i] = points[i];
        }
        let mut r = build(&points, dimension as i32, 0.2, 0.0, 6, 2);
        for step in 0..=r.num_steps as usize {
            for b in 0..r.num_boxes as usize {
                let at = extent_offset(&r, step, b);
                for i in 0..dimension {
                    let c = points[b * dimension + i];
                    assert_eq!(r.box_extents[at + i], c);
                    assert_eq!(r.box_extents[at + dimension + i], c);
                }
            }
        }
        assert_eq!(r.num_edges, 1);
        for (_, f) in simplices(&mut r) {
            assert_eq!(f, 0.0);
        }
    }
}

#[test]
fn alpha_one_reduces_to_l_infinity_balls() {
    for dimension in 2..=3usize {
        let mut rng = Rng::new(505 + dimension as u64);
        let points = random_cloud(&mut rng, 14, dimension, 1.0);
        let step_size = 0.3;
        let mut r = build(&points, dimension as i32, step_size, 1.0, 12, 1);
        for step in 1..=r.num_steps as usize {
            for b in 0..r.num_boxes as usize {
                let at = extent_offset(&r, step, b);
                for i in 0..dimension {
                    let centre = points[b * dimension + i];
                    let radius = step as f64 * step_size;
                    assert_eq!(r.box_extents[at + i], centre - radius);
                    assert_eq!(r.box_extents[at + dimension + i], centre + radius);
                }
            }
        }
        let emitted = keyed(&simplices(&mut r));
        for a in 0..r.num_boxes as usize {
            for b in a + 1..r.num_boxes as usize {
                let mut linf = 0.0f64;
                for i in 0..dimension {
                    linf = linf.max((points[a * dimension + i] - points[b * dimension + i]).abs());
                }
                let mut expected = 0;
                while f64::from(expected) * 2.0 * step_size < linf {
                    expected += 1;
                }
                let found = emitted.get(&vec![a as i32, b as i32]);
                if expected <= r.num_steps {
                    let f = found.expect("edge born by the closed form");
                    assert!((f - f64::from(expected) * step_size).abs() <= 1.0e-12);
                } else {
                    assert!(found.is_none());
                }
            }
        }
    }
}

// ---- filtration properties --------------------------------------------------

// Lemma 2.25: boxes only grow, so the nerves nest.
#[test]
fn boxes_grow_monotonically_and_complexes_nest() {
    for dimension in 2..=3usize {
        let mut rng = Rng::new(88 + dimension as u64);
        let points = random_cloud(&mut rng, 16, dimension, 1.0);
        let mut r = build(&points, dimension as i32, 0.2, 0.65, 10, 3);
        for step in 1..=r.num_steps as usize {
            for b in 0..r.num_boxes as usize {
                let now = extent_offset(&r, step, b);
                let before = extent_offset(&r, step - 1, b);
                for i in 0..dimension {
                    assert!(r.box_extents[now + i] <= r.box_extents[before + i]);
                    assert!(
                        r.box_extents[now + dimension + i] >= r.box_extents[before + dimension + i]
                    );
                }
            }
        }
        // Faces are never born after their cofaces.
        let emitted = keyed(&simplices(&mut r));
        for (v, f) in &emitted {
            for drop in 0..v.len() {
                let mut face = v.clone();
                face.remove(drop);
                if face.is_empty() {
                    continue;
                }
                let g = emitted.get(&face).expect("face present");
                assert!(g <= f);
            }
        }
    }
}

// Every filtration value is an exact multiple of pi, bit for bit.
#[test]
fn filtration_values_lie_exactly_on_the_pi_grid() {
    let mut rng = Rng::new(1234);
    for step_size in [0.1, 0.25, 1.0 / 3.0] {
        let points = random_cloud(&mut rng, 14, 2, 1.0);
        let mut r = build(&points, 2, step_size, 0.7, 12, 3);
        let num_steps = f64::from(r.num_steps);
        for (_, f) in simplices(&mut r) {
            let rounded = (f / step_size + 0.5).floor();
            assert!(rounded >= 0.0);
            assert!(rounded <= num_steps);
            assert_eq!(f.to_bits(), (rounded * step_size).to_bits());
        }
    }
}

// Determinism: identical input and pi give a bit-identical stream.
#[test]
fn two_calls_agree_bit_for_bit() {
    for dimension in 2..=3usize {
        let mut rng = Rng::new(60013 + dimension as u64);
        let points = random_cloud(&mut rng, 20, dimension, 1.0);
        let mut first = build(&points, dimension as i32, 0.15, 0.55, 10, 3);
        let mut second = build(&points, dimension as i32, 0.15, 0.55, 10, 3);
        let (a, b) = (simplices(&mut first), simplices(&mut second));
        assert_eq!(a.len(), b.len());
        for (x, y) in a.iter().zip(&b) {
            assert_eq!(x.0, y.0);
            assert_eq!(x.1.to_bits(), y.1.to_bits());
        }
        let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
        assert_eq!(bits(&first.box_extents), bits(&second.box_extents));
    }
}

// A small pi with few steps connects only near-coincident points.
#[test]
fn small_pi_connects_only_near_coincident_points() {
    let mut points = Vec::new();
    for c in 0..4 {
        let x = f64::from(c) * 10.0;
        points.extend_from_slice(&[x, 0.0, x + 0.001, 0.001]);
    }
    let mut r = build(&points, 2, 0.001, 0.9, 3, 2);
    assert_eq!(r.num_edges, 4);
    for (v, _) in simplices(&mut r) {
        if v.len() == 2 {
            assert_eq!(v[0] / 2, v[1] / 2);
        }
    }
}

// ---- degenerate input -------------------------------------------------------

#[test]
fn duplicate_points_are_accepted_and_connect_at_zero() {
    let points = [0.0, 0.0, 0.0, 0.0, 5.0, 5.0];
    let mut r = build(&points, 2, 0.5, 0.8, 4, 2);
    let emitted = keyed(&simplices(&mut r));
    assert_eq!(emitted.get(&vec![0, 1]), Some(&0.0));
    assert!(nerve_equals_flag(&mut r));
}

#[test]
fn degenerate_clouds_are_accepted() {
    // n = 0: the empty complex.
    let mut empty = build(&[], 2, 0.5, 0.5, 4, 2);
    assert!(simplices(&mut empty).is_empty());
    assert_eq!(empty.num_steps, 0);
    // n = 1: one vertex, no steps.
    let mut single = build(&[1.0, 2.0], 2, 0.5, 0.5, 4, 2);
    let s = simplices(&mut single);
    assert_eq!(s.len(), 1);
    assert_eq!(s[0].1, 0.0);
    // Collinear in 2D: boxes may stay degenerate along y (l_i = u_i is legal).
    let collinear: Vec<f64> = (0..8).flat_map(|i| [f64::from(i) * 0.5, 0.0]).collect();
    let mut line = build(&collinear, 2, 0.25, 0.8, 8, 3);
    assert!(nerve_equals_flag(&mut line));
    for step in 0..=line.num_steps as usize {
        for b in 0..line.num_boxes as usize {
            let at = extent_offset(&line, step, b);
            assert!(line.box_extents[at + 1] <= line.box_extents[at + 3]);
        }
    }
    // Coplanar in 3D.
    let mut plane = Vec::new();
    for i in 0..3 {
        for j in 0..3 {
            plane.extend_from_slice(&[f64::from(i), f64::from(j), 0.0]);
        }
    }
    let mut flat = build(&plane, 3, 0.5, 0.7, 6, 3);
    assert!(nerve_equals_flag(&mut flat));
}

#[test]
fn invalid_input_throws() {
    let p = [0.0, 0.0, 1.0, 1.0];
    let refused = |pts: &[f64], d: i32, s: f64, a: f64, m: i32, k: i32| {
        matches!(
            box_filtration(pts, d, s, a, m, k, true),
            Err(Error::Invalid(_))
        )
    };
    assert!(refused(&p, 1, 0.5, 0.5, 4, 2));
    assert!(refused(&p, 4, 0.5, 0.5, 4, 2));
    assert!(refused(&p, 2, 0.0, 0.5, 4, 2));
    assert!(refused(&p, 2, -1.0, 0.5, 4, 2));
    assert!(refused(&p, 2, 0.5, -0.1, 4, 2));
    assert!(refused(&p, 2, 0.5, 1.1, 4, 2));
    assert!(refused(&p, 2, 0.5, 0.5, 4, -1));
    assert!(refused(&[0.0, 0.0, 1.0], 2, 0.5, 0.5, 4, 2));
    assert!(refused(&[0.0, 0.0, 1.0, f64::NAN], 2, 0.5, 0.5, 4, 2));
}

// m = floor(extent / pi) + 1 must fit in an int, or the cap must be below it;
// the boxes of every step must fit in 2^28 - 1 doubles.
#[test]
fn step_counts_past_int_and_boxes_past_the_limit_are_refused() {
    let two = [0.0, 0.0, 1.0, 0.0];
    assert_eq!(
        box_filtration(&two, 2, 1e-10, 0.5, 0, 1, true).unwrap_err(),
        Error::Invalid("box_filtration: step size too small for this point cloud".into())
    );
    // The cap applies before the int check: m = 10^10 + 1 capped to 3.
    assert_eq!(build(&two, 2, 1e-10, 0.5, 3, 1).num_steps, 3);
    // m = 2^31 - 1 exactly (extent / pi just below 2^31 - 1) is an int: the
    // count passes and the extent limit refuses (steps + 1 = 2^31 in the text).
    assert_eq!(
        box_filtration(&two, 2, 1.0 / 2_147_483_646.5, 0.5, 0, 1, true).unwrap_err(),
        Error::TooLarge(
            "box_filtration: the boxes of 2 points at 2147483648 steps exceed 2^28 - 1 \
             doubles; raise the step size or cap the steps"
                .into()
        )
    );
    // (steps + 1) * 2 boxes * 4 doubles past 2^28 - 1.
    assert_eq!(
        box_filtration(&two, 2, 1.0 / 40_000_000.0, 0.5, 0, 1, true).unwrap_err(),
        Error::TooLarge(
            "box_filtration: the boxes of 2 points at 40000002 steps exceed 2^28 - 1 \
             doubles; raise the step size or cap the steps"
                .into()
        )
    );
}

// ---- end-to-end differential against the independent simulator ------------

#[test]
fn brute_force_differential_small_clouds() {
    let mut rng = Rng::new(5150);
    let mut checked = 0;
    for _ in 0..48 {
        let count = 3 + (rng.next() % 3) as usize; // 3..5
        let points = random_cloud(&mut rng, count, 2, 1.0);
        let alpha = rng.uniform(0.0, 1.0);
        let step_size = 0.2 + rng.uniform(0.0, 0.4);
        let mut actual = build(&points, 2, step_size, alpha, 4, 3);
        let expected =
            brute_force_filtration(&points, step_size, alpha, actual.num_steps as usize, 3);
        let got = keyed(&simplices(&mut actual));
        let want = keyed(&expected);
        assert_eq!(got.len(), want.len());
        for (v, f) in &want {
            let g = got.get(v).expect("simplex of the brute-force nerve");
            assert_eq!(g.to_bits(), f.to_bits(), "{v:?}");
            checked += 1;
        }
    }
    assert!(checked > 100, "{checked}");
}
