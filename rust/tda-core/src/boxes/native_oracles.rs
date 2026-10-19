//! The growth-solver tests of the native box-filtration suite
//! (`archive/cpp:test/native/test_box.cpp`, base 9bbbef70), ported onto
//! the Rust solver ([`super::solve_expansion`], private, hence a child module
//! of `boxes.rs`); the suite's tests of the whole builder are in
//! `tests/box_oracles_from_native.rs`. The pseudo-random problems are the
//! C++'s (its 64-bit LCG and its draw order).
//!
//! The oracle is the widest minimiser of the growth objective found by
//! enumerating the vertices of the hyperplane arrangement that its kinks
//! induce: no convexity argument, where the solver uses L-natural-convex
//! steepest descent. If that argument were wrong, the two would disagree.

#![allow(
    clippy::needless_range_loop,
    clippy::neg_cmp_op_on_partial_ord,
    clippy::manual_range_contains
)]

use super::{expansion_cost, solve_expansion, Growth, Problem, Scratch, MAX_VARS};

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
    fn uniform(&mut self, lo: f64, hi: f64) -> f64 {
        let u = (self.next() % 1_000_000_007) as f64 / 1_000_000_007.0;
        lo + (hi - lo) * u
    }
}

/// Eq. (2a) with w_x eliminated, written again so that the oracle uses
/// nothing of the solver.
fn oracle_cost(p: &Problem, alpha: f64, z: &Growth) -> f64 {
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

/// Widest minimiser by arrangement-vertex enumeration, and its cost.
fn brute_force_expansion(p: &Problem, alpha: f64) -> (Growth, f64) {
    let planes = arrangement_planes(p);
    let vars = p.num_vars;
    let total = planes.len();
    let mut best = [0.0; MAX_VARS];
    let mut best_cost = oracle_cost(p, alpha, &best);
    let mut best_width = 0.0;
    if total < vars {
        return (best, best_cost);
    }
    let mut pick: Vec<usize> = memory_phase::capacity_collect!(0..vars);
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
                let c = oracle_cost(p, alpha, &cand);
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
    (best, oracle_cost(p, alpha, &best))
}

fn random_problem(rng: &mut Rng, dimension: usize, num_points: usize) -> Problem {
    let mut p = Problem {
        num_vars: 2 * dimension,
        cap: [0.0; MAX_VARS],
        excess: Vec::new(),
    };
    for k in 0..p.num_vars {
        p.cap[k] = rng.uniform(0.0, 2.0);
    }
    for _ in 0..num_points {
        let mut excess = [0.0; MAX_VARS];
        for i in 0..dimension {
            // A point sticks out on at most one side of each axis.
            let amount = rng.uniform(0.0, 2.5);
            if rng.next() % 3 == 0 {
                excess[2 * i] = amount;
            } else if rng.next() % 2 == 0 {
                excess[2 * i + 1] = amount;
            }
        }
        p.excess.push(excess);
    }
    p
}

#[track_caller]
fn close(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol, "{a:.17e} vs {b:.17e} (tol {tol:e})");
}

fn one_point(num_vars: usize, cap: f64, sticks_out: &[usize]) -> Problem {
    let mut p = Problem {
        num_vars,
        cap: [0.0; MAX_VARS],
        excess: Vec::new(),
    };
    p.cap[..num_vars].fill(cap);
    let mut e = [0.0; MAX_VARS];
    for &k in sticks_out {
        e[k] = 1.0;
    }
    p.excess.push(e);
    p
}

// The descent against the arrangement-vertex enumeration, on random 2D
// instances: the same optimal cost and the same widest minimiser.
#[test]
fn expansion_matches_brute_force_vertex_enumeration() {
    let mut rng = Rng::new(20_240_405);
    let mut scratch = Scratch::default();
    let mut nontrivial = 0;
    for _ in 0..240 {
        let points = 1 + (rng.next() % 3) as usize;
        let p = random_problem(&mut rng, 2, points);
        for alpha in [0.0, 0.25, 0.5, 0.6, 0.75, 1.0] {
            let (expected, brute_cost) = brute_force_expansion(&p, alpha);
            let actual = solve_expansion(&p, alpha, &mut scratch);
            assert!(!actual.hit_iteration_cap);
            close(
                expansion_cost(&p, alpha, &actual.growth),
                brute_cost,
                1.0e-9,
            );
            for k in 0..p.num_vars {
                close(actual.growth[k], expected[k], 1.0e-9);
                if actual.growth[k] > 1.0e-9 {
                    nontrivial += 1;
                }
            }
        }
    }
    // Guard against a generator that only ever produces zero growth.
    assert!(nontrivial > 200, "{nontrivial}");
}

// The descent's answer is never beaten by a dense random probe of the feasible
// box, in 3D where the enumeration is too expensive.
#[test]
fn expansion_is_not_beaten_by_random_probes_3d() {
    let mut rng = Rng::new(777);
    let mut scratch = Scratch::default();
    for _ in 0..150 {
        let points = 1 + (rng.next() % 4) as usize;
        let p = random_problem(&mut rng, 3, points);
        let alpha = rng.uniform(0.0, 1.0);
        let actual = solve_expansion(&p, alpha, &mut scratch);
        assert!(!actual.hit_iteration_cap);
        let actual_cost = expansion_cost(&p, alpha, &actual.growth);
        for _ in 0..400 {
            let mut z = [0.0; MAX_VARS];
            for k in 0..p.num_vars {
                z[k] = rng.uniform(0.0, p.cap[k]);
            }
            assert!(oracle_cost(&p, alpha, &z) >= actual_cost - 1.0e-9);
        }
    }
}

// The header's 2D counterexample: the joint optimum refuses to cover a
// diagonal point that a per-axis reading would cover.
#[test]
fn growth_does_not_separate_per_axis() {
    let p = one_point(4, 2.0, &[1, 3]);
    let mut scratch = Scratch::default();
    let alpha = 0.6;
    let joint = solve_expansion(&p, alpha, &mut scratch);
    // Growing costs 0.4 per axis per unit and buys 0.6: the box stays, the
    // point uncovered, at cost alpha * 1.
    assert_eq!(joint.growth[1], 0.0);
    assert_eq!(joint.growth[3], 0.0);
    let joint_cost = expansion_cost(&p, alpha, &joint.growth);
    close(joint_cost, 0.6, 1.0e-12);
    // Per axis each 1-D problem would grow fully, at cost 0.8: strictly worse.
    let mut separated = [0.0; MAX_VARS];
    separated[1] = 1.0;
    separated[3] = 1.0;
    close(oracle_cost(&p, alpha, &separated), 0.8, 1.0e-12);
    assert!(joint_cost < oracle_cost(&p, alpha, &separated));
    // Three axes: covering pays only from alpha >= 3 (1 - alpha), 0.75.
    let cube = one_point(6, 2.0, &[1, 3, 5]);
    assert_eq!(solve_expansion(&cube, 0.7, &mut scratch).growth[1], 0.0);
    let above = solve_expansion(&cube, 0.8, &mut scratch);
    close(above.growth[1], 1.0, 1.0e-12);
    close(above.growth[3], 1.0, 1.0e-12);
    close(above.growth[5], 1.0, 1.0e-12);
}

// Example 2.2: at alpha = 0.5 the 1-D objective is flat; the largest-optimal
// rule must pick the widest box, the whole neighbourhood.
#[test]
fn flat_objective_takes_the_largest_optimal_expansion() {
    let mut p = one_point(4, 0.0, &[1]);
    p.cap[1] = 1.0; // may grow up along axis 0 only
    let mut scratch = Scratch::default();
    let flat = solve_expansion(&p, 0.5, &mut scratch);
    close(expansion_cost(&p, 0.5, &flat.growth), 0.5, 1.0e-12);
    close(flat.growth[1], 1.0, 1.0e-12);
    assert_eq!(solve_expansion(&p, 0.49, &mut scratch).growth[1], 0.0);
    close(
        solve_expansion(&p, 0.51, &mut scratch).growth[1],
        1.0,
        1.0e-12,
    );
}
