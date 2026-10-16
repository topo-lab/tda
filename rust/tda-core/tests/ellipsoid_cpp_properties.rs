//! The checks of `archive/cpp:test/native/test_ellipsoid.cpp` (the C++
//! oracle's own test suite, on branch `archive/cpp` since 2026-10-16), ported
//! to the shipped Rust ellipsoid builder (`tda_core::ellipsoid`), test for
//! test, on the same inputs (the same xorshift generator, so the same clouds)
//! and with the same predicates and tolerances. The C++ ran these against its
//! own builder; here they run against the Rust, which reproduces the C++ bit
//! for bit on the recorded cases (`ellipsoid_fixtures.rs`,
//! `ellipsoid_engine_fixtures.rs`, `ellipsoid_pair_cpp_oracle.rs`), so
//! nothing they established is lost with the C++.
//!
//! Oracles, as in the C++ file:
//!
//! * B, the verifier: the Gilitschenski-Hanebeck K-function, evaluated here in
//!   the joint eigenbasis of the two shape matrices by its own Jacobi
//!   eigensolver and golden-section search (the C++'s `ellipsoid_pencil` and
//!   `ellipsoid_min_k`, which were test-only code; ported below), must change
//!   sign at every birth radius;
//! * C, t-uda/ellphi 0.1.2 (MIT), and A, the paper's reference implementation
//!   (only its numbers), recorded in
//!   `fixtures/ellipsoid/reference_oracles.txt` (moved verbatim from
//!   `archive/cpp:test/native/ellipsoid_fixture.hpp`);
//! * the paper's structural properties: K monotone in r, the Rips sandwich
//!   (Prop. 2.5), the isotropic limit equal to the Rips length bit for bit,
//!   symmetry, scale equivariance, the pruning bound.
//!
//! The five eigensolver tests of the C++ file test a crate-private function
//! and are ported in `src/ellipsoid/linalg_cpp_tests.rs`.

// The C++'s comparisons (`!(x > 0.0)`, true for NaN) and index loops over
// parallel arrays are kept, so that the port can be read against the C++.
#![allow(clippy::neg_cmp_op_on_partial_ord, clippy::needless_range_loop)]

use std::collections::BTreeMap;
use std::fs;
use std::path::PathBuf;

use tda_core::ellipsoid::{
    fit_ellipsoids, pair_birth, rips_edges, AxesMode, Ellipsoid, Options, RipsEdges,
};

/// The C++ test's generator, verbatim.
struct Rng(u64);

impl Rng {
    fn new() -> Self {
        Rng(0x9E37_79B9_7F4A_7C15)
    }
    fn next(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 as i64) as f64 / i64::MAX as f64
    }
}

fn random_cloud(rng: &mut Rng, n: usize, dim: usize, scale: f64) -> Vec<f64> {
    (0..n * dim).map(|_| rng.next() * scale).collect()
}

/// The Rips path's distance (sum of squared differences in order, then sqrt).
fn euclidean_distance(p1: &[f64], p2: &[f64], dim: usize) -> f64 {
    let mut sum = 0.0;
    for d in 0..dim {
        let diff = p1[d] - p2[d];
        sum += diff * diff;
    }
    sum.sqrt()
}

fn opts(k: i32, ratio: f64) -> Options {
    Options {
        neighborhood_size: k,
        axes_mode: AxesMode::FixedRatio,
        axes_ratio: ratio,
        ..Options::default()
    }
}

fn edges(pts: &[f64], dim: usize, o: &Options) -> RipsEdges {
    rips_edges(pts, dim, o).expect("rips_edges")
}

fn close(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol
}

// ---- the K-function verifier (Oracle B), a port of the C++'s test-only
// ---- ellipsoid_pencil and ellipsoid_min_k

/// Cyclic Jacobi for a symmetric `dim x dim` matrix (dim <= 3): eigenvalues
/// and orthonormal eigenvectors as rows. Independent of the crate's solver.
fn jacobi(a: &[f64], dim: usize) -> (Vec<f64>, Vec<f64>) {
    let mut m = a[..dim * dim].to_vec();
    let mut v = vec![0.0; dim * dim];
    for i in 0..dim {
        v[i * dim + i] = 1.0;
    }
    for _ in 0..100 {
        let mut off = 0.0;
        for p in 0..dim {
            for q in p + 1..dim {
                off += m[p * dim + q] * m[p * dim + q];
            }
        }
        if off == 0.0 {
            break;
        }
        for p in 0..dim {
            for q in p + 1..dim {
                let apq = m[p * dim + q];
                if apq == 0.0 {
                    continue;
                }
                let theta = (m[q * dim + q] - m[p * dim + p]) / (2.0 * apq);
                let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                let t = if theta == 0.0 { 1.0 } else { t };
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..dim {
                    let (mkp, mkq) = (m[k * dim + p], m[k * dim + q]);
                    m[k * dim + p] = c * mkp - s * mkq;
                    m[k * dim + q] = s * mkp + c * mkq;
                }
                for k in 0..dim {
                    let (mpk, mqk) = (m[p * dim + k], m[q * dim + k]);
                    m[p * dim + k] = c * mpk - s * mqk;
                    m[q * dim + k] = s * mpk + c * mqk;
                }
                for k in 0..dim {
                    // Columns of V are the eigenvectors.
                    let (vkp, vkq) = (v[k * dim + p], v[k * dim + q]);
                    v[k * dim + p] = c * vkp - s * vkq;
                    v[k * dim + q] = s * vkp + c * vkq;
                }
            }
        }
    }
    let values: Vec<f64> = (0..dim).map(|i| m[i * dim + i]).collect();
    let mut rows = vec![0.0; dim * dim];
    for i in 0..dim {
        for k in 0..dim {
            rows[i * dim + k] = v[k * dim + i];
        }
    }
    (values, rows)
}

/// The K-function of the paper's Prop. 3.1 in the joint eigenbasis of
/// (Sigma_A, Sigma_B).
struct Pencil {
    lambda: Vec<f64>,
    w2: Vec<f64>,
}

impl Pencil {
    fn new(a: &Ellipsoid, b: &Ellipsoid) -> Self {
        let dim = a.dim;
        let l = &b.shape_cholesky;
        let mut w = vec![0.0; dim * dim];
        let mut sol = [0.0; 3];
        // W = L^-1 Sigma_A L^-T, column by column.
        for j in 0..dim {
            for i in 0..dim {
                let mut s = a.shape[i * dim + j];
                for t in 0..i {
                    s -= l[i * dim + t] * sol[t];
                }
                sol[i] = s / l[i * dim + i];
            }
            for i in 0..dim {
                w[i * dim + j] = sol[i];
            }
        }
        for i in 0..dim {
            let row: Vec<f64> = (0..dim).map(|t| w[i * dim + t]).collect();
            for j in 0..dim {
                let mut s = row[j];
                for t in 0..j {
                    s -= l[j * dim + t] * sol[t];
                }
                sol[j] = s / l[j * dim + j];
            }
            for j in 0..dim {
                w[i * dim + j] = sol[j];
            }
        }
        let (lambda, psi) = jacobi(&w, dim);
        let mut v = [0.0; 3];
        for d in 0..dim {
            v[d] = a.center[d] - b.center[d];
        }
        for i in 0..dim {
            let mut s = v[i];
            for t in 0..i {
                s -= l[i * dim + t] * sol[t];
            }
            sol[i] = s / l[i * dim + i];
        }
        let w2 = (0..dim)
            .map(|i| {
                let wi: f64 = (0..dim).map(|k| psi[i * dim + k] * sol[k]).sum();
                wi * wi
            })
            .collect();
        Pencil { lambda, w2 }
    }

    fn k(&self, s: f64, r: f64) -> f64 {
        let mut sum = 0.0;
        for i in 0..self.lambda.len() {
            let den = 1.0 + s * (self.lambda[i] - 1.0);
            if den <= 0.0 {
                return f64::NEG_INFINITY;
            }
            sum += self.w2[i] * (s * (1.0 - s)) / den;
        }
        1.0 - sum / (r * r)
    }

    /// min_s K(s; r) over (0, 1), golden-section search.
    fn min_k(&self, r: f64, iterations: i32) -> f64 {
        const INV_PHI: f64 = 0.618_033_988_749_894_9;
        let (mut lo, mut hi) = (0.0f64, 1.0f64);
        let mut c = hi - INV_PHI * (hi - lo);
        let mut d = lo + INV_PHI * (hi - lo);
        let (mut fc, mut fd) = (self.k(c, r), self.k(d, r));
        let mut best = fc.min(fd);
        for _ in 0..iterations {
            if fc < fd {
                hi = d;
                d = c;
                fd = fc;
                c = hi - INV_PHI * (hi - lo);
                fc = self.k(c, r);
            } else {
                lo = c;
                c = d;
                fc = fd;
                d = lo + INV_PHI * (hi - lo);
                fd = self.k(d, r);
            }
            best = best.min(fc.min(fd));
            if hi - lo <= 1e-15 {
                break;
            }
        }
        best
    }
}

// ---- the recorded reference oracles (A and C)

struct RefEdge {
    u: u32,
    v: u32,
    filtration_a: f64,
    filtration_c: f64,
}

struct RefCase {
    name: String,
    points: Vec<f64>,
    dim: usize,
    options: Options,
    semi_axes: Vec<f64>,
    sigma: Vec<f64>,
    edges: Vec<RefEdge>,
}

fn reference_cases() -> Vec<RefCase> {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures/ellipsoid/reference_oracles.txt");
    let text = fs::read_to_string(path).unwrap();
    let mut lines = text.lines().filter(|l| !l.starts_with('#'));
    assert_eq!(
        lines.next(),
        Some("tda-wasm ellipsoid reference oracles, format 1")
    );
    let nums = |s: &str| -> Vec<f64> { s.split(' ').map(|t| t.parse().unwrap()).collect() };
    let mut out: Vec<RefCase> = Vec::new();
    for line in lines {
        let (key, rest) = line.split_once(' ').unwrap();
        if key == "case" {
            out.push(RefCase {
                name: rest.to_string(),
                points: Vec::new(),
                dim: 0,
                options: Options::default(),
                semi_axes: Vec::new(),
                sigma: Vec::new(),
                edges: Vec::new(),
            });
            continue;
        }
        let c = out.last_mut().unwrap();
        match key {
            "dim" => c.dim = rest.parse().unwrap(),
            "k" => c.options.neighborhood_size = rest.parse().unwrap(),
            "axes" if rest == "pca" => c.options.axes_mode = AxesMode::PcaSingularValues,
            "axes" => {
                c.options.axes_mode = AxesMode::FixedRatio;
                c.options.axes_ratio = rest.parse().unwrap();
            }
            "points" => c.points = nums(rest),
            "semi_axes" => c.semi_axes = nums(rest),
            "sigma" => c.sigma = nums(rest),
            "edge" => {
                let f = nums(rest);
                c.edges.push(RefEdge {
                    u: f[0] as u32,
                    v: f[1] as u32,
                    filtration_a: f[2],
                    filtration_c: f[3],
                });
            }
            _ => panic!("unknown line {key}"),
        }
    }
    assert_eq!(out.len(), 8);
    out
}

fn edge_map(res: &RipsEdges) -> BTreeMap<(u32, u32), f64> {
    res.edges
        .iter()
        .map(|e| ((e.u, e.v), e.filtration))
        .collect()
}

// ---- Fitting

#[test]
fn fit_shape_matrix_matches_reference_oracle() {
    for c in reference_cases() {
        let fits = fit_ellipsoids(&c.points, c.dim, &c.options).unwrap();
        let n = fits.len();
        assert_eq!(n * c.dim * c.dim, c.sigma.len(), "{}", c.name);
        let (mut bad_axes, mut bad_sigma) = (0, 0);
        for (i, f) in fits.iter().enumerate() {
            for a in 0..c.dim {
                let want = c.semi_axes[i * c.dim + a];
                if (f.semi_axes[a] - want).abs() > 1e-11 * (1.0 + want.abs()) {
                    bad_axes += 1;
                }
            }
            for e in 0..c.dim * c.dim {
                let want = c.sigma[i * c.dim * c.dim + e];
                if (f.shape[e] - want).abs() > 1e-11 * (1.0 + want.abs()) {
                    bad_sigma += 1;
                }
            }
        }
        assert_eq!((bad_axes, bad_sigma), (0, 0), "{}", c.name);
    }
}

#[test]
fn fit_frame_is_orthonormal_and_consistent_with_shape() {
    for c in reference_cases() {
        for e in fit_ellipsoids(&c.points, c.dim, &c.options).unwrap() {
            let dim = e.dim;
            assert_eq!(e.semi_axes[0], 1.0);
            for i in 1..dim {
                assert!(e.semi_axes[i] <= e.semi_axes[i - 1]);
                assert!(e.semi_axes[i] > 0.0);
            }
            for i in 0..dim {
                for j in 0..dim {
                    let d: f64 = (0..dim)
                        .map(|k| e.frame[i * dim + k] * e.frame[j * dim + k])
                        .sum();
                    assert!(
                        close(d, if i == j { 1.0 } else { 0.0 }, 1e-13),
                        "{}",
                        c.name
                    );
                    let s: f64 = (0..dim)
                        .map(|k| e.shape[i * dim + k] * e.inverse_shape[k * dim + j])
                        .sum();
                    assert!(close(s, if i == j { 1.0 } else { 0.0 }, 1e-9), "{}", c.name);
                }
            }
        }
    }
}

#[test]
fn fit_pca_mode_floors_degenerate_axes() {
    let mut pts = Vec::new();
    for i in 0..12 {
        pts.push(0.25 * f64::from(i));
        pts.push(0.5 * f64::from(i));
    }
    let o = Options {
        neighborhood_size: 5,
        axes_mode: AxesMode::PcaSingularValues,
        ..Options::default()
    };
    for e in fit_ellipsoids(&pts, 2, &o).unwrap() {
        assert_eq!(e.semi_axes[0], 1.0);
        assert!(close(e.semi_axes[1], o.min_semi_axis, 1e-15));
    }
}

#[test]
fn fit_all_neighbours_coincident_falls_back_to_ball() {
    let pts = vec![3.5; 20];
    let o = Options {
        neighborhood_size: 4,
        axes_mode: AxesMode::PcaSingularValues,
        ..Options::default()
    };
    for e in fit_ellipsoids(&pts, 2, &o).unwrap() {
        assert!(e.is_ball);
        assert_eq!(e.semi_axes, vec![1.0, 1.0]);
    }
}

#[test]
fn fit_neighborhood_larger_than_cloud_is_clamped() {
    let pts = random_cloud(&mut Rng::new(), 5, 2, 1.0);
    let o = Options {
        neighborhood_size: 500,
        ..Options::default()
    };
    assert_eq!(fit_ellipsoids(&pts, 2, &o).unwrap().len(), 5);
}

#[test]
fn fit_below_full_rank_neighbourhood_still_yields_spd_shape() {
    let pts = random_cloud(&mut Rng::new(), 9, 3, 1.0);
    let o = Options {
        neighborhood_size: 2,
        axes_ratio: 4.0,
        ..Options::default()
    };
    for e in fit_ellipsoids(&pts, 3, &o).unwrap() {
        assert_eq!(e.semi_axes[0], 1.0);
        assert_eq!(e.semi_axes[1], 1.0);
        assert!(close(e.semi_axes[2], 0.25, 1e-15));
        assert!(!e.shape_cholesky.is_empty());
    }
}

#[test]
fn fit_rejects_bad_input() {
    let pts2 = random_cloud(&mut Rng::new(), 6, 2, 1.0);
    let o = Options {
        neighborhood_size: 4,
        ..Options::default()
    };
    assert!(fit_ellipsoids(&pts2, 4, &o).is_err());
    assert!(fit_ellipsoids(&pts2, 1, &o).is_err());
    let mut ragged = pts2.clone();
    ragged.pop();
    assert!(fit_ellipsoids(&ragged, 2, &o).is_err());
    let mut nan_pts = pts2.clone();
    nan_pts[3] = f64::NAN;
    assert!(fit_ellipsoids(&nan_pts, 2, &o).is_err());
    let bad: [fn(&mut Options); 7] = [
        |b| b.neighborhood_size = 1,
        |b| b.axes_ratio = 0.5,
        |b| b.tangent_dimension = 0,
        |b| b.tangent_dimension = 3,
        |b| b.min_semi_axis = 0.0,
        |b| b.solver_tolerance = 0.0,
        |b| b.solver_max_iterations = 0,
    ];
    for (i, f) in bad.iter().enumerate() {
        let mut b = o.clone();
        f(&mut b);
        assert!(fit_ellipsoids(&pts2, 2, &b).is_err(), "bad option {i}");
    }
}

// ---- Pair solver: structural properties

#[test]
fn k_function_is_monotone_increasing_in_r() {
    let pts = random_cloud(&mut Rng::new(), 14, 3, 2.0);
    let fits = fit_ellipsoids(&pts, 3, &opts(6, 3.0)).unwrap();
    let mut violations = 0;
    for i in 0..fits.len() {
        for j in i + 1..fits.len() {
            let p = Pencil::new(&fits[i], &fits[j]);
            for si in 1..10 {
                let s = f64::from(si) / 10.0;
                let mut prev = f64::NEG_INFINITY;
                for ri in 1..=20 {
                    let cur = p.k(s, 0.25 * f64::from(ri));
                    if cur < prev - 1e-12 {
                        violations += 1;
                    }
                    prev = cur;
                }
            }
        }
    }
    assert_eq!(violations, 0);
}

#[test]
fn pair_birth_sits_at_the_sign_change_of_min_k() {
    let mut rng = Rng::new();
    let (mut checked, mut bad) = (0, 0);
    for dim in [2, 3] {
        let pts = random_cloud(&mut rng, 16, dim, 2.0);
        let fits = fit_ellipsoids(&pts, dim, &opts(7, 2.5)).unwrap();
        for i in 0..fits.len() {
            for j in i + 1..fits.len() {
                let r = pair_birth(&fits[i], &fits[j], 1e-6, 64).radius;
                let p = Pencil::new(&fits[i], &fits[j]);
                let delta = 1e-4 * r;
                let (below, above) = (p.min_k(r - delta, 400), p.min_k(r + delta, 400));
                checked += 1;
                if !(below < 0.0 && above >= 0.0) {
                    bad += 1;
                }
            }
        }
    }
    assert!(checked > 200);
    assert_eq!(bad, 0, "{bad} of {checked} sign brackets fail");
}

#[test]
fn pair_birth_enclosure_is_certified_and_tight() {
    let mut rng = Rng::new();
    for dim in [2, 3] {
        let pts = random_cloud(&mut rng, 14, dim, 2.0);
        let fits = fit_ellipsoids(&pts, dim, &opts(6, 4.0)).unwrap();
        for i in 0..fits.len() {
            for j in i + 1..fits.len() {
                let b = pair_birth(&fits[i], &fits[j], 1e-9, 200);
                assert!(b.converged);
                assert!(b.radius_lower <= b.radius_upper);
                assert_eq!(b.radius, b.radius_lower);
                assert!(b.radius_upper - b.radius_lower <= 1e-9 * b.radius_upper);
                assert!(b.mu > 0.0 && b.mu < 1.0);
                let p = Pencil::new(&fits[i], &fits[j]);
                let delta = 1e-6;
                assert!(p.min_k(b.radius_lower * (1.0 - delta), 400) < 0.0);
                assert!(p.min_k(b.radius_upper * (1.0 + delta), 400) >= 0.0);
            }
        }
    }
}

#[test]
fn pair_birth_respects_the_rips_sandwich() {
    let mut rng = Rng::new();
    for q in [1.5, 2.0, 5.0] {
        for dim in [2, 3] {
            let pts = random_cloud(&mut rng, 18, dim, 2.0);
            let res = edges(&pts, dim, &opts(7, q));
            let (mut below, mut above) = (0, 0);
            for e in &res.edges {
                let (u, v) = (e.u as usize, e.v as usize);
                let dist = euclidean_distance(
                    &pts[u * dim..(u + 1) * dim],
                    &pts[v * dim..(v + 1) * dim],
                    dim,
                );
                if e.filtration < dist * (1.0 - 1e-9) {
                    below += 1;
                }
                if e.filtration > q * dist * (1.0 + 1e-9) {
                    above += 1;
                }
            }
            assert_eq!((below, above), (0, 0), "q={q} dim={dim}");
        }
    }
}

#[test]
fn pair_birth_isotropic_limit_reproduces_rips_bit_for_bit() {
    let mut rng = Rng::new();
    for dim in [2, 3] {
        let pts = random_cloud(&mut rng, 40, dim, 2.0);
        let res = edges(&pts, dim, &opts(8, 1.0));
        assert_eq!(res.edges.len(), 40 * 39 / 2);
        for e in &res.edges {
            let (u, v) = (e.u as usize, e.v as usize);
            let dist = euclidean_distance(
                &pts[u * dim..(u + 1) * dim],
                &pts[v * dim..(v + 1) * dim],
                dim,
            );
            assert_eq!(
                e.filtration.to_bits(),
                dist.to_bits(),
                "dim {dim} edge {u}-{v}"
            );
        }
    }
    let mut dup = vec![1.25; 16];
    dup[0] = 4.0;
    let o = Options {
        neighborhood_size: 3,
        axes_mode: AxesMode::PcaSingularValues,
        ..Options::default()
    };
    for e in &edges(&dup, 2, &o).edges {
        let (u, v) = (e.u as usize, e.v as usize);
        let dist = euclidean_distance(&dup[u * 2..u * 2 + 2], &dup[v * 2..v * 2 + 2], 2);
        assert_eq!(e.filtration.to_bits(), dist.to_bits());
    }
}

#[test]
fn pair_birth_of_duplicate_points_is_zero() {
    let pts = [0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0];
    let o = Options {
        neighborhood_size: 3,
        ..Options::default()
    };
    let mut seen = false;
    for e in &edges(&pts, 2, &o).edges {
        if (e.u, e.v) == (0, 1) {
            seen = true;
            assert_eq!(e.filtration, 0.0);
        } else {
            assert!(e.filtration > 0.0);
        }
    }
    assert!(seen);
}

#[test]
fn pair_birth_is_symmetric_in_its_arguments() {
    let pts = random_cloud(&mut Rng::new(), 12, 3, 2.0);
    let fits = fit_ellipsoids(&pts, 3, &opts(6, 3.0)).unwrap();
    for i in 0..fits.len() {
        for j in i + 1..fits.len() {
            let ab = pair_birth(&fits[i], &fits[j], 1e-10, 200);
            let ba = pair_birth(&fits[j], &fits[i], 1e-10, 200);
            assert!(close(ab.radius, ba.radius, 1e-9 * (1.0 + ab.radius)));
            assert!(close(ab.mu, 1.0 - ba.mu, 1e-6));
        }
    }
}

#[test]
fn pair_birth_scales_with_the_point_cloud() {
    let pts = random_cloud(&mut Rng::new(), 14, 2, 1.0);
    let c = 7.5;
    let scaled: Vec<f64> = pts.iter().map(|x| x * c).collect();
    let o = opts(6, 2.0);
    let (a, b) = (edges(&pts, 2, &o), edges(&scaled, 2, &o));
    assert_eq!(a.edges.len(), b.edges.len());
    for (x, y) in a.edges.iter().zip(&b.edges) {
        assert_eq!((x.u, x.v), (y.u, y.v));
        assert!(close(
            y.filtration,
            c * x.filtration,
            1e-9 * c * (1.0 + x.filtration)
        ));
    }
}

// ---- Fixture oracles

#[test]
fn edges_match_the_mit_ellphi_oracle() {
    let mut total = 0;
    for c in reference_cases() {
        let o = Options {
            solver_tolerance: 1e-13,
            solver_max_iterations: 200,
            ..c.options.clone()
        };
        let got = edge_map(&edges(&c.points, c.dim, &o));
        let (mut missing, mut bad) = (0, 0);
        for e in &c.edges {
            match got.get(&(e.u, e.v)) {
                None => missing += 1,
                Some(&f) => {
                    if (f - e.filtration_c).abs() / (1.0 + e.filtration_c.abs()) > 1e-9 {
                        bad += 1;
                    }
                }
            }
        }
        total += c.edges.len();
        assert_eq!((missing, bad), (0, 0), "{}", c.name);
    }
    assert_eq!(total, 2232);
}

#[test]
fn default_solver_tolerance_holds_against_the_ellphi_oracle() {
    for c in reference_cases() {
        let got = edge_map(&edges(&c.points, c.dim, &c.options));
        let mut bad = 0;
        for e in &c.edges {
            let Some(&f) = got.get(&(e.u, e.v)) else {
                continue;
            };
            let band = c.options.solver_tolerance * (1.0 + e.filtration_c);
            let err = f - e.filtration_c;
            if err > band || err < -band {
                bad += 1;
            }
        }
        assert_eq!(bad, 0, "{}", c.name);
    }
}

#[test]
fn edges_match_the_reference_implementation_within_its_tolerance() {
    for c in reference_cases() {
        let got = edge_map(&edges(&c.points, c.dim, &c.options));
        let mut bad = 0;
        for e in &c.edges {
            let Some(&f) = got.get(&(e.u, e.v)) else {
                continue;
            };
            if (f - e.filtration_a).abs() > 2.0e-3 {
                bad += 1;
            }
        }
        assert_eq!(bad, 0, "{}", c.name);
    }
}

#[test]
fn fixture_births_pass_the_independent_k_function_verifier() {
    let (mut checked, mut bad) = (0, 0);
    for c in reference_cases() {
        let fits = fit_ellipsoids(&c.points, c.dim, &c.options).unwrap();
        for e in &c.edges {
            let r = 0.5 * e.filtration_c;
            if !(r > 0.0) {
                continue;
            }
            let p = Pencil::new(&fits[e.u as usize], &fits[e.v as usize]);
            let delta = 1e-6 * r;
            checked += 1;
            if !(p.min_k(r - delta, 400) < 0.0 && p.min_k(r + delta, 400) >= 0.0) {
                bad += 1;
            }
        }
    }
    assert!(checked > 2000);
    assert_eq!(bad, 0, "{bad} of {checked}");
}

#[test]
fn pencil_reproduces_the_dual_identity() {
    let pts = random_cloud(&mut Rng::new(), 14, 2, 2.0);
    let fits = fit_ellipsoids(&pts, 2, &opts(6, 3.0)).unwrap();
    for i in 0..fits.len() {
        for j in i + 1..fits.len() {
            let b = pair_birth(&fits[i], &fits[j], 1e-12, 200);
            let p = Pencil::new(&fits[i], &fits[j]);
            assert!(close(p.min_k(b.radius, 400), 0.0, 1e-7));
            assert!(close(p.k(b.mu, b.radius), 0.0, 1e-7));
        }
    }
}

// ---- Edge stream assembly

#[test]
fn edges_are_emitted_once_per_pair_in_ascending_order() {
    let pts = random_cloud(&mut Rng::new(), 20, 2, 2.0);
    let res = edges(&pts, 2, &opts(7, 2.0));
    let want: Vec<(u32, u32)> = (0..20)
        .flat_map(|i| (i + 1..20).map(move |j| (i, j)))
        .collect();
    let got: Vec<(u32, u32)> = res.edges.iter().map(|e| (e.u, e.v)).collect();
    assert_eq!(got, want);
}

#[test]
fn max_filtration_prunes_without_changing_surviving_births() {
    let pts = random_cloud(&mut Rng::new(), 26, 2, 2.0);
    let o = opts(7, 2.0);
    let full = edges(&pts, 2, &o);
    let capped = Options {
        max_filtration: 1.0,
        ..o
    };
    let cut = edges(&pts, 2, &capped);
    assert!(cut.edges.len() < full.edges.len());
    assert!(cut.pruned_pairs > 0);
    let want: BTreeMap<(u32, u32), f64> = full
        .edges
        .iter()
        .filter(|e| e.filtration <= 1.0)
        .map(|e| ((e.u, e.v), e.filtration))
        .collect();
    assert_eq!(cut.edges.len(), want.len());
    for e in &cut.edges {
        assert_eq!(want.get(&(e.u, e.v)), Some(&e.filtration));
    }
}

#[test]
fn pruning_bound_never_discards_a_surviving_edge() {
    let pts = random_cloud(&mut Rng::new(), 22, 3, 2.0);
    let o = opts(8, 4.0);
    let full = edges(&pts, 3, &o);
    for cap in [0.4, 0.8, 1.6, 3.2] {
        let cut = edges(
            &pts,
            3,
            &Options {
                max_filtration: cap,
                ..o.clone()
            },
        );
        let expected = full.edges.iter().filter(|e| e.filtration <= cap).count();
        assert_eq!(cut.edges.len(), expected, "cap {cap}");
        assert!(cut.pruned_pairs + cut.edges.len() <= full.edges.len());
    }
}

#[test]
fn solver_converges_on_every_fixture_pair() {
    for c in reference_cases() {
        assert_eq!(
            edges(&c.points, c.dim, &c.options).unconverged_pairs,
            0,
            "{}",
            c.name
        );
    }
}

#[test]
fn extreme_anisotropy_stays_bounded() {
    let pts = random_cloud(&mut Rng::new(), 16, 2, 2.0);
    let res = edges(&pts, 2, &opts(6, 200.0));
    assert_eq!(res.unconverged_pairs, 0);
    for e in &res.edges {
        let (u, v) = (e.u as usize, e.v as usize);
        let dist = euclidean_distance(&pts[u * 2..u * 2 + 2], &pts[v * 2..v * 2 + 2], 2);
        assert!(e.filtration.is_finite());
        assert!(e.filtration >= dist * (1.0 - 1e-9));
        assert!(e.filtration <= 200.0 * dist * (1.0 + 1e-9));
    }
}
