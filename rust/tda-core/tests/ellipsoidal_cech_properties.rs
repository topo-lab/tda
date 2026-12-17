//! Property checks of `topolab_tda::ellipsoid::cech` on xorshift inputs.
//! Recorded cases are in `ellipsoidal_cech_engine.rs` and
//! `ellipsoid_fixtures.rs`. Oracles:
//!
//! * V, the verifiers: a primal
//!   Newton search on the log-sum-exp smoothing of `max_i ||x - c_i||^2_{M_i}`
//!   (every value it evaluates is a feasibility witness, so an upper bound on
//!   MIR^2), and a coordinate search over the probability simplex on the
//!   closed form of `h(lambda)` (Lemma 2.8; every value a certified lower
//!   bound), itself checked against `min_x sum_i lambda_i ||x - c_i||^2`;
//! * P, the paper's published MIR "approximately 4.87" (Section 2.4);
//! * R, reductions: unit balls give the minimum enclosing ball (the crate's
//!   Welzl, `geometry::ball`) and the Euclidean Čech complex
//!   (`geometry::cech::cech_complex`); two members give the pair solver; the
//!   1-skeleton is the Rips-type edges bit for bit;
//! * S, structure: nerve within the flag complex, monotone on faces, MIR
//!   monotone and translation and scale equivariant.
//!
//! This file re-solves every simplex of three or more members with the
//! builder's tolerance and iteration cap and requires convergence, which
//! covers the inherited ones too.

// `!(x > 0.0)` is true for NaN.
#![allow(clippy::neg_cmp_op_on_partial_ord, clippy::needless_range_loop)]

use std::collections::{BTreeMap, BTreeSet};

use topolab_tda::ellipsoid::cech::{self, CechOptions, CechSimplices, MirCertificate, MAX_FAMILY};
use topolab_tda::ellipsoid::{
    finalize_ellipsoid, fit_ellipsoids, pair_minimal_intersection_radius, rips_edges, AxesMode,
    Ellipsoid, Options,
};
use topolab_tda::geometry::ball::min_enclosing_ball;
use topolab_tda::geometry::cech::cech_complex;

/// Test input generator.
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
    fn uniform(&mut self) -> f64 {
        0.5 * (self.next() + 1.0)
    }
}

fn random_cloud(rng: &mut Rng, n: usize, dim: usize, scale: f64) -> Vec<f64> {
    (0..n * dim).map(|_| rng.next() * scale).collect()
}

fn opts(k: i32, ratio: f64) -> Options {
    Options {
        neighborhood_size: k,
        axes_mode: AxesMode::FixedRatio,
        axes_ratio: ratio,
        ..Options::default()
    }
}

fn close(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol
}

/// `size` distinct indices in ascending order.
fn pick(rng: &mut Rng, size: usize, scale: f64) -> Vec<usize> {
    let mut set = BTreeSet::new();
    while set.len() < size {
        set.insert((rng.uniform() * scale) as usize);
    }
    set.into_iter().collect()
}

fn family<'a>(fits: &'a [Ellipsoid], idx: &[usize]) -> Vec<&'a Ellipsoid> {
    idx.iter().map(|&i| &fits[i]).collect()
}

fn mir(fam: &[&Ellipsoid], tol: f64, iters: i32) -> MirCertificate {
    cech::mir(fam, tol, iters).expect("mir")
}

fn relative_gap(c: &MirCertificate) -> f64 {
    if c.radius_upper > 0.0 {
        (c.radius_upper - c.radius_lower) / c.radius_upper
    } else {
        0.0
    }
}

// ---- small linear algebra for the verifiers ----

fn quad_form(a: &[f64], x: &[f64], dim: usize) -> f64 {
    let mut s = 0.0;
    for i in 0..dim {
        let mut row = 0.0;
        for j in 0..dim {
            row += a[i * dim + j] * x[j];
        }
        s += x[i] * row;
    }
    s
}

fn mat_vec(a: &[f64], x: &[f64], dim: usize, out: &mut [f64]) {
    for i in 0..dim {
        let mut s = 0.0;
        for j in 0..dim {
            s += a[i * dim + j] * x[j];
        }
        out[i] = s;
    }
}

fn cholesky(a: &[f64], dim: usize, l: &mut [f64]) -> bool {
    for v in l[..dim * dim].iter_mut() {
        *v = 0.0;
    }
    for i in 0..dim {
        for j in 0..=i {
            let mut s = a[i * dim + j];
            for k in 0..j {
                s -= l[i * dim + k] * l[j * dim + k];
            }
            if i == j {
                if !(s > 0.0) {
                    return false;
                }
                l[i * dim + i] = s.sqrt();
            } else {
                l[i * dim + j] = s / l[j * dim + j];
            }
        }
    }
    true
}

fn cholesky_solve(l: &[f64], b: &[f64], dim: usize, x: &mut [f64]) {
    let mut y = [0.0; 3];
    for i in 0..dim {
        let mut s = b[i];
        for k in 0..i {
            s -= l[i * dim + k] * y[k];
        }
        y[i] = s / l[i * dim + i];
    }
    for i in (0..dim).rev() {
        let mut s = y[i];
        for k in i + 1..dim {
            s -= l[k * dim + i] * x[k];
        }
        x[i] = s / l[i * dim + i];
    }
}

/// `h(lambda)` by Lemma 2.8's closed form (offsets from the first centre); -1 when the
/// weighted precision is not positive definite.
fn dual_value(fam: &[&Ellipsoid], lambda: &[f64]) -> f64 {
    let n = fam.len();
    assert!((1..=MAX_FAMILY).contains(&n));
    let dim = fam[0].dim;
    let offsets: Vec<f64> = (0..n * dim)
        .map(|k| fam[k / dim].center[k % dim] - fam[0].center[k % dim])
        .collect();
    let (mut a, mut rhs) = ([0.0; 9], [0.0; 3]);
    for i in 0..n {
        let li = lambda[i];
        if li <= 0.0 {
            continue;
        }
        let m = &fam[i].inverse_shape;
        let d = &offsets[i * dim..(i + 1) * dim];
        for k in 0..dim * dim {
            a[k] += li * m[k];
        }
        let mut md = [0.0; 3];
        mat_vec(m, d, dim, &mut md);
        for k in 0..dim {
            rhs[k] += li * md[k];
        }
    }
    let (mut chol, mut m) = ([0.0; 9], [0.0; 3]);
    if !cholesky(&a, dim, &mut chol) {
        return -1.0;
    }
    cholesky_solve(&chol, &rhs, dim, &mut m);
    let mut h = 0.0;
    for i in 0..n {
        let mut v = [0.0; 3];
        for k in 0..dim {
            v[k] = offsets[i * dim + k] - m[k];
        }
        let mut qi = quad_form(&fam[i].inverse_shape, &v, dim);
        if !(qi > 0.0) {
            qi = 0.0;
        }
        if lambda[i] > 0.0 {
            h += lambda[i] * qi;
        }
    }
    if !(h > 0.0) {
        h = 0.0;
    }
    h
}

/// Upper bound on MIR^2: Newton on the log-sum-exp smoothing, annealed.
fn brute_upper_sq(fam: &[&Ellipsoid]) -> f64 {
    let dim = fam[0].dim;
    let n = fam.len();
    let psi = |x: &[f64]| cech::family_worst_sq_norm(fam, x);
    let mut x = [0.0; 3];
    for e in fam {
        for a in 0..dim {
            x[a] += e.center[a];
        }
    }
    for a in 0..dim {
        x[a] /= n as f64;
    }
    let mut best = psi(&x);
    let scale = best.max(1e-300);
    let smooth = |at: &[f64], mu: f64, grad: &mut [f64; 3], h: &mut [f64; 9]| -> f64 {
        let mut phi = [0.0; MAX_FAMILY];
        let mut grad_i = [0.0; MAX_FAMILY * 3];
        let mut w = [0.0; MAX_FAMILY];
        let mut top = f64::NEG_INFINITY;
        for i in 0..n {
            let mut v = [0.0; 3];
            for a in 0..dim {
                v[a] = at[a] - fam[i].center[a];
            }
            phi[i] = quad_form(&fam[i].inverse_shape, &v, dim);
            mat_vec(&fam[i].inverse_shape, &v, dim, &mut grad_i[i * dim..]);
            for a in 0..dim {
                grad_i[i * dim + a] *= 2.0;
            }
            top = top.max(phi[i]);
        }
        let mut total = 0.0;
        for i in 0..n {
            w[i] = ((phi[i] - top) / mu).exp();
            total += w[i];
        }
        for wi in w[..n].iter_mut() {
            *wi /= total;
        }
        *grad = [0.0; 3];
        *h = [0.0; 9];
        for i in 0..n {
            let g = &grad_i[i * dim..(i + 1) * dim];
            for a in 0..dim {
                grad[a] += w[i] * g[a];
            }
            for a in 0..dim {
                for b in 0..dim {
                    h[a * dim + b] +=
                        w[i] * (2.0 * fam[i].inverse_shape[a * dim + b] + g[a] * g[b] / mu);
                }
            }
        }
        for a in 0..dim {
            for b in 0..dim {
                h[a * dim + b] -= grad[a] * grad[b] / mu;
            }
        }
        top + mu * total.ln()
    };
    let (mut grad, mut hess, mut l, mut step) = ([0.0; 3], [0.0; 9], [0.0; 9], [0.0; 3]);
    let mut mu = 0.25 * scale;
    while mu > 1e-15 * scale {
        for _ in 0..60 {
            let f0 = smooth(&x, mu, &mut grad, &mut hess);
            let mut gnorm = 0.0f64;
            for a in 0..dim {
                gnorm = gnorm.max(grad[a].abs());
            }
            if !(gnorm > 1e-16 * scale) {
                break;
            }
            let mut rhs = [0.0; 3];
            for a in 0..dim {
                rhs[a] = -grad[a];
            }
            if cholesky(&hess, dim, &mut l) {
                cholesky_solve(&l, &rhs, dim, &mut step);
            } else {
                step = rhs;
            }
            let mut s = 1.0;
            let mut ok = false;
            for _ in 0..60 {
                let mut trial = [0.0; 3];
                for a in 0..dim {
                    trial[a] = x[a] + s * step[a];
                }
                let (mut g2, mut h2) = ([0.0; 3], [0.0; 9]);
                let f1 = smooth(&trial, mu, &mut g2, &mut h2);
                best = best.min(psi(&trial));
                if f1 < f0 {
                    x = trial;
                    ok = true;
                    break;
                }
                s *= 0.5;
            }
            if !ok {
                break;
            }
        }
        best = best.min(psi(&x));
        mu *= 0.2;
    }
    best
}

/// Lower bound on MIR^2: coordinate search over the probability simplex on
/// `h`.
fn brute_lower_sq(fam: &[&Ellipsoid], rounds: usize) -> f64 {
    let n = fam.len();
    let mut lam = vec![1.0 / n as f64; n];
    let mut best = dual_value(fam, &lam);
    let mut step: f64 = 0.5;
    let mut round = 0;
    while round < rounds && step > 1e-14 {
        let mut improved = false;
        for i in 0..n {
            if n <= 1 {
                break;
            }
            for j in 0..n {
                if i == j {
                    continue;
                }
                let mv = step.min(lam[j]);
                if mv <= 0.0 {
                    continue;
                }
                let mut trial = lam.clone();
                trial[i] += mv;
                trial[j] -= mv;
                let val = dual_value(fam, &trial);
                if val > best {
                    best = val;
                    lam = trial;
                    improved = true;
                }
            }
        }
        if !improved {
            step *= 0.5;
        }
        round += 1;
    }
    best
}

/// `h(lambda)` from its defining minimization, by coordinate search.
fn weighted_sum_min(fam: &[&Ellipsoid], lam: &[f64]) -> f64 {
    let dim = fam[0].dim;
    let value = |x: &[f64]| {
        let mut s = 0.0;
        for (i, e) in fam.iter().enumerate() {
            let mut v = [0.0; 3];
            for a in 0..dim {
                v[a] = x[a] - e.center[a];
            }
            s += lam[i] * quad_form(&e.inverse_shape, &v, dim);
        }
        s
    };
    let mut x = [0.0; 3];
    for e in fam {
        for a in 0..dim {
            x[a] += e.center[a];
        }
    }
    for a in 0..dim {
        x[a] /= fam.len() as f64;
    }
    let mut best = value(&x);
    let mut step = 1.0;
    let mut round = 0;
    while round < 400 && step > 1e-15 {
        let mut improved = false;
        for a in 0..dim {
            for sign in [1.0, -1.0] {
                let mut trial = x;
                trial[a] += sign * step;
                let val = value(&trial);
                if val < best {
                    best = val;
                    x = trial;
                    improved = true;
                }
            }
        }
        if !improved {
            step *= 0.5;
        }
        round += 1;
    }
    best
}

/// An ellipsoid with a prescribed precision matrix `M` (2D), through the
/// crate's `finalize_ellipsoid`: frame rows the eigenvectors of `M` in
/// ascending eigenvalue order, semi-axes `1 / sqrt(eigenvalue)`.
fn ellipsoid_from_precision_2d(m: [f64; 4], center: [f64; 2]) -> Ellipsoid {
    // Eigenpairs of a symmetric 2x2, closed form.
    let (a, b, d) = (m[0], m[1], m[3]);
    let mean = 0.5 * (a + d);
    let rad = (0.25 * (a - d) * (a - d) + b * b).sqrt();
    let (lo, hi) = (mean - rad, mean + rad);
    let vec_for = |l: f64| -> [f64; 2] {
        let v = if b != 0.0 {
            [b, l - a]
        } else if (l - a).abs() <= (l - d).abs() {
            [1.0, 0.0]
        } else {
            [0.0, 1.0]
        };
        let n = (v[0] * v[0] + v[1] * v[1]).sqrt();
        [v[0] / n, v[1] / n]
    };
    let (v_lo, v_hi) = (vec_for(lo), vec_for(hi));
    let mut e = Ellipsoid {
        dim: 2,
        center: center.to_vec(),
        frame: vec![v_lo[0], v_lo[1], v_hi[0], v_hi[1]],
        semi_axes: vec![1.0 / lo.sqrt(), 1.0 / hi.sqrt()],
        ..Ellipsoid::default()
    };
    finalize_ellipsoid(&mut e).expect("finalize");
    e
}

fn simplex_map(s: &CechSimplices) -> BTreeMap<Vec<u32>, f64> {
    (0..s.values.len())
        .map(|i| {
            let (a, b) = (s.offsets[i] as usize, s.offsets[i + 1] as usize);
            (s.vertices[a..b].to_vec(), s.values[i])
        })
        .collect()
}

fn simplices(pts: &[f64], dim: usize, co: &CechOptions) -> CechSimplices {
    cech::simplices(pts, dim, co).expect("ellipsoid Čech")
}

fn cech_opts(fit: Options, max_dim: i32) -> CechOptions {
    CechOptions {
        fit,
        max_simplex_dimension: max_dim,
        ..CechOptions::default()
    }
}

// ---- MIR solver: degenerate and closed-form cases

#[test]
fn mir_of_a_single_ellipsoid_is_zero() {
    let pts = random_cloud(&mut Rng::new(), 8, 2, 2.0);
    let fits = fit_ellipsoids(&pts, 2, &opts(4, 3.0)).unwrap();
    let cert = mir(&family(&fits, &[3]), 1e-10, 128);
    assert_eq!(cert.radius_lower, 0.0);
    assert_eq!(cert.radius_upper, 0.0);
    assert!(cert.converged);
    assert_eq!(cert.witness[0], fits[3].center[0]);
    assert_eq!(cert.witness[1], fits[3].center[1]);
}

#[test]
fn mir_of_coincident_centres_is_zero() {
    let pts = [1.5, -0.5, 1.5, -0.5, 1.5, -0.5, 4.0, 4.0];
    let fits = fit_ellipsoids(&pts, 2, &opts(3, 2.0)).unwrap();
    let cert = mir(&family(&fits, &[0, 1, 2]), 1e-10, 128);
    assert_eq!(cert.radius_lower, 0.0);
    assert_eq!(cert.radius_upper, 0.0);
    assert!(cert.converged);
    assert!(mir(&family(&fits, &[0, 1, 2, 3]), 1e-10, 128).radius_lower > 0.0);
}

#[test]
fn mir_reproduces_the_published_counterexample() {
    let a = [
        [36.0, 28.0, 28.0, 36.0],
        [64.0, 0.0, 0.0, 16.0],
        [16.0, 0.0, 0.0, 64.0],
    ];
    let c = [[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]];
    let es: Vec<Ellipsoid> = (0..3)
        .map(|i| ellipsoid_from_precision_2d(a[i], c[i]))
        .collect();
    for i in 0..3 {
        for k in 0..4 {
            assert!(
                close(es[i].inverse_shape[k], a[i][k], 1e-12),
                "member {i} entry {k}"
            );
        }
    }
    let fam: Vec<&Ellipsoid> = es.iter().collect();
    let cert = mir(&fam, 1e-12, 256);
    assert!(cert.converged);
    assert!(
        close(cert.radius_lower, 4.87, 5e-3),
        "{}",
        cert.radius_lower
    );
    assert!(close(cert.radius_upper, 4.87, 5e-3));
    let up = brute_upper_sq(&fam).sqrt();
    let lo = brute_lower_sq(&fam, 200).sqrt();
    assert!(lo <= cert.radius_upper * (1.0 + 1e-9));
    assert!(up >= cert.radius_lower * (1.0 - 1e-9));
    assert!(
        close(cert.radius_lower, lo, 1e-6),
        "{} vs {lo}",
        cert.radius_lower
    );
    assert!(
        close(cert.radius_upper, up, 1e-6),
        "{} vs {up}",
        cert.radius_upper
    );
}

#[test]
fn mir_of_equal_unit_balls_is_the_minimum_enclosing_ball_radius() {
    let mut rng = Rng::new();
    let mut worst = 0.0f64;
    for dim in [2usize, 3] {
        let pts = random_cloud(&mut rng, 24, dim, 3.0);
        let fits = fit_ellipsoids(&pts, dim, &opts(6, 1.0)).unwrap();
        assert!(fits.iter().all(|e| e.is_ball));
        for trial in 0..60 {
            let idx = pick(&mut rng, 2 + trial % 4, 23.999);
            let cert = mir(&family(&fits, &idx), 1e-13, 256);
            let coords: Vec<f64> = idx
                .iter()
                .flat_map(|&i| pts[i * dim..(i + 1) * dim].iter().copied())
                .collect();
            let mut center = vec![0.0; dim];
            let r2 = min_enclosing_ball(&coords, dim, &mut center);
            let meb = r2.max(0.0).sqrt();
            assert!(cert.radius_lower <= meb * (1.0 + 1e-9) + 1e-12);
            assert!(cert.radius_upper >= meb * (1.0 - 1e-9) - 1e-12);
            worst = worst.max((cert.radius_lower - meb).abs() / meb.max(1e-300));
        }
    }
    assert!(worst < 1e-9, "{worst:e}");
}

#[test]
fn mir_of_two_ellipsoids_equals_the_pairwise_touch_radius() {
    let mut rng = Rng::new();
    let mut worst = 0.0f64;
    for dim in [2usize, 3] {
        for q in [1.0, 2.0, 5.0] {
            let pts = random_cloud(&mut rng, 20, dim, 2.5);
            let fits = fit_ellipsoids(&pts, dim, &opts(7, q)).unwrap();
            for i in 0..fits.len() {
                for j in i + 1..fits.len() {
                    let pair =
                        pair_minimal_intersection_radius(&fits[i], &fits[j], 1e-13, 256).unwrap();
                    let m = mir(&[&fits[i], &fits[j]], 1e-13, 256);
                    assert!(m.radius_lower <= pair.radius_upper * (1.0 + 1e-9) + 1e-14);
                    assert!(pair.radius_lower <= m.radius_upper * (1.0 + 1e-9) + 1e-14);
                    worst =
                        worst.max((m.radius_lower - pair.radius).abs() / pair.radius.max(1e-300));
                }
            }
        }
    }
    assert!(worst < 1e-8, "{worst:e}");
}

// ---- MIR solver: the certificate itself

#[test]
fn mir_certificate_is_two_sided_and_verifiable() {
    let mut rng = Rng::new();
    let (mut checked, mut worst_gap) = (0, 0.0f64);
    for dim in [2usize, 3] {
        for q in [1.5, 3.0] {
            let pts = random_cloud(&mut rng, 22, dim, 2.0);
            let fits = fit_ellipsoids(&pts, dim, &opts(8, q)).unwrap();
            for trial in 0..120 {
                let idx = pick(&mut rng, 2 + trial % 5, 21.999);
                let fam = family(&fits, &idx);
                let cert = mir(&fam, 1e-10, 128);
                checked += 1;
                assert!(cert.radius_lower <= cert.radius_upper);
                assert!(cert.converged);
                worst_gap = worst_gap.max(relative_gap(&cert));
                let at_witness = cech::family_worst_sq_norm(&fam, &cert.witness);
                let upper2 = cert.radius_upper * cert.radius_upper;
                assert!(at_witness <= upper2 * (1.0 + 1e-12) + 1e-300);
                let h = dual_value(&fam, &cert.weights[..fam.len()]);
                assert!(h >= 0.0);
                assert!(close(
                    h,
                    cert.radius_lower * cert.radius_lower,
                    1e-12 * (1.0 + h)
                ));
                let below = cert.radius_lower * (1.0 - 1e-6);
                assert!(h - below * below > 0.0);
            }
        }
    }
    assert_eq!(checked, 480);
    assert!(worst_gap <= 1e-10, "{worst_gap:e}");
}

#[test]
fn mir_tolerance_has_headroom_below_its_default() {
    let mut rng = Rng::new();
    for tol in [1e-10, 1e-12, 1e-14] {
        let (mut unconverged, mut worst) = (0, 0.0f64);
        for dim in [2usize, 3] {
            for q in [1.5, 3.0] {
                let pts = random_cloud(&mut rng, 22, dim, 2.0);
                let fits = fit_ellipsoids(&pts, dim, &opts(8, q)).unwrap();
                for trial in 0..60 {
                    let idx = pick(&mut rng, 2 + trial % 5, 21.999);
                    let cert = mir(&family(&fits, &idx), tol, 256);
                    if !cert.converged {
                        unconverged += 1;
                    }
                    worst = worst.max(relative_gap(&cert));
                    assert!(cert.radius_lower <= cert.radius_upper);
                }
            }
        }
        assert_eq!(unconverged, 0, "tolerance {tol:e}");
        assert!(worst <= tol, "tolerance {tol:e}: {worst:e}");
    }
}

#[test]
fn mir_agrees_with_independent_derivative_free_search() {
    let mut rng = Rng::new();
    let mut worst = 0.0f64;
    for dim in [2usize, 3] {
        let pts = random_cloud(&mut rng, 14, dim, 2.0);
        let o = Options {
            neighborhood_size: 6,
            axes_mode: AxesMode::PcaSingularValues,
            ..Options::default()
        };
        let fits = fit_ellipsoids(&pts, dim, &o).unwrap();
        for trial in 0..24 {
            let idx = pick(&mut rng, 3 + trial % 3, 13.999);
            let fam = family(&fits, &idx);
            let cert = mir(&fam, 1e-12, 256);
            let up = brute_upper_sq(&fam).sqrt();
            let lo = brute_lower_sq(&fam, 200).sqrt();
            assert!(lo <= cert.radius_upper * (1.0 + 1e-8));
            assert!(up >= cert.radius_lower * (1.0 - 1e-8));
            let scale = cert.radius_upper.max(1e-300);
            worst = worst.max((up - cert.radius_upper).abs() / scale);
            worst = worst.max((lo - cert.radius_lower).abs() / scale);
            let lam = &cert.weights[..fam.len()];
            let closed = dual_value(&fam, lam);
            let direct = weighted_sum_min(&fam, lam);
            assert!(
                close(closed, direct, 1e-7 * (1.0 + closed.abs())),
                "{closed} vs {direct}"
            );
        }
    }
    assert!(worst < 1e-6, "{worst:e}");
}

#[test]
fn mir_is_monotone_translation_and_scale_equivariant() {
    let mut rng = Rng::new();
    let dim = 2;
    let pts = random_cloud(&mut rng, 16, dim, 1.0);
    let c = 6.25;
    let (mut shifted, mut scaled) = (Vec::new(), Vec::new());
    for i in 0..16 {
        shifted.push(pts[2 * i] + 100.0);
        shifted.push(pts[2 * i + 1] - 250.0);
        scaled.push(pts[2 * i] * c);
        scaled.push(pts[2 * i + 1] * c);
    }
    let o = opts(6, 2.5);
    let base = fit_ellipsoids(&pts, dim, &o).unwrap();
    let mv = fit_ellipsoids(&shifted, dim, &o).unwrap();
    let grow = fit_ellipsoids(&scaled, dim, &o).unwrap();
    for trial in 0..40 {
        let idx = pick(&mut rng, 3 + trial % 2, 15.999);
        let a = mir(&family(&base, &idx), 1e-12, 256);
        let b = mir(&family(&mv, &idx), 1e-12, 256);
        let s = mir(&family(&grow, &idx), 1e-12, 256);
        assert!(close(
            b.radius_lower,
            a.radius_lower,
            1e-9 * (1.0 + a.radius_lower)
        ));
        assert!(close(
            s.radius_lower,
            c * a.radius_lower,
            1e-9 * c * (1.0 + a.radius_lower)
        ));
        if let Some(extra) = (0..16).find(|e| !idx.contains(e)) {
            let mut bigger = idx.clone();
            bigger.push(extra);
            let big = mir(&family(&base, &bigger), 1e-12, 256);
            assert!(big.radius_upper >= a.radius_lower * (1.0 - 1e-9));
        }
    }
}

#[test]
fn mir_rejects_malformed_families() {
    let mut rng = Rng::new();
    let pts2 = random_cloud(&mut rng, 6, 2, 1.0);
    let pts3 = random_cloud(&mut rng, 6, 3, 1.0);
    let o = Options {
        neighborhood_size: 4,
        ..Options::default()
    };
    let f2 = fit_ellipsoids(&pts2, 2, &o).unwrap();
    let f3 = fit_ellipsoids(&pts3, 3, &o).unwrap();
    assert!(cech::mir(&[&f2[0], &f3[0]], 1e-10, 128).is_err());
    assert!(cech::mir(&[], 1e-10, 128).is_err());
    assert!(cech::mir(&[&f2[0]], 0.0, 128).is_err());
    assert!(cech::mir(&[&f2[0]], 1e-9, 0).is_err());
}

// ---- The complex

#[test]
fn cech_radii_doubled_are_bit_identical_to_the_rips_type_edges() {
    let mut rng = Rng::new();
    for dim in [2usize, 3] {
        for q in [1.0, 2.0, 4.0] {
            let pts = random_cloud(&mut rng, 26, dim, 2.0);
            let o = opts(8, q);
            let flag = rips_edges(&pts, dim, &o).unwrap();
            let nerve = simplices(&pts, dim, &cech_opts(o.clone(), 2));
            let want: BTreeMap<Vec<u32>, u64> = flag
                .edges
                .iter()
                .map(|e| (vec![e.u, e.v], e.filtration.to_bits()))
                .collect();
            let got: BTreeMap<Vec<u32>, u64> = simplex_map(&nerve)
                .into_iter()
                .filter(|(k, _)| k.len() == 2)
                .map(|(k, v)| (k, (2. * v).to_bits()))
                .collect();
            assert_eq!(got, want, "dim={dim} q={q}");
            // The Rust builder takes its ellipsoids from rips_edges itself;
            // the fit is the same function in both.
            assert_eq!(flag.ellipsoids, fit_ellipsoids(&pts, dim, &o).unwrap());
        }
    }
}

#[test]
fn cech_nerve_is_a_subcomplex_of_the_flag_complex() {
    let mut rng = Rng::new();
    let (mut total_flag, mut total_nerve, mut missing_total) = (0, 0, 0);
    let mut worst_ratio = 1.0f64;
    for dim in [2usize, 3] {
        for q in [2.0, 4.0] {
            let pts = random_cloud(&mut rng, 22, dim, 2.0);
            let o = Options {
                max_filtration: 1.6,
                ..opts(8, q)
            };
            let co = cech_opts(
                Options {
                    max_filtration: o.max_filtration / 2.,
                    ..o.clone()
                },
                3,
            );
            let nerve = simplices(&pts, dim, &co);
            // The flag complex over the same edges, expanded by hand.
            let flag_edges = rips_edges(&pts, dim, &o).unwrap();
            let mut nbr: Vec<Vec<u32>> = vec![Vec::new(); pts.len() / dim];
            let mut edge_value: BTreeMap<(u32, u32), f64> = BTreeMap::new();
            for e in &flag_edges.edges {
                nbr[e.u as usize].push(e.v);
                edge_value.insert((e.u, e.v), e.filtration);
            }
            let mut flag: BTreeMap<Vec<u32>, f64> = BTreeMap::new();
            let mut level: Vec<Vec<u32>> = Vec::new();
            for (&(u, v), &f) in &edge_value {
                level.push(vec![u, v]);
                flag.insert(vec![u, v], f);
            }
            for _ in 2..=co.max_simplex_dimension {
                if level.is_empty() {
                    break;
                }
                let mut next = Vec::new();
                for s in &level {
                    let mut cand = nbr[*s.last().unwrap() as usize].clone();
                    for vi in 0..s.len() - 1 {
                        let list = &nbr[s[vi] as usize];
                        cand.retain(|x| list.contains(x));
                    }
                    for v in cand {
                        let mut child = s.clone();
                        child.push(v);
                        let mut value = flag[s];
                        for &u in s {
                            value = value.max(edge_value[&(u.min(v), u.max(v))]);
                        }
                        flag.insert(child.clone(), value);
                        next.push(child);
                    }
                }
                level = next;
            }
            for (verts, value) in simplex_map(&nerve) {
                if verts.len() < 2 {
                    continue;
                }
                total_nerve += 1;
                let f = flag.get(&verts).copied();
                assert!(
                    f.is_some(),
                    "nerve simplex {verts:?} not in the flag complex"
                );
                let f = f.unwrap();
                assert!(2. * value >= f * (1.0 - 1e-9));
                if f > 0.0 {
                    worst_ratio = worst_ratio.max(2. * value / f);
                }
            }
            let have = simplex_map(&nerve);
            for (k, &v) in &flag {
                if v <= o.max_filtration {
                    total_flag += 1;
                    if !have.contains_key(k) {
                        missing_total += 1;
                    }
                }
            }
        }
    }
    assert!(total_nerve < total_flag);
    assert!(missing_total > 0);
    assert!(worst_ratio > 1.0);
}

#[test]
fn cech_filtration_is_monotone_on_faces() {
    let mut rng = Rng::new();
    for dim in [2usize, 3] {
        let pts = random_cloud(&mut rng, 20, dim, 2.0);
        let o = Options {
            max_filtration: 1.8,
            ..opts(7, 3.0)
        };
        let have = simplex_map(&simplices(&pts, dim, &cech_opts(o, 3)));
        for (s, &value) in &have {
            if s.len() < 2 {
                continue;
            }
            for drop in 0..s.len() {
                let face: Vec<u32> = s
                    .iter()
                    .enumerate()
                    .filter(|&(i, _)| i != drop)
                    .map(|(_, &v)| v)
                    .collect();
                let f = have.get(&face);
                assert!(f.is_some(), "face {face:?} of {s:?} missing");
                assert!(*f.unwrap() <= value);
            }
        }
    }
}

#[test]
fn cech_isotropic_limit_matches_the_meb_cech_complex() {
    let mut rng = Rng::new();
    let mut worst = 0.0f64;
    for dim in [2usize, 3] {
        let pts = random_cloud(&mut rng, 24, dim, 2.0);
        let max_radius = 0.85;
        let o = Options {
            max_filtration: max_radius,
            ..opts(6, 1.0)
        };
        let co = CechOptions {
            mir_tolerance: 1e-13,
            ..cech_opts(o, 3)
        };
        let got = simplex_map(&simplices(&pts, dim, &co));
        let meb = cech_complex(&pts, dim, max_radius, 3, usize::MAX).unwrap();
        let mut want: BTreeMap<Vec<u32>, f64> = BTreeMap::new();
        for level in &meb.levels {
            for i in 0..level.len() {
                want.insert(
                    level.vertices[i * level.width..(i + 1) * level.width].to_vec(),
                    level.values[i],
                );
            }
        }
        assert_eq!(got.len(), want.len(), "dim {dim}");
        for (k, &v) in &want {
            let mine = *got
                .get(k)
                .unwrap_or_else(|| panic!("dim {dim}: {k:?} missing"));
            worst = worst.max((mine - v).abs() / v.max(1e-300));
        }
    }
    assert!(worst < 1e-9, "{worst:e}");
}

#[test]
fn cech_verifier_sweeps_a_whole_complex() {
    let mut rng = Rng::new();
    let dim = 2;
    let pts = random_cloud(&mut rng, 18, dim, 2.0);
    let o = Options {
        max_filtration: 1.7,
        ..opts(7, 2.5)
    };
    let co = cech_opts(o.clone(), 3);
    let res = simplices(&pts, dim, &co);
    let fits = fit_ellipsoids(&pts, dim, &o).unwrap();
    let (mut checked, mut feasible_fail, mut infeasible_fail, mut unconverged) = (0, 0, 0, 0);
    for (verts, value) in simplex_map(&res) {
        if verts.len() < 2 {
            continue;
        }
        let idx: Vec<usize> = verts.iter().map(|&v| v as usize).collect();
        let fam = family(&fits, &idx);
        let r = value;
        checked += 1;
        let up = brute_upper_sq(&fam).sqrt();
        if !(up <= r * (1.0 + 1e-6)) {
            feasible_fail += 1;
        }
        let h = brute_lower_sq(&fam, 200);
        let below = r * (1.0 - 1e-6);
        if !(h - below * below > 0.0) {
            infeasible_fail += 1;
        }
        if fam.len() >= 3 && !mir(&fam, co.mir_tolerance, co.mir_max_iterations).converged {
            unconverged += 1;
        }
    }
    assert!(checked > 40, "{checked}");
    assert_eq!((feasible_fail, infeasible_fail, unconverged), (0, 0, 0));
}

#[test]
fn cech_respects_the_filtration_cutoff() {
    let mut rng = Rng::new();
    let pts = random_cloud(&mut rng, 20, 2, 2.0);
    let o = opts(7, 2.0);
    let uncapped = simplices(&pts, 2, &cech_opts(o.clone(), 2));
    let cap = 1.4;
    let capped = simplices(
        &pts,
        2,
        &cech_opts(
            Options {
                max_filtration: cap,
                ..o
            },
            2,
        ),
    );
    let have = simplex_map(&capped);
    assert!(capped.values.iter().all(|&v| v <= cap));
    let mut expected = 0;
    for (k, &v) in &simplex_map(&uncapped) {
        if v <= cap {
            expected += 1;
            let got = have.get(k);
            assert!(got.is_some(), "{k:?}");
            assert!(close(*got.unwrap(), v, 1e-12 * (1.0 + v)));
        }
    }
    assert_eq!(have.len(), expected);
    assert!(capped.values.len() < uncapped.values.len());
}

#[test]
fn cech_handles_duplicate_points_and_dimension_zero() {
    let pts = [0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 0.6, 0.6];
    let o = opts(3, 2.0);
    let res = simplices(&pts, 2, &cech_opts(o.clone(), 2));
    let have = simplex_map(&res);
    assert_eq!(have.get(&vec![0, 1]), Some(&0.0));
    assert!(res.values.iter().all(|v| v.is_finite()));
    let vertices_only = simplices(&pts, 2, &cech_opts(o, 0));
    assert_eq!(vertices_only.values.len(), 5);
    for i in 0..5 {
        assert_eq!(vertices_only.offsets[i + 1] - vertices_only.offsets[i], 1);
        assert_eq!(vertices_only.values[i], 0.0);
    }
}

#[test]
fn cech_rejects_bad_options_and_honours_the_budget() {
    let mut rng = Rng::new();
    let pts = random_cloud(&mut rng, 14, 2, 2.0);
    let base = cech_opts(
        Options {
            neighborhood_size: 6,
            ..Options::default()
        },
        2,
    );
    let refused = |co: CechOptions, p: &[f64], dim: usize| cech::simplices(p, dim, &co).is_err();
    assert!(refused(
        CechOptions {
            max_simplex_dimension: -1,
            ..base.clone()
        },
        &pts,
        2
    ));
    assert!(refused(
        CechOptions {
            max_simplex_dimension: MAX_FAMILY as i32,
            ..base.clone()
        },
        &pts,
        2
    ));
    assert!(refused(
        CechOptions {
            mir_tolerance: 0.0,
            ..base.clone()
        },
        &pts,
        2
    ));
    assert!(refused(
        CechOptions {
            mir_max_iterations: 0,
            ..base.clone()
        },
        &pts,
        2
    ));
    assert!(refused(
        CechOptions {
            max_simplices: 20,
            ..base.clone()
        },
        &pts,
        2
    ));
    let pts4 = random_cloud(&mut rng, 10, 4, 2.0);
    assert!(refused(
        CechOptions {
            max_simplices: 100_000,
            ..base
        },
        &pts4,
        4
    ));
}

#[test]
fn cech_is_reproducible() {
    let pts = random_cloud(&mut Rng::new(), 24, 3, 2.0);
    let o = Options {
        max_filtration: 1.5,
        ..opts(8, 2.0)
    };
    let co = cech_opts(o, 3);
    let (a, b) = (simplices(&pts, 3, &co), simplices(&pts, 3, &co));
    assert_eq!(a.vertices, b.vertices);
    assert_eq!(a.offsets, b.offsets);
    let bits = |s: &CechSimplices| s.values.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
    assert_eq!(bits(&a), bits(&b));
}

#[test]
fn cech_values_and_inclusive_cutoff_are_radii() {
    // Four isotropic sites, diameter four. The edge [0,1] enters at r=1/2.
    let points = [0., 0., 1., 0., 2., 0., 4., 0.];
    for limit in [f64::INFINITY, 2., 0.5, 0.5_f64.next_down()] {
        let co = cech_opts(
            Options {
                max_filtration: limit,
                ..opts(3, 1.)
            },
            2,
        );
        let got = simplex_map(&cech::simplices(&points, 2, &co).unwrap());
        let mut high = cech::complex(&points, 2, 3, 1., 2, limit).unwrap();
        high.prepare(true, false).unwrap();
        let want: BTreeMap<Vec<u32>, f64> = high
            .offsets()
            .windows(2)
            .zip(high.values())
            .map(|(span, &v)| {
                let ids = high.vertices()[span[0] as usize..span[1] as usize]
                    .iter()
                    .map(|&x| x as u32)
                    .collect();
                (ids, v)
            })
            .collect();
        assert_eq!(got, want);
        assert_eq!(got.contains_key(&vec![0, 1]), limit >= 0.5);
        if limit >= 2. {
            assert_eq!(got.values().copied().fold(0., f64::max), 2.);
            assert_eq!(want.values().copied().fold(0., f64::max), 2.);
        }
    }
}
