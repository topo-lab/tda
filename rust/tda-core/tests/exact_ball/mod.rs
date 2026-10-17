//! An exact reference for the Čech family's filtration values: the radius of
//! the smallest ball enclosing a finite point set, in any dimension, written
//! from the definition and independent of the builders' code
//! (rust-port-2026-10, report 35). Used with `tests/exact_reference/`
//! (whose `decode` and `ulps` it shares), which a test file must declare
//! first: `mod exact_reference; mod exact_ball;`.
//!
//! **Numbers.** The coordinates of a point set are integers on one grid
//! `2^e` (`e` the exponent of the lowest set bit among them), held as
//! `num_bigint::BigInt`s; every quantity below is an exact integer or a
//! fraction of two.
//!
//! **The smallest enclosing ball.** It exists, is unique, and is the
//! circumscribed ball (centre in the affine hull) of an affinely independent
//! subset of the points that it encloses; every other enclosing ball is at
//! least as large. So its squared radius is the least squared radius among
//! the circumscribed balls of the affinely independent subsets that enclose
//! every point: a brute force over all subsets (at most `dim + 1` points,
//! fewer than 2^n subsets). The circumscribed ball of `p_0, ..., p_k`: with
//! `v_i = p_i - p_0` and the Gram matrix `G_ij = v_i . v_j`, the centre is
//! `p_0 + sum_j lambda_j v_j` with `G lambda = (|v_i|^2 / 2)_i`, solved by
//! Cramer's rule (`det G > 0` exactly when the subset is independent).
//!
//! **Radii.** The radius is the square root of that rational. [`round_sqrt`]
//! gives its nearest double (ties to even, `+inf` beyond the range) by
//! comparing squares of exact midpoints; [`radius_within_contract`] decides
//! the contract of report 33 on a radius exactly: `|got - r| <= 2^-44 r`
//! (as `(1 - 2^-44)^2 q <= got^2 <= (1 + 2^-44)^2 q` for `r^2 = q`) when the
//! nearest double of `r` is in [2^-1021, 2^1023), and that nearest double
//! bit for bit otherwise.

#![allow(dead_code, clippy::needless_range_loop)]

use crate::exact_reference::decode;
use num_bigint::BigInt;
use num_traits::{One, Signed, Zero};
use std::cmp::Ordering;

/// An exact non-negative rational `num / den`, `den > 0`.
#[derive(Clone, Debug)]
pub struct Q {
    pub num: BigInt,
    pub den: BigInt,
}

impl Q {
    pub fn zero() -> Q {
        Q {
            num: BigInt::zero(),
            den: BigInt::one(),
        }
    }

    pub fn cmp(&self, o: &Q) -> Ordering {
        (&self.num * &o.den).cmp(&(&o.num * &self.den))
    }

    /// The value times `4^k` (a squared length when coordinates scale by
    /// `2^k`).
    pub fn times_4pow(&self, k: i64) -> Q {
        if k >= 0 {
            Q {
                num: &self.num << (2 * k as usize),
                den: self.den.clone(),
            }
        } else {
            Q {
                num: self.num.clone(),
                den: &self.den << (2 * (-k) as usize),
            }
        }
    }
}

/// The grid exponent of a set of coordinates: every one is an integer times
/// `2^e`.
pub fn grid_of(coords: &[f64]) -> i64 {
    coords
        .iter()
        .filter(|&&x| x != 0.0)
        .map(|&x| decode(x).1)
        .min()
        .unwrap_or(0)
}

fn to_int(x: f64, e: i64) -> BigInt {
    let (m, xe) = decode(x);
    if m == 0 {
        return BigInt::zero();
    }
    assert!(xe >= e);
    BigInt::from(m) << ((xe - e) as usize)
}

/// The determinant of a square matrix of integers (Laplace along the first
/// row; the matrices here are at most 5 x 5).
pub fn det(m: &[Vec<BigInt>]) -> BigInt {
    let n = m.len();
    match n {
        0 => BigInt::one(),
        1 => m[0][0].clone(),
        2 => &m[0][0] * &m[1][1] - &m[0][1] * &m[1][0],
        _ => {
            let mut s = BigInt::zero();
            for c in 0..n {
                if m[0][c].is_zero() {
                    continue;
                }
                let minor: Vec<Vec<BigInt>> = m[1..]
                    .iter()
                    .map(|row| {
                        row.iter()
                            .enumerate()
                            .filter(|&(j, _)| j != c)
                            .map(|(_, x)| x.clone())
                            .collect()
                    })
                    .collect();
                let t = &m[0][c] * det(&minor);
                if c % 2 == 0 {
                    s += t;
                } else {
                    s -= t;
                }
            }
            s
        }
    }
}

/// A circumscribed ball in grid units: centre `p0 + x / g`, squared radius
/// `|x|^2 / g^2`, `g > 0`.
#[derive(Clone, Debug)]
pub struct EBall {
    pub p0: Vec<BigInt>,
    pub x: Vec<BigInt>,
    pub g: BigInt,
}

impl EBall {
    pub fn r2(&self) -> Q {
        let n: BigInt = self.x.iter().map(|c| c * c).sum();
        Q {
            num: n,
            den: &self.g * &self.g,
        }
    }

    /// The sign of `|q - c|^2 - r^2`: `|g u - x|^2 - |x|^2` with `u = q - p0`.
    pub fn side(&self, q: &[BigInt]) -> Ordering {
        let mut s = BigInt::zero();
        for c in 0..q.len() {
            let u = &q[c] - &self.p0[c];
            // |g u - x|^2 - |x|^2 = g u (g u - 2 x)
            let gu = &self.g * &u;
            s += &gu * (&gu - (&self.x[c] << 1usize));
        }
        s.cmp(&BigInt::zero())
    }
}

/// The circumscribed ball of the integer points `pts` (centre in their
/// affine hull), `None` when they are affinely dependent.
pub fn circumball(pts: &[&[BigInt]]) -> Option<EBall> {
    let dim = pts[0].len();
    let k = pts.len() - 1;
    let p0 = pts[0].to_vec();
    if k == 0 {
        return Some(EBall {
            p0,
            x: vec![BigInt::zero(); dim],
            g: BigInt::one(),
        });
    }
    let v: Vec<Vec<BigInt>> = (1..=k)
        .map(|i| (0..dim).map(|c| &pts[i][c] - &p0[c]).collect())
        .collect();
    let dot = |a: &[BigInt], b: &[BigInt]| -> BigInt { a.iter().zip(b).map(|(x, y)| x * y).sum() };
    // 2 G lambda = (|v_i|^2)_i.
    let g2: Vec<Vec<BigInt>> = (0..k)
        .map(|i| (0..k).map(|j| dot(&v[i], &v[j]) << 1usize).collect())
        .collect();
    let rhs: Vec<BigInt> = (0..k).map(|i| dot(&v[i], &v[i])).collect();
    let d = det(&g2);
    if d.is_zero() {
        return None;
    }
    let mut d = d;
    let mut lam: Vec<BigInt> = (0..k)
        .map(|c| {
            let mut mc = g2.clone();
            for r in 0..k {
                mc[r][c] = rhs[r].clone();
            }
            det(&mc)
        })
        .collect();
    if d.is_negative() {
        d = -d;
        for l in &mut lam {
            *l = -l.clone();
        }
    }
    let mut x = vec![BigInt::zero(); dim];
    for i in 0..k {
        for c in 0..dim {
            x[c] += &lam[i] * &v[i][c];
        }
    }
    Some(EBall { p0, x, g: d })
}

/// The smallest enclosing ball of integer points: its squared radius (grid
/// units) and the subset (indices into `pts`, increasing) it circumscribes,
/// the first in the order of the bitmask among the subsets of that radius.
pub fn meb_int(pts: &[Vec<BigInt>]) -> (Q, Vec<usize>) {
    let n = pts.len();
    let dim = pts[0].len();
    assert!(n < 31);
    let mut best: Option<(Q, Vec<usize>)> = None;
    for mask in 1u32..(1u32 << n) {
        if mask.count_ones() as usize > dim + 1 {
            continue;
        }
        let idx: Vec<usize> = (0..n).filter(|&i| mask >> i & 1 == 1).collect();
        let sub: Vec<&[BigInt]> = idx.iter().map(|&i| pts[i].as_slice()).collect();
        let Some(b) = circumball(&sub) else { continue };
        let r2 = b.r2();
        if let Some((br, _)) = &best {
            if r2.cmp(br) != Ordering::Less {
                continue;
            }
        }
        if pts.iter().all(|q| b.side(q) != Ordering::Greater) {
            best = Some((r2, idx));
        }
    }
    best.expect("some subset's ball encloses every point")
}

/// The exact squared radius of the smallest ball enclosing `points` (flat,
/// `dim` coordinates per point), in the input's units.
pub fn meb_r2(points: &[f64], dim: usize) -> Q {
    let e = grid_of(points);
    let pts: Vec<Vec<BigInt>> = points
        .chunks_exact(dim)
        .map(|p| p.iter().map(|&x| to_int(x, e)).collect())
        .collect();
    meb_int(&pts).0.times_4pow(e)
}

/// The exact squared radius of the smallest ball enclosing the vertices `s`
/// of `points`.
pub fn simplex_r2(points: &[f64], dim: usize, s: &[u32]) -> Q {
    let sub: Vec<f64> = s
        .iter()
        .flat_map(|&v| {
            points[v as usize * dim..(v as usize + 1) * dim]
                .iter()
                .copied()
        })
        .collect();
    meb_r2(&sub, dim)
}

/// A double as an exact dyadic `m 2^e` (`m` odd or 0).
fn dyadic(x: f64) -> (BigInt, i64) {
    let (m, e) = decode(x);
    (BigInt::from(m), e)
}

/// The order of `(m 2^e)^2` against `q`.
fn cmp_square(m: &BigInt, e: i64, q: &Q) -> Ordering {
    // m^2 2^(2e) vs num / den  <=>  m^2 den 2^(2e) vs num.
    let lhs = m * m * &q.den;
    if e >= 0 {
        (lhs << (2 * e as usize)).cmp(&q.num)
    } else {
        lhs.cmp(&(&q.num << (2 * (-e) as usize)))
    }
}

/// The midpoint of two adjacent non-negative doubles `a < b` (`b` may be
/// `+inf`, standing for 2^1024) as `m 2^e`.
fn midpoint(a: f64, b: f64) -> (BigInt, i64) {
    let (ma, ea) = dyadic(a);
    let (mb, eb) = if b.is_infinite() {
        (BigInt::one(), 1024)
    } else {
        dyadic(b)
    };
    // (ma 2^ea + mb 2^eb) / 2 on the finer grid.
    let e = ea.min(eb);
    let s = (ma << ((ea - e) as usize)) + (mb << ((eb - e) as usize));
    (s, e - 1)
}

fn even(x: f64) -> bool {
    x.is_infinite() || x.to_bits() & 1 == 0
}

/// The double nearest to `sqrt(q)` (ties to even; `+inf` beyond the range).
pub fn round_sqrt(q: &Q) -> f64 {
    if q.num.is_zero() {
        return 0.0;
    }
    // A start within a few ulps: sqrt of q scaled into range, scaled back.
    let bits = q.num.bits() as i64 - q.den.bits() as i64;
    let k = bits.div_euclid(2) - 10; // q 4^-k near 2^20
    let scaled = q.times_4pow(-k);
    let approx = crate::exact_reference::round_frac(&scaled.num, &scaled.den).sqrt();
    let mut r = approx;
    let mut kk = k;
    while kk > 0 {
        let s = kk.min(500);
        r *= f64::from_bits(((1023 + s) as u64) << 52);
        kk -= s;
    }
    while kk < 0 {
        let s = (-kk).min(500);
        r *= f64::from_bits(((1023 - s) as u64) << 52);
        kk += s;
    }
    if r.is_infinite() {
        r = f64::MAX;
    }
    // Walk to the nearest: r is nearest iff q lies between the squares of
    // the midpoints to its neighbours (ties to even).
    loop {
        let up = if r == f64::MAX {
            f64::INFINITY
        } else {
            f64::from_bits(r.to_bits() + 1)
        };
        let (m, e) = midpoint(r, up);
        match cmp_square(&m, e, q) {
            Ordering::Less => {
                r = up;
                if r.is_infinite() {
                    return r;
                }
                continue;
            }
            Ordering::Equal if !even(r) => return up,
            _ => {}
        }
        if r == 0.0 {
            return r;
        }
        let down = f64::from_bits(r.to_bits() - 1);
        let (m, e) = midpoint(down, r);
        match cmp_square(&m, e, q) {
            Ordering::Greater => {
                r = down;
                continue;
            }
            Ordering::Equal if !even(r) => return down,
            _ => return r,
        }
    }
}

/// `2^-44`, the contract's relative bound.
pub const BOUND: f64 = 1.0 / 17_592_186_044_416.0;

/// Whether `got` meets the contract for the radius `sqrt(q)`.
pub fn radius_within_contract(q: &Q, got: f64) -> bool {
    let near = round_sqrt(q);
    if near == 0.0 {
        return got == 0.0;
    }
    let lo = f64::from_bits(0x0020_0000_0000_0000); // 2^-1021
    let hi = f64::from_bits(0x7FE0_0000_0000_0000); // 2^1023
    if !(lo..hi).contains(&near) {
        return got.to_bits() == near.to_bits();
    }
    if got.is_nan() || got < 0.0 || got.is_infinite() {
        return false;
    }
    // (1 - 2^-44)^2 q <= got^2 <= (1 + 2^-44)^2 q, with 1 +- 2^-44 = (2^44 +- 1) / 2^44.
    let (m, e) = dyadic(got);
    let t = BigInt::one() << 44usize;
    let lo_f = Q {
        num: &q.num * (&t - 1) * (&t - 1),
        den: &q.den * &t * &t,
    };
    let hi_f = Q {
        num: &q.num * (&t + 1) * (&t + 1),
        den: &q.den * &t * &t,
    };
    cmp_square(&m, e, &lo_f) != Ordering::Less && cmp_square(&m, e, &hi_f) != Ordering::Greater
}

/// The values the contract allows for the radius `sqrt(q)` lie at or below
/// the double `r` for some of them (`may`) or for all of them (`must`): a
/// complex cut at `r` must keep a simplex in the second case and may keep it
/// in the first.
pub fn allowed_at_or_below(q: &Q, r: f64) -> (bool, bool) {
    let near = round_sqrt(q);
    let lo = f64::from_bits(0x0020_0000_0000_0000);
    let hi = f64::from_bits(0x7FE0_0000_0000_0000);
    if near == 0.0 || !(lo..hi).contains(&near) {
        return (near <= r, near <= r);
    }
    if r.is_nan() || r < 0.0 {
        return (false, false);
    }
    if r.is_infinite() {
        return (true, true);
    }
    // sqrt(q) (1 -+ 2^-44) <= r  <=>  q (1 -+ 2^-44)^2 <= r^2.
    let (m, e) = dyadic(r);
    let t = BigInt::one() << 44usize;
    let scaled = |f: &BigInt| Q {
        num: &q.num * f * f,
        den: &q.den * &t * &t,
    };
    let may = cmp_square(&m, e, &scaled(&(&t - 1))) != Ordering::Less;
    let must = cmp_square(&m, e, &scaled(&(&t + 1))) != Ordering::Less;
    (may, must)
}

/// `|got - sqrt(q)| / sqrt(q)` as a double (approximate: for reports only).
pub fn radius_rel_err(q: &Q, got: f64) -> f64 {
    let near = round_sqrt(q);
    if near == 0.0 {
        return if got == 0.0 { 0.0 } else { f64::INFINITY };
    }
    if near.is_infinite() || !got.is_finite() {
        return if got == near { 0.0 } else { f64::INFINITY };
    }
    // Relative to the nearest double, plus its own half ulp (< 2^-53).
    ((got - near) / near).abs()
}

#[cfg(test)]
mod self_tests {}
