//! Exact 2D predicates for the planar regular triangulation: `orient2d` and
//! the lifted power test `side3h` with a consistent Simulation of Simplicity.
//!
//! * `orient2d(p0, p1, p2)` is the sign of det[p1 - p0; p2 - p0] (Geogram's
//!   `orient_2d`).
//! * `side3h(p0..p3, h0..h3)` is the expression of Geogram's
//!   `side3h_2d_exact_SOS`: with a_i = p_i - p0 and a_i3 = h0 - h_i
//!   (i = 1..3), Delta_k the 2x2 determinants of the a_i omitting row k, and
//!   r = Delta1 a13 - Delta2 a23 + Delta3 a33 (the 3x3 determinant of the
//!   lifted rows), the result is sign(Delta3) sign(r). It is positive when p3
//!   has negative power distance to the circle orthogonal to p0, p1, p2: p3
//!   is in conflict with the triangle (Geogram's `triangle_is_conflict` reads
//!   it that way).
//!
//! # The tie rule, and why it is not Geogram's
//!
//! When r = 0 exactly, the sign is that of r on perturbed heights. The
//! height of the site of priority rank k (its index, or its Morton rank)
//! becomes h - eps^(k+1) for one infinitesimal eps > 0, the rule of the 3D
//! predicate (`predicates.rs`): every weight grows by eps^(k+1), the
//! smallest index the most.
//!
//! *Consistency.* r is affine in each height and the Delta_k do not depend on
//! the heights, so r(eps) = r - sum_k (dr/dh_k) eps^(k+1) exactly, with
//! dr/dh0 = Delta1 - Delta2 + Delta3, dr/dh1 = -Delta1, dr/dh2 = Delta2,
//! dr/dh3 = -Delta3. For r = 0 and eps small enough the sign of r(eps) is the
//! sign of the coefficient of the smallest power of eps that is nonzero, that
//! is of -dr/dh_k for the first k in priority order with dr/dh_k != 0. The
//! cascade below returns exactly that, times sign(Delta3):
//!
//! | site | -dr/dh_k | returned |
//! |---|---|---|
//! | p0 | Delta2 - Delta1 - Delta3 | sign(Delta3) sign(Delta2 - Delta1 - Delta3) |
//! | p1 | Delta1 | sign(Delta3) sign(Delta1) |
//! | p2 | -Delta2 | -sign(Delta3) sign(Delta2) |
//! | p3 | Delta3 | +1 |
//!
//! Delta3 != 0 for a triangle of the triangulation, so the cascade always
//! decides. Every call is therefore the exact sign of one predicate on one
//! fixed perturbed input (the same heights h_i - eps^(rank_i + 1) in every
//! call, whichever triangle and site are tested), with eps below every
//! call's threshold: there are finitely many calls. So the incremental
//! construction computes the regular triangulation of that perturbed input,
//! in which no four lifted sites are coplanar over a non-flat triangle, and
//! that triangulation does not depend on the insertion order.
//!
//! *Geogram's 2D rule* (`side3h_2d_exact_SOS`, unchanged in upstream Geogram
//! on 2026-10-15) returns sign(Delta3) sign(Delta1) for p1 and
//! -sign(Delta3) sign(Delta2) for p2, as above, but -1 for p3 and
//! sign(Delta3) sign(Delta2 - Delta1 + Delta3) for p0. The p3 term is the
//! perturbation with the opposite sign (heights raised, not lowered) and the
//! p0 term is neither, so no single perturbation answers all its calls; its
//! output on cocircular input followed its insertion order (research report
//! 01, §1.3.2; `tests2.rs` reproduces it with Geogram's rule plugged into
//! this triangulation). The 3D rule is consistent, and this 2D rule is its
//! 2D analogue.

use super::expansion::fixed::{diff, mul2, negate, sign, sum};

/// Unit roundoff of a double, 2^-53.
const U: f64 = 1.1102230246251565e-16;

/// Shewchuk's orient2d stage-A bound, (3 + 16 u) u.
const O2D_ERRBOUND: f64 = (3.0 + 16.0 * U) * U;

/// Bound for the lifted determinant r: 16 u times its permanent. The
/// longest rounding path to r has 8 operations (difference, product, minor
/// subtraction, the difference h0 - h_i, its product, two additions), so the
/// error is at most gamma_8 * P with P the permanent of the exact entries;
/// the computed permanent underestimates P by at most a factor
/// (1 - gamma_8), and 16 u covers both with margin.
const SIDE3H_ERRBOUND: f64 = 16.0 * U;

/// Below this permanent a relative bound may be broken by underflow.
const TINY: f64 = 1e-200;

/// Which tie rule the exact side3h applies. Only the tests use Geogram's.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum TieRule {
    /// The consistent perturbation of the module documentation.
    Consistent,
    /// Geogram's `side3h_2d_exact_SOS`, for the tests that show its
    /// inconsistency.
    #[cfg(test)]
    Geogram,
}

#[inline]
fn sgn(x: f64) -> i32 {
    if x > 0.0 {
        1
    } else if x < 0.0 {
        -1
    } else {
        0
    }
}

#[derive(Clone, Copy)]
struct E2 {
    c: [f64; 2],
    n: usize,
}

impl E2 {
    #[inline]
    fn diff(a: f64, b: f64) -> Self {
        let mut c = [0.0; 2];
        let n = diff(a, b, &mut c);
        E2 { c, n }
    }
    #[inline]
    fn s(&self) -> &[f64] {
        &self.c[..self.n]
    }
}

/// m = x1 * y2 - x2 * y1 for two-component entries; `out` holds 16.
fn minor(x1: &E2, y2: &E2, x2: &E2, y1: &E2, out: &mut [f64; 16]) -> usize {
    let mut p = [0.0; 8];
    let mut q = [0.0; 8];
    let mut tmp = [0.0; 8];
    let np = mul2(x1.s(), y2.s(), &mut p, &mut tmp);
    let nq = mul2(x2.s(), y1.s(), &mut q, &mut tmp);
    negate(&mut q[..nq]);
    sum(&p[..np], &q[..nq], out)
}

/// Sign of det[p1 - p0; p2 - p0], exact.
#[inline]
pub fn orient2d(p0: &[f64; 2], p1: &[f64; 2], p2: &[f64; 2]) -> i32 {
    let a11 = p1[0] - p0[0];
    let a12 = p1[1] - p0[1];
    let a21 = p2[0] - p0[0];
    let a22 = p2[1] - p0[1];
    let x = a11 * a22;
    let y = a12 * a21;
    let det = x - y;
    let perm = x.abs() + y.abs();
    let bound = O2D_ERRBOUND * perm;
    if perm > TINY && perm.is_finite() && (det > bound || -det > bound) {
        return sgn(det);
    }
    orient2d_exact(p0, p1, p2)
}

/// Sign of det[p1 - p0; p2 - p0] in exact arithmetic.
pub fn orient2d_exact(p0: &[f64; 2], p1: &[f64; 2], p2: &[f64; 2]) -> i32 {
    let mut m = [0.0; 16];
    let n = minor(
        &E2::diff(p1[0], p0[0]),
        &E2::diff(p2[1], p0[1]),
        &E2::diff(p2[0], p0[0]),
        &E2::diff(p1[1], p0[1]),
        &mut m,
    );
    sign(&m[..n])
}

/// Plain double orientation, for the inexact first stage of point location
/// only.
#[inline]
pub(crate) fn orient2d_inexact(p0: &[f64; 2], p1: &[f64; 2], p2: &[f64; 2]) -> i32 {
    sgn((p1[0] - p0[0]) * (p2[1] - p0[1]) - (p1[1] - p0[1]) * (p2[0] - p0[0]))
}

/// Filter for side3h. Returns `Some(sign)` when certified.
#[inline]
fn side3h_filter(p: [&[f64; 2]; 4], h: [f64; 4]) -> Option<i32> {
    let p0 = p[0];
    let mut a = [[0.0f64; 3]; 3];
    for i in 0..3 {
        a[i][0] = p[i + 1][0] - p0[0];
        a[i][1] = p[i + 1][1] - p0[1];
        a[i][2] = h[0] - h[i + 1];
    }
    let m = |r: usize, s: usize| {
        let x = a[r][0] * a[s][1];
        let y = a[r][1] * a[s][0];
        (x - y, x.abs() + y.abs())
    };
    // Delta1 = det[a2; a3], Delta2 = det[a1; a3], Delta3 = det[a1; a2].
    let (d1, p1) = m(1, 2);
    let (d2, p2) = m(0, 2);
    let (d3, p3) = m(0, 1);
    let r = d1 * a[0][2] - d2 * a[1][2] + d3 * a[2][2];
    let pr = p1 * a[0][2].abs() + p2 * a[1][2].abs() + p3 * a[2][2].abs();
    if !(pr.is_finite() && p3.is_finite()) || p3 <= TINY || pr <= TINY {
        return None;
    }
    let b3 = O2D_ERRBOUND * p3;
    let br = SIDE3H_ERRBOUND * pr;
    if (d3 > b3 || -d3 > b3) && (r > br || -r > br) {
        return Some(sgn(d3) * sgn(r));
    }
    None
}

/// Exact side3h with the tie rule `rule`; `idx` are the priorities of
/// p0..p3 (a smaller index is perturbed more).
pub(crate) fn side3h_exact(p: [&[f64; 2]; 4], h: [f64; 4], idx: [u32; 4], rule: TieRule) -> i32 {
    let row = |q: &[f64; 2]| [E2::diff(q[0], p[0][0]), E2::diff(q[1], p[0][1])];
    let a1 = row(p[1]);
    let a2 = row(p[2]);
    let a3 = row(p[3]);
    let hd = [
        E2::diff(h[0], h[1]),
        E2::diff(h[0], h[2]),
        E2::diff(h[0], h[3]),
    ];
    let mut d = [[0.0; 16]; 3];
    let mut dn = [0usize; 3];
    dn[0] = minor(&a2[0], &a3[1], &a3[0], &a2[1], &mut d[0]);
    dn[1] = minor(&a1[0], &a3[1], &a3[0], &a1[1], &mut d[1]);
    dn[2] = minor(&a1[0], &a2[1], &a2[0], &a1[1], &mut d[2]);
    let s3 = sign(&d[2][..dn[2]]);
    // No flat triangle was found on the coordinates this module
    // triangulates (see delaunay2.rs), so this is a guard: answer "no
    // conflict" rather than abort if one is ever tested.
    if s3 == 0 {
        return -1;
    }
    // r = D1 a13 - D2 a23 + D3 a33
    let mut u = [[0.0; 64]; 3];
    let mut un = [0usize; 3];
    let mut tmp = [0.0; 64];
    for k in 0..3 {
        un[k] = mul2(&d[k][..dn[k]], hd[k].s(), &mut u[k], &mut tmp);
    }
    negate(&mut u[1][..un[1]]);
    let mut s12 = [0.0; 128];
    let n12 = sum(&u[0][..un[0]], &u[1][..un[1]], &mut s12);
    let mut r = [0.0; 192];
    let nr = sum(&s12[..n12], &u[2][..un[2]], &mut r);
    let rs = sign(&r[..nr]);
    if rs != 0 {
        return s3 * rs;
    }
    let mut order = [0usize, 1, 2, 3];
    order.sort_by_key(|&k| idx[k]);
    let s1 = sign(&d[0][..dn[0]]);
    let s2 = sign(&d[1][..dn[1]]);
    // z = Delta2 - Delta1 -/+ Delta3
    let z = |plus_d3: bool| {
        let mut n1 = [0.0; 16];
        n1[..dn[0]].copy_from_slice(&d[0][..dn[0]]);
        negate(&mut n1[..dn[0]]);
        let mut d3 = [0.0; 16];
        d3[..dn[2]].copy_from_slice(&d[2][..dn[2]]);
        if !plus_d3 {
            negate(&mut d3[..dn[2]]);
        }
        let mut z1 = [0.0; 32];
        let a = sum(&d[1][..dn[1]], &n1[..dn[0]], &mut z1);
        let mut z = [0.0; 48];
        let b = sum(&z1[..a], &d3[..dn[2]], &mut z);
        sign(&z[..b])
    };
    for &k in &order {
        let s = match (k, rule) {
            (0, TieRule::Consistent) => z(false),
            #[cfg(test)]
            (0, TieRule::Geogram) => z(true),
            (1, _) => s1,
            (2, _) => -s2,
            (_, TieRule::Consistent) => return 1,
            #[cfg(test)]
            (_, TieRule::Geogram) => return -1,
        };
        if s != 0 {
            return s3 * s;
        }
    }
    unreachable!("the term of p3 always decides")
}

/// side3h with the tie rule: positive iff p3 is in conflict with the
/// triangle p0, p1, p2 (see the module documentation). `idx` are the four
/// sites' priorities.
#[inline]
pub(crate) fn side3h_sos(p: [&[f64; 2]; 4], h: [f64; 4], idx: [u32; 4], rule: TieRule) -> i32 {
    if let Some(s) = side3h_filter(p, h) {
        return s;
    }
    side3h_exact(p, h, idx, rule)
}

#[cfg(test)]
pub(crate) mod reference {
    //! The predicates written directly from their definitions with
    //! [`Expansion`]: the references the fast paths are tested against.
    use super::super::expansion::Expansion;

    fn det2(a: &[Expansion; 2], b: &[Expansion; 2]) -> Expansion {
        a[0].mul(&b[1]).sub(&a[1].mul(&b[0]))
    }

    fn row(q: &[f64; 2], p0: &[f64; 2]) -> [Expansion; 2] {
        [Expansion::diff(q[0], p0[0]), Expansion::diff(q[1], p0[1])]
    }

    pub fn orient2d(p0: &[f64; 2], p1: &[f64; 2], p2: &[f64; 2]) -> i32 {
        det2(&row(p1, p0), &row(p2, p0)).sign()
    }

    /// (Delta1, Delta2, Delta3) and r.
    pub fn side3h_terms(p: [&[f64; 2]; 4], h: [f64; 4]) -> ([Expansion; 3], Expansion) {
        let (a1, a2, a3) = (row(p[1], p[0]), row(p[2], p[0]), row(p[3], p[0]));
        let d = [det2(&a2, &a3), det2(&a1, &a3), det2(&a1, &a2)];
        let r = d[0]
            .mul(&Expansion::diff(h[0], h[1]))
            .sub(&d[1].mul(&Expansion::diff(h[0], h[2])))
            .add(&d[2].mul(&Expansion::diff(h[0], h[3])));
        (d, r)
    }

    /// The exact unperturbed sign (0 on a tie).
    pub fn side3h(p: [&[f64; 2]; 4], h: [f64; 4]) -> i32 {
        let (d, r) = side3h_terms(p, h);
        d[2].sign() * r.sign()
    }

    /// The perturbed sign by the definition: heights h_k - eps^(k+1) with k
    /// the priority rank, r expanded in eps (coefficients -dr/dh_k).
    pub fn side3h_sos(p: [&[f64; 2]; 4], h: [f64; 4], idx: [u32; 4]) -> i32 {
        let (d, r) = side3h_terms(p, h);
        let s3 = d[2].sign();
        if r.sign() != 0 {
            return s3 * r.sign();
        }
        let dr = [
            d[0].sub(&d[1]).add(&d[2]),
            d[0].clone().negate(),
            d[1].clone(),
            d[2].clone().negate(),
        ];
        let mut order = [0usize, 1, 2, 3];
        order.sort_by_key(|&k| idx[k]);
        for k in order {
            let s = dr[k].clone().negate().sign();
            if s != 0 {
                return s3 * s;
            }
        }
        0
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    struct Rng(u64);
    impl Rng {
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

    #[test]
    fn orient2d_filter_agrees_with_exact_near_degenerate() {
        let mut rng = Rng(4321);
        for i in 0..200_000 {
            let p0 = [rng.next(), rng.next()];
            let p1 = [rng.next(), rng.next()];
            let t = rng.next() * 3.0 - 1.0;
            let mut p2 = [p0[0] + t * (p1[0] - p0[0]), p0[1] + t * (p1[1] - p0[1])];
            if i % 3 == 0 {
                p2[0] += (rng.next() - 0.5) * 1e-15;
            }
            let want = reference::orient2d(&p0, &p1, &p2);
            assert_eq!(orient2d(&p0, &p1, &p2), want, "case {i}");
            assert_eq!(orient2d_exact(&p0, &p1, &p2), want, "case {i}");
        }
    }

    #[test]
    fn side3h_filter_agrees_with_exact_near_cocircular() {
        let mut rng = Rng(98765);
        let mut certified = 0;
        for i in 0..200_000 {
            let mut p = [[0.0f64; 2]; 4];
            let mut h = [0.0f64; 4];
            for k in 0..4 {
                let phi = std::f64::consts::TAU * rng.next();
                p[k] = [phi.cos(), phi.sin()];
                h[k] = p[k][0] * p[k][0] + p[k][1] * p[k][1];
                if i % 2 == 0 {
                    h[k] += (rng.next() - 0.5) * 4e-16;
                }
            }
            let refs = [&p[0], &p[1], &p[2], &p[3]];
            if reference::orient2d(refs[0], refs[1], refs[2]) == 0 {
                continue;
            }
            if let Some(s) = side3h_filter(refs, h) {
                certified += 1;
                assert_eq!(s, reference::side3h(refs, h), "case {i}");
            }
            assert_eq!(
                side3h_sos(refs, h, [0, 1, 2, 3], TieRule::Consistent),
                reference::side3h_sos(refs, h, [0, 1, 2, 3]),
                "case {i}"
            );
        }
        assert!(certified > 1000);
    }

    #[test]
    fn side3h_filter_is_right_where_rounding_decides() {
        // Random triangles, and a fourth height solved from r = 0 in
        // floating point: the exact r is then of the order of the rounding
        // of h3 times Delta3, about the size of the error in the computed r,
        // so the computed sign is often wrong. The filter must decline those
        // cases; whatever it certifies must be the exact sign.
        let mut rng = Rng(424_242);
        let (mut certified, mut wrong_naive) = (0, 0);
        for i in 0..200_000 {
            let mut p = [[0.0f64; 2]; 4];
            for q in &mut p {
                *q = [rng.next(), rng.next()];
            }
            let refs = [&p[0], &p[1], &p[2], &p[3]];
            if reference::orient2d(refs[0], refs[1], refs[2]) == 0 {
                continue;
            }
            let a = |k: usize| [p[k][0] - p[0][0], p[k][1] - p[0][1]];
            let (a1, a2, a3) = (a(1), a(2), a(3));
            let d1 = a2[0] * a3[1] - a2[1] * a3[0];
            let d2 = a1[0] * a3[1] - a1[1] * a3[0];
            let d3 = a1[0] * a2[1] - a1[1] * a2[0];
            let h0 = 2.0 * rng.next();
            let (h1, h2) = (2.0 * rng.next(), 2.0 * rng.next());
            let h3 = h0 - (d2 * (h0 - h2) - d1 * (h0 - h1)) / d3;
            let h = [h0, h1, h2, h3];
            let exact = reference::side3h(refs, h);
            let naive = sgn(d3) * sgn(d1 * (h0 - h1) - d2 * (h0 - h2) + d3 * (h0 - h3));
            if naive != exact {
                wrong_naive += 1;
            }
            if let Some(s) = side3h_filter(refs, h) {
                certified += 1;
                assert_eq!(s, exact, "case {i}");
            }
        }
        // The inputs reach the cases a filter must decline (132,771 computed
        // signs differ from the exact one, many where the exact r is 0), and
        // the filter still certifies some (146).
        assert!(wrong_naive > 100_000, "{wrong_naive}");
        assert!(certified > 100, "{certified}");
    }

    #[test]
    fn exact_path_and_perturbation_match_the_definition() {
        // Integer points (exact ties) with quarter weights, random priorities.
        let mut rng = Rng(271828);
        let mut ties = 0;
        for i in 0..200_000 {
            let mut p = [[0.0f64; 2]; 4];
            let mut h = [0.0f64; 4];
            for k in 0..4 {
                p[k] = [(rng.bits() % 4) as f64, (rng.bits() % 4) as f64];
                h[k] = p[k][0] * p[k][0] + p[k][1] * p[k][1]
                    - if i % 3 == 0 {
                        (rng.bits() % 3) as f64 * 0.25
                    } else {
                        0.0
                    };
            }
            let r = [&p[0], &p[1], &p[2], &p[3]];
            if reference::orient2d(r[0], r[1], r[2]) == 0
                || p[3] == p[0]
                || p[3] == p[1]
                || p[3] == p[2]
            {
                continue;
            }
            let mut idx = [0u32; 4];
            for (k, x) in idx.iter_mut().enumerate() {
                *x = (rng.bits() % 1000) as u32 * 8 + k as u32;
            }
            let want = reference::side3h_sos(r, h, idx);
            assert_ne!(want, 0);
            ties += usize::from(reference::side3h(r, h) == 0);
            assert_eq!(
                side3h_exact(r, h, idx, TieRule::Consistent),
                want,
                "case {i}"
            );
            assert_eq!(side3h_sos(r, h, idx, TieRule::Consistent), want, "case {i}");
        }
        assert!(ties > 1000, "{ties} ties");
    }

    #[test]
    fn geogram_rule_differs_from_the_perturbation_exactly_where_the_proof_says() {
        // On ties, Geogram's rule agrees with the perturbation whenever p1 or
        // p2 decides, and differs when p3 decides (always) or p0 decides with
        // sign(Delta2 - Delta1 + Delta3) != sign(Delta2 - Delta1 - Delta3).
        let mut rng = Rng(161803);
        let (mut same, mut differ_p0, mut differ_p3) = (0, 0, 0);
        for _ in 0..200_000 {
            let mut p = [[0.0f64; 2]; 4];
            let mut h = [0.0f64; 4];
            for k in 0..4 {
                p[k] = [(rng.bits() % 3) as f64, (rng.bits() % 3) as f64];
                h[k] = p[k][0] * p[k][0] + p[k][1] * p[k][1];
            }
            let r = [&p[0], &p[1], &p[2], &p[3]];
            if reference::orient2d(r[0], r[1], r[2]) == 0 || reference::side3h(r, h) != 0 {
                continue;
            }
            let mut idx = [0u32, 1, 2, 3];
            for i in (1..4).rev() {
                let j = (rng.bits() % (i as u64 + 1)) as usize;
                idx.swap(i, j);
            }
            let c = side3h_exact(r, h, idx, TieRule::Consistent);
            let g = side3h_exact(r, h, idx, TieRule::Geogram);
            if c == g {
                same += 1;
            } else {
                let mut order = [0usize, 1, 2, 3];
                order.sort_by_key(|&k| idx[k]);
                let (d, _) = reference::side3h_terms(r, h);
                let first = order
                    .iter()
                    .copied()
                    .find(|&k| match k {
                        0 => {
                            d[1].sub(&d[0]).sub(&d[2]).sign() != 0
                                || d[1].sub(&d[0]).add(&d[2]).sign() != 0
                        }
                        1 => d[0].sign() != 0,
                        2 => d[1].sign() != 0,
                        _ => true,
                    })
                    .unwrap();
                assert!(first == 0 || first == 3, "differ only on p0 or p3");
                if first == 0 {
                    differ_p0 += 1;
                } else {
                    differ_p3 += 1;
                }
            }
        }
        assert!(same > 0 && differ_p0 > 0, "{same} {differ_p0} {differ_p3}");
    }
}
