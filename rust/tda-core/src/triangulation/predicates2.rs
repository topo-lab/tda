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
//! *Geogram's 2D rule* (`side3h_2d_exact_SOS`) returns sign(Delta3) sign(Delta1) for p1 and
//! -sign(Delta3) sign(Delta2) for p2, as above, but -1 for p3 and
//! sign(Delta3) sign(Delta2 - Delta1 + Delta3) for p0. The p3 term is the
//! perturbation with the opposite sign (heights raised, not lowered) and the
//! p0 term is neither, so no single perturbation answers all its calls; its
//! output on cocircular input follows its insertion order (`tests2.rs`
//! reproduces it with Geogram's rule plugged into
//! this triangulation). The 3D rule is consistent, and this 2D rule is its
//! 2D analogue.

use super::expansion::fixed::{diff, mul, mul2, negate, sign, sum};
use super::predicates::{height_diff, lexicographic_desc, Lift, Tie};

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
///
/// The sites are coplanar points q_i of space (`[x, y, z, w]`), triangulated
/// in two of their coordinates p_i (the plane is the graph of an affine
/// function over those two, so p -> q is affine). In the frame of q0, as
/// the 3D filter (`predicates.rs`): with b_i = q_i - q0 and
/// l_i = |b_i|^2 - (w_i - w0), the exact height difference is
/// h0 - h_i = -l_i - 2 q0 . b_i, and the last term is an affine function of
/// p_i - p0 (b_i is a linear one), so it does not change the determinant:
/// r = -(Delta1 l1 - Delta2 l2 + Delta3 l3), Delta_k from the a_i = p_i - p0.
/// Each monomial carries at most 13 rounding factors (Delta_k 4: two
/// entries, the product and the subtraction; l_k 6: two from its entry,
/// the square, two additions and, with weights, the subtraction, the weight
/// difference two; the product 1; two additions), so the error is at most
/// gamma_13 P with P the permanent (|l_i| replaced by |b_i|^2 + |w_i - w0|,
/// exact entries); the computed permanent underestimates P by at most a
/// factor (1 - gamma_13), and 16 u covers both with margin.
#[inline]
fn side3h_filter(p: [&[f64; 2]; 4], q: [&[f64; 4]; 4], weighted: bool) -> Option<i32> {
    let p0 = p[0];
    let q0 = q[0];
    let mut a = [[0.0f64; 2]; 3];
    let mut l = [0.0f64; 3];
    let mut pl = [0.0f64; 3];
    for i in 0..3 {
        a[i][0] = p[i + 1][0] - p0[0];
        a[i][1] = p[i + 1][1] - p0[1];
        let b0 = q[i + 1][0] - q0[0];
        let b1 = q[i + 1][1] - q0[1];
        let b2 = q[i + 1][2] - q0[2];
        let sq = b0 * b0 + b1 * b1 + b2 * b2;
        if weighted {
            let wd = q[i + 1][3] - q0[3];
            l[i] = sq - wd;
            pl[i] = sq + wd.abs();
        } else {
            l[i] = sq;
            pl[i] = sq;
        }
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
    // -r
    let nr = d1 * l[0] - d2 * l[1] + d3 * l[2];
    let pr = p1 * pl[0] + p2 * pl[1] + p3 * pl[2];
    if !(pr.is_finite() && p3.is_finite()) || p3 <= TINY || pr <= TINY {
        return None;
    }
    let b3 = O2D_ERRBOUND * p3;
    let br = SIDE3H_ERRBOUND * pr;
    if (d3 > b3 || -d3 > b3) && (nr > br || -nr > br) {
        return Some(-sgn(d3) * sgn(nr));
    }
    None
}

/// The tie cascade: `minus_dr(k)` is the sign of -dr/dh_k for p0..p2 (p3's
/// term always decides), visited in increasing priority; see the module
/// documentation.
fn cascade(
    q: [&[f64; 4]; 4],
    idx: &[u32; 4],
    s3: i32,
    rule: TieRule,
    tie: Tie,
    mut minus_dr: impl FnMut(usize, TieRule) -> i32,
) -> i32 {
    let mut order = [0usize, 1, 2, 3];
    match tie {
        Tie::Lower => order.sort_by_key(|&k| idx[k]),
        Tie::Raise => order.sort_by(|&i, &j| lexicographic_desc(&q[i][..3], &q[j][..3])),
    }
    let directed = |sign: i32| match tie {
        Tie::Lower => sign,
        Tie::Raise => -sign,
    };
    // The permutation contains 3 exactly once. Its term decides if no
    // higher-priority nonzero term preceded it.
    for &k in &order {
        if k == 3 {
            break;
        }
        let s = minus_dr(k, rule);
        if s != 0 {
            return directed(s3 * s);
        }
    }
    match rule {
        TieRule::Consistent => directed(1),
        #[cfg(test)]
        TieRule::Geogram => -1,
    }
}

/// Exact side3h with the tie rule `rule` and direction `lift.tie`; `idx`
/// are the priorities of p0..p3 (a smaller index is perturbed more).
pub(crate) fn side3h_exact(
    p: [&[f64; 2]; 4],
    q: [&[f64; 4]; 4],
    idx: [u32; 4],
    rule: TieRule,
    lift: Lift,
) -> i32 {
    if !lift.expansions {
        return side3h_exact_int(p, q, idx, rule, lift);
    }
    let row = |q: &[f64; 2]| [E2::diff(q[0], p[0][0]), E2::diff(q[1], p[0][1])];
    let a1 = row(p[1]);
    let a2 = row(p[2]);
    let a3 = row(p[3]);
    let mut d = [[0.0; 16]; 3];
    let mut dn = [0usize; 3];
    dn[0] = minor(&a2[0], &a3[1], &a3[0], &a2[1], &mut d[0]);
    dn[1] = minor(&a1[0], &a3[1], &a3[0], &a1[1], &mut d[1]);
    dn[2] = minor(&a1[0], &a2[1], &a2[0], &a1[1], &mut d[2]);
    let s3 = sign(&d[2][..dn[2]]);
    // The triangulation never tests a flat triangle (its cells are
    // positively oriented in exact arithmetic on the input), so this is a
    // guard: answer "no conflict" rather than abort.
    if s3 == 0 {
        return -1;
    }
    // r = D1 a13 - D2 a23 + D3 a33 with a_k3 = h0 - hk exact.
    let mut hd = [[0.0f64; 16]; 3];
    let mut hn = [0usize; 3];
    for k in 0..3 {
        hn[k] = height_diff(q[0], q[k + 1], lift.weighted, &mut hd[k]);
    }
    let mut u = [[0.0f64; 512]; 3];
    let mut un = [0usize; 3];
    let mut acc = [0.0f64; 512];
    let mut tmp = [0.0f64; 32];
    for k in 0..3 {
        un[k] = mul(
            &d[k][..dn[k]],
            &hd[k][..hn[k]],
            &mut u[k],
            &mut acc,
            &mut tmp,
        );
    }
    negate(&mut u[1][..un[1]]);
    let mut s12 = [0.0; 1024];
    let n12 = sum(&u[0][..un[0]], &u[1][..un[1]], &mut s12);
    let mut r = [0.0; 1536];
    let nr = sum(&s12[..n12], &u[2][..un[2]], &mut r);
    let rs = sign(&r[..nr]);
    if rs != 0 {
        return s3 * rs;
    }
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
    cascade(q, &idx, s3, rule, lift.tie, |k, rule| match (k, rule) {
        (0, TieRule::Consistent) => z(false),
        #[cfg(test)]
        (0, TieRule::Geogram) => z(true),
        (1, _) => s1,
        _ => -s2,
    })
}

/// [`side3h_exact`] in arbitrary-precision integers (coordinates on the
/// grid 2^e of the four sites' lowest set bit, weights on 2^(2e)), for
/// inputs outside the expansions' range.
fn side3h_exact_int(
    p: [&[f64; 2]; 4],
    q: [&[f64; 4]; 4],
    idx: [u32; 4],
    rule: TieRule,
    lift: Lift,
) -> i32 {
    use crate::geometry::exact_int::{low_exponent, Int};
    let mut e = i64::MAX;
    for site in q {
        for &x in &site[..3] {
            if x != 0.0 {
                e = e.min(low_exponent(x));
            }
        }
        if lift.weighted && site[3] != 0.0 {
            e = e.min(low_exponent(site[3]).div_euclid(2));
        }
    }
    if e == i64::MAX {
        e = 0;
    }
    let c: Vec<[Int; 2]> =
        memory_phase::capacity_collect!(p.iter().map(|x| x.map(|x| Int::from_f64_at(x, e))));
    let c3: Vec<[Int; 3]> = memory_phase::capacity_collect!(q
        .iter()
        .map(|x| std::array::from_fn(|d| Int::from_f64_at(x[d], e))));
    let a: Vec<[Int; 2]> = memory_phase::capacity_collect!(
        (1..4).map(|i| std::array::from_fn(|d| c[i][d].sub(&c[0][d])))
    );
    let det2 = |x: &[Int; 2], y: &[Int; 2]| x[0].mul(&y[1]).sub(&x[1].mul(&y[0]));
    let dl = [det2(&a[1], &a[2]), det2(&a[0], &a[2]), det2(&a[0], &a[1])];
    let s3 = dl[2].signum();
    if s3 == 0 {
        return -1;
    }
    let height = |i: usize| -> Int {
        let mut h = c3[i][0]
            .mul(&c3[i][0])
            .add(&c3[i][1].mul(&c3[i][1]))
            .add(&c3[i][2].mul(&c3[i][2]));
        if lift.weighted {
            h = h.sub(&Int::from_f64_at(q[i][3], 2 * e));
        }
        h
    };
    let h: Vec<Int> = memory_phase::capacity_collect!((0..4).map(height));
    let r = dl[0]
        .mul(&h[0].sub(&h[1]))
        .sub(&dl[1].mul(&h[0].sub(&h[2])))
        .add(&dl[2].mul(&h[0].sub(&h[3])));
    if r.signum() != 0 {
        return s3 * r.signum();
    }
    cascade(q, &idx, s3, rule, lift.tie, |k, rule| match (k, rule) {
        (0, TieRule::Consistent) => dl[1].sub(&dl[0]).sub(&dl[2]).signum(),
        #[cfg(test)]
        (0, TieRule::Geogram) => dl[1].sub(&dl[0]).add(&dl[2]).signum(),
        (1, _) => dl[0].signum(),
        _ => -dl[1].signum(),
    })
}

/// side3h with the tie rule: positive iff p3 is in conflict with the
/// triangle p0, p1, p2 (see the module documentation), for the exact
/// heights |q_i|^2 - w_i of the coplanar sites `q` (`[x, y, z, w]`) whose
/// coordinates in the plane are `p`. `idx` are the four sites' priorities
/// for [`Tie::Lower`]; with [`Tie::Raise`] the priority is the decreasing
/// lexicographic order of the points `q`.
#[inline]
pub(crate) fn side3h_sos(
    p: [&[f64; 2]; 4],
    q: [&[f64; 4]; 4],
    idx: [u32; 4],
    rule: TieRule,
    lift: Lift,
) -> i32 {
    if let Some(s) = side3h_filter(p, q, lift.weighted) {
        return s;
    }
    side3h_exact(p, q, idx, rule, lift)
}

#[cfg(test)]
pub(crate) mod reference {
    //! The predicates written directly from their definitions with
    //! [`Expansion`]: the references the fast paths are tested against.
    use super::super::expansion::Expansion;
    use super::Tie;

    fn det2(a: &[Expansion; 2], b: &[Expansion; 2]) -> Expansion {
        a[0].mul(&b[1]).sub(&a[1].mul(&b[0]))
    }

    fn row(q: &[f64; 2], p0: &[f64; 2]) -> [Expansion; 2] {
        [Expansion::diff(q[0], p0[0]), Expansion::diff(q[1], p0[1])]
    }

    pub fn orient2d(p0: &[f64; 2], p1: &[f64; 2], p2: &[f64; 2]) -> i32 {
        det2(&row(p1, p0), &row(p2, p0)).sign()
    }

    /// The exact height |q|^2 - w of a site `[x, y, z, w]`.
    pub fn height(q: &[f64; 4]) -> Expansion {
        Expansion::product(q[0], q[0])
            .add(&Expansion::product(q[1], q[1]))
            .add(&Expansion::product(q[2], q[2]))
            .sub(&Expansion::from_f64(q[3]))
    }

    /// (Delta1, Delta2, Delta3) and r, with the exact heights of `q`.
    pub fn side3h_terms(p: [&[f64; 2]; 4], q: [&[f64; 4]; 4]) -> ([Expansion; 3], Expansion) {
        let (a1, a2, a3) = (row(p[1], p[0]), row(p[2], p[0]), row(p[3], p[0]));
        let d = [det2(&a2, &a3), det2(&a1, &a3), det2(&a1, &a2)];
        let h: Vec<Expansion> = q.iter().map(|s| height(s)).collect();
        let hd = |k: usize| h[0].sub(&h[k]);
        let r = d[0]
            .mul(&hd(1))
            .sub(&d[1].mul(&hd(2)))
            .add(&d[2].mul(&hd(3)));
        (d, r)
    }

    /// The exact unperturbed sign (0 on a tie).
    pub fn side3h(p: [&[f64; 2]; 4], q: [&[f64; 4]; 4]) -> i32 {
        let (d, r) = side3h_terms(p, q);
        d[2].sign() * r.sign()
    }

    /// The perturbed sign by the definition: heights h_k -/+ eps^(k+1)
    /// with k the priority rank, r expanded in eps (coefficients -/+
    /// dr/dh_k).
    pub fn side3h_sos(p: [&[f64; 2]; 4], q: [&[f64; 4]; 4], idx: [u32; 4], tie: Tie) -> i32 {
        let (d, r) = side3h_terms(p, q);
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
        // The priority: the index for the lowered heights, the decreasing
        // lexicographic order of the points for the raised ones (CGAL's).
        let mut order = [0usize, 1, 2, 3];
        match tie {
            Tie::Lower => order.sort_by_key(|&k| idx[k]),
            Tie::Raise => order.sort_by(|&i, &j| {
                q[j][..3]
                    .partial_cmp(&q[i][..3])
                    .expect("finite coordinates")
            }),
        }
        for k in order {
            let s = match tie {
                Tie::Lower => dr[k].clone().negate().sign(),
                Tie::Raise => dr[k].sign(),
            };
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

    fn lift(weighted: bool, tie: Tie, expansions: bool) -> Lift {
        Lift {
            weighted,
            tie,
            expansions,
        }
    }

    /// Planar sites `[u, v, 0, w]` and their points.
    fn planar(p: &[[f64; 2]; 4], w: [f64; 4]) -> [[f64; 4]; 4] {
        std::array::from_fn(|k| [p[k][0], p[k][1], 0.0, w[k]])
    }

    #[test]
    fn exact_tie_contracts() {
        // In the independent polynomial oracle the first coefficient
        // may vanish (the last site lies on the opposite line).
        for sites in [[[0., 0.], [1., 0.], [0., 1.], [1., 0.]], [[0., 0.]; 4]] {
            let q = planar(&sites, [0.; 4]);
            let s = reference::side3h_sos(
                [&sites[0], &sites[1], &sites[2], &sites[3]],
                [&q[0], &q[1], &q[2], &q[3]],
                [0, 1, 2, 3],
                Tie::Lower,
            );
            assert_eq!(s, if sites[1][0] == 0. { 0 } else { -1 });
        }
        let square = [[0., 0.], [1., 0.], [0., 1.], [1., 1.]];
        for expansions in [false, true] {
            for (p, signs) in [(square, [1, -1, -1, 1]), ([[0.; 2]; 4], [-1; 4])] {
                let q = planar(&p, [0.; 4]);
                for (first, expected) in signs.into_iter().enumerate() {
                    let mut idx = [0, 1, 2, 3];
                    idx.swap(0, first);
                    let pp = [&p[0], &p[1], &p[2], &p[3]];
                    let qq = [&q[0], &q[1], &q[2], &q[3]];
                    assert_eq!(
                        side3h_exact(
                            pp,
                            qq,
                            idx,
                            TieRule::Consistent,
                            lift(false, Tie::Lower, expansions)
                        ),
                        expected
                    );
                    assert_eq!(
                        side3h_exact(
                            pp,
                            qq,
                            idx,
                            TieRule::Geogram,
                            lift(false, Tie::Lower, expansions)
                        ),
                        if first == 3 { -1 } else { expected }
                    );
                }
            }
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
        // Points on the unit circle (rounded), on some cases far from the
        // origin, and weights of a few ulps.
        let mut rng = Rng(98765);
        let mut certified = 0;
        for i in 0..=200_000 {
            let mut p = [[0.0f64; 2]; 4];
            let mut w = [0.0f64; 4];
            let off = [0.0, 1.0, 1e3][i % 3];
            for k in 0..4 {
                let v = [2.0 * rng.next() - 1.0, 2.0 * rng.next() - 1.0];
                let s = (v[0] * v[0] + v[1] * v[1]).sqrt().max(0.1);
                p[k] = [off + v[0] / s, v[1] / s];
                if i % 2 == 0 {
                    w[k] = (rng.next() - 0.5) * 4e-16;
                }
            }
            // One additional flat base, after all original random cases.
            if i == 200_000 {
                p[2] = p[1];
            }
            let q = planar(&p, w);
            let weighted = w.iter().any(|&x| x != w[0]);
            let refs = [&p[0], &p[1], &p[2], &p[3]];
            let qr = [&q[0], &q[1], &q[2], &q[3]];
            if reference::orient2d(refs[0], refs[1], refs[2]) == 0 {
                assert_eq!(orient2d(refs[0], refs[1], refs[2]), 0);
                continue;
            }
            if let Some(s) = side3h_filter(refs, qr, weighted) {
                certified += 1;
                assert_eq!(s, reference::side3h(refs, qr), "case {i}");
            }
            for tie in [Tie::Lower, Tie::Raise] {
                for expansions in [true, false] {
                    assert_eq!(
                        side3h_sos(
                            refs,
                            qr,
                            [0, 1, 2, 3],
                            TieRule::Consistent,
                            lift(weighted, tie, expansions)
                        ),
                        reference::side3h_sos(refs, qr, [0, 1, 2, 3], tie),
                        "case {i}"
                    );
                }
            }
        }
        assert!(certified > 1000);
    }

    #[test]
    fn side3h_filter_is_right_where_rounding_decides() {
        // Random triangles, and a fourth weight solved from r = 0 in
        // floating point: the exact r is then of the order of the rounding,
        // about the size of the error in the computed r, so the computed
        // sign is often wrong. The filter must decline those cases; whatever
        // it certifies must be the exact sign.
        let mut rng = Rng(424_242);
        let (mut certified, mut wrong_naive) = (0, 0);
        for i in 0..=200_000 {
            let mut p = [[0.0f64; 2]; 4];
            for x in &mut p {
                *x = [rng.next(), rng.next()];
            }
            // One additional flat base, after all original random cases.
            if i == 200_000 {
                p[2] = p[1];
            }
            let refs = [&p[0], &p[1], &p[2], &p[3]];
            if reference::orient2d(refs[0], refs[1], refs[2]) == 0 {
                assert_eq!(orient2d(refs[0], refs[1], refs[2]), 0);
                continue;
            }
            let a = |k: usize| [p[k][0] - p[0][0], p[k][1] - p[0][1]];
            let (a1, a2, a3) = (a(1), a(2), a(3));
            let d1 = a2[0] * a3[1] - a2[1] * a3[0];
            let d2 = a1[0] * a3[1] - a1[1] * a3[0];
            let d3 = a1[0] * a2[1] - a1[1] * a2[0];
            let sq = |k: usize| p[k][0] * p[k][0] + p[k][1] * p[k][1];
            let mut w = [rng.next(), rng.next(), rng.next(), 0.0];
            let h = |k: usize, w: &[f64; 4]| sq(k) - w[k];
            let (h0, h1, h2) = (h(0, &w), h(1, &w), h(2, &w));
            let h3 = h0 - (d2 * (h0 - h2) - d1 * (h0 - h1)) / d3;
            w[3] = sq(3) - h3;
            let q = planar(&p, w);
            let qr = [&q[0], &q[1], &q[2], &q[3]];
            let exact = reference::side3h(refs, qr);
            let hh: [f64; 4] = std::array::from_fn(|k| h(k, &w));
            let naive =
                sgn(d3) * sgn(d1 * (hh[0] - hh[1]) - d2 * (hh[0] - hh[2]) + d3 * (hh[0] - hh[3]));
            if naive != exact {
                wrong_naive += 1;
            }
            if let Some(s) = side3h_filter(refs, qr, true) {
                certified += 1;
                assert_eq!(s, exact, "case {i}");
            }
        }
        assert!(wrong_naive > 10_000, "{wrong_naive}");
        assert!(certified > 100, "{certified}");
    }

    #[test]
    fn exact_path_and_perturbation_match_the_definition() {
        // Integer points (exact ties) with quarter weights, random priorities,
        // both tie directions, expansions and integers.
        let mut rng = Rng(271828);
        let mut ties = 0;
        for i in 0..100_000 {
            let mut p = [[0.0f64; 2]; 4];
            let mut w = [0.0f64; 4];
            for k in 0..4 {
                p[k] = [(rng.bits() % 4) as f64, (rng.bits() % 4) as f64];
                if i % 3 == 0 {
                    w[k] = (rng.bits() % 3) as f64 * 0.25;
                }
            }
            let r = [&p[0], &p[1], &p[2], &p[3]];
            if reference::orient2d(r[0], r[1], r[2]) == 0
                || p[3] == p[0]
                || p[3] == p[1]
                || p[3] == p[2]
            {
                continue;
            }
            let q = planar(&p, w);
            let qr = [&q[0], &q[1], &q[2], &q[3]];
            let weighted = w.iter().any(|&x| x != w[0]);
            let mut idx = [0u32; 4];
            for (k, x) in idx.iter_mut().enumerate() {
                *x = (rng.bits() % 1000) as u32 * 8 + k as u32;
            }
            ties += usize::from(reference::side3h(r, qr) == 0);
            for tie in [Tie::Lower, Tie::Raise] {
                let want = reference::side3h_sos(r, qr, idx, tie);
                assert_ne!(want, 0);
                for expansions in [true, false] {
                    let l = lift(weighted, tie, expansions);
                    assert_eq!(
                        side3h_exact(r, qr, idx, TieRule::Consistent, l),
                        want,
                        "case {i}"
                    );
                    assert_eq!(
                        side3h_sos(r, qr, idx, TieRule::Consistent, l),
                        want,
                        "case {i}"
                    );
                }
            }
        }
        assert!(ties > 1000, "{ties} ties");
    }

    #[test]
    fn coplanar_sites_give_the_same_answer_in_every_projection() {
        // Integer sites on planes z = a x + b y + c with weights: the
        // lifted test with the heights of the points in space is the test in
        // their plane, so it does not depend on which two coordinates are
        // read (each projection is affine and one to one on the plane), ties
        // and perturbation included.
        let mut rng = Rng(5150);
        let mut decided = [0usize; 2];
        for i in 0..50_000 {
            let (a, b, c) = (
                (rng.bits() % 5) as f64 - 2.0,
                (rng.bits() % 5) as f64 - 2.0,
                (rng.bits() % 3) as f64,
            );
            let q: [[f64; 4]; 4] = std::array::from_fn(|_| {
                let (x, y) = ((rng.bits() % 4) as f64, (rng.bits() % 4) as f64);
                let w = if i % 2 == 0 {
                    (rng.bits() % 3) as f64 * 0.5
                } else {
                    0.0
                };
                [x, y, a * x + b * y + c, w]
            });
            let weighted = q.iter().any(|s| s[3] != q[0][3]);
            let qr = [&q[0], &q[1], &q[2], &q[3]];
            let mut idx = [0u32, 1, 2, 3];
            for k in (1..4).rev() {
                idx.swap(k, (rng.bits() % (k as u64 + 1)) as usize);
            }
            let mut answers = Vec::new();
            for axes in [[0usize, 1], [0, 2], [1, 2]] {
                let p: [[f64; 2]; 4] = std::array::from_fn(|k| [q[k][axes[0]], q[k][axes[1]]]);
                let pr = [&p[0], &p[1], &p[2], &p[3]];
                if reference::orient2d(pr[0], pr[1], pr[2]) == 0 {
                    continue;
                }
                let tie = if i % 3 == 0 { Tie::Lower } else { Tie::Raise };
                let s = side3h_sos(
                    pr,
                    qr,
                    idx,
                    TieRule::Consistent,
                    lift(weighted, tie, i % 5 != 0),
                );
                answers.push(s);
                decided[usize::from(reference::side3h(pr, qr) == 0)] += 1;
            }
            assert!(
                answers.windows(2).all(|x| x[0] == x[1]),
                "case {i}: {q:?} {answers:?}"
            );
        }
        assert!(decided[0] > 1000 && decided[1] > 1000, "{decided:?}");
    }

    #[test]
    fn geogram_rule_differs_from_the_perturbation_exactly_where_the_proof_says() {
        // On ties, Geogram's rule agrees with the perturbation whenever p1 or
        // p2 decides, and differs when p3 decides (always) or p0 decides with
        // sign(Delta2 - Delta1 + Delta3) != sign(Delta2 - Delta1 - Delta3).
        let mut rng = Rng(161803);
        let (mut same, mut differ_p0, mut differ_p3) = (0, 0, 0);
        let l = lift(false, Tie::Lower, true);
        for _ in 0..200_000 {
            let mut p = [[0.0f64; 2]; 4];
            for k in 0..4 {
                p[k] = [(rng.bits() % 3) as f64, (rng.bits() % 3) as f64];
            }
            let q = planar(&p, [0.0; 4]);
            let qr = [&q[0], &q[1], &q[2], &q[3]];
            let r = [&p[0], &p[1], &p[2], &p[3]];
            if reference::orient2d(r[0], r[1], r[2]) == 0 || reference::side3h(r, qr) != 0 {
                continue;
            }
            let mut idx = [0u32, 1, 2, 3];
            for i in (1..4).rev() {
                let j = (rng.bits() % (i as u64 + 1)) as usize;
                idx.swap(i, j);
            }
            let c = side3h_exact(r, qr, idx, TieRule::Consistent, l);
            let g = side3h_exact(r, qr, idx, TieRule::Geogram, l);
            if c == g {
                same += 1;
            } else {
                let mut order = [0usize, 1, 2, 3];
                order.sort_by_key(|&k| idx[k]);
                let (d, _) = reference::side3h_terms(r, qr);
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
