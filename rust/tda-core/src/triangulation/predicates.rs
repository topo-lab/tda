//! Exact geometric predicates on doubles: a floating-point filter with a
//! proven error bound, and an exact fallback in expansion arithmetic
//! (`expansion.rs`) when the filter cannot certify the sign.
//!
//! Conventions follow Geogram's PCK (Bruno Levy, Inria, BSD-3-Clause; the
//! vendored copy this module replaces), so that a triangulation built here
//! is the one Geogram builds, simplex for simplex:
//!
//! * `orient3d(p0, p1, p2, p3)` is the sign of det[p1 - p0; p2 - p0; p3 - p0].
//! * `side4h(p0..p4, h0..h4)` is Geogram's `side4h_3d_exact_SOS`: with
//!   a_i = p_i - p0 and a_i4 = h0 - h_i (i = 1..4), Delta_k the 3x3
//!   determinants of the a_i omitting row k, and
//!   r = Delta1 a14 - Delta2 a24 + Delta3 a34 - Delta4 a44,
//!   the result is sign(Delta4) sign(r). It is negative when the lifted point
//!   (p4, h4) lies below the hyperplane through the lifted (p0..p3, h0..h3),
//!   i.e. when p4 has negative power distance to the sphere orthogonal to
//!   p0..p3: p4 is in conflict with the tetrahedron.
//! * Ties (r = 0 exactly) are broken by Simulation of Simplicity on the
//!   heights, with the priority of a site given by its index (Geogram uses
//!   its address in the vertex array, the same order). The rule is Geogram's
//!   term for term. It is a consistent perturbation: the height of the site
//!   of priority rank k becomes h - eps^(k+1) for one infinitesimal eps > 0
//!   (its weight grows by eps^(k+1), the smallest index the most). r is
//!   affine in the heights, so r(eps) = r - sum_k (dr/dh_k) eps^(k+1)
//!   exactly; when r = 0 its sign for small eps is that of the first nonzero
//!   -dr/dh_k in priority order, and that is what the cascade returns, times
//!   sign(Delta4). Here dr/dh0 = Delta1 - Delta2 + Delta3 - Delta4,
//!   dr/dh1 = -Delta1, dr/dh2 = Delta2, dr/dh3 = -Delta3, dr/dh4 = Delta4;
//!   the last is never 0, so the cascade always decides.
//!
//! Exactness: for finite doubles every sign below is the exact sign of the
//! expression on the given doubles, provided no exact intermediate overflows
//! or underflows. Overflow: Dekker's split multiplies a factor by 2^27 + 1,
//! so every factor must stay below about 2^996; `scaled_to_exact_range` in
//! `mod.rs` keeps coordinates below 2 and heights below 2^995, where every
//! intermediate is finite (the bound is derived there). Underflow: a product
//! is exact while its exact value is a multiple of 2^-1074. Every component
//! is a multiple of the lowest set bits of its factors, so it suffices that
//! L_x L_y L_z min(L_h, 1) >= 2^-1074, with L_a and L_h the smallest lowest
//! set bits of the nonzero coordinates on axis a and of the heights; the
//! triangulations check it on every call and refuse inputs that fail it.
//! Products use Dekker's split, not FMA, so every target gives the same
//! bits.

use super::expansion::fixed::{diff, mul2, negate, sign, sum};

/// Unit roundoff of a double, 2^-53.
const U: f64 = 1.1102230246251565e-16;

/// Shewchuk's orient3d stage-A bound, (7 + 56 u) u.
const O3D_ERRBOUND: f64 = (7.0 + 56.0 * U) * U;

/// Bound for the lifted determinant r: 16 u times its permanent (the longest
/// rounding path has 10 operations; see `side4h_filter`).
const SIDE4H_ERRBOUND: f64 = 16.0 * U;

/// Below this permanent a relative bound may be broken by underflow; such
/// cases go to the exact path.
const TINY: f64 = 1e-200;

/// Doubles of scratch the exact side4h needs (the worst-case lengths of its
/// degree-4 terms: 4 x 768 + 768 + 2 x 1,536 + 3,072).
pub(crate) const SIDE4H_SCRATCH: usize = 9_984;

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

/// Counters for the predicate stages (diagnostics and tests).
#[derive(Clone, Copy, Debug, Default)]
pub struct PredicateStats {
    /// Calls of the lifted power test.
    pub side4h_calls: u64,
    /// Calls that the filter could not certify.
    pub side4h_exact: u64,
    /// Exact calls that tied and were decided by the perturbation.
    pub side4h_sos: u64,
}

/// Sign of det[p1 - p0; p2 - p0; p3 - p0], exact.
#[inline]
pub fn orient3d(p0: &[f64; 3], p1: &[f64; 3], p2: &[f64; 3], p3: &[f64; 3]) -> i32 {
    let a11 = p1[0] - p0[0];
    let a12 = p1[1] - p0[1];
    let a13 = p1[2] - p0[2];
    let a21 = p2[0] - p0[0];
    let a22 = p2[1] - p0[1];
    let a23 = p2[2] - p0[2];
    let a31 = p3[0] - p0[0];
    let a32 = p3[1] - p0[1];
    let a33 = p3[2] - p0[2];
    let m1 = a22 * a33 - a23 * a32;
    let m2 = a12 * a33 - a13 * a32;
    let m3 = a12 * a23 - a13 * a22;
    let det = a11 * m1 - a21 * m2 + a31 * m3;
    let perm = a11.abs() * ((a22 * a33).abs() + (a23 * a32).abs())
        + a21.abs() * ((a12 * a33).abs() + (a13 * a32).abs())
        + a31.abs() * ((a12 * a23).abs() + (a13 * a22).abs());
    let bound = O3D_ERRBOUND * perm;
    if perm > TINY && perm.is_finite() && (det > bound || -det > bound) {
        return sgn(det);
    }
    orient3d_exact(p0, p1, p2, p3)
}

/// Plain double orientation, for the inexact first stage of point location
/// only (never decides anything about the output).
#[inline]
pub(crate) fn orient3d_inexact(p0: &[f64; 3], p1: &[f64; 3], p2: &[f64; 3], p3: &[f64; 3]) -> i32 {
    let a11 = p1[0] - p0[0];
    let a12 = p1[1] - p0[1];
    let a13 = p1[2] - p0[2];
    let a21 = p2[0] - p0[0];
    let a22 = p2[1] - p0[1];
    let a23 = p2[2] - p0[2];
    let a31 = p3[0] - p0[0];
    let a32 = p3[1] - p0[1];
    let a33 = p3[2] - p0[2];
    let det = a11 * (a22 * a33 - a23 * a32) - a21 * (a12 * a33 - a13 * a32)
        + a31 * (a12 * a23 - a13 * a22);
    sgn(det)
}

/// A difference of two doubles as an expansion of at most two components.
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

/// det[r0; r1; r2] of two-component entries, expanded along column 0 as the
/// filters are; `out` holds 192.
fn det3(r: [&[E2; 3]; 3], out: &mut [f64; 192]) -> usize {
    let mut m = [[0.0; 16]; 3];
    let n1 = minor(&r[1][1], &r[2][2], &r[1][2], &r[2][1], &mut m[0]);
    let n2 = minor(&r[0][1], &r[2][2], &r[0][2], &r[2][1], &mut m[1]);
    let n3 = minor(&r[0][1], &r[1][2], &r[0][2], &r[1][1], &mut m[2]);
    let mut t = [[0.0; 64]; 3];
    let mut tmp = [0.0; 64];
    let a = mul2(&m[0][..n1], r[0][0].s(), &mut t[0], &mut tmp);
    let b = mul2(&m[1][..n2], r[1][0].s(), &mut t[1], &mut tmp);
    let c = mul2(&m[2][..n3], r[2][0].s(), &mut t[2], &mut tmp);
    negate(&mut t[1][..b]);
    let mut ab = [0.0; 128];
    let nab = sum(&t[0][..a], &t[1][..b], &mut ab);
    sum(&ab[..nab], &t[2][..c], out)
}

fn rows3(p0: &[f64; 3], q: &[f64; 3]) -> [E2; 3] {
    [
        E2::diff(q[0], p0[0]),
        E2::diff(q[1], p0[1]),
        E2::diff(q[2], p0[2]),
    ]
}

/// Sign of det[p1 - p0; p2 - p0; p3 - p0] in exact arithmetic.
pub fn orient3d_exact(p0: &[f64; 3], p1: &[f64; 3], p2: &[f64; 3], p3: &[f64; 3]) -> i32 {
    let (a1, a2, a3) = (rows3(p0, p1), rows3(p0, p2), rows3(p0, p3));
    let mut d = [0.0; 192];
    let n = det3([&a1, &a2, &a3], &mut d);
    sign(&d[..n])
}

/// True if p0, p1, p2 are collinear (exactly): every 2x2 minor of
/// [p1 - p0; p2 - p0] is zero.
pub fn collinear3d(p0: &[f64; 3], p1: &[f64; 3], p2: &[f64; 3]) -> bool {
    for (i, j) in [(0usize, 1usize), (0, 2), (1, 2)] {
        let a = E2::diff(p1[i], p0[i]);
        let b = E2::diff(p1[j], p0[j]);
        let c = E2::diff(p2[i], p0[i]);
        let d = E2::diff(p2[j], p0[j]);
        let mut m = [0.0; 16];
        let n = minor(&a, &d, &b, &c, &mut m);
        if sign(&m[..n]) != 0 {
            return false;
        }
    }
    true
}

/// Filter for side4h. Returns `Some(sign)` when certified.
///
/// Error bound. Every entry a_ij is one rounded subtraction of doubles, so it
/// carries a relative error of at most u. Each monomial of r carries 13
/// rounding factors: its four entries (three coordinate differences and the
/// height difference a_i4, one rounding each), the 2x2 product and
/// subtraction, the product by a first-column entry, two additions in the 3x3
/// sum, the product by a_i4 and three additions in the 4-term sum. So
/// |fl(r) - r| <= gamma_13 * P where P is the permanent (the same expression on
/// absolute values, exact inputs) and gamma_13 = 13u / (1 - 13u). The
/// permanent computed in floating point underestimates P by at most a factor
/// (1 - gamma_13), so 16 u * fl(P) is a valid bound with margin. Delta4 is a 3x3 determinant of rounded
/// differences: Shewchuk's orient3d bound applies to it.
#[inline]
fn side4h_filter(p: [&[f64; 3]; 5], h: [f64; 5]) -> Option<i32> {
    let p0 = p[0];
    let mut a = [[0.0f64; 4]; 4];
    for i in 0..4 {
        let q = p[i + 1];
        a[i][0] = q[0] - p0[0];
        a[i][1] = q[1] - p0[1];
        a[i][2] = q[2] - p0[2];
        a[i][3] = h[0] - h[i + 1];
    }
    // 2x2 minors of columns (1, 2) for row pairs, and their permanents.
    #[inline(always)]
    fn m2(a: &[[f64; 4]; 4], r: usize, s: usize) -> (f64, f64) {
        let x = a[r][1] * a[s][2];
        let y = a[r][2] * a[s][1];
        (x - y, x.abs() + y.abs())
    }
    let (m01, pm01) = m2(&a, 0, 1);
    let (m02, pm02) = m2(&a, 0, 2);
    let (m03, pm03) = m2(&a, 0, 3);
    let (m12, pm12) = m2(&a, 1, 2);
    let (m13, pm13) = m2(&a, 1, 3);
    let (m23, pm23) = m2(&a, 2, 3);
    // Delta_k: rows other than k-1, expanded along column 0.
    // det[r; s; t] = a_r0 * m_st - a_s0 * m_rt + a_t0 * m_rs.
    let d1 = a[1][0] * m23 - a[2][0] * m13 + a[3][0] * m12;
    let d2 = a[0][0] * m23 - a[2][0] * m03 + a[3][0] * m02;
    let d3 = a[0][0] * m13 - a[1][0] * m03 + a[3][0] * m01;
    let d4 = a[0][0] * m12 - a[1][0] * m02 + a[2][0] * m01;
    let pd1 = a[1][0].abs() * pm23 + a[2][0].abs() * pm13 + a[3][0].abs() * pm12;
    let pd2 = a[0][0].abs() * pm23 + a[2][0].abs() * pm03 + a[3][0].abs() * pm02;
    let pd3 = a[0][0].abs() * pm13 + a[1][0].abs() * pm03 + a[3][0].abs() * pm01;
    let pd4 = a[0][0].abs() * pm12 + a[1][0].abs() * pm02 + a[2][0].abs() * pm01;
    let r = d1 * a[0][3] - d2 * a[1][3] + d3 * a[2][3] - d4 * a[3][3];
    let pr = pd1 * a[0][3].abs() + pd2 * a[1][3].abs() + pd3 * a[2][3].abs() + pd4 * a[3][3].abs();
    if !(pr.is_finite() && pd4.is_finite()) || pd4 <= TINY || pr <= TINY {
        return None;
    }
    let b4 = O3D_ERRBOUND * pd4;
    let br = SIDE4H_ERRBOUND * pr;
    if (d4 > b4 || -d4 > b4) && (r > br || -r > br) {
        return Some(sgn(d4) * sgn(r));
    }
    None
}

/// Exact side4h with Simulation of Simplicity (see the module
/// documentation), on `scratch` (grown to [`SIDE4H_SCRATCH`] on first use).
/// `idx` are the priorities of p0..p4: a smaller index is perturbed more.
fn side4h_exact(
    p: [&[f64; 3]; 5],
    h: [f64; 5],
    idx: [u32; 5],
    stats: &mut PredicateStats,
    scratch: &mut Vec<f64>,
) -> i32 {
    stats.side4h_exact += 1;
    let a1 = rows3(p[0], p[1]);
    let a2 = rows3(p[0], p[2]);
    let a3 = rows3(p[0], p[3]);
    let a4 = rows3(p[0], p[4]);
    let hd = [
        E2::diff(h[0], h[1]),
        E2::diff(h[0], h[2]),
        E2::diff(h[0], h[3]),
        E2::diff(h[0], h[4]),
    ];
    let mut d = [[0.0; 192]; 4];
    let mut dn = [0usize; 4];
    dn[0] = det3([&a2, &a3, &a4], &mut d[0]);
    dn[1] = det3([&a1, &a3, &a4], &mut d[1]);
    dn[2] = det3([&a1, &a2, &a4], &mut d[2]);
    dn[3] = det3([&a1, &a2, &a3], &mut d[3]);
    let s4 = sign(&d[3][..dn[3]]);
    // Geogram asserts s4 != 0 (the tetrahedron is not flat). No flat
    // tetrahedron was found on the coordinates this module triangulates
    // (see delaunay3.rs), so this is a guard: answer "no conflict" rather
    // than abort if one is ever tested.
    if s4 == 0 {
        return 1;
    }
    if scratch.len() < SIDE4H_SCRATCH {
        scratch.resize(SIDE4H_SCRATCH, 0.0);
    }
    // r = D1 a14 - D2 a24 + D3 a34 - D4 a44.
    let (u, rest) = scratch.split_at_mut(4 * 768);
    let (tmp, rest) = rest.split_at_mut(768);
    let (s12, rest) = rest.split_at_mut(1536);
    let (s34, rest) = rest.split_at_mut(1536);
    let r = &mut rest[..3072];
    let mut un = [0usize; 4];
    for k in 0..4 {
        let uk = &mut u[768 * k..768 * (k + 1)];
        un[k] = mul2(&d[k][..dn[k]], hd[k].s(), uk, tmp);
        if k % 2 == 1 {
            negate(&mut uk[..un[k]]);
        }
    }
    let n12 = sum(&u[..un[0]], &u[768..768 + un[1]], s12);
    let n34 = sum(&u[1536..1536 + un[2]], &u[2304..2304 + un[3]], s34);
    let nr = sum(&s12[..n12], &s34[..n34], r);
    let rs = sign(&r[..nr]);
    if rs != 0 {
        return s4 * rs;
    }
    stats.side4h_sos += 1;
    let mut order = [0usize, 1, 2, 3, 4];
    order.sort_by_key(|&k| idx[k]);
    for &k in &order {
        match k {
            0 => {
                // z = (D2 - D1) + (D4 - D3) = -dr/dh0
                let mut n1 = [0.0; 192];
                n1[..dn[0]].copy_from_slice(&d[0][..dn[0]]);
                negate(&mut n1[..dn[0]]);
                let mut n3 = [0.0; 192];
                n3[..dn[2]].copy_from_slice(&d[2][..dn[2]]);
                negate(&mut n3[..dn[2]]);
                let mut z1 = [0.0; 384];
                let mut z2 = [0.0; 384];
                let mut z = [0.0; 768];
                let a = sum(&d[1][..dn[1]], &n1[..dn[0]], &mut z1);
                let b = sum(&d[3][..dn[3]], &n3[..dn[2]], &mut z2);
                let c = sum(&z1[..a], &z2[..b], &mut z);
                let zs = sign(&z[..c]);
                if zs != 0 {
                    return s4 * zs;
                }
            }
            1 => {
                let s = sign(&d[0][..dn[0]]);
                if s != 0 {
                    return s4 * s;
                }
            }
            2 => {
                let s = sign(&d[1][..dn[1]]);
                if s != 0 {
                    return -s4 * s;
                }
            }
            3 => {
                let s = sign(&d[2][..dn[2]]);
                if s != 0 {
                    return s4 * s;
                }
            }
            // -dr/dh4 = -Delta4, times sign(Delta4): always negative.
            _ => return -1,
        }
    }
    unreachable!("the term of p4 always decides")
}

/// Geogram's side4h with Simulation of Simplicity: negative iff p4 is in
/// conflict with the tetrahedron p0..p3 (positively oriented or not; see
/// the module documentation). `idx` are the five sites' priorities, `scratch`
/// a buffer the exact path reuses across calls.
#[inline]
pub fn side4h_sos(
    p: [&[f64; 3]; 5],
    h: [f64; 5],
    idx: [u32; 5],
    stats: &mut PredicateStats,
    scratch: &mut Vec<f64>,
) -> i32 {
    stats.side4h_calls += 1;
    if let Some(s) = side4h_filter(p, h) {
        return s;
    }
    side4h_exact(p, h, idx, stats, scratch)
}

#[cfg(test)]
pub(crate) mod reference {
    //! The allocating forms of the exact predicates, written directly from
    //! the formulas with [`Expansion`]: the references the fast paths are
    //! tested against.
    use super::super::expansion::Expansion;

    fn det3(a: &[[Expansion; 3]; 3]) -> Expansion {
        let m1 = a[1][1].mul(&a[2][2]).sub(&a[1][2].mul(&a[2][1]));
        let m2 = a[0][1].mul(&a[2][2]).sub(&a[0][2].mul(&a[2][1]));
        let m3 = a[0][1].mul(&a[1][2]).sub(&a[0][2].mul(&a[1][1]));
        a[0][0]
            .mul(&m1)
            .sub(&a[1][0].mul(&m2))
            .add(&a[2][0].mul(&m3))
    }

    fn row(q: &[f64; 3], p0: &[f64; 3]) -> [Expansion; 3] {
        [
            Expansion::diff(q[0], p0[0]),
            Expansion::diff(q[1], p0[1]),
            Expansion::diff(q[2], p0[2]),
        ]
    }

    pub fn orient3d(p0: &[f64; 3], p1: &[f64; 3], p2: &[f64; 3], p3: &[f64; 3]) -> i32 {
        det3(&[row(p1, p0), row(p2, p0), row(p3, p0)]).sign()
    }

    /// (Delta1..Delta4, r) of the module documentation.
    pub fn side4h_terms(p: [&[f64; 3]; 5], h: [f64; 5]) -> ([Expansion; 4], Expansion) {
        let a: Vec<[Expansion; 3]> = (1..5).map(|i| row(p[i], p[0])).collect();
        let d = [
            det3(&[a[1].clone(), a[2].clone(), a[3].clone()]),
            det3(&[a[0].clone(), a[2].clone(), a[3].clone()]),
            det3(&[a[0].clone(), a[1].clone(), a[3].clone()]),
            det3(&[a[0].clone(), a[1].clone(), a[2].clone()]),
        ];
        let r = d[0]
            .mul(&Expansion::diff(h[0], h[1]))
            .sub(&d[1].mul(&Expansion::diff(h[0], h[2])))
            .add(&d[2].mul(&Expansion::diff(h[0], h[3])))
            .sub(&d[3].mul(&Expansion::diff(h[0], h[4])));
        (d, r)
    }

    /// The exact unperturbed sign (0 on a tie).
    pub fn side4h(p: [&[f64; 3]; 5], h: [f64; 5]) -> i32 {
        let (d, r) = side4h_terms(p, h);
        d[3].sign() * r.sign()
    }

    /// The perturbed sign by the definition: the heights h_k - eps^(k+1)
    /// with k the priority rank, r expanded in eps (r is affine in the
    /// heights, so the coefficient of eps^(k+1) is -dr/dh_k).
    pub fn side4h_sos(p: [&[f64; 3]; 5], h: [f64; 5], idx: [u32; 5]) -> i32 {
        let (d, r) = side4h_terms(p, h);
        let s4 = d[3].sign();
        if r.sign() != 0 {
            return s4 * r.sign();
        }
        // dr/dh_k
        let dr = [
            d[0].sub(&d[1]).add(&d[2]).sub(&d[3]),
            d[0].clone().negate(),
            d[1].clone(),
            d[2].clone().negate(),
            d[3].clone(),
        ];
        let mut order = [0usize, 1, 2, 3, 4];
        order.sort_by_key(|&k| idx[k]);
        for k in order {
            let s = dr[k].clone().negate().sign();
            if s != 0 {
                return s4 * s;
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
    fn orient_filter_agrees_with_exact_near_degenerate() {
        let mut rng = Rng(12345);
        for i in 0..200_000 {
            let p0 = [rng.next(), rng.next(), rng.next()];
            let p1 = [rng.next(), rng.next(), rng.next()];
            let p2 = [rng.next(), rng.next(), rng.next()];
            // p3 on (or within a few ulps of) the plane of p0, p1, p2.
            let s = rng.next();
            let t = rng.next();
            let mut p3 = [0.0; 3];
            for d in 0..3 {
                p3[d] = p0[d] + s * (p1[d] - p0[d]) + t * (p2[d] - p0[d]);
                if i % 3 == 0 {
                    p3[d] += (rng.next() - 0.5) * 1e-15;
                }
            }
            let want = reference::orient3d(&p0, &p1, &p2, &p3);
            assert_eq!(orient3d(&p0, &p1, &p2, &p3), want, "case {i}");
            assert_eq!(orient3d_exact(&p0, &p1, &p2, &p3), want, "case {i}");
        }
    }

    #[test]
    fn side4h_filter_agrees_with_exact_near_cospherical() {
        let mut rng = Rng(987_654_321);
        let mut stats = PredicateStats::default();
        let mut scratch = Vec::new();
        let mut certified = 0;
        for i in 0..200_000 {
            // Points on the unit sphere (rounded), heights |p|^2 rounded,
            // plus a few ulps of noise on some heights.
            let mut p = [[0.0f64; 3]; 5];
            let mut h = [0.0f64; 5];
            for k in 0..5 {
                let z = 2.0 * rng.next() - 1.0;
                let phi = std::f64::consts::TAU * rng.next();
                let r = (1.0 - z * z).sqrt();
                p[k] = [r * phi.cos(), r * phi.sin(), z];
                h[k] = p[k][0] * p[k][0] + p[k][1] * p[k][1] + p[k][2] * p[k][2];
                if i % 2 == 0 {
                    h[k] += (rng.next() - 0.5) * 4e-16;
                }
            }
            let refs = [&p[0], &p[1], &p[2], &p[3], &p[4]];
            if let Some(s) = side4h_filter(refs, h) {
                certified += 1;
                assert_eq!(s, reference::side4h(refs, h), "case {i}");
            }
            let s = side4h_sos(refs, h, [0, 1, 2, 3, 4], &mut stats, &mut scratch);
            assert_eq!(
                s,
                reference::side4h_sos(refs, h, [0, 1, 2, 3, 4]),
                "case {i}"
            );
        }
        assert!(certified > 1000);
    }

    #[test]
    fn exact_path_and_perturbation_match_the_definition() {
        // Integer grid points (exact ties everywhere) and random points with
        // quarter weights: the fast exact path and its SoS cascade against
        // the perturbation expanded from its definition.
        let mut rng = Rng(31337);
        let mut scratch = Vec::new();
        let mut st = PredicateStats::default();
        for i in 0..100_000 {
            let mut p = [[0.0f64; 3]; 5];
            let mut h = [0.0f64; 5];
            for k in 0..5 {
                for d in 0..3 {
                    p[k][d] = if i % 2 == 0 {
                        (rng.bits() % 4) as f64
                    } else {
                        rng.next()
                    };
                }
                h[k] = p[k][0] * p[k][0] + p[k][1] * p[k][1] + p[k][2] * p[k][2]
                    - if i % 3 == 0 {
                        (rng.bits() % 3) as f64 * 0.25
                    } else {
                        0.0
                    };
            }
            let r = [&p[0], &p[1], &p[2], &p[3], &p[4]];
            if reference::orient3d(r[0], r[1], r[2], r[3]) == 0 {
                continue;
            }
            let mut idx = [0u32; 5];
            for x in &mut idx {
                *x = (rng.bits() % 1000) as u32;
            }
            // distinct priorities
            for k in 0..5 {
                idx[k] = idx[k] * 8 + k as u32;
            }
            assert_eq!(
                orient3d_exact(r[0], r[1], r[2], r[3]),
                reference::orient3d(r[0], r[1], r[2], r[3])
            );
            let want = reference::side4h_sos(r, h, idx);
            assert_ne!(want, 0);
            assert_eq!(
                side4h_exact(r, h, idx, &mut st, &mut scratch),
                want,
                "case {i}"
            );
            assert_eq!(
                side4h_sos(r, h, idx, &mut st, &mut scratch),
                want,
                "case {i}"
            );
        }
        assert!(st.side4h_sos > 100);
    }

    #[test]
    fn conflict_sign_convention() {
        // Positively oriented unit tetrahedron; its centroid is in conflict
        // (inside the circumsphere), a far point is not.
        let p0 = [0.0, 0.0, 0.0];
        let p1 = [1.0, 0.0, 0.0];
        let p2 = [0.0, 1.0, 0.0];
        let p3 = [0.0, 0.0, 1.0];
        assert_eq!(orient3d(&p0, &p1, &p2, &p3), 1);
        let hh = |p: &[f64; 3]| p[0] * p[0] + p[1] * p[1] + p[2] * p[2];
        let inside = [0.25, 0.25, 0.25];
        let outside = [3.0, 3.0, 3.0];
        let mut st = PredicateStats::default();
        let mut sc = Vec::new();
        let s_in = side4h_sos(
            [&p0, &p1, &p2, &p3, &inside],
            [hh(&p0), hh(&p1), hh(&p2), hh(&p3), hh(&inside)],
            [0, 1, 2, 3, 4],
            &mut st,
            &mut sc,
        );
        let s_out = side4h_sos(
            [&p0, &p1, &p2, &p3, &outside],
            [hh(&p0), hh(&p1), hh(&p2), hh(&p3), hh(&outside)],
            [0, 1, 2, 3, 4],
            &mut st,
            &mut sc,
        );
        assert_eq!(s_in, -1);
        assert_eq!(s_out, 1);
        assert!(sc.is_empty(), "the filter decided both; no scratch needed");
    }

    /// p1..p4 coplanar (z = 0) with equal heights H and h0 = 0, p0 off the
    /// plane: r = (h0 - H) (Delta1 - Delta2 + Delta3 - Delta4) and the sum
    /// is the orientation of p1..p4, 0, so r = 0 exactly for every H and the
    /// perturbation decides, from terms that do not involve the heights.
    fn tie_with_heights(hh: f64, heavy_first: bool) -> ([[f64; 3]; 5], [f64; 5]) {
        let p = [
            [0.25, 0.5, 1.0],
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [1.0, 1.0, 0.0],
        ];
        let h = if heavy_first {
            [hh, 0.0, 0.0, 0.0, 0.0]
        } else {
            [0.0, hh, hh, hh, hh]
        };
        (p, h)
    }

    const PRIORITIES: [[u32; 5]; 6] = [
        [0, 1, 2, 3, 4],
        [4, 3, 2, 1, 0],
        [1, 0, 3, 2, 4],
        [2, 4, 0, 1, 3],
        [3, 2, 4, 0, 1],
        [4, 0, 1, 2, 3],
    ];

    #[test]
    fn exact_path_decides_ties_up_to_the_top_of_the_height_range() {
        // The scaling of mod.rs keeps every height at or below 2^995 (see
        // `scaled_to_exact_range`); up to there the exact path must give the
        // answer it gives at unit heights.
        for heavy_first in [false, true] {
            for idx in PRIORITIES {
                let (p, h1) = tie_with_heights(1.0, heavy_first);
                let pr = [&p[0], &p[1], &p[2], &p[3], &p[4]];
                let want = reference::side4h_sos(pr, h1, idx);
                assert_ne!(want, 0);
                for e in [1, 100, 500, 900, 990, 994, 995] {
                    let (_, h) = tie_with_heights(2f64.powi(e), heavy_first);
                    let mut st = PredicateStats::default();
                    let mut sc = Vec::new();
                    let got = side4h_sos(pr, h, idx, &mut st, &mut sc);
                    assert_eq!(st.side4h_sos, 1, "2^{e}: decided by the perturbation");
                    assert_eq!(got, want, "2^{e} {idx:?} heavy_first={heavy_first}");
                }
            }
        }
    }

    #[test]
    #[should_panic(expected = "non-finite")]
    fn exact_path_beyond_the_height_range_is_refused_in_tests() {
        // At 2^998 Dekker's split of the height difference overflows
        // (2^998 (2^27 + 1) > 2^1024) and the expansions turn to NaN, whose
        // sign would read as -1. The scaling never produces such heights;
        // test builds stop instead of answering.
        let (p, h) = tie_with_heights(2f64.powi(998), true);
        let mut st = PredicateStats::default();
        let mut sc = Vec::new();
        side4h_sos(
            [&p[0], &p[1], &p[2], &p[3], &p[4]],
            h,
            [0, 1, 2, 3, 4],
            &mut st,
            &mut sc,
        );
    }

    #[test]
    fn collinear_is_exact() {
        assert!(collinear3d(&[0.0; 3], &[0.5, 1.0, 1.5], &[1.0, 2.0, 3.0]));
        assert!(collinear3d(&[0.0; 3], &[1.0, 2.0, 3.0], &[2.0, 4.0, 6.0]));
        assert!(!collinear3d(&[0.0; 3], &[1.0, 2.0, 3.0], &[2.0, 4.0, 6.5]));
    }
}
