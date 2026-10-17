//! Exact geometric predicates on doubles: a floating-point filter with a
//! proven error bound, and an exact fallback in expansion arithmetic
//! (`expansion.rs`) when the filter cannot certify the sign.
//!
//! Conventions follow Geogram's PCK (Bruno Levy, Inria, BSD-3-Clause; the
//! vendored copy this module replaced):
//!
//! * `orient3d(p0, p1, p2, p3)` is the sign of det[p1 - p0; p2 - p0; p3 - p0].
//! * `side4h(p0..p4, h0..h4)` is Geogram's `side4h_3d_exact_SOS`: with
//!   a_i = p_i - p0 and a_i4 = h0 - h_i (i = 1..4), Delta_k the 3x3
//!   determinants of the a_i omitting row k, and
//!   r = Delta1 a14 - Delta2 a24 + Delta3 a34 - Delta4 a44,
//!   the result is sign(Delta4) sign(r). It is negative when the lifted point
//!   (p4, h4) lies below the hyperplane through the lifted (p0..p3, h0..h3),
//!   i.e. when p4 has negative power distance to the sphere orthogonal to
//!   p0..p3: p4 is in conflict with the tetrahedron. The heights are the
//!   exact `h_i = |p_i|^2 - w_i` of the caller's points and weights (since
//!   2026-10-17; before, heights rounded to doubles): the filter reads them
//!   relative to p0 (`side4h_filter`), the exact stage as expansions or
//!   integers.
//! * Ties (r = 0 exactly) are broken by Simulation of Simplicity on the
//!   heights. It is a consistent perturbation: the height of the site of
//!   priority rank k becomes h - eps^(k+1) ([`Tie::Lower`], Geogram's rule)
//!   or h + eps^(k+1) ([`Tie::Raise`], CGAL's) for one infinitesimal
//!   eps > 0. r is affine in the heights, so r(eps) = r -/+ sum_k (dr/dh_k)
//!   eps^(k+1) exactly; when r = 0 its sign for small eps is that of the
//!   first nonzero -/+ dr/dh_k in priority order, and that is what the
//!   cascade returns, times sign(Delta4). Here
//!   dr/dh0 = Delta1 - Delta2 + Delta3 - Delta4, dr/dh1 = -Delta1,
//!   dr/dh2 = Delta2, dr/dh3 = -Delta3, dr/dh4 = Delta4; the last is never
//!   0, so the cascade always decides.
//!
//! Exactness: for finite doubles every sign below is the exact sign of the
//! expression on the given doubles, provided no exact intermediate overflows
//! or underflows. Overflow: Dekker's split multiplies a factor by 2^27 + 1,
//! so every factor must stay below about 2^996; `exact_range_scale` in
//! `mod.rs` keeps coordinates below 2 and weights below 2^994, where every
//! intermediate is finite (the bound is derived there). Underflow: a product
//! is exact while its exact value is a multiple of 2^-1074. Every component
//! is a multiple of the lowest set bits of its factors, so the orientations
//! are exact if L_x L_y L_z >= 2^-1074 (the triangulations refuse inputs
//! that fail it), and the lifted test's expansions if moreover
//! L_x L_y L_z min(L_h, 1) >= 2^-1074, L_h the lowest set bit of the
//! squares and weights; where that fails the lifted test runs in integers
//! ([`Lift::expansions`]). Products use Dekker's split, not FMA, so every
//! target gives the same bits.

use super::expansion::fixed::{compress, diff, mul, mul2, negate, sign, sum};
use super::expansion::two_product;

/// Unit roundoff of a double, 2^-53.
const U: f64 = 1.1102230246251565e-16;

/// Shewchuk's orient3d stage-A bound, (7 + 56 u) u.
const O3D_ERRBOUND: f64 = (7.0 + 56.0 * U) * U;

/// Bound for the lifted determinant r: 32 u times its permanent (at most 18
/// rounding factors per monomial; see `side4h_filter`).
const SIDE4H_ERRBOUND: f64 = 32.0 * U;

/// Below this permanent a relative bound may be broken by underflow; such
/// cases go to the exact path.
const TINY: f64 = 1e-200;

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

/// How the symbolic perturbation breaks an exact tie of the lifted test: the
/// site of priority rank k (the smaller its priority, the larger its
/// perturbation) has its height h = |p|^2 - w changed by eps^(k+1).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Tie {
    /// Lowered (its weight grows): Geogram's 3D rule, the k-fold and
    /// Delaunay–Čech paths. The tested site, when its own term decides, is
    /// in conflict.
    Lower,
    /// Raised (its weight shrinks): CGAL's rule (`Delaunay_triangulation`
    /// and `Regular_triangulation` of the dD package, the triangulations
    /// under GUDHI's `AlphaComplex`), with the priority the decreasing
    /// lexicographic order of the points; the weighted alpha path. The
    /// tested site, when its own term decides, is not in conflict.
    Raise,
}

/// What the lifted test needs to know about the whole input.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Lift {
    /// Some two weights differ (otherwise they cancel in every test and
    /// are not read).
    pub weighted: bool,
    /// The tie rule.
    pub tie: Tie,
    /// The exact stage may use expansion arithmetic: every product of the
    /// exact lifted test is representable (`mod.rs` checks the lowest set
    /// bits of the scaled input); otherwise it uses arbitrary-precision
    /// integers ([`crate::geometry::exact_int`]).
    pub expansions: bool,
}

/// The filter of [`side4h_sos`]: `Some(sign)` when certified.
///
/// The lifted test in the frame of p0. With a_i = p_i - p0 and the exact
/// heights h_i = |p_i|^2 - w_i, the height difference is
/// h0 - h_i = -(|a_i|^2 - (w_i - w0)) - 2 p0 . a_i. The last term is a
/// combination of the coordinate columns, so it does not change the 4x4
/// determinant r: with l_i = |a_i|^2 - (w_i - w0),
/// r = -(Delta1 l1 - Delta2 l2 + Delta3 l3 - Delta4 l4), computed here from
/// the coordinates and weights alone (no height is rounded, and the result
/// does not depend on where the origin is).
///
/// Error bound. Each entry a_ij is one rounded subtraction (relative error
/// at most u). Each monomial of r carries at most 18 rounding factors: the
/// Delta_k part 8 (three entries, the 2x2 product and subtraction, the
/// product by a first-column entry, two additions), l_i 6 (two from its
/// entry, the square, two additions; with weights one more for the
/// subtraction, the weight difference w_i - w0 two), the product Delta_k l_k
/// (1) and the three additions of r (3). So |fl(r) - r| <= gamma_18 P, with P
/// the permanent: the same expression on absolute values, where |l_i| is
/// replaced by |a_i|^2 + |w_i - w0| (exact entries). The computed permanent
/// underestimates P by at most a factor (1 - gamma_18), so 32 u times it is
/// a valid bound with margin. Delta4 is a 3x3 determinant of rounded
/// differences: Shewchuk's orient3d bound applies to it.
#[inline]
fn side4h_filter(p: [&[f64; 3]; 5], w: [f64; 5], weighted: bool) -> Option<i32> {
    let p0 = p[0];
    let mut a = [[0.0f64; 3]; 4];
    let mut l = [0.0f64; 4];
    let mut pl = [0.0f64; 4];
    for i in 0..4 {
        let q = p[i + 1];
        a[i][0] = q[0] - p0[0];
        a[i][1] = q[1] - p0[1];
        a[i][2] = q[2] - p0[2];
        let sq = a[i][0] * a[i][0] + a[i][1] * a[i][1] + a[i][2] * a[i][2];
        if weighted {
            let wd = w[i + 1] - w[0];
            l[i] = sq - wd;
            pl[i] = sq + wd.abs();
        } else {
            l[i] = sq;
            pl[i] = sq;
        }
    }
    // 2x2 minors of columns (1, 2) for row pairs, and their permanents.
    #[inline(always)]
    fn m2(a: &[[f64; 3]; 4], r: usize, s: usize) -> (f64, f64) {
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
    // -r
    let nr = d1 * l[0] - d2 * l[1] + d3 * l[2] - d4 * l[3];
    let pr = pd1 * pl[0] + pd2 * pl[1] + pd3 * pl[2] + pd4 * pl[3];
    if !(pr.is_finite() && pd4.is_finite()) || pd4 <= TINY || pr <= TINY {
        return None;
    }
    let b4 = O3D_ERRBOUND * pd4;
    let br = SIDE4H_ERRBOUND * pr;
    if (d4 > b4 || -d4 > b4) && (nr > br || -nr > br) {
        return Some(-sgn(d4) * sgn(nr));
    }
    None
}

/// h0 - hk = (|p0|^2 - w0) - (|pk|^2 - wk) exactly for sites `[x, y, z,
/// w]`, compressed into `out` (each square is an exact two-term product; at
/// most 14 components before compression). The weights are left out when
/// `weighted` is false (they are all equal and cancel).
pub(crate) fn height_diff(
    s0: &[f64; 4],
    sk: &[f64; 4],
    weighted: bool,
    out: &mut [f64; 16],
) -> usize {
    let (p0, pk, w0, wk) = (s0, sk, s0[3], sk[3]);
    let mut buf = [[0.0f64; 16]; 2];
    let mut n = 0usize;
    let mut cur = 0usize;
    let add = |buf: &mut [[f64; 16]; 2], cur: &mut usize, n: &mut usize, e: &[f64]| {
        let (src, dst) = if *cur == 0 {
            let (a, b) = buf.split_at_mut(1);
            (&a[0], &mut b[0])
        } else {
            let (a, b) = buf.split_at_mut(1);
            (&b[0], &mut a[0])
        };
        *n = sum(&src[..*n], e, dst);
        *cur ^= 1;
    };
    for d in 0..3 {
        for (x, s) in [(p0[d], 1.0), (pk[d], -1.0)] {
            let (hi, lo) = two_product(x, x);
            let mut e = [0.0f64; 2];
            let mut m = 0;
            if lo != 0.0 {
                e[m] = s * lo;
                m += 1;
            }
            if hi != 0.0 {
                e[m] = s * hi;
                m += 1;
            }
            add(&mut buf, &mut cur, &mut n, &e[..m]);
        }
    }
    if weighted {
        let mut e = [0.0f64; 2];
        let m = diff(wk, w0, &mut e);
        add(&mut buf, &mut cur, &mut n, &e[..m]);
    }
    compress(&buf[cur][..n], out)
}

/// The tie cascade of the perturbation (see the module documentation):
/// `minus_dr(k)` is the sign of -dr/dh_k for the sites p0..p3 (p4's term,
/// -Delta4, always decides); visited in increasing priority.
fn cascade(idx: &[u32; 5], s4: i32, tie: Tie, mut minus_dr: impl FnMut(usize) -> i32) -> i32 {
    let mut order = [0usize, 1, 2, 3, 4];
    order.sort_by_key(|&k| idx[k]);
    for &k in &order {
        // Lowered heights: the coefficient of eps^(rank+1) in r(eps) is
        // -dr/dh_k; raised heights: +dr/dh_k.
        let s = if k == 4 { -s4 } else { minus_dr(k) };
        if s != 0 {
            return match tie {
                Tie::Lower => s4 * s,
                Tie::Raise => -s4 * s,
            };
        }
    }
    unreachable!("the term of p4 always decides")
}

/// Exact side4h with Simulation of Simplicity (see the module
/// documentation), on `scratch` (grown on demand). `idx` are the priorities
/// of p0..p4: a smaller index is perturbed more.
fn side4h_exact(
    p: [&[f64; 3]; 5],
    w: [f64; 5],
    idx: [u32; 5],
    lift: Lift,
    stats: &mut PredicateStats,
    scratch: &mut Vec<f64>,
) -> i32 {
    stats.side4h_exact += 1;
    if !lift.expansions {
        return side4h_exact_int(p, w, idx, lift, stats);
    }
    let a1 = rows3(p[0], p[1]);
    let a2 = rows3(p[0], p[2]);
    let a3 = rows3(p[0], p[3]);
    let a4 = rows3(p[0], p[4]);
    let mut d = [[0.0; 192]; 4];
    let mut dn = [0usize; 4];
    dn[0] = det3([&a2, &a3, &a4], &mut d[0]);
    dn[1] = det3([&a1, &a3, &a4], &mut d[1]);
    dn[2] = det3([&a1, &a2, &a4], &mut d[2]);
    dn[3] = det3([&a1, &a2, &a3], &mut d[3]);
    let s4 = sign(&d[3][..dn[3]]);
    // Geogram asserts s4 != 0 (the tetrahedron is not flat). The
    // triangulation never tests a flat tetrahedron (its cells are
    // positively oriented in exact arithmetic on the input), so this is a
    // guard: answer "no conflict" rather than abort.
    if s4 == 0 {
        return 1;
    }
    // r = D1 a14 - D2 a24 + D3 a34 - D4 a44 with a_k4 = h0 - hk exact.
    let mut hd = [[0.0f64; 16]; 4];
    let mut hn = [0usize; 4];
    for k in 0..4 {
        let s0 = [p[0][0], p[0][1], p[0][2], w[0]];
        let sk = [p[k + 1][0], p[k + 1][1], p[k + 1][2], w[k + 1]];
        hn[k] = height_diff(&s0, &sk, lift.weighted, &mut hd[k]);
    }
    let len: [usize; 4] = std::array::from_fn(|k| 2 * dn[k] * hn[k]);
    let total_u: usize = len.iter().sum();
    let maxlen = *len.iter().max().unwrap_or(&0);
    // The four products, the two partial sums and r, the product's
    // accumulator and one scaled copy of a Delta.
    let need = 3 * total_u + maxlen + 2 * 192;
    if scratch.len() < need {
        scratch.resize(need, 0.0);
    }
    let (u, rest) = scratch.split_at_mut(total_u);
    let (sums, rest) = rest.split_at_mut(2 * total_u);
    let (acc, tmp) = rest.split_at_mut(maxlen);
    let mut un = [0usize; 4];
    let mut off = [0usize; 4];
    let mut o = 0;
    for k in 0..4 {
        off[k] = o;
        let uk = &mut u[o..o + len[k]];
        un[k] = mul(&d[k][..dn[k]], &hd[k][..hn[k]], uk, acc, tmp);
        if k % 2 == 1 {
            negate(&mut uk[..un[k]]);
        }
        o += len[k];
    }
    let (s12, rest) = sums.split_at_mut(len[0] + len[1]);
    let (s34, r) = rest.split_at_mut(len[2] + len[3]);
    let n12 = sum(&u[off[0]..off[0] + un[0]], &u[off[1]..off[1] + un[1]], s12);
    let n34 = sum(&u[off[2]..off[2] + un[2]], &u[off[3]..off[3] + un[3]], s34);
    let r = &mut r[..n12 + n34];
    let nr = sum(&s12[..n12], &s34[..n34], r);
    let rs = sign(&r[..nr]);
    if rs != 0 {
        return s4 * rs;
    }
    stats.side4h_sos += 1;
    cascade(&idx, s4, lift.tie, |k| match k {
        0 => {
            // -dr/dh0 = (D2 - D1) + (D4 - D3)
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
            sign(&z[..c])
        }
        // -dr/dh1 = D1, -dr/dh2 = -D2, -dr/dh3 = D3.
        1 => sign(&d[0][..dn[0]]),
        2 => -sign(&d[1][..dn[1]]),
        _ => sign(&d[2][..dn[2]]),
    })
}

/// [`side4h_exact`] in arbitrary-precision integers, for inputs whose
/// lowest set bits are too far apart for the expansions' products: every
/// coordinate is an integer on the grid 2^e of the five sites' lowest set
/// bit, every weight on 2^(2e).
fn side4h_exact_int(
    p: [&[f64; 3]; 5],
    w: [f64; 5],
    idx: [u32; 5],
    lift: Lift,
    stats: &mut PredicateStats,
) -> i32 {
    use crate::geometry::exact_int::{low_exponent, Int};
    let mut e = i64::MAX;
    for q in p {
        for &x in q {
            if x != 0.0 {
                e = e.min(low_exponent(x));
            }
        }
    }
    if lift.weighted {
        for &x in &w {
            if x != 0.0 {
                e = e.min(low_exponent(x).div_euclid(2));
            }
        }
    }
    if e == i64::MAX {
        e = 0;
    }
    let c: Vec<[Int; 3]> = p
        .iter()
        .map(|q| q.map(|x| Int::from_f64_at(x, e)))
        .collect();
    let a: Vec<[Int; 3]> = (1..5)
        .map(|i| std::array::from_fn(|d| c[i][d].sub(&c[0][d])))
        .collect();
    let det3 = |r: [&[Int; 3]; 3]| -> Int {
        let m1 = r[1][1].mul(&r[2][2]).sub(&r[1][2].mul(&r[2][1]));
        let m2 = r[0][1].mul(&r[2][2]).sub(&r[0][2].mul(&r[2][1]));
        let m3 = r[0][1].mul(&r[1][2]).sub(&r[0][2].mul(&r[1][1]));
        r[0][0]
            .mul(&m1)
            .sub(&r[1][0].mul(&m2))
            .add(&r[2][0].mul(&m3))
    };
    let dl = [
        det3([&a[1], &a[2], &a[3]]),
        det3([&a[0], &a[2], &a[3]]),
        det3([&a[0], &a[1], &a[3]]),
        det3([&a[0], &a[1], &a[2]]),
    ];
    let s4 = dl[3].signum();
    if s4 == 0 {
        return 1;
    }
    let height = |i: usize| -> Int {
        let mut h = c[i][0]
            .mul(&c[i][0])
            .add(&c[i][1].mul(&c[i][1]))
            .add(&c[i][2].mul(&c[i][2]));
        if lift.weighted {
            h = h.sub(&Int::from_f64_at(w[i], 2 * e));
        }
        h
    };
    let h: Vec<Int> = (0..5).map(height).collect();
    let mut r = Int::zero();
    for k in 0..4 {
        let t = dl[k].mul(&h[0].sub(&h[k + 1]));
        r = if k % 2 == 0 { r.add(&t) } else { r.sub(&t) };
    }
    if r.signum() != 0 {
        return s4 * r.signum();
    }
    stats.side4h_sos += 1;
    cascade(&idx, s4, lift.tie, |k| match k {
        0 => dl[1].sub(&dl[0]).add(&dl[3]).sub(&dl[2]).signum(),
        1 => dl[0].signum(),
        2 => -dl[1].signum(),
        _ => dl[2].signum(),
    })
}

/// The lifted power test with Simulation of Simplicity: negative iff p4 is
/// in conflict with the tetrahedron p0..p3 (positively oriented or not; see
/// the module documentation), for the exact heights |p_i|^2 - w_i. `ids`
/// are the five sites' indices and `prio` maps an index to its priority
/// (the index itself when `None`), read only when the filter cannot decide;
/// `scratch` is a buffer the exact path reuses across calls.
#[inline]
pub fn side4h_sos(
    p: [&[f64; 3]; 5],
    w: [f64; 5],
    ids: [u32; 5],
    prio: Option<&[u32]>,
    lift: Lift,
    stats: &mut PredicateStats,
    scratch: &mut Vec<f64>,
) -> i32 {
    stats.side4h_calls += 1;
    if let Some(s) = side4h_filter(p, w, lift.weighted) {
        return s;
    }
    let idx = match prio {
        Some(pr) => ids.map(|v| pr[v as usize]),
        None => ids,
    };
    side4h_exact(p, w, idx, lift, stats, scratch)
}

#[cfg(test)]
pub(crate) mod reference {
    //! The allocating forms of the exact predicates, written directly from
    //! the formulas with [`Expansion`]: the references the fast paths are
    //! tested against.
    use super::super::expansion::Expansion;
    use super::Tie;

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

    /// The exact height |p|^2 - w.
    pub fn height(p: &[f64; 3], w: f64) -> Expansion {
        Expansion::product(p[0], p[0])
            .add(&Expansion::product(p[1], p[1]))
            .add(&Expansion::product(p[2], p[2]))
            .sub(&Expansion::from_f64(w))
    }

    /// (Delta1..Delta4, r) of the module documentation, for the exact
    /// heights |p_i|^2 - w_i.
    pub fn side4h_terms(p: [&[f64; 3]; 5], w: [f64; 5]) -> ([Expansion; 4], Expansion) {
        let a: Vec<[Expansion; 3]> = (1..5).map(|i| row(p[i], p[0])).collect();
        let d = [
            det3(&[a[1].clone(), a[2].clone(), a[3].clone()]),
            det3(&[a[0].clone(), a[2].clone(), a[3].clone()]),
            det3(&[a[0].clone(), a[1].clone(), a[3].clone()]),
            det3(&[a[0].clone(), a[1].clone(), a[2].clone()]),
        ];
        let h: Vec<Expansion> = (0..5).map(|i| height(p[i], w[i])).collect();
        let hd = |k: usize| h[0].sub(&h[k]);
        let r = d[0]
            .mul(&hd(1))
            .sub(&d[1].mul(&hd(2)))
            .add(&d[2].mul(&hd(3)))
            .sub(&d[3].mul(&hd(4)));
        (d, r)
    }

    /// The exact unperturbed sign (0 on a tie).
    pub fn side4h(p: [&[f64; 3]; 5], w: [f64; 5]) -> i32 {
        let (d, r) = side4h_terms(p, w);
        d[3].sign() * r.sign()
    }

    /// The perturbed sign by the definition: the heights h_k -/+ eps^(k+1)
    /// with k the priority rank (lowered for [`Tie::Lower`], raised for
    /// [`Tie::Raise`]), r expanded in eps (r is affine in the heights, so
    /// the coefficient of eps^(k+1) is -/+ dr/dh_k).
    pub fn side4h_sos(p: [&[f64; 3]; 5], w: [f64; 5], idx: [u32; 5], tie: Tie) -> i32 {
        let (d, r) = side4h_terms(p, w);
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
            let s = match tie {
                Tie::Lower => dr[k].clone().negate().sign(),
                Tie::Raise => dr[k].sign(),
            };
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

    fn lift(weighted: bool, tie: Tie, expansions: bool) -> Lift {
        Lift {
            weighted,
            tie,
            expansions,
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
        // Points on the unit sphere (rounded) and, on some cases, an offset
        // of up to 1e3 (the heights' rounding grows with it) and weights of
        // a few ulps: the filter must never certify a wrong sign of the
        // exact heights.
        let mut rng = Rng(987_654_321);
        let mut stats = PredicateStats::default();
        let mut scratch = Vec::new();
        let mut certified = 0;
        for i in 0..200_000 {
            let mut p = [[0.0f64; 3]; 5];
            let mut w = [0.0f64; 5];
            let off = [0.0, 1.0, 1e3][i % 3];
            for k in 0..5 {
                let v: [f64; 3] = std::array::from_fn(|_| 2.0 * rng.next() - 1.0);
                let s = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt().max(0.1);
                p[k] = [off + v[0] / s, off + v[1] / s, v[2] / s];
                if i % 2 == 0 {
                    w[k] = (rng.next() - 0.5) * 4e-16;
                }
            }
            let weighted = w.iter().any(|&x| x != w[0]);
            let refs = [&p[0], &p[1], &p[2], &p[3], &p[4]];
            if reference::orient3d(refs[0], refs[1], refs[2], refs[3]) == 0 {
                continue;
            }
            if let Some(s) = side4h_filter(refs, w, weighted) {
                certified += 1;
                assert_eq!(s, reference::side4h(refs, w), "case {i}");
            }
            for tie in [Tie::Lower, Tie::Raise] {
                let want = reference::side4h_sos(refs, w, [0, 1, 2, 3, 4], tie);
                for expansions in [true, false] {
                    let got = side4h_sos(
                        refs,
                        w,
                        [0, 1, 2, 3, 4],
                        None,
                        lift(weighted, tie, expansions),
                        &mut stats,
                        &mut scratch,
                    );
                    assert_eq!(got, want, "case {i} {tie:?} expansions {expansions}");
                }
            }
        }
        assert!(certified > 1000);
        assert!(stats.side4h_exact > 1000, "{stats:?}");
    }

    #[test]
    fn exact_path_and_perturbation_match_the_definition() {
        // Integer grid points (exact ties everywhere) and random points with
        // quarter weights: the exact path (expansions and integers) and its
        // perturbation cascade against the perturbation expanded from its
        // definition, for both tie rules.
        let mut rng = Rng(31337);
        let mut scratch = Vec::new();
        let mut st = PredicateStats::default();
        for i in 0..100_000 {
            let mut p = [[0.0f64; 3]; 5];
            let mut w = [0.0f64; 5];
            for k in 0..5 {
                for d in 0..3 {
                    p[k][d] = if i % 2 == 0 {
                        (rng.bits() % 4) as f64
                    } else {
                        rng.next()
                    };
                }
                if i % 3 == 0 {
                    w[k] = (rng.bits() % 3) as f64 * 0.25;
                }
            }
            let weighted = w.iter().any(|&x| x != w[0]);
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
            for tie in [Tie::Lower, Tie::Raise] {
                let want = reference::side4h_sos(r, w, idx, tie);
                assert_ne!(want, 0);
                for expansions in [true, false] {
                    let l = lift(weighted, tie, expansions);
                    assert_eq!(
                        side4h_exact(r, w, idx, l, &mut st, &mut scratch),
                        want,
                        "case {i}"
                    );
                    assert_eq!(
                        side4h_sos(r, w, idx, None, l, &mut st, &mut scratch),
                        want,
                        "case {i}"
                    );
                }
            }
        }
        assert!(st.side4h_sos > 100);
    }

    #[test]
    fn exact_heights_differ_from_rounded_ones() {
        // Five points on the sphere x^2 + y^2 + z^2 = 1 + 2^-52, made of
        // doubles whose squares are not doubles: rounding the heights, as the
        // predicates did until 2026-10-17, decides a sign the exact heights
        // decide otherwise on some of them.
        let mut rng = Rng(4242);
        let mut differ = 0;
        let (mut st, mut sc) = (PredicateStats::default(), Vec::new());
        for _ in 0..20_000 {
            let mut p = [[0.0f64; 3]; 5];
            for q in &mut p {
                let v: [f64; 3] = std::array::from_fn(|_| 2.0 * rng.next() - 1.0);
                let s = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt().max(0.1);
                *q = [v[0] / s, v[1] / s, v[2] / s];
            }
            let r = [&p[0], &p[1], &p[2], &p[3], &p[4]];
            if reference::orient3d(r[0], r[1], r[2], r[3]) == 0 {
                continue;
            }
            let exact = reference::side4h(r, [0.0; 5]);
            if exact == 0 {
                continue;
            }
            // The old heights: rounded to doubles, then exact on those.
            let rounded: [f64; 5] =
                std::array::from_fn(|k| p[k][0] * p[k][0] + p[k][1] * p[k][1] + p[k][2] * p[k][2]);
            let (d, _) = reference::side4h_terms(r, [0.0; 5]);
            let hr = |k: usize| super::super::expansion::Expansion::diff(rounded[0], rounded[k]);
            let old = d[3].sign()
                * d[0]
                    .mul(&hr(1))
                    .sub(&d[1].mul(&hr(2)))
                    .add(&d[2].mul(&hr(3)))
                    .sub(&d[3].mul(&hr(4)))
                    .sign();
            if old != exact {
                differ += 1;
            }
            assert_eq!(
                side4h_sos(
                    r,
                    [0.0; 5],
                    [0, 1, 2, 3, 4],
                    None,
                    lift(false, Tie::Lower, true),
                    &mut st,
                    &mut sc
                ),
                exact
            );
        }
        assert!(differ > 100, "{differ}");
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
        let inside = [0.25, 0.25, 0.25];
        let outside = [3.0, 3.0, 3.0];
        let mut st = PredicateStats::default();
        let mut sc = Vec::new();
        let l = lift(false, Tie::Lower, true);
        let s_in = side4h_sos(
            [&p0, &p1, &p2, &p3, &inside],
            [0.0; 5],
            [0, 1, 2, 3, 4],
            None,
            l,
            &mut st,
            &mut sc,
        );
        let s_out = side4h_sos(
            [&p0, &p1, &p2, &p3, &outside],
            [0.0; 5],
            [0, 1, 2, 3, 4],
            None,
            l,
            &mut st,
            &mut sc,
        );
        assert_eq!(s_in, -1);
        assert_eq!(s_out, 1);
        assert!(sc.is_empty(), "the filter decided both; no scratch needed");
    }

    /// p1..p4 cocircular in the plane z = 0, p0 off it, weights W on p1..p4
    /// and 0 on p0 (or the reverse): the lifted p1..p4 lie on a plane of
    /// the lifted space for every W, so r = 0 exactly and the perturbation
    /// decides, from terms that do not involve the heights.
    fn tie_with_weights(ww: f64, heavy_first: bool) -> ([[f64; 3]; 5], [f64; 5]) {
        let p = [
            [0.25, 0.5, 1.0],
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [1.0, 1.0, 0.0],
        ];
        let w = if heavy_first {
            [ww, 0.0, 0.0, 0.0, 0.0]
        } else {
            [0.0, ww, ww, ww, ww]
        };
        (p, w)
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
    fn exact_path_decides_ties_up_to_the_top_of_the_weight_range() {
        // The scaling of mod.rs keeps every weight below 2^994 (see
        // `exact_range_scale`); up to there the exact path must give the
        // answer it gives at unit weights.
        for heavy_first in [false, true] {
            for idx in PRIORITIES {
                for tie in [Tie::Lower, Tie::Raise] {
                    let (p, w1) = tie_with_weights(1.0, heavy_first);
                    let pr = [&p[0], &p[1], &p[2], &p[3], &p[4]];
                    let want = reference::side4h_sos(pr, w1, idx, tie);
                    assert_ne!(want, 0);
                    for e in [1, 100, 500, 900, 990, 993] {
                        let (_, w) = tie_with_weights(2f64.powi(e), heavy_first);
                        for expansions in [true, false] {
                            let mut st = PredicateStats::default();
                            let mut sc = Vec::new();
                            let got = side4h_sos(
                                pr,
                                w,
                                idx,
                                None,
                                lift(true, tie, expansions),
                                &mut st,
                                &mut sc,
                            );
                            assert_eq!(st.side4h_sos, 1, "2^{e}: decided by the perturbation");
                            assert_eq!(got, want, "2^{e} {idx:?} heavy_first={heavy_first}");
                        }
                    }
                }
            }
        }
    }

    #[test]
    #[should_panic(expected = "non-finite")]
    fn exact_path_beyond_the_weight_range_is_refused_in_tests() {
        // At 2^1000 Dekker's split of the height difference overflows
        // (2^1000 (2^27 + 1) > 2^1024) and the expansions turn to NaN, whose
        // sign would read as -1. The scaling never produces such weights;
        // test builds stop instead of answering.
        let (p, w) = tie_with_weights(2f64.powi(1000), true);
        let mut st = PredicateStats::default();
        let mut sc = Vec::new();
        side4h_sos(
            [&p[0], &p[1], &p[2], &p[3], &p[4]],
            w,
            [0, 1, 2, 3, 4],
            None,
            lift(true, Tie::Lower, true),
            &mut st,
            &mut sc,
        );
    }

    #[test]
    fn the_integer_path_needs_no_range() {
        // Coordinates whose lowest set bits are far apart (1 and 2^-600):
        // products of the expansions would underflow; the integer path is
        // exact, and agrees with the expansions where both apply.
        let tiny = 2f64.powi(-600);
        let p = [
            [0.0, 0.0, 0.0],
            [1.0, tiny, 0.0],
            [0.0, 1.0, tiny],
            [tiny, 0.0, 1.0],
            [1.0, 1.0, 1.0],
        ];
        let r = [&p[0], &p[1], &p[2], &p[3], &p[4]];
        let mut st = PredicateStats::default();
        let got = side4h_exact(
            r,
            [0.0; 5],
            [0, 1, 2, 3, 4],
            lift(false, Tie::Lower, false),
            &mut st,
            &mut Vec::new(),
        );
        // The unit cube's circumsphere passes through (1, 1, 1); the tiny
        // offsets put it just outside or inside: the definition decides.
        assert_eq!(
            got,
            reference::side4h_sos(r, [0.0; 5], [0, 1, 2, 3, 4], Tie::Lower)
        );
    }

    #[test]
    fn mul_and_compress_are_exact() {
        use super::super::expansion::fixed;
        use super::super::expansion::Expansion;
        let mut rng = Rng(77);
        for _ in 0..20_000 {
            let mut e = Expansion::zero();
            let mut f = Expansion::zero();
            for _ in 0..1 + rng.bits() % 6 {
                e = e.add(&Expansion::product(
                    rng.next() - 0.5,
                    (rng.next() - 0.5) * 1e8,
                ));
            }
            for _ in 0..1 + rng.bits() % 6 {
                f = f.add(&Expansion::product(rng.next() - 0.5, rng.next() * 1e-8));
            }
            let (ec, fc) = (e.components(), f.components());
            let n = 2 * ec.len() * fc.len();
            let (mut h, mut acc, mut tmp) = (vec![0.0; n], vec![0.0; n], vec![0.0; 2 * ec.len()]);
            // The value of a list of doubles, whatever their overlap.
            let value = |c: &[f64]| {
                c.iter()
                    .fold(Expansion::zero(), |a, &x| a.add(&Expansion::from_f64(x)))
            };
            let m = fixed::mul(ec, fc, &mut h, &mut acc, &mut tmp);
            let want = e.mul(&f);
            assert_eq!(value(&h[..m]).sub(&want).sign(), 0);
            let mut c = vec![0.0; m];
            let k = fixed::compress(&h[..m], &mut c);
            assert!(k <= m && c[..k].iter().all(|&x| x != 0.0));
            assert_eq!(value(&c[..k]).sub(&want).sign(), 0);
            assert_eq!(fixed::sign(&c[..k]), want.sign());
        }
    }

    #[test]
    fn collinear_is_exact() {
        assert!(collinear3d(&[0.0; 3], &[0.5, 1.0, 1.5], &[1.0, 2.0, 3.0]));
        assert!(collinear3d(&[0.0; 3], &[1.0, 2.0, 3.0], &[2.0, 4.0, 6.0]));
        assert!(!collinear3d(&[0.0; 3], &[1.0, 2.0, 3.0], &[2.0, 4.0, 6.5]));
    }
}
