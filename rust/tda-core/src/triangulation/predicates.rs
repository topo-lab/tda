//! Exact geometric predicates on doubles: a floating-point filter with a
//! proven error bound and, when the filter cannot certify the sign, integers
//! of a fixed size (`grid.rs`), which hold the points of ordinary inputs, or
//! an exact fallback for all: expansion arithmetic (`expansion.rs`) for the
//! orientation, integers of any size (`integers.rs`) for the lifted test.
//!
//! Conventions follow Geogram's PCK (Bruno Levy, Inria, BSD-3-Clause; see
//! THIRD_PARTY_LICENSES.md):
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
//!   exact `h_i = |p_i|^2 - w_i` of the caller's points and weights: the
//!   filter reads them about a centre of the whole input (`side4h_terms`),
//!   the exact stage as integers and, for points that need long ones, first
//!   in doubles about p0 (`side4h_near`).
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
//! expression on the given doubles. The integers need nothing else; the
//! orientation's expansions need that no exact intermediate overflows or
//! underflows. `exact_range_scale` in `mod.rs` keeps the coordinates below 2,
//! where every intermediate is finite. A product is exact while its exact
//! value is a multiple of 2^-1074, and every component is a multiple of the
//! lowest set bits of its factors, so the orientations are exact if
//! L_x L_y L_z >= 2^-1074 (the triangulations refuse inputs that fail it).
//! Products use Dekker's split, not FMA, so every target gives the same bits.

use super::expansion::fixed::{diff, mul2, negate, sign, sum};
use super::grid;
use crate::lanes::Real;

/// Unit roundoff of a double, 2^-53.
const U: f64 = 1.1102230246251565e-16;

/// Shewchuk's orient3d stage-A bound, (7 + 56 u) u.
const O3D_ERRBOUND: f64 = (7.0 + 56.0 * U) * U;

/// Bound for the lifted determinant r on the approximate heights: 16 u times
/// its permanent (13 rounding factors per monomial; see `side4h_terms`).
const SIDE4H_ERRBOUND: f64 = 16.0 * U;

/// The same on heights about p0: 18 rounding factors ([`side4h_near`]).
const NEAR_ERRBOUND: f64 = 20.0 * U;

/// Below this permanent a relative bound may be broken by underflow; such
/// cases go to the exact path.
const TINY: f64 = 1e-200;

/// The sign of a number other than zero.
#[inline]
fn sgn(x: f64) -> i32 {
    if x > 0.0 {
        1
    } else {
        -1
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

/// The filter of [`orient3d`]: `Some(sign)` when Shewchuk's stage-A bound
/// certifies it (never 0).
#[inline]
pub(crate) fn orient3d_filter(
    p0: &[f64; 3],
    p1: &[f64; 3],
    p2: &[f64; 3],
    p3: &[f64; 3],
) -> Option<i32> {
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
        return Some(sgn(det));
    }
    None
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
    grid::orient3([p0, p1, p2, p3]).unwrap_or_else(|| orient3d_exact(p0, p1, p2, p3))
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
}

/// What the filter knows about the whole input: the centre `c0` of the
/// approximate heights it reads, and `eh`, a bound on twice the error of
/// any of them (see `side4h_terms`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Frame {
    /// A double near the centre of the sites (the centroid rounded to a
    /// multiple of 2^-20 after the scaling, so that on lattices of short
    /// binary fractions the differences to it are exact).
    pub c0: [f64; 3],
    /// `(18 / 16) M`, M the largest computed `|p - c0|^2 + |w|`: added to
    /// every |height difference| in the filter's permanent, it adds
    /// `18 u M` times the sum of the Delta_k permanents to the bound.
    pub eh: f64,
}

impl Frame {
    /// The frame of sites `pts` with weights `w` (`weighted`: not all
    /// equal), and each site's approximate height (see [`Frame::height`]).
    pub fn new(pts: &[[f64; 3]], w: &[f64], weighted: bool) -> (Frame, Vec<f64>) {
        let n = pts.len().max(1) as f64;
        let mut c = [0.0f64; 3];
        for p in pts {
            for d in 0..3 {
                c[d] += p[d];
            }
        }
        let k = 1_048_576.0; // 2^20
        let c0 = c.map(|x| (x / n * k).round() / k);
        let mut frame = Frame { c0, eh: 0.0 };
        let mut m = 0.0f64;
        let mut ht = memory_phase::capacity_vec!(pts.len(), (pts.len()) as u64);
        for (p, &wi) in pts.iter().zip(w) {
            let (h, mag) = frame.height(p, if weighted { wi } else { 0.0 });
            m = m.max(mag);
            ht.push(h);
        }
        frame.eh = 1.125 * m;
        (frame, ht)
    }

    /// The approximate height `fl(fl((dx^2 + dy^2) + dz^2) - w)` of a site,
    /// `d = fl(p - c0)`, and the magnitude `fl(S + |w|)` its error is bounded
    /// by (`S` the computed sum of squares).
    #[inline]
    pub fn height(&self, p: &[f64; 3], w: f64) -> (f64, f64) {
        let dx = p[0] - self.c0[0];
        let dy = p[1] - self.c0[1];
        let dz = p[2] - self.c0[2];
        let s = (dx * dx + dy * dy) + dz * dz;
        (s - w, s + w.abs())
    }
}

/// The filter of [`side4h_sos`]: Delta4, its permanent, r and its permanent
/// for [`side4h_sign`], one test per lane of `T`.
///
/// It reads the approximate heights `ht` of [`Frame::height`] about the
/// centre c0. With H_i = |p_i - c0|^2 - w_i the exact heights about c0,
/// H_i = h_i - 2 c0 . p_i + |c0|^2 differs from h_i = |p_i|^2 - w_i by an
/// affine function of p_i, which does not change the 4x4 determinant r; so
/// r may be taken with the H_i. Their rounding: each `fl(p - c0)` is one
/// rounding, each square carries three factors, the sum of three
/// non-negative squares five, the subtraction of w one more, so
/// |ht_i - H_i| <= gamma_7 (S_i + |w_i|) with S_i the exact sum of squares,
/// and (S_i + |w_i|) <= M (1 + gamma_7) for the computed maximum M: each
/// |ht_i - H_i| is at most 8 u M, a height difference's at most 16 u M.
///
/// Error bound. Taking the ht_i as exact inputs: each entry a_ij one rounded subtraction,
/// each monomial of r 13 rounding factors (four entries, the 2x2 product and
/// subtraction, the product by a first-column entry, two additions in the
/// 3x3 sum, the product by a_i4 and three additions), so |fl(r) - r(ht)| is
/// at most gamma_13 P, P the permanent, and 16 u times the computed
/// permanent bounds it with margin. Then |r(ht) - r(H)| = |sum_k +-Delta_k
/// (e_0 - e_k)| <= 16 u M sum_k |Delta_k|, and |Delta_k| is at most its
/// permanent, which the computed pd_k underestimates by at most a factor
/// (1 - gamma_8): `18 u M` times the sum of the pd_k covers it. That term
/// is folded into the permanent: 16 u times sum_k pd_k (|a_k4| + eh) with
/// eh = (18/16) M, whose evaluation underestimates it by at most a factor
/// (1 - gamma_6), inside the margins of both terms.
/// Delta4 is a 3x3 determinant of rounded differences: Shewchuk's orient3d
/// bound applies to it.
///
/// `a` has the rows `(p_i - p_0, ht_0 - ht_i)`, `size` the `|a_i4| + eh`.
#[inline(always)]
pub(crate) fn side4h_terms<T: Real>(a: &[[T; 4]; 4], size: &[T; 4]) -> [T; 4] {
    // 2x2 minors of columns (1, 2) for row pairs, and their permanents.
    let m2 = |r: usize, s: usize| {
        let x = a[r][1] * a[s][2];
        let y = a[r][2] * a[s][1];
        (x - y, x.abs() + y.abs())
    };
    let (m01, pm01) = m2(0, 1);
    let (m02, pm02) = m2(0, 2);
    let (m03, pm03) = m2(0, 3);
    let (m12, pm12) = m2(1, 2);
    let (m13, pm13) = m2(1, 3);
    let (m23, pm23) = m2(2, 3);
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
    let pr = pd1 * size[0] + pd2 * size[1] + pd3 * size[2] + pd4 * size[3];
    [d4, pd4, r, pr]
}

/// The sign of one test of [`side4h_terms`], when certified.
#[inline(always)]
pub(crate) fn side4h_sign(terms: [f64; 4]) -> Option<i32> {
    certified(terms, SIDE4H_ERRBOUND)
}

/// The sign of Delta4 r, for an error of r of at most `bound` times its
/// permanent.
#[inline(always)]
fn certified([d4, pd4, r, pr]: [f64; 4], bound: f64) -> Option<i32> {
    if !(pr.is_finite() && pd4.is_finite()) || pd4 <= TINY || pr <= TINY {
        return None;
    }
    let b4 = O3D_ERRBOUND * pd4;
    let br = bound * pr;
    if (d4 > b4 || -d4 > b4) && (r > br || -r > br) {
        return Some(sgn(d4) * sgn(r));
    }
    None
}

/// The filter again, with heights about p0. Those about the centre of the
/// whole input have one error for all, which hides what points say that are
/// close together in a large cloud; these have an error that follows their
/// own size.
///
/// With `b_i = p_i - p0`, `h_0 - h_i = (w_i - w_0) - |b_i|^2 - 2 p0 . b_i`,
/// and the last term is a linear function of `b_i`: it does not change r. A
/// computed `|b_i|^2 - (w_i - w_0)` carries at most six rounding factors (two
/// from its entry, the square, two additions, the weights' difference), so a
/// monomial of r carries 18 instead of the 13 of [`side4h_terms`], and
/// 20 u times the permanent of the computed `|b_i|^2 + |w_i - w_0|` bounds the
/// error with margin.
///
/// This takes coordinates below 2 and weights below 2^994, as the
/// triangulations scale their points (`exact_range_scale` in `mod.rs`). Then
/// nothing overflows, and the bits that products lose below 2^-1074 add less
/// than 2^-1060 times the largest of these sums (or 1): nothing next to a
/// permanent above `TINY` times it. With larger coordinates they can decide the
/// sign.
fn side4h_near(p: [&[f64; 3]; 5], w: Option<&[f64; 5]>) -> Option<i32> {
    let mut size = [0.0; 4];
    let a = std::array::from_fn(|i| {
        let b: [f64; 3] = std::array::from_fn(|d| p[i + 1][d] - p[0][d]);
        let square = (b[0] * b[0] + b[1] * b[1]) + b[2] * b[2];
        let weight = w.map_or(0.0, |w| w[i + 1] - w[0]);
        size[i] = square + weight.abs();
        [b[0], b[1], b[2], weight - square]
    });
    let terms = side4h_terms(&a, &size);
    let largest = size.into_iter().fold(1.0, f64::max);
    certified(terms, NEAR_ERRBOUND).filter(|_| terms[3] > TINY * largest)
}

/// The filter for five sites with their heights.
#[cfg(test)]
pub(crate) fn side4h_filter(p: [&[f64; 3]; 5], ht: [f64; 5], eh: f64) -> Option<i32> {
    let a: [[f64; 4]; 4] = std::array::from_fn(|i| {
        let q = p[i + 1];
        [
            q[0] - p[0][0],
            q[1] - p[0][1],
            q[2] - p[0][2],
            ht[0] - ht[i + 1],
        ]
    });
    side4h_sign(side4h_terms(&a, &a.map(|a| a[3].abs() + eh)))
}

/// The tie cascade of the perturbation (see the module documentation):
/// `minus_dr(k)` is the sign of -dr/dh_k for the sites p0..p3 (p4's term,
/// -Delta4, always decides); visited in increasing priority: the index
/// `idx` for [`Tie::Lower`], decreasing lexicographic order of the points
/// for [`Tie::Raise`].
fn cascade(
    p: [&[f64; 3]; 5],
    idx: &[u32; 5],
    s4: i32,
    tie: Tie,
    mut minus_dr: impl FnMut(usize) -> i32,
) -> i32 {
    let mut order = [0usize, 1, 2, 3, 4];
    match tie {
        Tie::Lower => order.sort_by_key(|&k| idx[k]),
        Tie::Raise => order.sort_by(|&i, &j| lexicographic_desc(p[i], p[j])),
    }
    for &k in &order {
        // Lowered heights: the coefficient of eps^(rank+1) in r(eps) is
        // -dr/dh_k; raised heights: +dr/dh_k.
        if k == 4 {
            break;
        }
        let s = minus_dr(k);
        if s != 0 {
            return match tie {
                Tie::Lower => s4 * s,
                Tie::Raise => -s4 * s,
            };
        }
    }
    // The final coefficient gives -s4*s4 for lowered heights.
    match tie {
        Tie::Lower => -1,
        Tie::Raise => 1,
    }
}

/// Decreasing lexicographic order of points (x, then y, then z; -0 = +0).
pub(crate) fn lexicographic_desc(a: &[f64], b: &[f64]) -> std::cmp::Ordering {
    for (x, y) in a.iter().zip(b) {
        if x < y {
            return std::cmp::Ordering::Greater;
        }
        if y < x {
            return std::cmp::Ordering::Less;
        }
    }
    std::cmp::Ordering::Equal
}

/// The exact stage of [`side4h_sos`], after the filter. `idx` are the
/// priorities of p0..p4 for [`Tie::Lower`].
pub(crate) fn side4h_exact(
    p: [&[f64; 3]; 5],
    w: &[f64; 5],
    idx: &[u32; 5],
    lift: Lift,
    stats: &mut PredicateStats,
) -> i32 {
    stats.side4h_exact += 1;
    let w = lift.weighted.then_some(w);
    let s = match grid::lifted3_coarse(p, w) {
        Some(s) => s,
        // Longer integers cost ten times the filter.
        None => match side4h_near(p, w) {
            Some(s) => return s,
            None => grid::lifted3(p, w),
        },
    };
    // Geogram asserts that the tetrahedron is not flat. The triangulation
    // never tests a flat one (its cells are positively oriented in exact
    // arithmetic on the input), so this is a guard: answer "no conflict"
    // rather than abort.
    if s.oriented == 0 {
        return 1;
    }
    if s.r != 0 {
        return s.oriented * s.r;
    }
    stats.side4h_sos += 1;
    cascade(p, idx, s.oriented, lift.tie, |k| s.minus_dr[k])
}

/// The lifted power test with Simulation of Simplicity: negative iff p4 is
/// in conflict with the tetrahedron p0..p3 (positively oriented or not; see
/// the module documentation), for the exact heights |p_i|^2 - w_i. `idx`
/// are the five sites' priorities for [`Tie::Lower`]. The triangulation calls
/// the stages itself with a frame of the whole input; this form makes one for
/// the five sites.
#[cfg(test)]
pub(crate) fn side4h_sos(
    p: [&[f64; 3]; 5],
    w: [f64; 5],
    idx: [u32; 5],
    lift: Lift,
    stats: &mut PredicateStats,
) -> i32 {
    stats.side4h_calls += 1;
    let (frame, ht) = Frame::new(&p.map(|q| *q), &w, lift.weighted);
    let ht: [f64; 5] = std::array::from_fn(|i| ht[i]);
    side4h_filter(p, ht, frame.eh).unwrap_or_else(|| side4h_exact(p, &w, &idx, lift, stats))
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
        // The priority: the index for the lowered heights, the decreasing
        // lexicographic order of the points for the raised ones (CGAL's).
        let mut order = [0usize, 1, 2, 3, 4];
        match tie {
            Tie::Lower => order.sort_by_key(|&k| idx[k]),
            Tie::Raise => {
                order.sort_by(|&i, &j| p[j].partial_cmp(p[i]).expect("finite coordinates"))
            }
        }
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

    fn lift(weighted: bool, tie: Tie) -> Lift {
        Lift { weighted, tie }
    }

    #[test]
    fn coplanar_reference_contracts_all_height_cofactors_are_zero() {
        let p = [
            [0., 0., 0.],
            [1., 0., 0.],
            [0., 1., 0.],
            [1., 1., 0.],
            [2., 3., 0.],
        ];
        for tie in [Tie::Lower, Tie::Raise] {
            assert_eq!(
                reference::side4h_sos(p.each_ref(), [0.; 5], [0, 1, 2, 3, 4], tie),
                0
            );
        }
    }

    #[test]
    fn flat_and_tiny_contracts() {
        let origin = [0.; 3];
        let idx = [0, 1, 2, 3, 4];
        let mut stats = PredicateStats::default();
        let l = lift(false, Tie::Lower);
        let flat = side4h_exact([&origin; 5], &[0.; 5], &idx, l, &mut stats);
        assert_eq!(flat, 1);
        // The orthosphere of these weighted points is the origin. Squaring
        // the tiny displacement of the query in doubles would underflow.
        let q = [
            &origin,
            &[1., 0., 0.],
            &[0., 1., 0.],
            &[0., 0., 1.],
            &[1e-200, 0., 0.],
        ];
        let w = [0., 1., 1., 1., 0.];
        let s = grid::lifted3(q, Some(&w));
        assert_eq!((s.oriented, s.r), (1, 1));
        // Too flat for the filter, and on no grid of a fixed size.
        for near in [2f64.powi(-130), -2f64.powi(-130)] {
            let p = [origin, [1., 0., 1.], [near, 1., 1.], [1., 1., 2.]];
            assert_eq!(grid::orient3(p.each_ref()), None);
            assert_eq!(orient3d(&p[0], &p[1], &p[2], &p[3]), sgn(near));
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
        let mut certified = 0;
        for i in 0..=200_001 {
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
            if i == 200_000 {
                p[3] = p[2];
            }
            if i == 200_001 {
                // Five cube corners share the sphere centred at (1/2,1/2,1/2).
                p = [
                    [0., 0., 0.],
                    [1., 0., 0.],
                    [0., 1., 0.],
                    [0., 0., 1.],
                    [1., 1., 1.],
                ];
                assert_eq!(w, [0.; 5]);
            }
            let weighted = w.iter().any(|&x| x != w[0]);
            let refs = [&p[0], &p[1], &p[2], &p[3], &p[4]];
            if reference::orient3d(refs[0], refs[1], refs[2], refs[3]) == 0 {
                continue;
            }
            let (frame, ht) = Frame::new(&p, &w, weighted);
            let ht: [f64; 5] = std::array::from_fn(|k| ht[k]);
            if let Some(s) = side4h_filter(refs, ht, frame.eh) {
                certified += 1;
                assert_eq!(s, reference::side4h(refs, w), "case {i}");
            }
            if i == 200_001 {
                assert_eq!(reference::side4h(refs, w), 0);
            }
            for tie in [Tie::Lower, Tie::Raise] {
                let want = reference::side4h_sos(refs, w, [0, 1, 2, 3, 4], tie);
                let got = side4h_sos(refs, w, [0, 1, 2, 3, 4], lift(weighted, tie), &mut stats);
                assert_eq!(got, want, "case {i} {tie:?}");
            }
        }
        assert!(certified > 1000);
        assert!(stats.side4h_exact > 1000, "{stats:?}");
    }

    /// Heights about p0 certify no wrong sign, and nearly all signs of points
    /// in general position, whatever the scales. Kinds: every coordinate over
    /// 30 powers of ten; close to a small sphere around the origin, or around
    /// a point as far as the doubles tell the points on it apart.
    #[test]
    fn heights_about_a_point_agree_with_exact_at_every_scale() {
        let mut rng = Rng(20_261_228);
        let mut certified = [0; 3];
        for i in 0..60_000 {
            let kind = i % 3;
            let radius = 10f64.powi(-((i / 3 % 6) as i32) * [0, 5, 2][kind]);
            let centre = [0; 3].map(|_| [0.0, 0.0, rng.next()][kind]);
            let p: [[f64; 3]; 5] = std::array::from_fn(|_| {
                let v = [0; 3].map(|_| 2.0 * rng.next() - 1.0);
                if kind == 0 {
                    return v.map(|x| x.signum() * 10f64.powf(-30.0 * x.abs()));
                }
                let s = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt().max(0.1);
                // (Off the sphere by a few units in the last place, or more.)
                let s = s * (1.0 + [0.0, 1e-15, 1e-12][i / 18 % 3] * rng.next());
                std::array::from_fn(|d| centre[d] + radius * v[d] / s)
            });
            let heavy = [1e-3 * radius * radius, 1.0, 1e270][i / 54 % 3];
            let w = [0; 5].map(|_| heavy * rng.next());
            let w = [None, Some(&w)][i / 9 % 2];
            let r = p.each_ref();
            if let Some(s) = side4h_near(r, w) {
                certified[kind] += 1;
                let want = reference::side4h(r, w.copied().unwrap_or([0.0; 5]));
                assert_eq!(s, want, "{p:?} {w:?}");
            }
        }
        assert!(certified[0] > 19_000, "{certified:?}");
        assert!(certified[1].min(certified[2]) > 10_000, "{certified:?}");
        assert!(certified[1].max(certified[2]) < 19_000, "{certified:?}");
    }

    /// A product of the points' tiny differences is lost in doubles, but a
    /// large weight would make it count.
    #[test]
    fn heights_about_a_point_leave_lost_products_to_integers() {
        let tiny = 2f64.powi(-1000);
        let p = [
            [0.0; 3],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [1.0, 0.5, tiny],
        ];
        let r = p.each_ref();
        let mut w = [0.0; 5];
        assert_eq!(side4h_near(r, Some(&w)), Some(reference::side4h(r, w)));
        w[1] = 2f64.powi(900);
        assert_eq!(side4h_near(r, Some(&w)), None);
        let (idx, l) = ([0, 1, 2, 3, 4], lift(true, Tie::Lower));
        let mut stats = PredicateStats::default();
        let got = side4h_exact(r, &w, &idx, l, &mut stats);
        assert_eq!(got, reference::side4h(r, w));
    }

    #[test]
    fn exact_path_and_perturbation_match_the_definition() {
        // Integer grid points (exact ties everywhere) and random points with
        // quarter weights: the exact path and its perturbation cascade against the perturbation expanded from its
        // definition, for both tie rules.
        let mut rng = Rng(31337);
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
                let l = lift(weighted, tie);
                let mut st1 = PredicateStats::default();
                assert_eq!(
                    side4h_exact(r, &w, &idx, l, &mut st1),
                    want,
                    "case {i} {tie:?}"
                );
                assert_eq!(side4h_sos(r, w, idx, l, &mut st), want, "case {i} {tie:?}");
            }
        }
        assert!(st.side4h_sos > 100 && st.side4h_exact < st.side4h_calls);
    }

    #[test]
    fn exact_heights_differ_from_rounded_ones() {
        // Five points on the sphere x^2 + y^2 + z^2 = 1 + 2^-52, made of
        // doubles whose squares are not doubles: rounding the heights
        // decides a sign the exact heights
        // decide otherwise on some of them.
        let mut rng = Rng(4242);
        let mut differ = 0;
        let mut st = PredicateStats::default();
        for i in 0..20_002 {
            let mut p = [[0.0f64; 3]; 5];
            for q in &mut p {
                let v: [f64; 3] = std::array::from_fn(|_| 2.0 * rng.next() - 1.0);
                let s = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt().max(0.1);
                *q = [v[0] / s, v[1] / s, v[2] / s];
            }
            // Also check the two cases where a rounded-height comparison
            // would be meaningless: a flat base and an exact tie.
            if i == 20_000 {
                p[3] = p[2];
            } else if i == 20_001 {
                p[4] = p[0];
            }
            let r = [&p[0], &p[1], &p[2], &p[3], &p[4]];
            if reference::orient3d(r[0], r[1], r[2], r[3]) == 0 {
                assert_eq!(orient3d_exact(r[0], r[1], r[2], r[3]), 0);
                continue;
            }
            let exact = reference::side4h(r, [0.0; 5]);
            if exact == 0 {
                assert_ne!(
                    reference::side4h_sos(r, [0.; 5], [0, 1, 2, 3, 4], Tie::Lower),
                    0
                );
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
                    lift(false, Tie::Lower),
                    &mut st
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
        let l = lift(false, Tie::Lower);
        let s_in = side4h_sos(
            [&p0, &p1, &p2, &p3, &inside],
            [0.0; 5],
            [0, 1, 2, 3, 4],
            l,
            &mut st,
        );
        let s_out = side4h_sos(
            [&p0, &p1, &p2, &p3, &outside],
            [0.0; 5],
            [0, 1, 2, 3, 4],
            l,
            &mut st,
        );
        assert_eq!(s_in, -1);
        assert_eq!(s_out, 1);
        assert_eq!((st.side4h_calls, st.side4h_exact), (2, 0), "the filter");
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
                    for e in [1, 60, 100, 500, 900, 990, 993, 1023] {
                        let (_, w) = tie_with_weights(2f64.powi(e), heavy_first);
                        let mut st = PredicateStats::default();
                        let got = side4h_sos(pr, w, idx, lift(true, tie), &mut st);
                        assert_eq!(st.side4h_sos, 1, "2^{e}: decided by the perturbation");
                        assert_eq!(got, want, "2^{e} {idx:?} heavy_first={heavy_first}");
                    }
                }
            }
        }
    }

    #[test]
    fn the_integer_path_needs_no_range() {
        // Coordinates whose lowest set bits are far apart (1 and 2^-600):
        // integers of any size decide.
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
        let l = lift(false, Tie::Lower);
        let got = side4h_exact(r, &[0.0; 5], &[0, 1, 2, 3, 4], l, &mut st);
        // The unit cube's circumsphere passes through (1, 1, 1); the tiny
        // offsets put it just outside or inside: the definition decides.
        assert_eq!(
            got,
            reference::side4h_sos(r, [0.0; 5], [0, 1, 2, 3, 4], Tie::Lower)
        );
    }

    #[test]
    fn compress_is_exact() {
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
            // The value of a list of doubles, whatever their overlap.
            let value = |c: &[f64]| {
                c.iter()
                    .fold(Expansion::zero(), |a, &x| a.add(&Expansion::from_f64(x)))
            };
            let want = e.mul(&f);
            let h = want.components();
            let mut c = vec![0.0; h.len()];
            let k = fixed::compress(h, &mut c);
            assert!(c[..k].iter().all(|&x| x != 0.0));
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
