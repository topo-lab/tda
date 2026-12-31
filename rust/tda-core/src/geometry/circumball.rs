//! Smallest enclosing balls of simplices in R^D, `D` from 1 to 4, with a
//! stated accuracy: the values of the full Čech complex ([`super::cech`])
//! and of the Delaunay–Čech complex (`crate::alpha::delaunay_cech`).
//!
//! # Accuracy contract
//!
//! [`Ball::radius`] is the radius of the smallest ball enclosing the
//! simplex's vertices within [`RADIUS_RELATIVE_BOUND`] = 2^-44 of it,
//! relatively, when that radius's nearest double is in [2^-1021, 2^1023),
//! and that nearest double (ties to even, `+inf` beyond the range)
//! otherwise; never NaN, for every finite input. [`contains`] is exact.
//!
//! # The value rule, decided exactly
//!
//! For a simplex `s` and a vertex `v` of it, if `v` lies in the smallest
//! ball of `s` without `v` (closed), that ball is the smallest ball of `s`
//! (it encloses `s`, and no ball enclosing `s` is smaller); otherwise `v`
//! is on the boundary of the smallest ball of `s`. The smallest ball of a
//! point set is the circumscribed ball (centre in the affine hull) of an
//! affinely independent subset, its support, which it encloses. So:
//!
//! 1. the facets are tried in a fixed order (the one omitting the last
//!    vertex first) and the first whose ball contains the omitted vertex,
//!    tested exactly ([`contains`]), gives its ball, copied;
//! 2. otherwise every vertex is on the boundary, and `s` is affinely
//!    independent (dependent points always have a vertex outside the
//!    support, whose facet passes test 1): the ball is the circumscribed
//!    ball of `s` ([`circumball`]).
//!
//! Each ball keeps its support (vertex ids), which the exact test reads.
//!
//! One choice among the values the contract allows: in case 2, when the
//! circumscribed radius exceeds the largest facet value by no more than
//! their two error bounds (the arithmetic cannot resolve the exact gap) and
//! the facet value is provably within 2^-44 of the exact radius, the
//! simplex takes that facet value ([`snap_to_facet`]). An exact tie of the
//! ideal configuration that the input's rounding split (a symmetric
//! polytope, a decimal lattice) then stays a tie instead of a class of an
//! ulp or two in the diagram. The ball itself (centre, support) stays the
//! simplex's, so the containment decisions remain exact.
//!
//! # The circumscribed ball
//!
//! With `v_i = p_i - p_0` (`i = 1..K`) the rows of a `K x D` matrix `V`,
//! `b_i = |v_i|^2` and `M = V V^T`, the centre is `p_0 + x` with `2 M l = b`,
//! `x = V^T l`, and `r^2 = |x|^2 = b^T adj(M) b / (4 det M)`. By the
//! Cauchy–Binet formula both are sums of squares of minors of `V`:
//!
//! * `den = det M = sum_T D_T^2` over the `K`-subsets `T` of the columns,
//!   `D_T = det V[:, T]`;
//! * `N = b^T adj(M) b = sum_S y_S^2` over the `(K-1)`-subsets `S`, `y_S =
//!   sum_i (-1)^i b_i m_{i,S}`, `m_{i,S} = det V[rows except i, S]`;
//! * `2 den x_c = X_c = sum_(S without c) y_S w_{S,c}`, `w_{S,c} = sum_i
//!   (-1)^i v_{i,c} m_{i,S}` (`+-D_T` for `T = S + c`).
//!
//! So `r^2 = N / (4 den)` with no subtraction of nearly equal squared terms:
//! a thin simplex makes the minors small, not the sums. (For `K = D = 3`
//! these are the cross products of `geometry::power_sphere`; for `K = 2`,
//! `y = b_1 v_2 - b_2 v_1` and the 2 x 2 minors of `v_1, v_2`.) Three
//! tiers, each run only when the one before cannot certify the radius:
//!
//! 1. Double, on the differences scaled by a power of two (largest in
//!    [1, 2)), with an a-priori bound: a straight-line program of `+`, `-`,
//!    `*` whose monomials see at most `k` roundings is within `gamma_k =
//!    k u / (1 - k u)` of its absolute-value program ([25](https://topolab.ai/tda/docs/references/#higham-2002),
//!    §3.1 and Lemma 3.3), plus an absolute term for underflow; a sum of
//!    squares of quantities each known within `e` is within `sum e (2 |y| +
//!    e)` plus its own roundings and underflows. If `r^2` is certified within
//!    1.5 2^-44, the radius `sqrt(r^2)` is within 2^-44.
//! 2. The same formulas in double-double on the exact differences (unit
//!    2^-100 per operation; [27](https://topolab.ai/tda/docs/references/#joldes-muller-and-popescu-2017)), the same kind of bound.
//! 3. Exact integers ([`super::exact_int`]): every coordinate is an integer
//!    on the grid `2^e` of the lowest set bit among the simplex's
//!    coordinates; `M`, `adj M`, `N` and `det M` are integers; `r^2` is
//!    rounded once, and the radius is its square root, or, where `r^2` is
//!    far from 1 in the double range, the nearest double of the exact square
//!    root ([`round_sqrt_quotient`]).
//!
//! An edge's ball is the diametral ball: `|a - b| / 2`, all terms positive,
//! certified in double unless the squared length leaves [2^-1000, 2^1000]
//! (then exact). Then `0.5 sqrt(|a - b|^2)` is the value the builders always
//! computed, bit for bit.
//!
//! # The exact containment test
//!
//! `q` lies in the ball of support `p_0, ..., p_K` iff `|u - x|^2 <= |x|^2`
//! with `u = q - p_0`, that is `Q = det(M) |u|^2 - a^T adj(M) b <= 0` with
//! `a_i = v_i . u` (`det M > 0`). Each ball keeps a centre, a squared radius
//! and bounds on their errors (absolute, per coordinate and on `r^2`); the
//! filter decides `|q - c|^2 - r^2` against those bounds and the roundings
//! of the test itself, and `Q` is computed in exact integers when it cannot.

// Index loops over the coordinates and rows mirror the formulas above.
#![allow(clippy::needless_range_loop)]

use super::exact_int::{low_exponent, round_quotient, Int};
use crate::triangulation::expansion::{two_diff, two_product, two_sum};
use core::cmp::Ordering;

/// The largest dimension of this module.
pub const MAX_DIM: usize = 4;
/// Most support points of a ball.
pub const SUPPORT_CAP: usize = MAX_DIM + 1;

/// The relative accuracy of [`Ball::radius`] in the normal range.
pub const RADIUS_RELATIVE_BOUND: f64 = 1.0 / 17_592_186_044_416.0; // 2^-44

/// What tiers 1 and 2 must certify of `r^2` (relatively): then `sqrt(r^2)`,
/// rounded, is within half of it plus one rounding, below 2^-44.
const R2_TARGET: f64 = 1.5 * RADIUS_RELATIVE_BOUND;

/// The unit roundoff, 2^-53.
const U: f64 = 1.0 / 9_007_199_254_740_992.0;

/// The unit of tier 2 (each double-double operation below is within 2^-100
/// of its exact result, relatively).
const UDD: f64 = 1.0 / 1_267_650_600_228_229_401_496_703_205_376.0; // 2^-100

/// `gamma_k`, rounded up (k <= 64).
#[inline(always)]
fn gamma(k: f64) -> f64 {
    k * U * (1.0 + 128.0 * U)
}

/// `gamma_k` of tier 2.
#[inline(always)]
fn gamma_dd(k: f64) -> f64 {
    k * UDD * (1.0 + 128.0 * UDD)
}

/// Inflation of a bound computed in rounded arithmetic (its own few dozen
/// roundings, each within `u`, together within 2^-46).
const INFLATE: f64 = 1.0 + 1.0 / 1_099_511_627_776.0; // 1 + 2^-40

/// The absolute term for underflow in scaled units (every scaled difference
/// below 2): a product that underflows is off by at most 2^-1074, its
/// cofactors in these formulas are below 2^20, over fewer than 2^10
/// operations. The products of the last step, the squares in `N` and `den`,
/// have no cofactor: the bounds of the two sums count 2^-1000 for them. (For a
/// thin simplex they underflow long before the area or the volume does.)
const ABS_UNIT: f64 = 9.332636185032189e-302; // 2^-1000

/// 2^-1021 and 2^1023: a radius in this range is returned within the
/// relative bound; outside, the exact tier gives the nearest double.
const SAFE_LO: f64 = f64::from_bits(0x0020_0000_0000_0000);
const SAFE_HI: f64 = f64::from_bits(0x7FE0_0000_0000_0000);

/// The squared lengths at which an edge is certified in double.
const EDGE_LO: f64 = 9.332636185032189e-302; // 2^-1000
const EDGE_HI: f64 = 1.0715086071862673e301; // 2^1000

/// A ball's filter is used when its squared radius and centre are in
/// [2^-900, 2^900] (no overflow, underflow far below its bounds).
const FILTER_LO: f64 = 1.183_052_186_166_774_7e-271; // 2^-900
const FILTER_HI: f64 = 8.452_712_498_170_644e270; // 2^900

/// The smallest positive subnormal, as a bound on one underflowing rounding.
const TINY: f64 = f64::from_bits(1); // 2^-1074

/// The ball of a simplex as the Čech rule keeps it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Ball<const D: usize> {
    /// The radius (the filtration value; see the module's contract).
    pub radius: f64,
    /// An absolute bound on the distance of `radius` to the exact radius of the
    /// simplex's smallest enclosing ball.
    pub radius_error_bound: f64,
    /// The centre, a double near the exact one.
    pub center: [f64; D],
    /// The squared radius, a double near the exact one.
    pub r2: f64,
    /// An absolute bound on the distance of every centre coordinate to the exact one;
    /// `+inf` when the filter is not used (then [`contains`] is exact
    /// throughout).
    pub center_error_bound: f64,
    /// An absolute bound on the distance of `r2` to the exact squared radius.
    pub squared_radius_error_bound: f64,
    /// The support: the vertex ids whose circumscribed ball this is.
    pub support: [u32; SUPPORT_CAP],
    /// The number of support points (1 to `D + 1`).
    pub len: usize,
}

impl<const D: usize> Ball<D> {
    /// Doubles per ball in a flat witness buffer ([`Ball::write`]).
    pub const WITNESS_LEN: usize = 6 + D + SUPPORT_CAP;

    /// Writes the ball into `w` ([`Ball::WITNESS_LEN`] doubles): radius,
    /// `r2`, `center_error_bound`, `squared_radius_error_bound`, the support length, `radius_error_bound`, the centre, the support
    /// ids (exact as doubles).
    #[inline(always)]
    pub fn write(&self, w: &mut [f64]) {
        w[0] = self.radius;
        w[1] = self.r2;
        w[2] = self.center_error_bound;
        w[3] = self.squared_radius_error_bound;
        w[4] = self.len as f64;
        w[5] = self.radius_error_bound;
        w[6..6 + D].copy_from_slice(&self.center);
        for (o, &s) in w[6 + D..6 + D + SUPPORT_CAP].iter_mut().zip(&self.support) {
            *o = f64::from(s);
        }
    }

    /// Reads a ball written by [`Ball::write`].
    #[inline(always)]
    pub fn read(w: &[f64]) -> Self {
        let mut center = [0.0; D];
        center.copy_from_slice(&w[6..6 + D]);
        let mut support = [0u32; SUPPORT_CAP];
        for (s, &x) in support.iter_mut().zip(&w[6 + D..6 + D + SUPPORT_CAP]) {
            *s = x as u32;
        }
        Ball {
            radius: w[0],
            radius_error_bound: w[5],
            center,
            r2: w[1],
            center_error_bound: w[2],
            squared_radius_error_bound: w[3],
            support,
            len: w[4] as usize,
        }
    }

    /// Turns the filter off when its numbers are out of its range.
    #[inline(always)]
    fn checked(mut self) -> Self {
        let in_range = (FILTER_LO..=FILTER_HI).contains(&self.r2)
            && self.center.iter().all(|c| c.abs() <= FILTER_HI)
            && self.center_error_bound.is_finite()
            && self.squared_radius_error_bound.is_finite();
        if !in_range {
            self.center_error_bound = f64::INFINITY;
        }
        self
    }
}

#[inline(always)]
fn pt<const D: usize>(points: &[f64], v: u32) -> [f64; D] {
    let mut p = [0.0; D];
    p.copy_from_slice(&points[v as usize * D..(v as usize + 1) * D]);
    p
}

/// `2^k` for `|k| <= 1022`.
#[inline(always)]
fn pow2(k: i32) -> f64 {
    f64::from_bits(((1023 + k) as u64) << 52)
}

/// `x 2^e` in steps that are exact while the result stays normal.
#[inline(always)]
fn scale2(x: f64, e: i32) -> f64 {
    let mut v = x;
    let mut e = e;
    while e > 1000 {
        v *= pow2(1000);
        e -= 1000;
    }
    while e < -1000 {
        v *= pow2(-1000);
        e += 1000;
    }
    v * pow2(e)
}

/// `(2^-s, s)` with `m 2^-s` in [1, 2), for a normal `m > 0` whose exponent
/// is at most 1022; `None` otherwise.
#[inline(always)]
fn unit_scale(m: f64) -> Option<(f64, i32)> {
    let field = ((m.to_bits() >> 52) & 0x7ff) as i32;
    if field == 0 || field >= 0x7fe {
        return None;
    }
    let s = field - 1023;
    Some((pow2(-s), s))
}

#[inline(always)]
fn fmax(a: f64, b: f64) -> f64 {
    if a > b {
        a
    } else {
        b
    }
}

// ---------------------------------------------------------------------------
// The value rule.
// ---------------------------------------------------------------------------

/// The ball of the vertex `v`: radius 0.
#[inline]
pub fn vertex_ball<const D: usize>(points: &[f64], v: u32) -> Ball<D> {
    let mut support = [0u32; SUPPORT_CAP];
    support[0] = v;
    Ball {
        radius: 0.0,
        radius_error_bound: 0.0,
        center: pt::<D>(points, v),
        r2: 0.0,
        center_error_bound: f64::INFINITY,
        squared_radius_error_bound: 0.0,
        support,
        len: 1,
    }
}

/// The ball of the edge `{a, b}`: the diametral ball, radius `|a - b| / 2`
/// (the vertex's ball when the points are equal).
#[inline]
pub fn edge_ball<const D: usize>(points: &[f64], a: u32, b: u32) -> Ball<D> {
    let (p, q) = (pt::<D>(points, a), pt::<D>(points, b));
    if p == q {
        return vertex_ball(points, a);
    }
    let mut d2 = 0.0f64;
    let mut center = [0.0f64; D];
    let mut cm = 0.0f64;
    for c in 0..D {
        let d = p[c] - q[c];
        d2 += d * d;
        center[c] = 0.5 * (p[c] + q[c]);
        cm = fmax(cm, center[c].abs());
    }
    if !(EDGE_LO..=EDGE_HI).contains(&d2) {
        return exact_edge(points, a, b);
    }
    let mut support = [0u32; SUPPORT_CAP];
    support[0] = a;
    support[1] = b;
    // d2: each square sees the difference's rounding twice and its own once,
    // the sum D - 1 more (gamma_(D+2)); squares that underflow are off by at
    // most 2^-1074 each. r2 = d2 / 4 is exact (d2 >= 2^-1000).
    let r2 = d2 / 4.0;
    let (radius, radius_error_bound) = edge_radius::<D>(d2);
    Ball {
        radius,
        radius_error_bound,
        center,
        r2,
        center_error_bound: cm * U * INFLATE + 2.0 * TINY,
        squared_radius_error_bound: (gamma((D + 2) as f64) * r2 + D as f64 * TINY) * INFLATE,
        support,
        len: 2,
    }
    .checked()
}

/// The radius of the ball of an edge with the square `d2` of its length, and
/// its bound: d2 is within gamma_(D+2) (plus D 2^-1074, below 2^-74 of it), its
/// square root within half that, plus one rounding.
#[inline(always)]
fn edge_radius<const D: usize>(d2: f64) -> (f64, f64) {
    let radius = 0.5 * d2.sqrt();
    let error = (0.5 * gamma((D + 2) as f64) + U) * radius * INFLATE + TINY;
    (radius, error)
}

/// Whether `q` lies in the closed ball, decided exactly.
#[inline]
pub fn contains<const D: usize>(points: &[f64], ball: &Ball<D>, q: u32) -> bool {
    let qp = pt::<D>(points, q);
    if ball.len == 1 {
        return qp == pt::<D>(points, ball.support[0]);
    }
    if ball.center_error_bound.is_finite() {
        // |q - c|^2 - r2 with d = q - c rounded: within gamma_(D+2) (dd +
        // r2) of its value at the computed centre and r2, which move it by
        // at most 2 center_error_bound |d|_1 + D center_error_bound^2 + squared_radius_error_bound.
        let mut dd = 0.0f64;
        let mut l1 = 0.0f64;
        for c in 0..D {
            let d = qp[c] - ball.center[c];
            dd += d * d;
            l1 += d.abs();
        }
        let val = dd - ball.r2;
        let center_error_bound = ball.center_error_bound;
        let bound = (gamma((D + 2) as f64) * (dd + ball.r2)
            + 2.0 * center_error_bound * l1
            + D as f64 * center_error_bound * center_error_bound
            + ball.squared_radius_error_bound)
            * INFLATE
            + 8.0 * TINY;
        if val > bound {
            return false;
        }
        if val < -bound {
            return true;
        }
    }
    exact_contains::<D>(points, &ball.support[..ball.len], q)
}

/// The rule for a simplex of at least three vertices: `facet_ball(j)` is
/// the ball of the facet omitting `s[j]`; the facets are tried for `j = m -
/// 1` down to 0, else the circumscribed ball of `s`.
#[inline]
pub fn simplex_ball<const D: usize>(
    points: &[f64],
    s: &[u32],
    mut facet_ball: impl FnMut(usize) -> Ball<D>,
) -> Ball<D> {
    let (mut top, mut top_err) = (f64::NEG_INFINITY, 0.0);
    for j in (0..s.len()).rev() {
        let f = facet_ball(j);
        if contains(points, &f, s[j]) {
            return f;
        }
        if f.radius > top {
            (top, top_err) = (f.radius, f.radius_error_bound);
        }
    }
    circumscribed(points, s, top, top_err)
}

/// [`simplex_ball`] of the triangle `s`, whose facets are edges, from the
/// squares of their lengths, where these decide. The ball of an edge contains
/// the third vertex iff its square is at least the sum of the other two, which
/// can hold for the longest edge only. Each square is within gamma_(D+2) of its
/// value; the sum and the difference take three roundings more.
pub fn triangle_ball<const D: usize>(points: &[f64], s: [u32; 3]) -> Option<Ball<D>> {
    let p = s.map(|v| pt::<D>(points, v));
    let square = |i: usize, j: usize| {
        let mut d2 = 0.0f64;
        for c in 0..D {
            let d = p[i][c] - p[j][c];
            d2 += d * d;
        }
        d2
    };
    let (a, b, c) = (square(0, 1), square(0, 2), square(1, 2));
    let longest = fmax(a, fmax(b, c));
    let sum = a + b + c;
    let excess = 2.0 * longest - sum;
    let certain = excess.abs() > gamma((3 * D + 12) as f64) * sum;
    if !certain || longest > EDGE_HI || [a, b, c].iter().any(|&d2| d2 < EDGE_LO) {
        return None;
    }
    if excess < 0.0 {
        let (top, top_err) = edge_radius::<D>(longest);
        return Some(circumscribed(points, &s, top, top_err));
    }
    let [i, j] = if a == longest {
        [0, 1]
    } else {
        [usize::from(b != longest), 2]
    };
    Some(edge_ball(points, s[i], s[j]))
}

/// Rule 2: the circumscribed ball of `s`, with the value `top` of its largest
/// facet where [`snap_to_facet`] says so.
#[inline(never)]
pub fn circumscribed<const D: usize>(points: &[f64], s: &[u32], top: f64, top_err: f64) -> Ball<D> {
    let mut ball = circumball(points, s);
    snap_to_facet(&mut ball, top, top_err);
    ball
}

/// Rule 2's value when the gap to the largest facet value `top` (known
/// within `top_err`) is within the two error bounds, so that the arithmetic
/// cannot tell the exact radius from the facet's: `top` itself, so that a
/// simplex whose exact radius exceeds a facet's by less than the
/// arithmetic's error (an exact tie of the ideal configuration that the
/// input's rounding split) gets its facet's value, not one a few units in
/// the last place above it (a class of that length in the diagram). With
/// `r` the exact radius and `r_f <= r` the facet's, `|top - r| <= top_err +
/// (r - r_f) <= (b - top) + e_b + 2 top_err`; the value moves only when that
/// is within 2^-44 of `r` too, and the ball (centre, support) stays the
/// simplex's for the containment tests.
#[inline]
pub fn snap_to_facet<const D: usize>(b: &mut Ball<D>, top: f64, top_err: f64) {
    const LO: f64 = f64::from_bits(0x0030_0000_0000_0000); // 2^-1020
    const HI: f64 = f64::from_bits(0x7FD0_0000_0000_0000); // 2^1022
    if !(b.radius > top) || !(LO..=HI).contains(&top) || !(b.radius <= HI) {
        return;
    }
    // Only a gap the arithmetic cannot resolve: within the two error bounds,
    // and of at most two ulps (the radii are within an ulp or so in the
    // common case; the bounds are a priori and wider).
    let gap = b.radius - top;
    let ulp = f64::from_bits(b.radius.to_bits() + 1) - b.radius;
    if gap > b.radius_error_bound + top_err || gap > 2.0 * ulp {
        return;
    }
    let err = (gap + b.radius_error_bound + 2.0 * top_err) * INFLATE;
    if err
        <= RADIUS_RELATIVE_BOUND
            * (b.radius - b.radius_error_bound)
            * (1.0 - 1.0 / 1_099_511_627_776.0)
    {
        b.radius = top;
        b.radius_error_bound = err;
    }
}

/// The circumscribed ball of the affinely independent vertices `s` (2 to
/// `D + 1` of them), centre in their affine hull. The rule calls it only on
/// such sets; on any other set (affinely dependent, or more than `D + 1`
/// points) it returns the smallest enclosing ball, found exactly.
///
/// The vertices are taken in lexicographic order of their coordinates (ties
/// to the smaller id), so that the ball's bits depend on where the vertices
/// are, not on how they are numbered (an edge's are symmetric already).
pub fn circumball<const D: usize>(points: &[f64], s: &[u32]) -> Ball<D> {
    let k = s.len() - 1;
    if k == 0 {
        return vertex_ball(points, s[0]);
    }
    if k == 1 {
        return edge_ball(points, s[0], s[1]);
    }
    if k > D {
        return exact_meb::<D>(points, s);
    }
    let mut ids = [0u32; SUPPORT_CAP];
    ids[..=k].copy_from_slice(s);
    let before = |a: u32, b: u32| {
        let (pa, pb) = (pt::<D>(points, a), pt::<D>(points, b));
        for c in 0..D {
            if pa[c] != pb[c] {
                return pa[c] < pb[c];
            }
        }
        a < b
    };
    for i in 1..=k {
        let v = ids[i];
        let mut j = i;
        while j > 0 && before(v, ids[j - 1]) {
            ids[j] = ids[j - 1];
            j -= 1;
        }
        ids[j] = v;
    }
    let s = &ids[..=k];
    // The early returns leave 2 <= k <= D. The support buffer
    // holds at most five points, so the remaining rank is four.
    match k {
        2 => tiered::<D, 2>(points, s),
        3 => tiered::<D, 3>(points, s),
        _ => tiered::<D, 4>(points, s),
    }
}

// ---------------------------------------------------------------------------
// Tiers 1 and 2: the minors.
// ---------------------------------------------------------------------------

/// The ring operations the formulas use.
trait Num: Copy {
    fn zero() -> Self;
    fn add(self, o: Self) -> Self;
    fn sub(self, o: Self) -> Self;
    fn mul(self, o: Self) -> Self;
}

impl Num for f64 {
    #[inline(always)]
    fn zero() -> Self {
        0.0
    }
    #[inline(always)]
    fn add(self, o: Self) -> Self {
        self + o
    }
    #[inline(always)]
    fn sub(self, o: Self) -> Self {
        self - o
    }
    #[inline(always)]
    fn mul(self, o: Self) -> Self {
        self * o
    }
}

/// The absolute-value program: the same operations on magnitudes, with
/// every subtraction an addition.
#[derive(Clone, Copy, Debug)]
struct Abs(f64);

impl Num for Abs {
    #[inline(always)]
    fn zero() -> Self {
        Abs(0.0)
    }
    #[inline(always)]
    fn add(self, o: Self) -> Self {
        Abs(self.0 + o.0)
    }
    #[inline(always)]
    fn sub(self, o: Self) -> Self {
        Abs(self.0 + o.0)
    }
    #[inline(always)]
    fn mul(self, o: Self) -> Self {
        Abs(self.0 * o.0)
    }
}

/// The absolute-value program and the largest value it takes at any step
/// (operands and results).
#[derive(Clone, Copy, Debug)]
struct AbsMax(f64, f64);

impl Num for AbsMax {
    #[inline(always)]
    fn zero() -> Self {
        AbsMax(0.0, 0.0)
    }
    #[inline(always)]
    fn add(self, o: Self) -> Self {
        let r = self.0 + o.0;
        AbsMax(r, fmax(fmax(self.1, o.1), r))
    }
    #[inline(always)]
    fn sub(self, o: Self) -> Self {
        self.add(o)
    }
    #[inline(always)]
    fn mul(self, o: Self) -> Self {
        let r = self.0 * o.0;
        AbsMax(r, fmax(fmax(self.1, o.1), r))
    }
}

/// A double-double `hi + lo` with `hi = fl(hi + lo)` (the operations of
/// `geometry::power_sphere`'s tier 2).
#[derive(Clone, Copy, Debug, Default)]
struct Dd(f64, f64);

#[inline(always)]
fn fast_two_sum(a: f64, b: f64) -> Dd {
    let s = a + b;
    Dd(s, b - (s - a))
}

impl Num for Dd {
    #[inline(always)]
    fn zero() -> Self {
        Dd(0.0, 0.0)
    }
    #[inline(always)]
    fn add(self, y: Dd) -> Dd {
        // AccurateDWPlusDW (Joldes, Muller, Popescu, Algorithm 6): 3u^2.
        let (sh, sl) = two_sum(self.0, y.0);
        let (th, tl) = two_sum(self.1, y.1);
        let v = fast_two_sum(sh, sl + th);
        fast_two_sum(v.0, tl + v.1)
    }
    #[inline(always)]
    fn sub(self, y: Dd) -> Dd {
        self.add(Dd(-y.0, -y.1))
    }
    #[inline(always)]
    fn mul(self, y: Dd) -> Dd {
        // DWTimesDW1 (ibid., Algorithm 10): 7u^2.
        let (ch, cl1) = two_product(self.0, y.0);
        let cl2 = self.0 * y.1 + self.1 * y.0;
        fast_two_sum(ch, cl1 + cl2)
    }
}

impl Dd {
    #[inline(always)]
    fn div(self, y: Dd) -> Dd {
        // DWDivDW2 (ibid., Algorithm 17): 15u^2.
        let th = self.0 / y.0;
        let r = y.mul(Dd(th, 0.0));
        let (ph, pl) = two_diff(self.0, r.0);
        let dl = (self.1 - r.1) + pl;
        let d = ph + dl;
        fast_two_sum(th, d / y.0)
    }
}

/// The `r`-subsets of `{0, .., n - 1}` as bitmasks, increasing, `n <= 4`.
const fn subsets(n: usize, r: usize) -> &'static [u8] {
    match (n, r) {
        (_, 0) => &[0],
        (1, 1) => &[1],
        (2, 1) => &[1, 2],
        (2, 2) => &[3],
        (3, 1) => &[1, 2, 4],
        (3, 2) => &[3, 5, 6],
        (3, 3) => &[7],
        (4, 1) => &[1, 2, 4, 8],
        (4, 2) => &[3, 5, 6, 9, 10, 12],
        (4, 3) => &[7, 11, 13, 14],
        (4, 4) => &[15],
        _ => &[],
    }
}

/// The set bits of a mask, increasing, and their count.
#[inline(always)]
fn bits(mask: u8) -> ([usize; 4], usize) {
    let mut out = [0usize; 4];
    let mut n = 0;
    let mut m = mask;
    while m != 0 {
        out[n] = m.trailing_zeros() as usize;
        n += 1;
        m &= m - 1;
    }
    (out, n)
}

/// `det V[rows, cols]` (`rows` and `cols` of the same length, 1 to 3),
/// Laplace along the first row.
#[inline(always)]
fn minor<N: Num>(v: &[[N; MAX_DIM]; MAX_DIM], rows: &[usize], cols: &[usize]) -> N {
    match rows.len() {
        1 => v[rows[0]][cols[0]],
        2 => v[rows[0]][cols[0]]
            .mul(v[rows[1]][cols[1]])
            .sub(v[rows[0]][cols[1]].mul(v[rows[1]][cols[0]])),
        _ => {
            let (r0, r) = (rows[0], &rows[1..3]);
            let m0 = minor(v, r, &[cols[1], cols[2]]);
            let m1 = minor(v, r, &[cols[0], cols[2]]);
            let m2 = minor(v, r, &[cols[0], cols[1]]);
            v[r0][cols[0]]
                .mul(m0)
                .sub(v[r0][cols[1]].mul(m1))
                .add(v[r0][cols[2]].mul(m2))
        }
    }
}

/// `y_S`, `w_{S,c}` and `D_T` of the module documentation for `k` rows in
/// R^d (`2 <= k <= d <= 4`), the `S` in the order of `subsets(d, k - 1)`.
struct Terms<N> {
    /// `y_S`.
    y: [N; 6],
    /// `w_{S,c}` (zero when `c` is in `S`).
    w: [[N; MAX_DIM]; 6],
    /// `D_T = w_{T - max T, max T}`, `T` in the order of `subsets(d, k)`.
    dt: [N; 6],
}

/// [`Terms`] of the rows `v` (the first `k` rows, the first `d` columns
/// used). Always inlined, so that constant `d` and `k` unroll it (tier 1);
/// the rare paths call it through [`terms_cold`].
#[inline(always)]
fn terms<N: Num>(v: &[[N; MAX_DIM]; MAX_DIM], d: usize, k: usize) -> Terms<N> {
    let mut b = [N::zero(); MAX_DIM];
    for i in 0..k {
        let mut s = v[i][0].mul(v[i][0]);
        for c in 1..d {
            s = s.add(v[i][c].mul(v[i][c]));
        }
        b[i] = s;
    }
    let mut out = Terms {
        y: [N::zero(); 6],
        w: [[N::zero(); MAX_DIM]; 6],
        dt: [N::zero(); 6],
    };
    let ss = subsets(d, k - 1);
    for (si, &smask) in ss.iter().enumerate() {
        let (cols, _) = bits(smask);
        let cols = &cols[..k - 1];
        let mut m = [N::zero(); MAX_DIM];
        for i in 0..k {
            let mut rows = [0usize; 3];
            let mut at = 0;
            for r in 0..k {
                if r != i {
                    rows[at] = r;
                    at += 1;
                }
            }
            m[i] = minor(v, &rows[..k - 1], cols);
        }
        let mut y = b[0].mul(m[0]);
        for i in 1..k {
            let t = b[i].mul(m[i]);
            y = if i % 2 == 1 { y.sub(t) } else { y.add(t) };
        }
        out.y[si] = y;
        for c in 0..d {
            if smask >> c & 1 == 1 {
                continue;
            }
            let mut w = v[0][c].mul(m[0]);
            for i in 1..k {
                let t = v[i][c].mul(m[i]);
                w = if i % 2 == 1 { w.sub(t) } else { w.add(t) };
            }
            out.w[si][c] = w;
        }
    }
    for (ti, &tmask) in subsets(d, k).iter().enumerate() {
        let c = 7 - tmask.leading_zeros() as usize; // max T
        let smask = tmask & !(1u8 << c);
        let si = ss.iter().position(|&x| x == smask).unwrap_or(0);
        out.dt[ti] = out.w[si][c];
    }
    out
}

/// [`terms`] as one function per number type (runtime `d` and `k`).
#[inline(never)]
fn terms_cold<N: Num>(v: &[[N; MAX_DIM]; MAX_DIM], d: usize, k: usize) -> Terms<N> {
    terms(v, d, k)
}

/// [`minor`] on rows of constant size (tier 1).
#[inline(always)]
fn minor_k<N: Num, const D: usize, const K: usize>(
    v: &[[N; D]; K],
    rows: &[usize],
    cols: &[usize],
) -> N {
    match rows.len() {
        1 => v[rows[0]][cols[0]],
        2 => v[rows[0]][cols[0]]
            .mul(v[rows[1]][cols[1]])
            .sub(v[rows[0]][cols[1]].mul(v[rows[1]][cols[0]])),
        _ => {
            let (r0, r) = (rows[0], &rows[1..3]);
            let m0 = minor_k(v, r, &[cols[1], cols[2]]);
            let m1 = minor_k(v, r, &[cols[0], cols[2]]);
            let m2 = minor_k(v, r, &[cols[0], cols[1]]);
            v[r0][cols[0]]
                .mul(m0)
                .sub(v[r0][cols[1]].mul(m1))
                .add(v[r0][cols[2]].mul(m2))
        }
    }
}

/// [`Terms`] on arrays of constant size (tier 1, unrolled).
struct TermsK<N, const D: usize> {
    /// `y_S`.
    y: [N; 6],
    /// `w_{S,c}` (zero when `c` is in `S`).
    w: [[N; D]; 6],
    /// `D_T = w_{T - max T, max T}`, `T` in the order of `subsets(D, K)`.
    dt: [N; 6],
    /// `(-1)^i m_{i,S}`, so that `y_S(c) = sum_i cs[S][i] c_i` for any
    /// right-hand side `c` (the refinement's residual).
    cs: [[N; MAX_DIM]; 6],
}

#[inline(always)]
fn terms_k<N: Num, const D: usize, const K: usize>(v: &[[N; D]; K]) -> TermsK<N, D> {
    let mut b = [N::zero(); K];
    for i in 0..K {
        let mut s = v[i][0].mul(v[i][0]);
        for c in 1..D {
            s = s.add(v[i][c].mul(v[i][c]));
        }
        b[i] = s;
    }
    let mut out = TermsK {
        y: [N::zero(); 6],
        w: [[N::zero(); D]; 6],
        dt: [N::zero(); 6],
        cs: [[N::zero(); MAX_DIM]; 6],
    };
    let ss = subsets(D, K - 1);
    for (si, &smask) in ss.iter().enumerate() {
        let (cols, _) = bits(smask);
        let cols = &cols[..K - 1];
        let mut m = [N::zero(); K];
        for i in 0..K {
            let mut rows = [0usize; 3];
            let mut at = 0;
            for r in 0..K {
                if r != i {
                    rows[at] = r;
                    at += 1;
                }
            }
            m[i] = minor_k(v, &rows[..K - 1], cols);
            out.cs[si][i] = if i % 2 == 1 {
                N::zero().sub(m[i])
            } else {
                m[i]
            };
        }
        let mut y = b[0].mul(m[0]);
        for i in 1..K {
            let t = b[i].mul(m[i]);
            y = if i % 2 == 1 { y.sub(t) } else { y.add(t) };
        }
        out.y[si] = y;
        for c in 0..D {
            if smask >> c & 1 == 1 {
                continue;
            }
            let mut w = v[0][c].mul(m[0]);
            for i in 1..K {
                let t = v[i][c].mul(m[i]);
                w = if i % 2 == 1 { w.sub(t) } else { w.add(t) };
            }
            out.w[si][c] = w;
        }
    }
    for (ti, &tmask) in subsets(D, K).iter().enumerate() {
        let c = 7 - tmask.leading_zeros() as usize; // max T
        let smask = tmask & !(1u8 << c);
        let si = ss.iter().position(|&x| x == smask).unwrap_or(0);
        out.dt[ti] = out.w[si][c];
    }
    out
}

/// `C(n, r)` for `n <= 4`.
const fn choose(n: usize, r: usize) -> usize {
    subsets(n, r).len()
}

/// Rounding depths of the formulas when every leaf `v` carries `dv`
/// roundings (1 in tier 1, the difference; 0 in tier 2): `(y, w, X)`.
const fn depths(d: usize, k: usize, dv: usize) -> (f64, f64, f64) {
    // A minor of order r by Laplace: order 1 is a leaf; order r is a leaf
    // times an order r - 1 minor, r terms summed.
    let dm = match k - 1 {
        1 => dv,
        2 => 2 * dv + 2,
        _ => 3 * dv + 5,
    };
    let db = 2 * dv + d; // d squares, d - 1 additions
    let dy = db + dm + 1 + (k - 1);
    let dw = dv + dm + 1 + (k - 1);
    let terms_x = choose(d - 1, k - 1); // the S without c
    let dx = dy + dw + 1 + terms_x - 1;
    (dy as f64, dw as f64, dx as f64)
}

/// Tier 1 or 2's result in scaled units.
struct Scaled {
    /// `r^2` in scaled units and its relative bound.
    r2: f64,
    delta: f64,
    /// The radius in scaled units, within `radius_error_bound` of the exact one (and
    /// within 2^-44 of it, relatively).
    rad: f64,
    radius_error_bound: f64,
    /// The centre offset in scaled units and its absolute bound per
    /// coordinate.
    x: [f64; MAX_DIM],
    ex: [f64; MAX_DIM],
}

impl Scaled {
    // A candidate can replace the certified radius only if the old
    // interval and its displacement still prove the relative bound.
    #[inline]
    fn consider_radius(&mut self, rad: f64) {
        let radius_error_bound = ((rad - self.rad).abs() + self.radius_error_bound) * INFLATE;
        if rad.is_finite()
            && radius_error_bound <= RADIUS_RELATIVE_BOUND * (rad - radius_error_bound)
        {
            self.rad = rad;
            self.radius_error_bound = radius_error_bound;
        }
    }
}

/// Tier 1 on the scaled differences `v` (`None` when it certifies
/// nothing).
///
/// When `lo` holds the exact low parts of the differences (`v + lo` exact),
/// one step of iterative refinement follows: the residual of the centre's
/// equations `v_i . x = |v_i|^2 / 2` computed with error-free products and
/// sums, its correction through the same minors, and `|x|^2` and its square
/// root in double-double, rounded once. The radius is then within an ulp of
/// the exact one in the common case (it is certified by the a-priori bound
/// plus its distance to the unrefined radius).
#[inline(always)]
fn tier1<const D: usize, const K: usize>(
    v: &[[f64; D]; K],
    lo: Option<&[[f64; D]; K]>,
) -> Option<Scaled> {
    let mut a = [[Abs(0.0); D]; K];
    for i in 0..K {
        for c in 0..D {
            a[i][c] = Abs(v[i][c].abs());
        }
    }
    let t = terms_k::<f64, D, K>(v);
    let ta = terms_k::<Abs, D, K>(&a);
    let (dy, dw, dx) = depths(D, K, 1);
    let (gy, gw, gx) = (gamma(dy), gamma(dw), gamma(dx));
    let ns = choose(D, K - 1);
    let nt = choose(D, K);
    let (mut n, mut en) = (0.0f64, 0.0f64);
    for s in 0..ns {
        let e = gy * ta.y[s].0 + ABS_UNIT;
        n += t.y[s] * t.y[s];
        en += e * (2.0 * t.y[s].abs() + e);
    }
    en += gamma(ns as f64) * n + ABS_UNIT;
    let (mut den, mut eden) = (0.0f64, 0.0f64);
    for s in 0..nt {
        let e = gw * ta.dt[s].0 + ABS_UNIT;
        den += t.dt[s] * t.dt[s];
        eden += e * (2.0 * t.dt[s].abs() + e);
    }
    eden += gamma(nt as f64) * den + ABS_UNIT;
    en *= INFLATE;
    eden *= INFLATE;
    if !(en < 0.5 * n) || !(eden < 0.5 * den) {
        return None;
    }
    let ra = en / (n - en);
    let rb = eden / (den - eden);
    let delta = ((1.0 + ra) * (1.0 + U) / (1.0 - rb) - 1.0) * INFLATE;
    if !(delta <= R2_TARGET) {
        return None;
    }
    let r2 = n / (4.0 * den);
    let two_den = 2.0 * den;
    let mut x = [0.0f64; MAX_DIM];
    let mut ex = [0.0f64; MAX_DIM];
    for c in 0..D {
        let (mut xc, mut xa) = (0.0f64, 0.0f64);
        for (s, &smask) in subsets(D, K - 1).iter().enumerate() {
            if smask >> c & 1 == 0 {
                xc += t.y[s] * t.w[s][c];
                xa += ta.y[s].0 * ta.w[s][c].0;
            }
        }
        let e_x = gx * xa + ABS_UNIT;
        x[c] = xc / two_den;
        ex[c] = ((e_x + xc.abs() * rb) / (two_den * (1.0 - rb)) + U * x[c].abs()) * INFLATE;
    }
    // r2 within delta: its square root within delta / 2 (1 + delta), plus
    // one rounding.
    let rad0 = r2.sqrt();
    let erad0 = (0.5 * delta * (1.0 + delta) + U) * rad0 * (1.0 + 2.0 * delta) * INFLATE;
    let mut sc = Scaled {
        r2,
        delta,
        rad: rad0,
        radius_error_bound: erad0,
        x,
        ex,
    };
    if let Some(lo) = lo {
        let rad = refine::<D, K>(v, lo, &t, den, &x);
        sc.consider_radius(rad);
    }
    Some(sc)
}

/// One step of iterative refinement of the centre `x` (offset from `p_0`,
/// scaled units) of the circumscribed ball of the exact rows `v + lo`, and
/// the radius `|x + dx|` from it in double-double, rounded once.
#[inline(always)]
fn refine<const D: usize, const K: usize>(
    v: &[[f64; D]; K],
    lo: &[[f64; D]; K],
    t: &TermsK<f64, D>,
    den: f64,
    x: &[f64; MAX_DIM],
) -> f64 {
    // r_i = (h + l) . ((h + l) / 2 - x), the main products and sums
    // error-free, the low-order terms in double.
    let mut res = [0.0f64; K];
    for i in 0..K {
        let (mut s, mut e) = (0.0f64, 0.0f64);
        for c in 0..D {
            let (h, l) = (v[i][c], lo[i][c]);
            let (d, de) = two_diff(0.5 * h, x[c]);
            let (p, pe) = two_product(h, d);
            let (s2, se) = two_sum(s, p);
            s = s2;
            e += se + pe + h * (de + 0.5 * l) + l * (d + de + 0.5 * l);
        }
        res[i] = s + e;
    }
    // dx = V^T adj(M) r / det M = sum_S y_S(r) w_S / den.
    let ss = subsets(D, K - 1);
    let mut yr = [0.0f64; 6];
    for si in 0..ss.len() {
        let mut y = 0.0;
        for i in 0..K {
            y += t.cs[si][i] * res[i];
        }
        yr[si] = y;
    }
    // |x + dx|^2 in double-double, then its square root.
    let (mut r, mut re) = (0.0f64, 0.0f64);
    for c in 0..D {
        let mut dx = 0.0;
        for (si, &smask) in ss.iter().enumerate() {
            if smask >> c & 1 == 0 {
                dx += yr[si] * t.w[si][c];
            }
        }
        let dx = dx / den;
        let (p, pe) = two_product(x[c], x[c]);
        let (r2, se) = two_sum(r, p);
        r = r2;
        re += se + pe + dx * (2.0 * x[c] + dx);
    }
    dd_sqrt(r, re)
}

/// `sqrt(hi + lo)` for a double-double with `hi > 0`, rounded once (one
/// Newton correction of the double square root, the square error-free).
#[inline(always)]
fn dd_sqrt(hi: f64, lo: f64) -> f64 {
    let s = hi.sqrt();
    let (q, qe) = two_product(s, s);
    s + (((hi - q) - qe) + lo) / (2.0 * s)
}

/// Tier 2 on the exact scaled differences `hi + lo` (`k` rows, `d`
/// columns).
#[inline(never)]
fn tier2(
    hi: &[[f64; MAX_DIM]; MAX_DIM],
    lo: &[[f64; MAX_DIM]; MAX_DIM],
    d: usize,
    k: usize,
) -> Option<Scaled> {
    let mut v = [[Dd(0.0, 0.0); MAX_DIM]; MAX_DIM];
    let mut a = [[Abs(0.0); MAX_DIM]; MAX_DIM];
    for i in 0..k {
        for c in 0..d {
            v[i][c] = fast_two_sum(hi[i][c], lo[i][c]);
            a[i][c] = Abs(hi[i][c].abs() * (1.0 + 2.0 * U));
        }
    }
    let t = terms_cold::<Dd>(&v, d, k);
    let ta = terms_cold::<Abs>(&a, d, k);
    let (dy, dw, dx) = depths(d, k, 0);
    // The magnitudes of the absolute-value program are themselves rounded
    // (tier 1's arithmetic): within a factor 1 + 2^-40.
    let (gy, gw, gx) = (
        gamma_dd(dy) * INFLATE,
        gamma_dd(dw) * INFLATE,
        gamma_dd(dx) * INFLATE,
    );
    let ns = choose(d, k - 1);
    let nt = choose(d, k);
    let (mut n, mut en) = (Dd(0.0, 0.0), 0.0f64);
    for s in 0..ns {
        let e = gy * ta.y[s].0 + ABS_UNIT;
        n = n.add(t.y[s].mul(t.y[s]));
        en += e * (2.0 * t.y[s].0.abs() * (1.0 + 4.0 * U) + e);
    }
    en += gamma_dd(ns as f64) * n.0.abs() * (1.0 + 4.0 * U) + ABS_UNIT;
    let (mut den, mut eden) = (Dd(0.0, 0.0), 0.0f64);
    for s in 0..nt {
        let e = gw * ta.dt[s].0 + ABS_UNIT;
        den = den.add(t.dt[s].mul(t.dt[s]));
        eden += e * (2.0 * t.dt[s].0.abs() * (1.0 + 4.0 * U) + e);
    }
    eden += gamma_dd(nt as f64) * den.0.abs() * (1.0 + 4.0 * U) + ABS_UNIT;
    en *= INFLATE;
    eden *= INFLATE;
    if !(en < 0.5 * n.0) || !(eden < 0.5 * den.0) {
        return None;
    }
    let ra = en / (n.0 * (1.0 - 4.0 * U) - en);
    let rb = eden / (den.0 * (1.0 - 4.0 * U) - eden);
    let q = n.div(den.mul(Dd(4.0, 0.0)));
    // The quotient (one operation within UDD), then its rounding to a
    // double (hi is the sum rounded: within u / 2).
    let delta = ((1.0 + ra) * (1.0 + UDD) * (1.0 + U) / (1.0 - rb) - 1.0) * INFLATE;
    if !(delta <= R2_TARGET) || !q.0.is_finite() {
        return None;
    }
    let two_den = den.mul(Dd(2.0, 0.0));
    let mut x = [0.0f64; MAX_DIM];
    let mut ex = [0.0f64; MAX_DIM];
    for c in 0..d {
        let (mut xc, mut xa) = (Dd(0.0, 0.0), 0.0f64);
        for (s, &smask) in subsets(d, k - 1).iter().enumerate() {
            if smask >> c & 1 == 0 {
                xc = xc.add(t.y[s].mul(t.w[s][c]));
                xa += ta.y[s].0 * ta.w[s][c].0;
            }
        }
        let e_x = gx * xa + ABS_UNIT;
        let xq = xc.div(two_den);
        x[c] = xq.0;
        ex[c] = ((e_x + xc.0.abs() * (1.0 + 4.0 * U) * rb)
            / (two_den.0 * (1.0 - 4.0 * U) * (1.0 - rb))
            + (UDD + U) * xq.0.abs() * (1.0 + 4.0 * U))
            * INFLATE;
    }
    // The radius from the double-double quotient, rounded once.
    let rad = dd_sqrt(q.0, q.1);
    Some(Scaled {
        r2: q.0,
        delta,
        rad,
        radius_error_bound: (0.5 * delta * (1.0 + delta) + U) * rad * (1.0 + 2.0 * delta) * INFLATE,
        x,
        ex,
    })
}

/// The ball from a certified scaled result: radius `sqrt(r2) 2^s` when it
/// is in [2^-1021, 2^1023), else `None` (the exact tier gives the nearest
/// double there).
#[inline(always)]
fn finish<const D: usize>(sc: &Scaled, s: i32, p0: &[f64; D], support: &[u32]) -> Option<Ball<D>> {
    let radius = scale2(sc.rad, s);
    if !(SAFE_LO..SAFE_HI).contains(&radius) {
        return None;
    }
    let r2 = scale2(sc.r2, 2 * s);
    let mut center = [0.0f64; D];
    let mut center_error_bound = 0.0f64;
    for c in 0..D {
        center[c] = p0[c] + scale2(sc.x[c], s);
        center_error_bound = fmax(
            center_error_bound,
            scale2(sc.ex[c], s) + U * center[c].abs(),
        );
    }
    let mut sup = [0u32; SUPPORT_CAP];
    sup[..support.len()].copy_from_slice(support);
    Some(
        Ball {
            radius,
            // The scaling is exact here (the radius is normal).
            radius_error_bound: scale2(sc.radius_error_bound, s) * INFLATE + TINY,
            center,
            r2,
            center_error_bound: center_error_bound * INFLATE + 4.0 * TINY,
            // `delta` was computed next to 1, where up to 4 u of it are lost.
            squared_radius_error_bound: (sc.delta / (1.0 - sc.delta) + 4.0 * U) * r2 * INFLATE
                + TINY,
            support: sup,
            len: support.len(),
        }
        .checked(),
    )
}

/// Tiers 1, 2, then 3 for the `K + 1` independent vertices `s`.
#[inline(always)]
fn tiered<const D: usize, const K: usize>(points: &[f64], s: &[u32]) -> Ball<D> {
    let p0 = pt::<D>(points, s[0]);
    let mut hi = [[0.0f64; D]; K];
    let mut lo = [[0.0f64; D]; K];
    let mut m = 0.0f64;
    for i in 0..K {
        let pi = pt::<D>(points, s[i + 1]);
        for c in 0..D {
            let (h, l) = two_diff(pi[c], p0[c]);
            hi[i][c] = h;
            lo[i][c] = l;
            m = fmax(m, h.abs());
        }
    }
    if let Some((f, sh)) = unit_scale(m) {
        // The scaled differences, exactly (hi + lo) unless a part of them is
        // subnormal (scaling by a power of two is exact for normal results):
        // tier 1's refinement and tier 2 need them exact.
        let mut exact = true;
        for i in 0..K {
            for c in 0..D {
                let (h, l) = (hi[i][c] * f, lo[i][c] * f);
                if (l != 0.0 && l.abs() < f64::MIN_POSITIVE)
                    || (h != 0.0 && h.abs() < f64::MIN_POSITIVE)
                {
                    exact = false;
                }
                hi[i][c] = h;
                lo[i][c] = l;
            }
        }
        if let Some(sc) = tier1::<D, K>(&hi, if exact { Some(&lo) } else { None }) {
            if let Some(b) = finish(&sc, sh, &p0, s) {
                return b;
            }
            return exact_ball::<D>(points, s);
        }
        if exact {
            let mut h4 = [[0.0f64; MAX_DIM]; MAX_DIM];
            let mut l4 = [[0.0f64; MAX_DIM]; MAX_DIM];
            for i in 0..K {
                h4[i][..D].copy_from_slice(&hi[i]);
                l4[i][..D].copy_from_slice(&lo[i]);
            }
            if let Some(sc) = tier2(&h4, &l4, D, K) {
                if let Some(b) = finish(&sc, sh, &p0, s) {
                    return b;
                }
            }
        }
    }
    exact_ball::<D>(points, s)
}

// ---------------------------------------------------------------------------
// Tier 3 and the exact containment test.
// ---------------------------------------------------------------------------

/// The grid exponent of the coordinates of the given points.
fn grid(points: &[f64], d: usize, ids: &[u32]) -> i64 {
    let mut e = i64::MAX;
    for &v in ids {
        for &x in ptd(points, d, v) {
            e = e.min(low_exponent(x));
        }
    }
    if e == i64::MAX {
        0
    } else {
        e
    }
}

/// The point `v` of `points` in dimension `d`.
#[inline(always)]
fn ptd(points: &[f64], d: usize, v: u32) -> &[f64] {
    &points[v as usize * d..(v as usize + 1) * d]
}

fn int_point(points: &[f64], d: usize, v: u32, e: i64) -> Vec<Int> {
    memory_phase::capacity_collect!(ptd(points, d, v).iter().map(|&x| Int::from_f64_at(x, e)))
}

fn idot(a: &[Int], b: &[Int]) -> Int {
    let mut s = Int::zero();
    for (x, y) in a.iter().zip(b) {
        s = s.add(&x.mul(y));
    }
    s
}

/// The determinant of a square integer matrix (at most 4 x 4), Laplace
/// along the first row.
fn idet(m: &[Vec<Int>]) -> Int {
    let n = m.len();
    match n {
        0 => Int::from_u64(1),
        1 => m[0][0].clone(),
        _ => {
            let mut s = Int::zero();
            for c in 0..n {
                if m[0][c].is_zero() {
                    continue;
                }
                let sub: Vec<Vec<Int>> =
                    memory_phase::capacity_collect!(m[1..].iter().map(|row| {
                        row.iter()
                            .enumerate()
                            .filter(|&(j, _)| j != c)
                            .map(|(_, x)| x.clone())
                            .collect()
                    }));
                let t = m[0][c].mul(&idet(&sub));
                s = if c % 2 == 0 { s.add(&t) } else { s.sub(&t) };
            }
            s
        }
    }
}

/// `adj(m)`: `adj_ij = (-1)^(i+j) det(m without row j and column i)`.
fn iadj(m: &[Vec<Int>]) -> Vec<Vec<Int>> {
    let n = m.len();
    if n == 1 {
        return vec![vec![Int::from_u64(1)]];
    }
    let mut out = vec![memory_phase::capacity_repeat!(Int::zero(), n, (n) as u64); n];
    for i in 0..n {
        for j in 0..n {
            let sub: Vec<Vec<Int>> =
                memory_phase::capacity_collect!((0..n).filter(|&r| r != j).map(|r| {
                    (0..n)
                        .filter(|&c| c != i)
                        .map(|c| m[r][c].clone())
                        .collect()
                }));
            let d = idet(&sub);
            out[i][j] = if (i + j) % 2 == 0 { d } else { d.negated() };
        }
    }
    out
}

/// The exact circumscribed ball of the points `ids` on the grid `2^e`:
/// `(v, G = V V^T, adj G b, det G)` with `b_i = |v_i|^2`.
struct IBall {
    p0: Vec<Int>,
    v: Vec<Vec<Int>>,
    /// `adj(G) b`.
    w: Vec<Int>,
    b: Vec<Int>,
    det: Int,
}

fn iball(points: &[f64], d: usize, ids: &[u32], e: i64) -> IBall {
    let p0 = int_point(points, d, ids[0], e);
    let v: Vec<Vec<Int>> = memory_phase::capacity_collect!(ids[1..].iter().map(|&q| {
        int_point(points, d, q, e)
            .iter()
            .zip(&p0)
            .map(|(x, y)| x.sub(y))
            .collect()
    }));
    let k = v.len();
    let g: Vec<Vec<Int>> = memory_phase::capacity_collect!(
        (0..k).map(|i| (0..k).map(|j| idot(&v[i], &v[j])).collect())
    );
    let b: Vec<Int> = memory_phase::capacity_collect!((0..k).map(|i| g[i][i].clone()));
    let det = idet(&g);
    let adj = iadj(&g);
    let w: Vec<Int> = memory_phase::capacity_collect!((0..k).map(|i| idot(&adj[i], &b)));
    IBall { p0, v, w, b, det }
}

/// `Q = det(M) |u|^2 - a^T adj(M) b` of the module documentation by the
/// minors (Cauchy–Binet): `det M = sum_T D_T^2` and `a^T adj(M) b = sum_S
/// y_S(a) y_S(b)`, for the support's differences `v` (`K` rows) and `u = q -
/// p_0`. Degree `2 K + 2` in the coordinates.
#[inline(always)]
fn q_terms<N: Num>(v: &[[N; MAX_DIM]; MAX_DIM], u: &[N; MAX_DIM], d: usize, k: usize) -> N {
    let mut b = [N::zero(); MAX_DIM];
    let mut a = [N::zero(); MAX_DIM];
    for i in 0..k {
        let (mut bb, mut aa) = (v[i][0].mul(v[i][0]), v[i][0].mul(u[0]));
        for c in 1..d {
            bb = bb.add(v[i][c].mul(v[i][c]));
            aa = aa.add(v[i][c].mul(u[c]));
        }
        b[i] = bb;
        a[i] = aa;
    }
    let mut uu = u[0].mul(u[0]);
    for c in 1..d {
        uu = uu.add(u[c].mul(u[c]));
    }
    if k == 1 {
        // det M = |v|^2 = b, adj M = 1.
        return b[0].mul(uu).sub(a[0].mul(b[0]));
    }
    let mut cross = N::zero();
    let mut den = N::zero();
    for &smask in subsets(d, k - 1) {
        let (cols, _) = bits(smask);
        let cols = &cols[..k - 1];
        let mut m = [N::zero(); MAX_DIM];
        for i in 0..k {
            let mut rows = [0usize; 3];
            let mut at = 0;
            for r in 0..k {
                if r != i {
                    rows[at] = r;
                    at += 1;
                }
            }
            m[i] = minor(v, &rows[..k - 1], cols);
        }
        let (mut yb, mut ya) = (b[0].mul(m[0]), a[0].mul(m[0]));
        for i in 1..k {
            let (tb, ta) = (b[i].mul(m[i]), a[i].mul(m[i]));
            if i % 2 == 1 {
                yb = yb.sub(tb);
                ya = ya.sub(ta);
            } else {
                yb = yb.add(tb);
                ya = ya.add(ta);
            }
        }
        cross = cross.add(ya.mul(yb));
        // D_T for T = S + c, c above every column of S (each T once).
        let top = 8 - smask.leading_zeros() as usize;
        for c in top..d {
            let mut w = v[0][c].mul(m[0]);
            for i in 1..k {
                let t = v[i][c].mul(m[i]);
                w = if i % 2 == 1 { w.sub(t) } else { w.add(t) };
            }
            den = den.add(w.mul(w));
        }
    }
    den.mul(uu).sub(cross)
}

/// A signed integer of at most `WIDE_LIMBS` 64-bit limbs on the stack, for
/// the exact containment test of inputs whose coordinates span at most 62
/// bits on their grid: sign and magnitude, `n` limbs used; an operation
/// whose result does not fit sets `over` (then the caller takes [`Int`]).
#[derive(Clone, Copy, Debug)]
struct Wide {
    neg: bool,
    over: bool,
    n: usize,
    mag: [u64; WIDE_LIMBS],
}

/// 768 bits: the test's degree is at most 10 in coordinates below 2^63.
const WIDE_LIMBS: usize = 12;

impl Wide {
    fn from_i128(x: i128) -> Wide {
        let m = x.unsigned_abs();
        let mut w = Wide {
            neg: x < 0,
            over: false,
            n: 0,
            mag: [0; WIDE_LIMBS],
        };
        w.mag[0] = m as u64;
        w.mag[1] = (m >> 64) as u64;
        w.n = if w.mag[1] != 0 {
            2
        } else if w.mag[0] != 0 {
            1
        } else {
            0
        };
        if w.n == 0 {
            w.neg = false;
        }
        w
    }

    fn trim(mut self) -> Wide {
        while self.n > 0 && self.mag[self.n - 1] == 0 {
            self.n -= 1;
        }
        if self.n == 0 {
            self.neg = false;
        }
        self
    }

    fn cmp_mag(&self, o: &Wide) -> Ordering {
        if self.n != o.n {
            return self.n.cmp(&o.n);
        }
        for i in (0..self.n).rev() {
            if self.mag[i] != o.mag[i] {
                return self.mag[i].cmp(&o.mag[i]);
            }
        }
        Ordering::Equal
    }

    fn signum(&self) -> i32 {
        if self.n == 0 {
            0
        } else if self.neg {
            -1
        } else {
            1
        }
    }
}

impl Num for Wide {
    #[inline(always)]
    fn zero() -> Self {
        Wide::from_i128(0)
    }

    fn add(self, o: Wide) -> Wide {
        let over = self.over || o.over;
        if self.neg == o.neg {
            let n = self.n.max(o.n);
            let mut out = Wide {
                neg: self.neg,
                over,
                n,
                mag: [0; WIDE_LIMBS],
            };
            let mut carry = 0u64;
            for i in 0..n {
                let (s1, c1) = self.mag[i].overflowing_add(o.mag[i]);
                let (s2, c2) = s1.overflowing_add(carry);
                out.mag[i] = s2;
                carry = u64::from(c1) + u64::from(c2);
            }
            if carry != 0 {
                if n == WIDE_LIMBS {
                    out.over = true;
                } else {
                    out.mag[n] = carry;
                    out.n = n + 1;
                }
            }
            return out.trim();
        }
        // Opposite signs: the larger magnitude minus the smaller.
        let (big, small) = match self.cmp_mag(&o) {
            Ordering::Equal => {
                let mut z = Wide::zero();
                z.over = over;
                return z;
            }
            Ordering::Greater => (self, o),
            Ordering::Less => (o, self),
        };
        let mut out = Wide {
            neg: big.neg,
            over,
            n: big.n,
            mag: [0; WIDE_LIMBS],
        };
        let mut borrow = 0u64;
        for i in 0..big.n {
            let (d1, b1) = big.mag[i].overflowing_sub(small.mag[i]);
            let (d2, b2) = d1.overflowing_sub(borrow);
            out.mag[i] = d2;
            borrow = u64::from(b1) + u64::from(b2);
        }
        out.trim()
    }

    #[inline(always)]
    fn sub(self, o: Wide) -> Wide {
        let mut n = o;
        if n.n != 0 {
            n.neg = !n.neg;
        }
        self.add(n)
    }

    fn mul(self, o: Wide) -> Wide {
        let mut out = Wide {
            neg: self.neg != o.neg,
            over: self.over || o.over,
            n: 0,
            mag: [0; WIDE_LIMBS],
        };
        if self.n == 0 || o.n == 0 {
            out.neg = false;
            return out;
        }
        if self.n + o.n > WIDE_LIMBS {
            out.over = true;
            return out;
        }
        for i in 0..self.n {
            let mut carry = 0u128;
            for j in 0..o.n {
                let t = u128::from(self.mag[i]) * u128::from(o.mag[j])
                    + u128::from(out.mag[i + j])
                    + carry;
                out.mag[i + j] = t as u64;
                carry = t >> 64;
            }
            out.mag[i + o.n] = carry as u64;
        }
        out.n = self.n + o.n;
        out.trim()
    }
}

/// The containment test in double when it is exact: the differences are
/// exact and, on their grid, integers whose test (and every intermediate,
/// which its absolute-value program bounds) stays below 2^53. `None`
/// otherwise.
#[inline(never)]
fn small_contains(points: &[f64], d: usize, support: &[u32], q: u32) -> Option<bool> {
    let k = support.len() - 1;
    let p0 = ptd(points, d, support[0]);
    let mut v = [[0.0f64; MAX_DIM]; MAX_DIM];
    let mut u = [0.0f64; MAX_DIM];
    let mut e = i64::MAX;
    for i in 0..=k {
        let p = ptd(points, d, if i < k { support[i + 1] } else { q });
        for c in 0..d {
            let (h, l) = two_diff(p[c], p0[c]);
            if l != 0.0 || !h.is_finite() {
                return None;
            }
            e = e.min(low_exponent(h));
            if i < k {
                v[i][c] = h;
            } else {
                u[c] = h;
            }
        }
    }
    if e == i64::MAX {
        // u = 0: q is p_0, on the sphere.
        return Some(true);
    }
    if !(-1000..=1000).contains(&e) {
        return None;
    }
    let f = pow2(-e as i32);
    let mut a = [[AbsMax(0.0, 0.0); MAX_DIM]; MAX_DIM];
    let mut ua = [AbsMax(0.0, 0.0); MAX_DIM];
    for c in 0..d {
        for i in 0..k {
            v[i][c] *= f;
            a[i][c] = AbsMax(v[i][c].abs(), v[i][c].abs());
        }
        u[c] *= f;
        ua[c] = AbsMax(u[c].abs(), u[c].abs());
    }
    // Every intermediate's magnitude is at most its absolute-value
    // program, whose largest value AbsMax keeps.
    let bound = q_terms::<AbsMax>(&a, &ua, d, k).1;
    if !(bound < 9.007_199_254_740_992e15) {
        return None;
    }
    Some(q_terms::<f64>(&v, &u, d, k) <= 0.0)
}

/// The containment test in [`Wide`] integers: the coordinates on their
/// common grid, each below 2^62 there after removing the support's first
/// point; `None` when they are not or a result does not fit.
#[inline(never)]
fn wide_contains(points: &[f64], d: usize, support: &[u32], q: u32) -> Option<bool> {
    let k = support.len() - 1;
    let mut ids = [0u32; SUPPORT_CAP + 1];
    ids[..=k].copy_from_slice(support);
    ids[k + 1] = q;
    let e = grid(points, d, &ids[..k + 2]);
    // Integer coordinates x / 2^e as i128 (each below 2^62).
    let int = |x: f64| -> Option<i128> {
        if x == 0.0 {
            return Some(0);
        }
        let (m, xe) = mant_exp(x.abs());
        let tz = m.trailing_zeros();
        let (m, xe) = (m >> tz, xe + i64::from(tz));
        let sh = xe - e; // >= 0: e is at or below every lowest set bit
        if 64 - i64::from(m.leading_zeros()) + sh > 62 {
            return None;
        }
        let mag = i128::from(m) << sh;
        Some(if x < 0.0 { -mag } else { mag })
    };
    let p0 = ptd(points, d, support[0]);
    let mut v = [[Wide::zero(); MAX_DIM]; MAX_DIM];
    let mut u = [Wide::zero(); MAX_DIM];
    for i in 0..=k {
        let p = ptd(points, d, if i < k { support[i + 1] } else { q });
        for c in 0..d {
            let w = Wide::from_i128(int(p[c])? - int(p0[c])?);
            if i < k {
                v[i][c] = w;
            } else {
                u[c] = w;
            }
        }
    }
    wide_sign_test(q_terms::<Wide>(&v, &u, d, k))
}

fn wide_sign_test(qv: Wide) -> Option<bool> {
    if qv.over {
        return None;
    }
    Some(qv.signum() <= 0)
}

/// Whether `q` lies in the closed circumscribed ball of the affinely
/// independent points `support` (1 to `D + 1`), exactly: in double where
/// that is exact, in `Wide` integers where they suffice, else in [`Int`].
#[inline]
pub fn exact_contains<const D: usize>(points: &[f64], support: &[u32], q: u32) -> bool {
    exact_contains_in(points, D, support, q)
}

/// [`exact_contains`] in dimension `d` (one function for every dimension).
#[inline(never)]
fn exact_contains_in(points: &[f64], d: usize, support: &[u32], q: u32) -> bool {
    if support.len() == 1 {
        return ptd(points, d, q) == ptd(points, d, support[0]);
    }
    if let Some(inside) =
        small_contains(points, d, support, q).or_else(|| wide_contains(points, d, support, q))
    {
        return inside;
    }
    int_contains(points, d, support, q)
}

/// [`exact_contains`] in [`Int`] (any input).
#[inline(never)]
fn int_contains(points: &[f64], d: usize, support: &[u32], q: u32) -> bool {
    let mut ids = support.to_vec();
    ids.push(q);
    let e = grid(points, d, &ids);
    let ib = iball(points, d, support, e);
    let u: Vec<Int> = memory_phase::capacity_collect!(int_point(points, d, q, e)
        .iter()
        .zip(&ib.p0)
        .map(|(x, y)| x.sub(y)));
    let k = ib.v.len();
    let a: Vec<Int> = memory_phase::capacity_collect!((0..k).map(|i| idot(&ib.v[i], &u)));
    // Q = det |u|^2 - a^T adj b.
    let qv = ib.det.mul(&idot(&u, &u)).sub(&idot(&a, &ib.w));
    debug_assert!(ib.det.signum() > 0);
    qv.signum() <= 0
}

/// A double as `(m, e)` with `x = m 2^e`, `m < 2^53` (finite `x >= 0`).
fn mant_exp(x: f64) -> (u64, i64) {
    let bits = x.to_bits();
    let exp = ((bits >> 52) & 0x7ff) as i64;
    let frac = bits & ((1u64 << 52) - 1);
    if exp == 0 {
        (frac, -1074)
    } else {
        (frac | (1u64 << 52), exp - 1075)
    }
}

/// The order of `mid^2` against `num / den 2^e`, `mid` the midpoint of the
/// adjacent non-negative doubles `a < b` (`b = +inf` stands for 2^1024).
fn cmp_mid_square(a: f64, b: f64, num: &Int, den: &Int, e: i64) -> Ordering {
    let (ma, ea) = mant_exp(a);
    let (mb, eb) = if b.is_infinite() {
        (1, 1024)
    } else {
        mant_exp(b)
    };
    let lo = ea.min(eb);
    // mid = (ma 2^(ea - lo) + mb 2^(eb - lo)) 2^(lo - 1), < 2^55 2^lo.
    let m = (u128::from(ma) << (ea - lo)) + (u128::from(mb) << (eb - lo));
    let m = Int::from_u64(m as u64);
    // m^2 2^(2 lo - 2) vs num / den 2^e  <=>  m^2 den 2^(2 lo - 2 - e) vs num.
    let lhs = m.mul(&m).mul(den);
    let t = 2 * lo - 2 - e;
    if t >= 0 {
        lhs.shl(t as u64).compare(num)
    } else {
        lhs.compare(&num.shl((-t) as u64))
    }
}

/// The double nearest to `sqrt(num / den 2^e)` (`num >= 0`, `den > 0`;
/// ties to even; `+inf` beyond the range).
pub fn round_sqrt_quotient(num: &Int, den: &Int, e: i64) -> f64 {
    if num.is_zero() {
        return 0.0;
    }
    // A start within a few units: the square root of the value scaled near
    // 1 by an even power of two.
    let lg = num.bits() as i64 - den.bits() as i64 + e;
    let k = lg.div_euclid(2);
    let a = round_quotient(num, den, e - 2 * k).sqrt();
    let mut r = a;
    let mut kk = k;
    while kk > 0 {
        let st = kk.min(1000);
        r *= pow2(st as i32);
        kk -= st;
    }
    while kk < 0 {
        let st = (-kk).min(1000);
        r *= pow2(-(st as i32));
        kk += st;
    }
    if r.is_infinite() {
        r = f64::MAX;
    }
    let even = |x: f64| x.is_infinite() || x.to_bits() & 1 == 0;
    loop {
        let up = if r == f64::MAX {
            f64::INFINITY
        } else {
            f64::from_bits(r.to_bits() + 1)
        };
        match cmp_mid_square(r, up, num, den, e) {
            Ordering::Less => {
                if up.is_infinite() {
                    return up;
                }
                r = up;
                continue;
            }
            Ordering::Equal if !even(r) => return up,
            _ => {}
        }
        if r == 0.0 {
            return r;
        }
        let down = f64::from_bits(r.to_bits() - 1);
        match cmp_mid_square(down, r, num, den, e) {
            Ordering::Greater => r = down,
            Ordering::Equal if !even(r) => return down,
            _ => return r,
        }
    }
}

/// A ball in dimension at most 4 (the first `d` centre coordinates used):
/// the exact tier's result, one function for every dimension.
struct RawBall {
    radius: f64,
    radius_error_bound: f64,
    center: [f64; MAX_DIM],
    r2: f64,
    center_error_bound: f64,
    squared_radius_error_bound: f64,
    support: [u32; SUPPORT_CAP],
    len: usize,
}

impl<const D: usize> From<RawBall> for Ball<D> {
    fn from(r: RawBall) -> Ball<D> {
        let mut center = [0.0; D];
        center.copy_from_slice(&r.center[..D]);
        Ball {
            radius: r.radius,
            radius_error_bound: r.radius_error_bound,
            center,
            r2: r.r2,
            center_error_bound: r.center_error_bound,
            squared_radius_error_bound: r.squared_radius_error_bound,
            support: r.support,
            len: r.len,
        }
        .checked()
    }
}

/// The diametral ball of `{a, b}` (distinct points) in exact integers.
#[inline(never)]
fn exact_edge<const D: usize>(points: &[f64], a: u32, b: u32) -> Ball<D> {
    exact_ball_in(points, D, &[a, b]).into()
}

/// Tier 3: the circumscribed ball of the affinely independent points `s`
/// in exact integers; [`exact_meb`] when they are dependent.
#[inline(never)]
fn exact_ball<const D: usize>(points: &[f64], s: &[u32]) -> Ball<D> {
    exact_ball_in(points, D, s).into()
}

fn exact_ball_in(points: &[f64], d: usize, s: &[u32]) -> RawBall {
    let e = grid(points, d, s);
    let ib = iball(points, d, s, e);
    if ib.det.is_zero() {
        return exact_meb_in(points, d, s);
    }
    ball_of_iball(points, d, s, &ib, e)
}

fn ball_of_iball(points: &[f64], d: usize, s: &[u32], ib: &IBall, e: i64) -> RawBall {
    let n = idot(&ib.b, &ib.w);
    let four_det = ib.det.shl(2);
    let r2 = round_quotient(&n, &four_det, 2 * e);
    // The radius's nearest double (the square root of the rounded r2 could
    // be one ulp off it).
    let radius = round_sqrt_quotient(&n, &four_det, 2 * e);
    let p0 = ptd(points, d, s[0]);
    let two_det = ib.det.shl(1);
    let mut center = [0.0f64; MAX_DIM];
    let mut center_error_bound = 0.0f64;
    for c in 0..d {
        let mut xc = Int::zero();
        for i in 0..ib.v.len() {
            xc = xc.add(&ib.v[i][c].mul(&ib.w[i]));
        }
        let x = round_quotient(&xc, &two_det, e);
        center[c] = p0[c] + x;
        center_error_bound = fmax(center_error_bound, U * (x.abs() + center[c].abs()));
    }
    let mut sup = [0u32; SUPPORT_CAP];
    sup[..s.len()].copy_from_slice(s);
    RawBall {
        radius,
        // The radius's nearest double: within u (and half the subnormal
        // spacing).
        radius_error_bound: U * radius + TINY,
        center,
        r2,
        center_error_bound: center_error_bound * INFLATE + 4.0 * TINY,
        squared_radius_error_bound: U * r2 + TINY,
        support: sup,
        len: s.len(),
    }
}

/// The smallest ball enclosing the points `s` by brute force over their
/// subsets of at most `D + 1` points, in exact integers: the least
/// circumscribed ball of an independent subset that contains every point
/// (ties to the first subset in lexicographic order of positions). The
/// value rule never needs it (see the module documentation); it answers
/// [`circumball`] on sets that are not independent.
#[inline(never)]
fn exact_meb<const D: usize>(points: &[f64], s: &[u32]) -> Ball<D> {
    exact_meb_in(points, D, s).into()
}

fn exact_meb_in(points: &[f64], d: usize, s: &[u32]) -> RawBall {
    let m = s.len();
    let e = grid(points, d, s);
    if s.iter().all(|&q| ptd(points, d, q) == ptd(points, d, s[0])) {
        let mut center = [0.0f64; MAX_DIM];
        center[..d].copy_from_slice(ptd(points, d, s[0]));
        let mut support = [0u32; SUPPORT_CAP];
        support[0] = s[0];
        return RawBall {
            radius: 0.0,
            radius_error_bound: 0.0,
            center,
            r2: 0.0,
            center_error_bound: f64::INFINITY,
            squared_radius_error_bound: 0.0,
            support,
            len: 1,
        };
    }
    let mut best: Option<(Vec<u32>, IBall, Int, Int)> = None;
    for size in 2..=(d + 1).min(m) {
        // The size-subsets of positions, lexicographically.
        let mut idx: Vec<usize> = memory_phase::capacity_collect!(0..size);
        loop {
            let sub: Vec<u32> = memory_phase::capacity_collect!(idx.iter().map(|&i| s[i]));
            let ib = iball(points, d, &sub, e);
            if !ib.det.is_zero() {
                let n = idot(&ib.b, &ib.w);
                let den = ib.det.clone();
                let smaller = match &best {
                    Some((_, _, bn, bd)) => n.mul(bd).compare(&bn.mul(&den)) == Ordering::Less,
                    None => true,
                };
                if smaller && s.iter().all(|&q| exact_contains_in(points, d, &sub, q)) {
                    best = Some((sub, ib, n, den));
                }
            }
            // Next combination.
            let mut i = size;
            while i > 0 && idx[i - 1] == m - size + i - 1 {
                i -= 1;
            }
            if i == 0 {
                break;
            }
            idx[i - 1] += 1;
            for j in i..size {
                idx[j] = idx[j - 1] + 1;
            }
        }
    }
    let (sub, ib, _, _) = best.expect("some subset's ball encloses every point");
    ball_of_iball(points, d, &sub, &ib, e)
}

#[cfg(test)]
mod tests;

#[cfg(test)]
mod circumball_contracts {
    use super::*;

    #[test]
    fn more_vertices_than_an_independent_support_in_each_dimension() {
        fn check<const D: usize>() {
            // A diameter from -3 to 5 on the last axis forces centre
            // 1 and radius 4. All D copies of the origin are interior.
            let mut points = vec![0.; D * (D + 2)];
            points[D - 1] = -3.;
            points[2 * D - 1] = 5.;
            let mut expected = [0.; D];
            expected[D - 1] = 1.;
            let mut order: Vec<_> = (0..D as u32 + 2).collect();
            let single = circumball::<D>(&points, &order[1..2]);
            assert_eq!(single.center[D - 1], 5.);
            assert_eq!(single.radius, 0.);
            for _ in 0..2 {
                let b = circumball::<D>(&points, &order);
                assert_eq!((b.center, b.radius, b.len), (expected, 4., 2));
                for &i in &order {
                    assert!(contains(&points, &b, i));
                }
                order.reverse();
            }
            let mut center = [0.; D];
            assert_eq!(
                crate::geometry::ball::min_enclosing_ball(&points, D, &mut center),
                16.
            );
            assert_eq!(center, expected);
            assert_eq!(
                crate::geometry::ball::min_enclosing_ball_generic(&points, D, &mut center),
                16.
            );
            assert_eq!(center, expected);
        }
        check::<1>();
        check::<2>();
        check::<3>();
        check::<4>();
    }

    #[test]
    fn closed_simplex_balls_and_empty_determinants() {
        let pts = [0., 0., 6., 8.];
        let point = circumball::<2>(&pts, &[1]);
        assert_eq!((point.center, point.radius), ([6., 8.], 0.));
        let diameter = circumball::<2>(&pts, &[1, 0]);
        assert_eq!((diameter.center, diameter.radius), ([3., 4.], 5.));
        assert!(exact_contains_in(&pts, 2, &[0], 0));
        assert!(!exact_contains_in(&pts, 2, &[0], 1));
        assert_eq!(small_contains(&[1.; 6], 2, &[0, 1], 2), Some(true));
        assert_eq!(subsets(4, 0), [0]);
        assert!(subsets(2, 3).is_empty());
        assert_eq!(idet(&[]).sub(&Int::from_u64(1)).signum(), 0);
    }

    #[test]
    fn subnormal_differences_and_exact_rounding() {
        let tiny = f64::from_bits(1);
        for triangle in [[0., 0., tiny, 1., 1., 0.], [-tiny, 0., 0., 1., 1., 0.]] {
            let b = circumball::<2>(&triangle, &[0, 1, 2]);
            assert_eq!(b.center, [0.5; 2]);
            assert!((b.radius - 0.5f64.sqrt()).abs() <= b.radius_error_bound + f64::EPSILON);
        }
        let d = f64::MIN_POSITIVE;
        let b = circumball::<2>(&[0., 0., d, 0., 0., d], &[0, 1, 2]);
        assert_eq!(b.center, [d / 2.; 2]);
        assert_eq!(b.radius, 0.5f64.sqrt() * d);
        let one = Int::from_u64(1);
        assert_eq!(round_sqrt_quotient(&Int::zero(), &one, 0), 0.);
        // Each root is halfway between successive binary64 numbers.
        // The even endpoint alternates as the lower significand changes.
        for i in 0..8u64 {
            let n = Int::from_u64((1 << 53) + 2 * i + 1);
            let r = round_sqrt_quotient(&n.mul(&n), &one, -106);
            assert_eq!(r.to_bits(), 1f64.to_bits() + i + i % 2);
        }
    }

    #[test]
    fn radius_contracts_require_a_certificate_after_refinement() {
        // A right triangle with hypotenuse sqrt(2) has R^2 = 1/2.
        let mut s = tier1::<2, 2>(&[[1., 0.], [0., 1.]], None).unwrap();
        assert_eq!(s.r2, 0.5);
        let before = (s.rad, s.radius_error_bound);
        for r in [f64::NAN, f64::INFINITY, 0.5, 1.] {
            s.consider_radius(r);
            assert_eq!((s.rad, s.radius_error_bound), before);
        }
        let adjacent = f64::from_bits(s.rad.to_bits() + 1);
        s.consider_radius(adjacent);
        assert_eq!(s.rad, adjacent);
        assert!(s.radius_error_bound >= before.1 + (adjacent - before.0));
        assert!(s.radius_error_bound <= RADIUS_RELATIVE_BOUND * (s.rad - s.radius_error_bound));
    }

    #[test]
    fn an_unresolved_gap_still_needs_a_certified_radius() {
        let original = circumball::<1>(&[0., 2.], &[0, 1]);
        let facet = f64::from_bits(1f64.to_bits() - 1);
        let mut ball = original;
        ball.radius_error_bound = f64::EPSILON;
        snap_to_facet(&mut ball, facet, RADIUS_RELATIVE_BOUND);
        assert_eq!((ball.radius, ball.radius_error_bound), (1., f64::EPSILON));
        snap_to_facet(&mut ball, facet, f64::EPSILON);
        assert_eq!(ball.radius, facet);
        assert!((ball.radius - 1.).abs() <= ball.radius_error_bound);
    }

    #[test]
    fn an_ill_conditioned_triangle_can_exceed_the_double_radius_range() {
        // For (0,0), (s,s), (2s,(2+d)s) twice the area is d*s^2.
        // The three lengths are at least s,s,2s, so R >= s/d.
        let s = 2f64.powi(1019);
        let d = 2f64.powi(-10);
        let rows = [[0.5, 0.5], [1., 1. + d / 2.]];
        assert!(tier1::<2, 2>(&rows, Some(&[[0.; 2]; 2])).is_none());
        let mut hi = [[0.; MAX_DIM]; MAX_DIM];
        hi[0][..2].copy_from_slice(&rows[0]);
        hi[1][..2].copy_from_slice(&rows[1]);
        let sc = tier2(&hi, &[[0.; MAX_DIM]; MAX_DIM], 2, 2).unwrap();
        assert!(finish(&sc, 1020, &[0.; 2], &[0, 1, 2]).is_none());
        let b = circumball::<2>(&[0., 0., s, s, 2. * s, (2. + d) * s], &[0, 1, 2]);
        assert_eq!(b.radius, f64::INFINITY);

        // Leave a subnormal component after scaling. A nonexact split
        // rules out the double-double pass, even for a normal radius.
        let points = [0., 0., 0., 1., 1., f64::from_bits(8), 2., 2. + d, 0.];
        let b = circumball::<3>(&points, &[0, 1, 2]);
        let reference = exact_ball::<3>(&points, &[0, 1, 2]);
        assert_eq!(b.radius, reference.radius);
        assert!(b.radius >= 1. / d && b.radius.is_finite());
    }

    #[test]
    fn overflow_does_not_decide_a_closed_ball_predicate() {
        let max = Wide {
            neg: false,
            over: false,
            n: WIDE_LIMBS,
            mag: [u64::MAX; WIDE_LIMBS],
        };
        let low = Wide::from_i128(i128::MIN);
        let high = Wide::from_i128(i128::MAX);
        assert_eq!((low.n, low.mag[0], low.mag[1]), (2, 0, 1 << 63));
        assert_eq!(low.add(high).signum(), -1);
        let one = Wide::from_i128(1);
        assert_eq!(low.add(high).add(one).signum(), 0);
        assert_eq!(wide_sign_test(max.add(one)), None);
        assert_eq!(wide_sign_test(max.mul(Wide::from_i128(2))), None);
        assert_eq!(wide_sign_test(one), Some(false));
        assert_eq!(wide_sign_test(Wide::zero()), Some(true));
        assert_eq!(wide_sign_test(Wide::from_i128(-1)), Some(true));
    }
}
