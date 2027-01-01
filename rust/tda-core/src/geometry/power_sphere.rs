//! The power sphere of 1 to 4 weighted points in 3D, and the sign of a
//! point's power distance to it, with a stated accuracy.
//!
//! The sphere orthogonal to the points, centre in their affine hull:
//! `|c - p_i|^2 = r2 + w_i` for every point (a weight acts as a squared
//! radius, as in GUDHI's and CGAL's weighted alpha complexes; `r2` may be
//! negative). For weight 0 it is the circumsphere, the diametral ball of an
//! edge, or the point itself.
//!
//! # Accuracy contract
//!
//! [`power_sphere`]'s `r2` is within [`R2_RELATIVE_BOUND`] = 2^-44 of the
//! exact squared radius of the input doubles, relative to it (at most 512
//! units in the last place), for every finite input. [`power_side`] returns
//! the exact sign of the power distance. The centre is a double near the
//! exact one, with no stated bound (nothing in the crate reads it).
//!
//! # How
//!
//! With `v_i = p_i - p_0` and `b_i = |v_i|^2 - w_i + w_0`, the centre is
//! `p_0 + x` with `2 v_i . x = b_i`, and `r2 + w_0 = |x|^2 = N / (4 den)`:
//!
//! | points | `N` | `den` | `x` |
//! |---|---|---|---|
//! | 2 | `b_1^2` | `|v_1|^2` | `b_1 v_1 / (2 den)` |
//! | 3 | `|t|^2`, `t = b_1 v_2 - b_2 v_1` | `|n|^2`, `n = v_1 x v_2` | `t x n / (2 den)` |
//! | 4 | `|Y|^2`, `Y = sum_i b_i c_i` | `D^2`, `D = v_1 . c_1` | `Y / (2 D)` |
//!
//! (`c_1 = v_2 x v_3`, `c_2 = v_3 x v_1`, `c_3 = v_1 x v_2`.) Three tiers,
//! each run only when the one before cannot certify the bound:
//!
//! 1. The closed forms in double, on the differences scaled by a power of
//!    two (largest magnitude in [1, 2)), with an a-priori bound: a
//!    straight-line program of `+`, `-`, `*` whose monomials see at most `k`
//!    roundings is within `gamma_k = k u / (1 - k u)` times its
//!    absolute-value program ([25](https://topolab.ai/tda/docs/references/#higham-2002), §3.1 and Lemma 3.3), plus
//!    a term for underflow. A difference counts one rounding, none when it
//!    is exact (checked). The bounds on `N` and `den` give one on
//!    `N / (4 den) - w_0`.
//! 2. The same formulas in double-double arithmetic on the exact
//!    differences, with the same kind of bound for operations within 2^-100
//!    of their exact results (accurate addition, products and quotient
//!    after [27](https://topolab.ai/tda/docs/references/#joldes-muller-and-popescu-2017): at most 3u^2, 7u^2 and 15u^2
//!    plus higher-order terms).
//! 3. Exact integer arithmetic ([`super::exact_int`]): every coordinate is
//!    an integer on the grid `2^e` of the lowest set bit among the points
//!    (weights on `2^(2e)`), the same formulas are integers, and
//!    `N / (4 den) - w_0` is rounded once to the nearest double. Affinely
//!    dependent points (`den = 0` exactly) take the sphere of a largest
//!    affinely independent subset, the first in lexicographic order of
//!    positions, when every other point is orthogonal to it (then it is the
//!    unique orthogonal sphere centred in their affine hull); otherwise
//!    there is no orthogonal sphere and `r2` is `+inf` (centre `p_0`).
//!
//! On the 100,000 uniform points of the benchmarks, tier 2 ran for 22,465
//! of the squared radii the alpha builder computed (0.8%) and tier 3 never.
//! The power distance's sign is filtered
//! in double from tier 1's centre and `|x|^2` with their bounds. When the
//! filter cannot decide, it is computed exactly, in integers
//! ([`crate::triangulation::grid`]), for dependent points by tier 3.

use super::exact_int::{low_exponent, round_quotient, Int};
use crate::lanes::{F64x2, Mask2, Real};
use crate::triangulation::expansion::{two_diff, two_product, two_sum, Factor};
use crate::Error;

/// A point with a weight (a squared radius). `#[repr(C)]`: four doubles.
#[repr(C)]
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct WeightedPoint {
    /// Coordinates.
    pub p: [f64; 3],
    /// Weight.
    pub w: f64,
}

/// A sphere: center and squared radius (may be negative). `#[repr(C)]`:
/// four doubles.
#[repr(C)]
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Sphere {
    /// Center.
    pub center: [f64; 3],
    /// Squared radius.
    pub r2: f64,
}

/// The relative accuracy of [`power_sphere`]'s `r2`: `|r2 - exact| <=
/// 2^-44 |exact|`.
pub const R2_RELATIVE_BOUND: f64 = 1.0 / 17_592_186_044_416.0; // 2^-44

/// The unit roundoff, 2^-53.
const U: f64 = 1.0 / 9_007_199_254_740_992.0;

/// The unit of tier 2: every double-double operation below is within
/// 2^-100 of its exact result, relatively.
const UDD: f64 = 1.0 / 1_267_650_600_228_229_401_496_703_205_376.0; // 2^-100

/// `gamma_k = k u / (1 - k u)`, rounded up (k <= 64).
#[inline(always)]
fn gamma(k: f64) -> f64 {
    k * U * (1.0 + 128.0 * U)
}

/// The same for tier 2's unit.
#[inline(always)]
fn gamma_dd(k: f64) -> f64 {
    k * UDD * (1.0 + 128.0 * UDD)
}

/// Inflation of a bound computed in rounded arithmetic: covers the roundings
/// of the bound's own few dozen operations (each within `u`, together
/// within 2^-46 relatively).
const INFLATE: f64 = 1.0 + 1.0 / 1_099_511_627_776.0; // 1 + 2^-40

/// The absolute term for underflow, in scaled units (every scaled
/// difference below 2 in magnitude): any product that underflows is off by
/// at most 2^-1075 (tier 2: its low part), and its cofactors in these
/// formulas are at most `(16 W)^3` with `W = 1 + max |scaled weight|`, over
/// fewer than 2^7 operations, so 2^-1000 W^3 covers them all. The products of
/// the last step, the squares in `N` and `den`, have no cofactor: the bounds
/// of the two sums count 2^-1000 for them. (For a flat simplex they underflow
/// long before the area or the volume does.)
const ABS_UNIT: f64 = 9.332636185032189e-302; // 2^-1000

#[inline(always)]
fn sub3<T: Real>(a: &[T; 3], b: &[T; 3]) -> [T; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

#[inline(always)]
fn dot<T: Real>(a: &[T; 3], b: &[T; 3]) -> T {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline(always)]
fn cross<T: Real>(a: &[T; 3], b: &[T; 3]) -> [T; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// The absolute-value program of [`cross`], on absolute values.
#[inline(always)]
fn pcross<T: Real>(a: &[T; 3], b: &[T; 3]) -> [T; 3] {
    [
        a[1] * b[2] + a[2] * b[1],
        a[2] * b[0] + a[0] * b[2],
        a[0] * b[1] + a[1] * b[0],
    ]
}

#[inline(always)]
fn amax<T: Real>(a: &[T; 3]) -> T {
    let m = Real::max(Real::abs(a[0]), Real::abs(a[1]));
    Real::max(Real::abs(a[2]), m)
}

/// `(2^-s, s)` with `m 2^-s` in [1, 2), for a normal `m > 0` whose exponent
/// is at most 1022; `None` otherwise (the exact tier runs).
#[inline(always)]
fn unit_scale(m: f64) -> Option<(f64, i32)> {
    let field = ((m.to_bits() >> 52) & 0x7ff) as i32;
    if field == 0 || field >= 0x7fe {
        return None;
    }
    let s = field - 1023;
    Some((f64::from_bits(((1023 - s) as u64) << 52), s))
}

/// 2^-1021 and 2^1023 (see [`certified_range`]).
pub(crate) const NORMAL_SAFE_LO: f64 = f64::from_bits(0x0020_0000_0000_0000);
pub(crate) const NORMAL_SAFE_HI: f64 = f64::from_bits(0x7FE0_0000_0000_0000);

/// Whether a result of tiers 1 and 2 (within 2^-44 of the exact value) may
/// be returned: `|x|` in [2^-1021, 2^1023). Then the exact value is in the
/// normal range, where the contract is the relative bound; a value near or
/// beyond the range's ends goes to the exact tier, which returns the nearest
/// double (a value just below 2^-1022 has subnormal neighbours 2^-1074
/// apart, finer than 2^-44 of it; one just below the largest double may
/// round to infinity).
#[inline(always)]
fn certified_range(x: f64) -> bool {
    (NORMAL_SAFE_LO..NORMAL_SAFE_HI).contains(&x.abs())
}

/// `2^k` for `|k| <= 1022`.
#[inline(always)]
fn pow2(k: i32) -> f64 {
    f64::from_bits(((1023 + k) as u64) << 52)
}

/// The sum of squares of a vector known to within `e` (componentwise), and
/// a bound on its distance to the exact sum of squares: the sum of `L`
/// squares rounds at most `L` times (`g` the matching gamma, all terms
/// non-negative), and the squares may underflow.
#[inline(always)]
fn norm2_with_bound<const L: usize>(a: &[f64; L], e: &[f64; L], g: f64) -> (f64, f64) {
    let mut s = 0.0;
    let mut b = 0.0;
    for c in 0..L {
        s += a[c] * a[c];
        b += e[c] * (2.0 * a[c].abs() + e[c]);
    }
    (s, b + g * s + ABS_UNIT)
}

/// The scaled differences and weights of `K + 1` points, shared by tiers 1
/// and 2.
struct Scaled<const K: usize> {
    /// `(p_i - p_0) 2^-s`, rounded (`lo` holds the rounding errors, exact).
    hi: [[f64; 3]; K],
    lo: [[f64; 3]; K],
    s: i32,
    /// Weights times `2^-2s` (0 unweighted).
    w: [f64; 4],
    weighted: bool,
    /// `2^-1000 (1 + max |w|)^3`.
    abs_term: f64,
}

#[inline(always)]
fn scaled<const K: usize>(wps: &[WeightedPoint]) -> Option<Scaled<K>> {
    let p0 = &wps[0].p;
    let mut hi = [[0.0f64; 3]; K];
    let mut lo = [[0.0f64; 3]; K];
    let mut m = 0.0f64;
    for i in 0..K {
        for c in 0..3 {
            let (d, e) = two_diff(wps[i + 1].p[c], p0[c]);
            hi[i][c] = d;
            lo[i][c] = e;
            m = if d.abs() > m { d.abs() } else { m };
        }
    }
    let (f, s) = unit_scale(m)?;
    for i in 0..K {
        for c in 0..3 {
            hi[i][c] *= f;
            lo[i][c] *= f;
        }
    }
    let weighted = wps[..=K].iter().any(|q| q.w != 0.0);
    let mut w = [0.0f64; 4];
    let mut big_w = 0.0f64;
    if weighted {
        for i in 0..=K {
            // Two exact steps (or an underflow: the absolute term).
            w[i] = (wps[i].w * f) * f;
            big_w = if w[i].abs() > big_w {
                w[i].abs()
            } else {
                big_w
            };
        }
    }
    let wf = 1.0 + big_w;
    Some(Scaled {
        hi,
        lo,
        s,
        w,
        weighted,
        abs_term: ABS_UNIT * (wf * wf * wf),
    })
}

/// Tier 1's result for one simplex.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Fast {
    /// The squared radius in the input's units.
    pub r2: f64,
    /// Whether `r2` is within [`R2_RELATIVE_BOUND`] of the exact value.
    pub r2_ok: bool,
    /// The centre.
    pub center: [f64; 3],
    /// `|x|^2 - w_0` (`= r2`, rounded once more when weighted): the power
    /// distance is `|q - centre|^2 - shift - w_q`.
    pub shift: f64,
    /// The power-distance filter's bound is `side_a |q - centre|^2 +
    /// side_c + gamma_8 |w_q|` (see [`power_side_from`]); `+inf` when tier 1
    /// gives no bound.
    pub side_a: f64,
    /// See `side_a`.
    pub side_c: f64,
}

impl Fast {
    /// Nothing certified.
    pub const NONE: Fast = Fast {
        r2: f64::NAN,
        r2_ok: false,
        center: [0.0; 3],
        shift: f64::NAN,
        side_a: f64::INFINITY,
        side_c: f64::INFINITY,
    };
}

/// Tier 1 for `K + 1` points (`1 <= K <= 3`).
#[inline(always)]
fn fast<const K: usize>(wps: &[WeightedPoint]) -> Fast {
    let Some(sc) = scaled::<K>(wps) else {
        return Fast::NONE;
    };
    let v = &sc.hi;
    let mut a = [[0.0f64; 3]; K];
    for i in 0..K {
        a[i] = [v[i][0].abs(), v[i][1].abs(), v[i][2].abs()];
    }
    let abs_term = sc.abs_term;
    // Rounding depths: a difference 1 (0 when exact), |v|^2 2 dv + 3, b two
    // more when weighted, a cross product 2 dv + 2.
    let dv = 1.0;
    let db = 2.0 * dv + if sc.weighted { 5.0 } else { 3.0 };
    let dc = 2.0 * dv + 2.0;
    let mut b = [0.0f64; 3];
    let mut bt = [0.0f64; 3];
    for i in 0..K {
        let vv = dot(&v[i], &v[i]);
        if sc.weighted {
            b[i] = (vv - sc.w[i + 1]) + sc.w[0];
            bt[i] = (vv + sc.w[i + 1].abs()) + sc.w[0].abs();
        } else {
            b[i] = vv;
            bt[i] = vv;
        }
    }
    // num, den with bounds; the offset x and a bound on each component.
    let (num, num_err, den, den_err, x, ex): (f64, f64, f64, f64, [f64; 3], f64);
    if K == 1 {
        let e_a = [gamma(db) * bt[0] + abs_term];
        (num, num_err) = norm2_with_bound(&[b[0]], &e_a, gamma(1.0));
        let e_b = [0, 1, 2].map(|c| dv * U * a[0][c] + abs_term);
        (den, den_err) = norm2_with_bound(&v[0], &e_b, gamma(3.0));
        let t = b[0] / (2.0 * den);
        x = [t * v[0][0], t * v[0][1], t * v[0][2]];
        let (rb, rdn) = (e_a[0] / b[0].abs(), den_err / den);
        ex = if rb < 0.25 && rdn < 0.25 {
            // t within rel b + rel den + one rounding, then one product
            // with v (dv + 1 roundings).
            let rt = (rb + rdn + U) / (1.0 - rb - rdn);
            let rx = rt + (dv + 1.0) * U * (1.0 + rt);
            rx * (1.0 + rx) * amax(&x) + abs_term
        } else {
            f64::INFINITY
        };
    } else if K == 2 {
        let n = cross(&v[0], &v[1]);
        let nt = pcross(&a[0], &a[1]);
        let mut t = [0.0f64; 3];
        let mut tt = [0.0f64; 3];
        let mut e_t = [0.0f64; 3];
        let mut e_n = [0.0f64; 3];
        // t = b_1 v_2 - b_2 v_1: depth db + dv + 2.
        let dt = db + dv + 2.0;
        let (gt, gn) = (gamma(dt), gamma(dc));
        for c in 0..3 {
            t[c] = b[0] * v[1][c] - b[1] * v[0][c];
            tt[c] = bt[0] * a[1][c] + bt[1] * a[0][c];
            e_t[c] = gt * tt[c] + abs_term;
            e_n[c] = gn * nt[c] + abs_term;
        }
        (num, num_err) = norm2_with_bound(&t, &e_t, gamma(3.0));
        (den, den_err) = norm2_with_bound(&n, &e_n, gamma(3.0));
        let xn = cross(&t, &n);
        let h = 1.0 / (2.0 * den);
        x = [xn[0] * h, xn[1] * h, xn[2] * h];
        // t x n: depth dt + dc + 2; then the product with h (h within rel
        // den + one rounding of 1 / (2 den)).
        let rd = den_err / den;
        ex = if rd < 0.25 {
            let xt = pcross(&tt, &nt);
            let g = gamma(dt + dc + 2.0);
            let mut e = 0.0f64;
            for c in 0..3 {
                let ec = ((g * xt[c] + abs_term) + xn[c].abs() * (rd + U)) * h / (1.0 - rd)
                    + U * x[c].abs();
                e = if ec > e { ec } else { e };
            }
            e + abs_term
        } else {
            f64::INFINITY
        };
    } else {
        let c = [
            cross(&v[1], &v[2]),
            cross(&v[2], &v[0]),
            cross(&v[0], &v[1]),
        ];
        let ct = [
            pcross(&a[1], &a[2]),
            pcross(&a[2], &a[0]),
            pcross(&a[0], &a[1]),
        ];
        let d = dot(&v[0], &c[0]);
        // D: product dv + dc + 1, two sums.
        let e_d = [gamma(dv + dc + 3.0) * dot(&a[0], &ct[0]) + abs_term];
        let mut y = [0.0f64; 3];
        let mut e_y = [0.0f64; 3];
        let gy = gamma(db + dc + 3.0);
        for k in 0..3 {
            y[k] = (b[0] * c[0][k] + b[1] * c[1][k]) + b[2] * c[2][k];
            e_y[k] = gy * ((bt[0] * ct[0][k] + bt[1] * ct[1][k]) + bt[2] * ct[2][k]) + abs_term;
        }
        (num, num_err) = norm2_with_bound(&y, &e_y, gamma(3.0));
        (den, den_err) = norm2_with_bound(&[d], &e_d, gamma(1.0));
        let h = 1.0 / (2.0 * d);
        x = [y[0] * h, y[1] * h, y[2] * h];
        // A tetrahedron is no facet of the complexes here: no bound.
        ex = f64::INFINITY;
    }
    finish(
        wps, sc.s, sc.w[0], abs_term, num, num_err, den, den_err, x, ex, 1.0,
    )
}

/// The common last step of tier 1: `q = num / (4 den)`, `r2 = q - w_0`,
/// their bounds, the centre and the filter's terms. `rho > 0` is a length
/// of the simplex in scaled units (the largest difference).
#[allow(clippy::too_many_arguments)]
#[inline(always)]
fn finish(
    wps: &[WeightedPoint],
    s: i32,
    ws0: f64,
    abs_term: f64,
    num: f64,
    num_err: f64,
    den: f64,
    den_err: f64,
    x: [f64; 3],
    ex: f64,
    rho: f64,
) -> Fast {
    let p0 = &wps[0].p;
    let back = pow2(s);
    let back2 = |v: f64| (v * back) * back;
    let center = [
        p0[0] + x[0] * back,
        p0[1] + x[1] * back,
        p0[2] + x[2] * back,
    ];
    let q = num / (4.0 * den);
    let rn = num_err / num;
    let rd = den_err / den;
    // NaN and infinities fail these comparisons: nothing certified.
    if !(rd < 0.5) || !(rn < 0.5) || !q.is_finite() {
        return Fast {
            center,
            ..Fast::NONE
        };
    }
    // The exact q is within eq = rq q.
    let rq = (rn + rd + U) / ((1.0 - rd) * (1.0 - U));
    let eq = rq * q + abs_term;
    let (r2s, err) = if ws0 == 0.0 {
        (q, (eq + U * q) * INFLATE)
    } else {
        // r2 = (N - 4 den w_0) / (4 den), rounded once at the end: the
        // numerator within its parts' bounds and two roundings, then the
        // quotient as above.
        let four_den = 4.0 * den;
        let t = four_den * ws0;
        let nn = num - t;
        let nn_err = num_err + 4.0 * ws0.abs() * den_err + U * (t.abs() + nn.abs()) + abs_term;
        let r2s = nn / four_den;
        let rr = (nn_err / nn.abs() + rd + U) / ((1.0 - rd) * (1.0 - U));
        let err = if rr < 0.5 {
            (rr * r2s.abs() + abs_term) * INFLATE
        } else {
            f64::INFINITY
        };
        (r2s, err)
    };
    // Back to the input's units: two exact steps unless the result leaves
    // the normal range (then the next tier rounds once instead).
    let r2 = back2(r2s);
    let r2_ok =
        err <= R2_RELATIVE_BOUND * (1.0 - R2_RELATIVE_BOUND) * r2s.abs() && certified_range(r2);
    if !(ex < f64::INFINITY) {
        return Fast {
            r2,
            r2_ok,
            center,
            ..Fast::NONE
        };
    }
    // The filter: |x|^2 = q within eq; the centre within e_c per
    // component (the offset's bound, its scaling's underflow, the sum's
    // rounding). The linear term 2 e_c |d|_1 <= 2 sqrt(3) e_c |d| is split
    // by 2 a b <= a^2 / rho + rho b^2 into a share of |d|^2 and a
    // constant.
    let big_r = back2(q);
    let rho = rho * back;
    let e_c = ((ex * back + 5e-324) + U * amax(&center)) * INFLATE;
    let e_r = back2(eq) * INFLATE + 5e-324;
    let k = 1.7320508075688774 * e_c; // sqrt(3) e_c, rounded up
    let side_a = (gamma(8.0) + k / rho) * INFLATE;
    let shift = big_r - wps[0].w;
    let side_c = (((gamma(8.0) * (big_r + wps[0].w.abs()) + e_r) + 3.0 * e_c * e_c)
        + (k * rho + U * shift.abs() + 1e-320))
        * INFLATE;
    if !(side_a < f64::INFINITY) || !(side_c < f64::INFINITY) || !shift.is_finite() {
        return Fast {
            r2,
            r2_ok,
            center,
            ..Fast::NONE
        };
    }
    Fast {
        r2,
        r2_ok,
        center,
        shift,
        side_a,
        side_c,
    }
}

/// The absolute term of the unscaled unweighted tier 1 (differences of
/// largest magnitude in [2^-60, 2^60]): a product that underflows is off by
/// at most 2^-1075 and its cofactors are below 2^390 in these formulas, over
/// fewer than 2^7 operations.
const ABS_UNSCALED: f64 = 2.409_919_865_102_884e-181; // 2^-600

/// Whether `m` (the largest difference) is in [2^-60, 2^60], where the
/// unweighted tier 1 runs unscaled.
#[inline(always)]
fn in_plain_range(m: f64) -> bool {
    (8.673_617_379_884_035e-19..=1.152_921_504_606_847e18).contains(&m)
}

/// `(2^-s, s)` that brings the largest difference `m` into [2^-60, 2^60]:
/// `(1, 0)` when it is there, else into [1, 2) ([`unit_scale`]). Scaling by
/// a power of two is exact (barring underflow, which the absolute term
/// covers), so the unweighted results are the same at every scale.
#[inline(always)]
fn plain_scale(m: f64) -> Option<(f64, i32)> {
    if in_plain_range(m) {
        Some((1.0, 0))
    } else {
        unit_scale(m)
    }
}

#[inline(always)]
fn scale3(a: &mut [f64; 3], f: f64) {
    a[0] *= f;
    a[1] *= f;
    a[2] *= f;
}

/// Tier 1, unweighted edge: `r2 = |v|^2 / 4`, centre `p_0 + v / 2`.
#[inline(always)]
fn fast_edge(wps: &[WeightedPoint]) -> Fast {
    let p0 = &wps[0].p;
    let mut v = sub3(&wps[1].p, p0);
    let center = [p0[0] + 0.5 * v[0], p0[1] + 0.5 * v[1], p0[2] + 0.5 * v[2]];
    let Some((f, s)) = plain_scale(amax(&v)) else {
        return Fast {
            center,
            ..Fast::NONE
        };
    };
    if s != 0 {
        scale3(&mut v, f);
    }
    let back = pow2(s);
    // |v|^2: depth 5 with v rounded, no cancellation, no overflow, and an
    // underflow of a square is negligible beside the largest.
    let r2 = ((0.25 * dot(&v, &v)) * back) * back;
    if !certified_range(r2) {
        return Fast {
            center,
            ..Fast::NONE
        };
    }
    let rho = amax(&v) * back;
    let e_c = (0.5 * U * rho + U * amax(&center) + 5e-324) * INFLATE;
    let e_r = gamma(5.0) * r2 * INFLATE + 5e-324;
    let k = 1.7320508075688774 * e_c;
    Fast {
        r2,
        r2_ok: true,
        center,
        shift: r2,
        side_a: (gamma(8.0) + k / rho) * INFLATE,
        side_c: (((gamma(8.0) * r2 + e_r) + 3.0 * e_c * e_c) + (k * rho + 1e-320)) * INFLATE,
    }
}

/// `|a|_1`.
#[inline(always)]
fn norm1<T: Real>(a: &[T; 3]) -> T {
    Real::abs(a[0]) + Real::abs(a[1]) + Real::abs(a[2])
}

/// Tier 1's quantities of an unweighted triangle ([`fast_triangle`]).
struct Triangle<T> {
    /// `|v_1|^2`, `|v_2|^2` and the largest components.
    b: [T; 2],
    m: [T; 2],
    num: T,
    num_err: T,
    den: T,
    den_err: T,
}

#[inline(always)]
fn triangle<T: Real>(v1: &[T; 3], v2: &[T; 3], w: &[T; 3]) -> Triangle<T> {
    let all = T::all;
    let (m1, m2) = (amax(v1), amax(v2));
    let (b1, b2, c2) = (dot(v1, v1), dot(v2, v2), dot(w, w));
    let n = cross(v1, v2);
    let den = dot(&n, &n);
    let num = (b1 * b2) * c2;
    // Depths with differences rounded: each squared length 5, so N 17; n
    // 4, |n|^2 by its components' bound.
    let e_n = all(gamma(4.0)) * (all(2.0) * m1 * m2) + all(ABS_UNSCALED);
    Triangle {
        b: [b1, b2],
        m: [m1, m2],
        num,
        num_err: all(gamma(17.0)) * num + all(ABS_UNSCALED),
        den,
        den_err: e_n * (all(2.0) * norm1(&n) + all(3.0) * e_n)
            + all(gamma(3.0)) * den
            + all(ABS_UNIT),
    }
}

/// Tier 1, unweighted triangle, unscaled when the differences allow it:
/// with side lengths `|v_1|`, `|v_2|`, `|w|` (`w = p_2 - p_1`, computed
/// from the points), `N = |t|^2 = |v_1|^2 |v_2|^2 |w|^2` (no cancellation;
/// the circumradius `abc / (4 area)`), `den = |v_1 x v_2|^2`, and the
/// offset `x = lambda_1 v_1 + lambda_2 v_2` with `lambda_1 = |v_2|^2 (-v_1
/// . w) / (2 den)` and `lambda_2 = |v_1|^2 (v_2 . w) / (2 den)` (the
/// Gram system solved with `den` for its determinant). The components of
/// `|v_1| x |v_2|` are at most `2 m_1 m_2` (`m_i` the largest component).
#[inline(always)]
fn fast_triangle<const FILTER: bool>(wps: &[WeightedPoint]) -> Fast {
    let p0 = &wps[0].p;
    let mut v1 = sub3(&wps[1].p, p0);
    let mut v2 = sub3(&wps[2].p, p0);
    let mut w = sub3(&wps[2].p, &wps[1].p);
    let Some((f, s)) = plain_scale(amax(&v1).max(amax(&v2))) else {
        return Fast::NONE;
    };
    if s != 0 {
        scale3(&mut v1, f);
        scale3(&mut v2, f);
        scale3(&mut w, f);
    }
    let Triangle {
        b: [b1, b2],
        m: [m1, m2],
        num,
        num_err,
        den,
        den_err,
    } = triangle(&v1, &v2, &w);
    let h = 1.0 / (2.0 * den);
    if !FILTER {
        // The squared radius only (the order-k mosaic).
        return finish(
            wps,
            s,
            0.0,
            ABS_UNSCALED,
            num,
            num_err,
            den,
            den_err,
            [0.0; 3],
            f64::INFINITY,
            1.0,
        );
    }
    let a1 = -dot(&v1, &w);
    let a2 = dot(&v2, &w);
    let l1 = (b2 * a1) * h;
    let l2 = (b1 * a2) * h;
    let x = [
        l1 * v1[0] + l2 * v2[0],
        l1 * v1[1] + l2 * v2[1],
        l1 * v1[2] + l2 * v2[2],
    ];
    let rd = den_err / den;
    let ex = if rd < 0.25 {
        // a_i: depth 5 on the absolute program sum |v_i| |w|; lambda_i:
        // b (5) and two products, h within rd + u (relative); x: one
        // product and one sum more on rounded v.
        let aw1 = v1[0].abs() * w[0].abs() + v1[1].abs() * w[1].abs() + v1[2].abs() * w[2].abs();
        let aw2 = v2[0].abs() * w[0].abs() + v2[1].abs() * w[1].abs() + v2[2].abs() * w[2].abs();
        let rh = (rd + 2.0 * U) / (1.0 - rd);
        let e1 = (b2 * h) * (gamma(5.0) * aw1 + (gamma(8.0) + rh) * a1.abs()) * (1.0 + rh);
        let e2 = (b1 * h) * (gamma(5.0) * aw2 + (gamma(8.0) + rh) * a2.abs()) * (1.0 + rh);
        ((e1 + gamma(3.0) * l1.abs()) * m1 + (e2 + gamma(3.0) * l2.abs()) * m2) * INFLATE
            + ABS_UNSCALED
    } else {
        f64::INFINITY
    };
    finish(
        wps,
        s,
        0.0,
        ABS_UNSCALED,
        num,
        num_err,
        den,
        den_err,
        x,
        ex,
        m1.max(m2),
    )
}

/// Tier 1's quantities of a tetrahedron (the module's table): `v` its
/// differences from vertex 0, rounded, `b` as there with its absolute-value
/// program `bt` of depth `db`.
struct Tetrahedron<T> {
    /// `D`, its absolute-value program and its error.
    d: T,
    dt: T,
    e_d: T,
    /// `c_j` and `Y`, and their absolute-value programs.
    c: [[T; 3]; 3],
    ct: [[T; 3]; 3],
    y: [T; 3],
    yt: [T; 3],
    num: T,
    num_err: T,
    den: T,
    den_err: T,
}

#[inline(always)]
fn tetrahedron<T: Real>(
    v: &[[T; 3]; 3],
    b: &[T; 3],
    bt: &[T; 3],
    db: f64,
    abs_term: T,
) -> Tetrahedron<T> {
    let all = T::all;
    let [v0, v1, v2] = v;
    let c = [cross(v1, v2), cross(v2, v0), cross(v0, v1)];
    let d = dot(v0, &c[0]);
    let [a0, a1, a2] = v.map(|r| r.map(Real::abs));
    let ct = [pcross(&a1, &a2), pcross(&a2, &a0), pcross(&a0, &a1)];
    let dt = dot(&a0, &ct[0]);
    // Depths with v rounded: c 4, D 8, Y db + 7.
    let e_d = all(gamma(8.0)) * dt + abs_term;
    let y = [0, 1, 2].map(|k| (b[0] * c[0][k] + b[1] * c[1][k]) + b[2] * c[2][k]);
    let yt = [0, 1, 2].map(|k| (bt[0] * ct[0][k] + bt[1] * ct[1][k]) + bt[2] * ct[2][k]);
    let e = [0, 1, 2].map(|k| {
        let e = all(gamma(db + 7.0)) * yt[k] + abs_term;
        e * (all(2.0) * Real::abs(y[k]) + e)
    });
    let num = dot(&y, &y);
    let den = d * d;
    Tetrahedron {
        d,
        dt,
        e_d,
        c,
        ct,
        y,
        yt,
        num,
        num_err: ((e[0] + e[1]) + e[2]) + all(gamma(3.0)) * num + all(ABS_UNIT),
        den,
        den_err: e_d * (all(2.0) * Real::abs(d) + e_d) + all(gamma(1.0)) * den + all(ABS_UNIT),
    }
}

impl<T: Real> Tetrahedron<T> {
    /// `2 D^2` times the centre's barycentric coordinates: `s_j = Y . c_j`
    /// for `j` = 1..3 (`c_j . v_k = D delta_jk`), and `s_0 = 2 D^2 - (s_1 +
    /// s_2 + s_3)`; and bounds on their errors, before the roundings of the
    /// bounds themselves. Depths: `Y` db + 7, `c` 4, so `s_j` db + 14, and
    /// `s_0` three more.
    #[inline(always)]
    fn sides(&self, db: f64, abs_term: T) -> ([T; 4], [T; 4]) {
        let all = T::all;
        let [s1, s2, s3] = [0, 1, 2].map(|j| dot(&self.y, &self.c[j]));
        let [t1, t2, t3] = [0, 1, 2].map(|j| dot(&self.yt, &self.ct[j]));
        let s0 = all(2.0) * self.den - ((s1 + s2) + s3);
        let t0 = all(2.0) * self.dt * self.dt + ((t1 + t2) + t3);
        let near = |t: T| all(gamma(db + 14.0)) * t + abs_term;
        (
            [s0, s1, s2, s3],
            [
                all(gamma(db + 17.0)) * t0 + abs_term,
                near(t1),
                near(t2),
                near(t3),
            ],
        )
    }
}

/// An unevaluated sum `x + lo` with `lo` a few units in the last place of
/// `x`'s absolute-value program, `x` split for products.
#[derive(Clone, Copy)]
struct Double<T> {
    hi: Factor<T>,
    lo: T,
}

impl<T: Real> Double<T> {
    #[inline(always)]
    fn new((hi, lo): (T, T)) -> Self {
        Double {
            hi: Factor::new(hi),
            lo,
        }
    }
}

// (T. Ogita, S. M. Rump and S. Oishi, "Accurate sum and dot product", SIAM
// J. Sci. Comput. 26(6), 2005.)
/// `sum_k a_k b_k` after Dot2 with the factors' low parts: the terms
/// of `hi + lo` that are of first order in `u`. Rounding errors and what is
/// left out are of second order.
#[inline(never)]
fn dot2<T: Real>(a: &[Double<T>; 3], b: &[Double<T>; 3]) -> (T, T) {
    let (p0, e0) = a[0].hi.times(&b[0].hi);
    let (p1, e1) = a[1].hi.times(&b[1].hi);
    let (p2, e2) = a[2].hi.times(&b[2].hi);
    let t0 = a[0].hi.x * b[0].lo + a[0].lo * b[0].hi.x;
    let t1 = a[1].hi.x * b[1].lo + a[1].lo * b[1].hi.x;
    let t2 = a[2].hi.x * b[2].lo + a[2].lo * b[2].hi.x;
    let (s, f1) = two_sum(p0, p1);
    let (s, f2) = two_sum(s, p2);
    (s, ((e0 + e1) + e2) + (f1 + f2) + ((t0 + t1) + t2))
}

/// The squared radius of a tetrahedron without weights as `hi + lo`,
/// normalized: tier 1's formulas in twice the working precision.
///
/// In units of `u^2` times the absolute-value program of each quantity, with
/// exact differences: a component of a `c_j` has an error of at most 14 (its
/// low part is 4 u: two products, their difference, and the differences'
/// low parts), a `b_j` 19 (5 u), `D` 53 and `Y` 108. The last three steps, two
/// sums of squares and a quotient, add less than 100 u^2 relative to the
/// result.
#[inline(always)]
fn sharp<T: Real>(p: &[[T; 3]; 4]) -> (T, T) {
    let [p0, p1, p2, p3] = p;
    let v = [
        difference2(p1, p0),
        difference2(p2, p0),
        difference2(p3, p0),
    ];
    let c = [
        cross2(&v[1], &v[2]),
        cross2(&v[2], &v[0]),
        cross2(&v[0], &v[1]),
    ];
    let b = [
        Double::new(square2(&v[0])),
        Double::new(square2(&v[1])),
        Double::new(square2(&v[2])),
    ];
    let d = normal2(dot2(&v[0], &c[0]));
    let y = [
        normal2(dot2(&b, &[c[0][0], c[1][0], c[2][0]])),
        normal2(dot2(&b, &[c[0][1], c[1][1], c[2][1]])),
        normal2(dot2(&b, &[c[0][2], c[1][2], c[2][2]])),
    ];
    let (num, num_lo) = square2(&y);
    // 4 D^2
    let four = T::all(4.0);
    let (den, e) = d.hi.times(&d.hi);
    let twice = d.hi.x * d.lo;
    let (den, den_lo) = (four * den, four * (e + (twice + twice)));
    let q = num / den;
    let (p, e) = Factor::new(q).times(&Factor::new(den));
    let rest = ((num - p) - e) + (num_lo - q * den_lo);
    // (|rest / den| is a few u of q.)
    let r = rest / den;
    let hi = q + r;
    (hi, r - (hi - q))
}

/// `a - b`, exactly.
#[inline(never)]
fn difference2<T: Real>(a: &[T; 3], b: &[T; 3]) -> [Double<T>; 3] {
    [
        Double::new(two_diff(a[0], b[0])),
        Double::new(two_diff(a[1], b[1])),
        Double::new(two_diff(a[2], b[2])),
    ]
}

/// `a x b`.
#[inline(never)]
fn cross2<T: Real>(a: &[Double<T>; 3], b: &[Double<T>; 3]) -> [Double<T>; 3] {
    [
        minor2(&a[1], &a[2], &b[1], &b[2]),
        minor2(&a[2], &a[0], &b[2], &b[0]),
        minor2(&a[0], &a[1], &b[0], &b[1]),
    ]
}

/// `a d - b c`.
#[inline(always)]
fn minor2<T: Real>(a: &Double<T>, b: &Double<T>, c: &Double<T>, d: &Double<T>) -> Double<T> {
    let (p, e) = a.hi.times(&d.hi);
    let (q, g) = b.hi.times(&c.hi);
    let (s, f) = two_diff(p, q);
    let t = (a.hi.x * d.lo + a.lo * d.hi.x) - (b.hi.x * c.lo + b.lo * c.hi.x);
    Double::new((s, ((e - g) + f) + t))
}

#[inline(always)]
fn square2<T: Real>(a: &[Double<T>; 3]) -> (T, T) {
    dot2(a, a)
}

#[inline(never)]
fn normal2<T: Real>((hi, lo): (T, T)) -> Double<T> {
    Double::new(two_sum(hi, lo))
}

/// Tier 1, unweighted tetrahedron, unscaled when the differences allow it
/// (`r2` and the centre; no filter terms: a tetrahedron is no facet here).
#[inline(always)]
fn fast_tetrahedron<const CENTER: bool>(wps: &[WeightedPoint]) -> Fast {
    let p0 = &wps[0].p;
    let mut v = [
        sub3(&wps[1].p, p0),
        sub3(&wps[2].p, p0),
        sub3(&wps[3].p, p0),
    ];
    let Some((f, s)) = plain_scale(amax(&v[0]).max(amax(&v[1])).max(amax(&v[2]))) else {
        return Fast::NONE;
    };
    if s != 0 {
        for r in &mut v {
            scale3(r, f);
        }
    }
    let b = v.map(|r| dot(&r, &r));
    let t = tetrahedron(&v, &b, &b, 5.0, ABS_UNSCALED);
    let x = if CENTER {
        let h = 1.0 / (2.0 * t.d);
        t.y.map(|y| y * h)
    } else {
        [0.0; 3]
    };
    finish(
        wps,
        s,
        0.0,
        ABS_UNSCALED,
        t.num,
        t.num_err,
        t.den,
        t.den_err,
        x,
        f64::INFINITY,
        1.0,
    )
}

/// The kernels of the weighted alpha sweep: a tetrahedron's squared radius
/// and the side of its orthogonal centre against each facet in one
/// computation; a triangle's and an edge's squared radius; and the Gabriel
/// tests of an edge in a triangle and of a vertex in an edge. Without
/// weights the formulas lose their weight terms (and their depths shrink).
pub(crate) mod alpha_kernels {
    use super::*;

    /// `(1 + W)^3` for the absolute term, `W` the largest |weight|.
    #[inline(always)]
    fn weight_factor(w: &[f64]) -> f64 {
        let mut m = 0.0f64;
        for &x in w {
            m = if x.abs() > m { x.abs() } else { m };
        }
        let f = 1.0 + m;
        f * f * f
    }

    /// The squared radius of a tetrahedron's orthogonal sphere (within
    /// [`R2_RELATIVE_BOUND`]) and, for each vertex `i`, the exact sign of
    /// the power distance of vertex `i` to the orthogonal sphere of the
    /// opposite facet (the facet is attached by the tetrahedron iff it is
    /// negative). Along the pencil of spheres orthogonal to a facet the power
    /// distance of the opposite vertex is linear and vanishes at the
    /// tetrahedron's centre, so that sign is the sign of the centre's `i`-th
    /// barycentric coordinate: with the offset `x = Y / (2 D)` and `c_j .
    /// v_k = D delta_jk`, the coordinates are `Y . c_j / (2 D^2)` (j = 1..3)
    /// and one minus their sum, so the signs are those of `Y . c_j` and `2
    /// D^2 - Y . (c_1 + c_2 + c_3)`. Each is filtered with its absolute-value
    /// program and decided exactly ([`exact_sign`]) when the filter cannot.
    ///
    /// `W`: whether the points may have weights (`false`: every weight is
    /// 0, and the weight terms are left out).
    pub fn tetrahedron<const W: bool>(wps: &[WeightedPoint; 4]) -> (f64, [i32; 4]) {
        let p0 = &wps[0].p;
        let mut v = [
            sub3(&wps[1].p, p0),
            sub3(&wps[2].p, p0),
            sub3(&wps[3].p, p0),
        ];
        let weighted = W && wps.iter().any(|q| q.w != 0.0);
        let mut sides = [2i32; 4];
        let mut r2 = f64::NAN;
        let m = amax(&v[0]).max(amax(&v[1])).max(amax(&v[2]));
        // Weighted: scaled into [1, 2) as the general tier 1 (its absolute
        // term is for that scale).
        let scale = if weighted {
            unit_scale(m)
        } else {
            plain_scale(m)
        };
        if let Some((f, s)) = scale {
            if s != 0 {
                for r in &mut v {
                    scale3(r, f);
                }
            }
            let mut ws = [0.0f64; 4];
            if weighted {
                for i in 0..4 {
                    ws[i] = if s != 0 { (wps[i].w * f) * f } else { wps[i].w };
                }
            }
            let abs_term = if weighted {
                ABS_UNIT * weight_factor(&ws)
            } else {
                ABS_UNSCALED
            };
            let vv = [dot(&v[0], &v[0]), dot(&v[1], &v[1]), dot(&v[2], &v[2])];
            let (b, bt) = if weighted {
                (
                    [0, 1, 2].map(|i| (vv[i] - ws[i + 1]) + ws[0]),
                    [0, 1, 2].map(|i| (vv[i] + ws[i + 1].abs()) + ws[0].abs()),
                )
            } else {
                (vv, vv)
            };
            // Depths with v rounded: b 5, 7 weighted.
            let db = if weighted { 7.0 } else { 5.0 };
            let t = super::tetrahedron(&v, &b, &bt, db, abs_term);
            let (num, num_err, den, den_err) = (t.num, t.num_err, t.den, t.den_err);
            let rd = den_err / den;
            // r2 = (num - 4 den w_0) / (4 den), one rounding at the end (the
            // numerator's subtraction exact without weights).
            let four_den = 4.0 * den;
            let (nn, nn_err) = if weighted {
                let t = four_den * ws[0];
                let nn = num - t;
                (
                    nn,
                    num_err + 4.0 * ws[0].abs() * den_err + U * (t.abs() + nn.abs()) + abs_term,
                )
            } else {
                (num, num_err)
            };
            let r2s = nn / four_den;
            let rn = nn_err / nn.abs();
            if rd < 0.5 && rn < 0.5 && r2s.is_finite() {
                let rr = (rn + rd + U) / ((1.0 - rd) * (1.0 - U));
                // (U r2: the unweighted tier 1 counts the quotient twice.)
                let extra = if weighted { 0.0 } else { U * r2s.abs() };
                let err = (rr * r2s.abs() + abs_term + extra) * INFLATE;
                let back = pow2(s);
                let r2u = (r2s * back) * back;
                if err <= R2_RELATIVE_BOUND * (1.0 - R2_RELATIVE_BOUND) * r2s.abs()
                    && certified_range(r2u)
                {
                    r2 = r2u;
                }
            }
            if t.d.abs() > t.e_d * INFLATE {
                let (s, bounds) = t.sides(db, abs_term);
                for i in 0..4 {
                    if s[i] > bounds[i] * INFLATE {
                        sides[i] = 1;
                    } else if s[i] < -bounds[i] * INFLATE {
                        sides[i] = -1;
                    }
                }
            }
        }
        if r2.is_nan() {
            r2 = slow_r2(wps);
        }
        for i in 0..4 {
            if sides[i] == 2 {
                let mut facet = [WeightedPoint::default(); 3];
                for (k, j) in (0..4).filter(|&j| j != i).enumerate() {
                    facet[k] = wps[j];
                }
                sides[i] = exact_sign(&facet, &wps[i]);
            }
        }
        (r2, sides)
    }

    /// Of a tetrahedron in [`Found::bits`]: bit `k` tells that it attaches
    /// the facet opposite vertex `k`, bit [`angle_bit`]`(k, l)` that this
    /// facet attaches its edge opposite `l`.
    #[inline(always)]
    pub const fn angle_bit(k: usize, l: usize) -> u32 {
        1 << (4 + 4 * k + l)
    }
    /// The angle bits of the facet opposite `k` are decided.
    #[inline(always)]
    pub const fn angles_known(k: usize) -> u32 {
        1 << (20 + k)
    }
    /// The facets' bits are decided.
    pub const FACETS_KNOWN: u32 = 1 << 24;
    /// The squared radius is decided.
    pub const RADIUS_KNOWN: u32 = 1 << 25;

    /// What [`two_tetrahedra`] finds, by lane.
    #[derive(Clone, Copy, Debug, PartialEq)]
    pub struct Found {
        /// The squared radius of [`tetrahedron`] when it is known; when only
        /// the facets are, what [`two_radii`] needs to compute it.
        pub value: F64x2,
        pub bits: Mask2,
    }

    /// Whether the sum of one to three squared lengths says that their
    /// largest component is in the range of [`in_plain_range`].
    #[inline(always)]
    fn plain(x: F64x2) -> Mask2 {
        const LO: f64 = 1.0 / (1u128 << 116) as f64;
        const HI: f64 = (1u128 << 119) as f64;
        F64x2::all(LO).below(x) & x.below(F64x2::all(HI))
    }

    /// `rel`, a bound on `rn + rd`, the relative errors of `num` and `den`;
    /// and whether `den > 2^-400`: for differences in the plain range neither
    /// a product nor a quotient then leaves the normal range, here and in
    /// [`two_radii`] (`num >= den m^2`, as the radius is at least half the
    /// largest difference `m`; `num < 2^490`).
    #[inline(always)]
    fn relative(num: F64x2, num_err: F64x2, den: F64x2, den_err: F64x2) -> (F64x2, Mask2) {
        const LO: f64 = 3.872591914849318e-121; // 2^-400
        let rel = (num_err * den + den_err * num) / (num * den);
        (rel, F64x2::all(LO).below(den))
    }

    /// Whether [`tetrahedron`] and [`finish`] return `num / (4 den)`, for
    /// numbers in the normal range. Their rule is `(rn + rd + u) / ((1 - rd)
    /// (1 - u)) + u` below 2^-44 = 512 u but for factors within 2^-39 of 1:
    /// `rn + rd < 508 u` is enough.
    #[inline(always)]
    fn certified(rel: F64x2) -> Mask2 {
        rel.below(F64x2::all(508.0 * U))
    }

    /// The bits of the facet opposite `k` with the vertices `at`, from the
    /// squared lengths of the edges opposite them.
    #[inline(always)]
    fn angles(k: usize, at: [usize; 3], l: [F64x2; 3]) -> Mask2 {
        let all = F64x2::all;
        let sum = (l[2] + l[1]) + l[0];
        let twice = [l[0] + l[0], l[1] + l[1], l[2] + l[2]];
        let longest = Real::max(Real::max(twice[0], twice[1]), twice[2]);
        let error = all(24.0 * U) * sum + all(ABS_UNSCALED);
        error.below(Real::abs(longest - sum)).bit(angles_known(k))
            | sum.below(twice[0]).bit(angle_bit(k, at[0]))
            | sum.below(twice[1]).bit(angle_bit(k, at[1]))
            | sum.below(twice[2]).bit(angle_bit(k, at[2]))
    }

    /// [`tetrahedron`] and the signs of [`edge_side`] in its facets for two
    /// tetrahedra without weights, as far as a pass without branches decides
    /// them. The squared radius has the same bits as there: the formulas are
    /// the same source, and what `certified` accepts that rule accepts.
    ///
    /// A triangle attaches an edge when its angle opposite is obtuse: when
    /// the edge's squared length is above the sum of the two others. With
    /// `s` the sum of all three, the sign of `2 l - s` for its longest edge
    /// decides, if it is certain: the other two are then not attached, and
    /// their computed values say so. A squared length has 5 roundings, the
    /// sum two more and the difference one, so the error is below `6 u (2 l)
    /// + 8 u s <= 20 u s`, times 1 + 2^-40; the test takes 24.
    #[inline(never)]
    pub fn two_tetrahedra(p: &[[F64x2; 3]; 4]) -> Found {
        let all = F64x2::all;
        let [p0, p1, p2, p3] = p;
        let v = [sub3(p1, p0), sub3(p2, p0), sub3(p3, p0)];
        let b = [dot(&v[0], &v[0]), dot(&v[1], &v[1]), dot(&v[2], &v[2])];
        let abs_term = all(ABS_UNSCALED);
        let t = super::tetrahedron(&v, &b, &b, 5.0, abs_term);
        let (s, bounds) = t.sides(5.0, abs_term);
        let (rel, normal) = relative(t.num, t.num_err, t.den, t.den_err);
        let radius = certified(rel);
        // `rel` is above 2 e_d / |D|: `D` has its sign. In between, where
        // that rule might accept, it decides itself.
        let between = !radius & rel.below(all(516.0 * U));
        let mut facets = plain((b[0] + b[1]) + b[2]) & normal;
        facets = facets & rel.below(all(MOST_REL)) & !between;
        for k in 0..4 {
            facets = facets & (bounds[k] * all(INFLATE)).below(Real::abs(s[k]));
        }
        let mut bits = facets.bit(FACETS_KNOWN) | (facets & radius).bit(RADIUS_KNOWN);
        for k in 0..4 {
            bits = bits | s[k].below(all(0.0)).bit(1 << k);
        }
        // Squared lengths of 01, 02, 03, 12, 13, 23.
        let (w12, w13, w23) = (sub3(p2, p1), sub3(p3, p1), sub3(p3, p2));
        let l = [
            b[0],
            b[1],
            b[2],
            dot(&w12, &w12),
            dot(&w13, &w13),
            dot(&w23, &w23),
        ];
        // By facet, its vertices and the edges opposite them.
        bits = bits
            | angles(0, [1, 2, 3], [l[5], l[4], l[3]])
            | angles(1, [0, 2, 3], [l[5], l[2], l[1]])
            | angles(2, [0, 1, 3], [l[4], l[2], l[0]])
            | angles(3, [0, 1, 2], [l[3], l[1], l[0]]);
        // (An overflow has left the plain range; its bits are not known.)
        Found {
            value: (t.num / (all(4.0) * t.den)).or_else(radius, rel),
            bits,
        }
    }

    /// The largest `rel` with which [`two_radii`] takes a tetrahedron, 2^-20.
    const MOST_REL: f64 = 9.5367431640625e-7;

    /// The squared radii that [`two_tetrahedra`] left open, from its `rel`:
    /// tier 2's results to the bit, per lane if the mask holds.
    ///
    /// Tier 2 returns the double nearest to a value within `E_2` of the exact
    /// squared radius, relatively. [`sharp`]'s `hi + lo` is within `E` of it.
    /// So when every number within `err >= E + E_2` of `hi + lo` rounds to
    /// `hi`, tier 2's result is `hi`.
    ///
    /// In units of `u`, tier 1's errors `e` of `D` and `Y` are 8 and 12
    /// times the permanents, tier 2's 5 and 8 times 128 u, so its relative
    /// errors are at most 43 u times tier 1's, twice that where a component of
    /// `Y` is below its error: `E_2 <= 87 u rel + 6 2^-100`. With [`sharp`]'s bounds (53
    /// u^2 and 108 u^2 times the permanents) `E <= 18 u rel + 2^-99`. `err`
    /// is more than twice their sum. (Tier 2 accepts: its rule asks for `E_2` below 2^-45.)
    #[inline(never)]
    pub fn two_radii(p: &[[F64x2; 3]; 4], rel: F64x2) -> (F64x2, Mask2) {
        let all = F64x2::all;
        let (hi, lo) = super::sharp(p);
        const SLOPE: f64 = 2.842170943040401e-14; // 2^-45
        const LEAST: f64 = 2.524354896707238e-29; // 2^-95
        let err = hi * (all(SLOPE) * rel + all(LEAST));
        let (from, to) = (hi + (lo - err), hi + (lo + err));
        let rounds = !from.below(to);
        (hi, rounds)
    }

    /// The edge of a tetrahedron between two of its vertices, in the order
    /// 01, 02, 03, 12, 13, 23 (9: no edge). Opposite edges add up to 5.
    pub const EDGE: [[usize; 4]; 4] = [[9, 0, 1, 2], [0, 9, 3, 4], [1, 3, 9, 5], [2, 4, 5, 9]];

    /// [`triangle_r2`] of two triangles without weights: per lane the squared
    /// radius, and whether that function returns it.
    #[inline(never)]
    pub fn two_triangles(p: &[[F64x2; 3]; 3]) -> (F64x2, Mask2) {
        let [p0, p1, p2] = p;
        let t = super::triangle(&sub3(p1, p0), &sub3(p2, p0), &sub3(p2, p1));
        let (rel, normal) = relative(t.num, t.num_err, t.den, t.den_err);
        (
            t.num / (F64x2::all(4.0) * t.den),
            plain(t.b[0] + t.b[1]) & normal & certified(rel),
        )
    }

    /// [`edge_r2`] of two edges without weights, as [`two_triangles`].
    #[inline(always)]
    pub fn two_edges(p: &[[F64x2; 3]; 2]) -> (F64x2, Mask2) {
        let v = sub3(&p[1], &p[0]);
        let length = dot(&v, &v);
        (F64x2::all(0.25) * length, plain(length))
    }

    /// The squared radius of a triangle (within [`R2_RELATIVE_BOUND`]).
    pub fn triangle_r2<const W: bool>(wps: &[WeightedPoint; 3]) -> f64 {
        let f = if !W || wps.iter().all(|q| q.w == 0.0) {
            fast_triangle::<false>(wps)
        } else {
            fast::<2>(wps)
        };
        if f.r2_ok {
            f.r2
        } else {
            slow_r2(wps)
        }
    }

    /// The squared radius of an edge (within [`R2_RELATIVE_BOUND`]).
    pub fn edge_r2<const W: bool>(wps: &[WeightedPoint; 2]) -> f64 {
        let f = if !W || (wps[0].w == 0.0 && wps[1].w == 0.0) {
            fast_edge(wps)
        } else {
            fast::<1>(wps)
        };
        if f.r2_ok {
            f.r2
        } else {
            slow_r2(wps)
        }
    }

    /// The exact sign of the power distance of `q` to the orthogonal sphere
    /// of the edge `ab`, times `|b - a|^2`: with `u = q - a`, `v = b - a`,
    /// `(|u|^2 + w_a - w_q) |v|^2 - (|v|^2 - w_b + w_a) (u . v)`; without
    /// weights `|v|^2 (a - q) . (b - q)`, so the sign of `(a - q) . (b - q)`
    /// (depths 14 and 4).
    #[inline(always)]
    pub fn edge_side<const W: bool>(
        a: &WeightedPoint,
        b: &WeightedPoint,
        q: &WeightedPoint,
    ) -> i32 {
        let (val, bound) = if !W || (a.w == 0.0 && b.w == 0.0 && q.w == 0.0) {
            let u = sub3(&a.p, &q.p);
            let w = sub3(&b.p, &q.p);
            let st = u[0].abs() * w[0].abs() + u[1].abs() * w[1].abs() + u[2].abs() * w[2].abs();
            (dot(&u, &w), (gamma(4.0) * st) * INFLATE + 2e-323)
        } else {
            let u = sub3(&q.p, &a.p);
            let v = sub3(&b.p, &a.p);
            let uu = dot(&u, &u);
            let vv = dot(&v, &v);
            let uv = dot(&u, &v);
            let l = (uu + a.w) - q.w;
            let lt = (uu + a.w.abs()) + q.w.abs();
            let beta = (vv - b.w) + a.w;
            let bt = (vv + b.w.abs()) + a.w.abs();
            let uvt = u[0].abs() * v[0].abs() + u[1].abs() * v[1].abs() + u[2].abs() * v[2].abs();
            let abs = 16.0 * 5e-324 * (((1.0 + lt) + bt) + (vv + uvt));
            (
                l * vv - beta * uv,
                (gamma(14.0) * (lt * vv + bt * uvt) + abs) * INFLATE,
            )
        };
        if val > bound {
            1
        } else if val < -bound {
            -1
        } else {
            exact_sign(&[*a, *b], q)
        }
    }

    /// The exact sign of the power distance of `q` to the vertex `a` (its
    /// own sphere, squared radius `-w_a`): `|q - a|^2 + w_a - w_q` (depth
    /// 7).
    pub fn vertex_side(a: &WeightedPoint, q: &WeightedPoint) -> i32 {
        let u = sub3(&q.p, &a.p);
        let uu = dot(&u, &u);
        let val = (uu + a.w) - q.w;
        let bound = (gamma(7.0) * ((uu + a.w.abs()) + q.w.abs()) + 2e-323) * INFLATE;
        if val > bound {
            1
        } else if val < -bound {
            -1
        } else {
            exact_sign(&[*a], q)
        }
    }

    /// The exact sign of the power distance of `q` to the orthogonal sphere
    /// of `facet` (1 to 3 points), in integers ([`power_side_exact`]).
    #[inline(never)]
    pub fn exact_sign(facet: &[WeightedPoint], q: &WeightedPoint) -> i32 {
        power_side_exact(facet, q)
    }
}

/// Tier 1 for 1 to 4 points.
#[inline]
pub(crate) fn fast_sphere(wps: &[WeightedPoint]) -> Fast {
    let unweighted = wps.iter().all(|q| q.w == 0.0);
    match wps.len() - 1 {
        0 => Fast {
            r2: -wps[0].w,
            r2_ok: true,
            center: wps[0].p,
            shift: -wps[0].w,
            side_a: gamma(8.0) * INFLATE,
            side_c: (gamma(8.0) * wps[0].w.abs() + 1e-320) * INFLATE,
        },
        1 if unweighted => fast_edge(wps),
        2 if unweighted => fast_triangle::<true>(wps),
        3 if unweighted => fast_tetrahedron::<true>(wps),
        1 => fast::<1>(wps),
        2 => fast::<2>(wps),
        _ => fast::<3>(wps),
    }
}

/// A double-double `hi + lo` with `hi = fl(hi + lo)`.
#[derive(Clone, Copy, Debug, Default)]
struct Dd(f64, f64);

#[inline(always)]
fn fast_two_sum(a: f64, b: f64) -> Dd {
    let s = a + b;
    Dd(s, b - (s - a))
}

impl Dd {
    #[inline(always)]
    fn add(self, y: Dd) -> Dd {
        // AccurateDWPlusDW (Joldes, Muller, Popescu, Algorithm 6).
        let (sh, sl) = two_sum(self.0, y.0);
        let (th, tl) = two_sum(self.1, y.1);
        let v = fast_two_sum(sh, sl + th);
        fast_two_sum(v.0, tl + v.1)
    }
    #[inline(always)]
    fn neg(self) -> Dd {
        Dd(-self.0, -self.1)
    }
    #[inline(always)]
    fn sub(self, y: Dd) -> Dd {
        self.add(y.neg())
    }
    #[inline(always)]
    fn mul(self, y: Dd) -> Dd {
        // DWTimesDW1 (ibid., Algorithm 10).
        let (ch, cl1) = two_product(self.0, y.0);
        let cl2 = self.0 * y.1 + self.1 * y.0;
        fast_two_sum(ch, cl1 + cl2)
    }
    #[inline(always)]
    fn mul_d(self, y: f64) -> Dd {
        // DWTimesFP1 (ibid., Algorithm 7).
        let (ch, cl1) = two_product(self.0, y);
        fast_two_sum(ch, cl1 + self.1 * y)
    }
    #[inline(always)]
    fn div(self, y: Dd) -> Dd {
        // DWDivDW2 (ibid., Algorithm 17).
        let th = self.0 / y.0;
        let r = y.mul_d(th);
        let (ph, pl) = two_diff(self.0, r.0);
        let dl = (self.1 - r.1) + pl;
        let d = ph + dl;
        fast_two_sum(th, d / y.0)
    }
}

#[inline(always)]
fn dd_dot(a: &[Dd; 3], b: &[Dd; 3]) -> Dd {
    a[0].mul(b[0]).add(a[1].mul(b[1])).add(a[2].mul(b[2]))
}

#[inline(always)]
fn dd_cross(a: &[Dd; 3], b: &[Dd; 3]) -> [Dd; 3] {
    [
        a[1].mul(b[2]).sub(a[2].mul(b[1])),
        a[2].mul(b[0]).sub(a[0].mul(b[2])),
        a[0].mul(b[1]).sub(a[1].mul(b[0])),
    ]
}

/// `|a|^2` of a double-double vector known to within `e`, and a bound on
/// its distance to the exact value (`L` squares, `L` roundings, and what
/// underflows).
#[inline(always)]
fn dd_norm2<const L: usize>(a: &[Dd; L], e: &[f64; L]) -> (Dd, f64) {
    let mut s = a[0].mul(a[0]);
    for c in 1..L {
        s = s.add(a[c].mul(a[c]));
    }
    let mut b = 0.0;
    for c in 0..L {
        b += e[c] * (2.0 * a[c].0.abs() + e[c]);
    }
    let rounding = gamma_dd(L as f64) * s.0.abs() * (1.0 + 4.0 * U);
    (s, b + rounding + ABS_UNIT)
}

/// Tier 2 for `K + 1` points: `Some(r2)` within [`R2_RELATIVE_BOUND`].
#[inline(never)]
fn dd_r2<const K: usize>(wps: &[WeightedPoint], k: i32) -> Option<f64> {
    let sc = scaled::<K>(wps)?;
    let mut v = [[Dd::default(); 3]; K];
    let mut a = [[0.0f64; 3]; K];
    for i in 0..K {
        for c in 0..3 {
            // Exact: the scaled hi and lo of the difference (lo may be
            // subnormal; an underflow there is in the absolute term).
            v[i][c] = fast_two_sum(sc.hi[i][c], sc.lo[i][c]);
            a[i][c] = sc.hi[i][c].abs() * (1.0 + 2.0 * U);
        }
    }
    let abs_term = sc.abs_term;
    let w = sc.w.map(|x| Dd(x, 0.0));
    // Depths with exact leaves: |v|^2 3, b 5 weighted, cross 2.
    let db = if sc.weighted { 5.0 } else { 3.0 };
    let dc = 2.0;
    let mut b = [Dd::default(); 3];
    let mut bt = [0.0f64; 3];
    for i in 0..K {
        let vv = dd_dot(&v[i], &v[i]);
        let at = a[i][0] * a[i][0] + a[i][1] * a[i][1] + a[i][2] * a[i][2];
        if sc.weighted {
            b[i] = vv.sub(w[i + 1]).add(w[0]);
            bt[i] = (at + sc.w[i + 1].abs()) + sc.w[0].abs();
        } else {
            b[i] = vv;
            bt[i] = at;
        }
    }
    let (num, num_err, den, den_err): (Dd, f64, Dd, f64);
    if K == 1 {
        (num, num_err) = dd_norm2(&[b[0]], &[gamma_dd(db) * bt[0] + abs_term]);
        (den, den_err) = dd_norm2(&v[0], &[abs_term; 3]);
    } else if K == 2 {
        let n = dd_cross(&v[0], &v[1]);
        let nt = pcross(&a[0], &a[1]);
        let mut t = [Dd::default(); 3];
        let mut e_t = [0.0f64; 3];
        let mut e_n = [0.0f64; 3];
        for c in 0..3 {
            t[c] = b[0].mul(v[1][c]).sub(b[1].mul(v[0][c]));
            e_t[c] = gamma_dd(db + 2.0) * (bt[0] * a[1][c] + bt[1] * a[0][c]) + abs_term;
            e_n[c] = gamma_dd(dc) * nt[c] + abs_term;
        }
        (num, num_err) = dd_norm2(&t, &e_t);
        (den, den_err) = dd_norm2(&n, &e_n);
    } else {
        let c = [
            dd_cross(&v[1], &v[2]),
            dd_cross(&v[2], &v[0]),
            dd_cross(&v[0], &v[1]),
        ];
        let ct = [
            pcross(&a[1], &a[2]),
            pcross(&a[2], &a[0]),
            pcross(&a[0], &a[1]),
        ];
        let d = dd_dot(&v[0], &c[0]);
        let e_d = gamma_dd(dc + 3.0) * dot(&a[0], &ct[0]) + abs_term;
        let mut y = [Dd::default(); 3];
        let mut e_y = [0.0f64; 3];
        for k in 0..3 {
            y[k] = b[0]
                .mul(c[0][k])
                .add(b[1].mul(c[1][k]))
                .add(b[2].mul(c[2][k]));
            e_y[k] = gamma_dd(db + dc + 3.0)
                * ((bt[0] * ct[0][k] + bt[1] * ct[1][k]) + bt[2] * ct[2][k])
                + abs_term;
        }
        (num, num_err) = dd_norm2(&y, &e_y);
        (den, den_err) = dd_norm2(&[d], &[e_d]);
    }
    let q = num.div(den.mul_d(4.0));
    let rn = num_err / num.0.abs();
    let rd = den_err / den.0.abs();
    if !(rd < 0.5) || !(rn < 0.5) || !q.0.is_finite() {
        return None;
    }
    // The quotient (one operation) and the subtraction (one more).
    let rq = (rn + rd + UDD) / ((1.0 - rd) * (1.0 - UDD));
    let r2 = q.sub(w[0]);
    let r2s = r2.0;
    let err = (rq * q.0.abs() * (1.0 + 4.0 * U)
        + UDD * r2s.abs() * (1.0 + 4.0 * U)
        + U * r2s.abs()
        + abs_term)
        * INFLATE;
    let r2u = scale2(r2s, 2 * sc.s + k);
    if err <= R2_RELATIVE_BOUND * (1.0 - R2_RELATIVE_BOUND) * r2s.abs() && certified_range(r2u) {
        Some(r2u)
    } else {
        None
    }
}

/// Tiers 2 and 3 for `r2` (tier 1 did not certify it).
#[inline(never)]
fn slow_r2(wps: &[WeightedPoint]) -> f64 {
    slow_r2_scaled(wps, 0)
}

/// Tiers 2 and 3 for `r2 2^k`.
#[inline(never)]
fn slow_r2_scaled(wps: &[WeightedPoint], k: i32) -> f64 {
    let dd = match wps.len() - 1 {
        1 => dd_r2::<1>(wps, k),
        2 => dd_r2::<2>(wps, k),
        _ => dd_r2::<3>(wps, k),
    };
    match dd {
        Some(r2) => r2,
        None => exact::sphere(wps, false, k).r2,
    }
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

/// The power sphere of 1 to 4 weighted points (see the module
/// documentation). Refuses any other count.
pub fn power_sphere(wps: &[WeightedPoint]) -> Result<Sphere, Error> {
    if wps.is_empty() || wps.len() > 4 {
        return Err(Error::InvalidInput(
            "power_sphere: need 1 to 4 points".to_string(),
        ));
    }
    let f = fast_sphere(wps);
    if !f.r2_ok {
        // The centre of an uncertified sphere may be far off (dependent
        // points): take the exact one.
        return Ok(Sphere {
            center: exact::sphere(wps, true, 0).center,
            r2: slow_r2(wps),
        });
    }
    Ok(Sphere {
        center: f.center,
        r2: f.r2,
    })
}

/// [`power_sphere`] by the exact tier only: `r2` and every centre
/// coordinate correctly rounded (tests and measurements).
#[doc(hidden)]
pub fn power_sphere_exact(wps: &[WeightedPoint]) -> Sphere {
    exact::sphere(wps, true, 0)
}

/// The squared radius of [`power_sphere`] times `2^k`, rounded once (1 to
/// 4 points, else a panic): within [`R2_RELATIVE_BOUND`] of the exact
/// `r2 2^k` where that is a normal double, its nearest double otherwise.
/// The order-k Delaunay mosaic takes its radii in the units of its scaled cloud this
/// way, so that they are the same at every power-of-two scale.
pub(crate) fn squared_radius_scaled(wps: &[WeightedPoint], k: i32) -> f64 {
    if wps.len() == 1 {
        return scale2(-wps[0].w, k);
    }
    let unweighted = wps.iter().all(|q| q.w == 0.0);
    let f = match wps.len() {
        3 if unweighted => fast_triangle::<false>(wps),
        4 if unweighted => fast_tetrahedron::<false>(wps),
        _ => fast_sphere(wps),
    };
    if f.r2_ok {
        let v = scale2(f.r2, k);
        if certified_range(v) {
            return v;
        }
    }
    slow_r2_scaled(wps, k)
}

/// Whether 1 to 4 weighted points have a common orthogonal sphere, decided
/// exactly: false only for affinely dependent points that no sphere is
/// orthogonal to (three collinear unweighted points, for example), whose
/// squared radius is `+inf`.
pub(crate) fn has_orthogonal_sphere(wps: &[WeightedPoint]) -> bool {
    exact::has_sphere(wps)
}

/// Distinguish exact cancellation of the weight from a rounded zero.
pub(crate) fn zero_radius(wps: &[WeightedPoint]) -> bool {
    exact::zero_radius(wps)
}

/// The sign of the power distance of `q` to the power sphere of `facet` (1
/// to 3 weighted points), exact: `|q - c|^2 - r2 - w_q`. Positive: `q` lies
/// outside the sphere (or is lighter than its power); 0 on it. When `facet`
/// has no orthogonal sphere (dependent points with inconsistent weights),
/// the sign is 1. The weighted alpha complex's Gabriel test: the facet is
/// attached by `q` iff the sign is negative.
pub fn power_side(facet: &[WeightedPoint], q: &WeightedPoint) -> i32 {
    assert!(
        (1..=3).contains(&facet.len()),
        "power_side: need 1 to 3 points, got {}",
        facet.len()
    );
    power_side_from(&fast_sphere(facet), facet, q)
}

/// The sign of the power distance of `q` to the sphere of a [`fast_sphere`]
/// result, when the filter decides it. With `d = q - centre`, the power
/// distance is `|d|^2 - |x|^2 + w_0 - w_q`; computed as `(|d|^2 - shift) -
/// w_q` (depth 8 with `d` rounded, `shift` one rounding from `|x|^2 - w_0`)
/// it is within `gamma_8 (|d|^2 + |x|^2 + |w_0| + |w_q|)` of its value at
/// the computed centre and `|x|^2`, which are within `e_c` per component
/// and `e_r` of the exact ones (adding `2 e_c |d|_1 + 3 e_c^2 + e_r`):
/// [`finish`] folds all but the `|w_q|` term into `side_a |d|^2 +
/// side_c`. `None` when the value does not clear the bound, and when it is not
/// finite: a sum on the way can leave the range where the power distance does
/// not, and has any sign.
#[inline(always)]
pub(crate) fn side_filter(f: &Fast, q: &WeightedPoint) -> Option<i32> {
    let d = sub3(&q.p, &f.center);
    let dd = dot(&d, &d);
    let val = (dd - f.shift) - q.w;
    let bound = f.side_a * dd + (f.side_c + gamma(8.0) * INFLATE * q.w.abs());
    if !val.is_finite() {
        None
    } else if val > bound {
        Some(1)
    } else if val < -bound {
        Some(-1)
    } else {
        None
    }
}

/// [`power_side`] from a [`fast_sphere`] result of `facet`.
#[inline]
pub(crate) fn power_side_from(f: &Fast, facet: &[WeightedPoint], q: &WeightedPoint) -> i32 {
    match side_filter(f, q) {
        Some(s) => s,
        None => power_side_exact(facet, q),
    }
}

/// [`power_side`] by the exact tier.
#[inline(never)]
pub(crate) fn power_side_exact(facet: &[WeightedPoint], q: &WeightedPoint) -> i32 {
    crate::triangulation::grid::power_side(facet, q).unwrap_or_else(|| exact::side(facet, q))
}

/// The exact paths.
mod exact {
    use super::*;

    /// A weighted point as integers on a common grid.
    #[derive(Clone)]
    struct IPoint {
        p: [Int; 3],
        w: Int,
    }

    /// The grid exponent `e` of a set of weighted points: every coordinate
    /// is an integer times `2^e` and every weight one times `2^(2e)`.
    fn grid(points: &[&WeightedPoint]) -> i64 {
        let mut e = i64::MAX;
        for q in points {
            for &x in &q.p {
                e = e.min(low_exponent(x));
            }
            let lw = low_exponent(q.w);
            if lw != i64::MAX {
                e = e.min(lw.div_euclid(2));
            }
        }
        if e == i64::MAX {
            0
        } else {
            e
        }
    }

    fn ipoint(q: &WeightedPoint, e: i64) -> IPoint {
        IPoint {
            p: [
                Int::from_f64_at(q.p[0], e),
                Int::from_f64_at(q.p[1], e),
                Int::from_f64_at(q.p[2], e),
            ],
            w: Int::from_f64_at(q.w, 2 * e),
        }
    }

    fn isub(a: &[Int; 3], b: &[Int; 3]) -> [Int; 3] {
        [a[0].sub(&b[0]), a[1].sub(&b[1]), a[2].sub(&b[2])]
    }

    fn idot(a: &[Int; 3], b: &[Int; 3]) -> Int {
        a[0].mul(&b[0]).add(&a[1].mul(&b[1])).add(&a[2].mul(&b[2]))
    }

    fn icross(a: &[Int; 3], b: &[Int; 3]) -> [Int; 3] {
        [
            a[1].mul(&b[2]).sub(&a[2].mul(&b[1])),
            a[2].mul(&b[0]).sub(&a[0].mul(&b[2])),
            a[0].mul(&b[1]).sub(&a[1].mul(&b[0])),
        ]
    }

    /// The sphere of independent points as integers: centre `P0 + X / (2
    /// den)`, `r2 + W0 = N / (4 den)`; `None` when `den = 0`.
    struct ISphere {
        p0: [Int; 3],
        w0: Int,
        x: [Int; 3],
        den: Int,
        num: Int,
    }

    fn point_sphere(p0: &IPoint) -> ISphere {
        ISphere {
            p0: p0.p.clone(),
            w0: p0.w.clone(),
            x: [Int::zero(), Int::zero(), Int::zero()],
            den: Int::from_u64(1),
            num: Int::zero(),
        }
    }

    fn isphere(pts: &[IPoint]) -> Option<ISphere> {
        let p0 = &pts[0];
        let k = pts.len() - 1;
        if k == 0 {
            return Some(point_sphere(p0));
        }
        let v: Vec<[Int; 3]> =
            memory_phase::capacity_collect!((1..=k).map(|i| isub(&pts[i].p, &p0.p)));
        let b: Vec<Int> = memory_phase::capacity_collect!(
            (0..k).map(|i| idot(&v[i], &v[i]).sub(&pts[i + 1].w).add(&p0.w))
        );
        let (num, den, x) = match k {
            1 => {
                let den = idot(&v[0], &v[0]);
                let x = [b[0].mul(&v[0][0]), b[0].mul(&v[0][1]), b[0].mul(&v[0][2])];
                (b[0].mul(&b[0]), den, x)
            }
            2 => {
                let n = icross(&v[0], &v[1]);
                let t = [0, 1, 2].map(|c| b[0].mul(&v[1][c]).sub(&b[1].mul(&v[0][c])));
                (idot(&t, &t), idot(&n, &n), icross(&t, &n))
            }
            _ => {
                let c1 = icross(&v[1], &v[2]);
                let c2 = icross(&v[2], &v[0]);
                let c3 = icross(&v[0], &v[1]);
                let d = idot(&v[0], &c1);
                let y = [0, 1, 2].map(|c| {
                    b[0].mul(&c1[c])
                        .add(&b[1].mul(&c2[c]))
                        .add(&b[2].mul(&c3[c]))
                });
                // Y / (2 D) = Y D / (2 D^2).
                let x = [y[0].mul(&d), y[1].mul(&d), y[2].mul(&d)];
                (idot(&y, &y), d.mul(&d), x)
            }
        };
        if den.is_zero() {
            return None;
        }
        Some(ISphere {
            p0: p0.p.clone(),
            w0: p0.w.clone(),
            x,
            den,
            num,
        })
    }

    /// `sign(power distance of q)` to an integer sphere: with `u = Q - P0`
    /// and `x = X / (2 den)`, `pi = |u|^2 - 2 u . x + W0 - Wq` (the squared
    /// radius cancels: `|x|^2 = r2 + W0`), so `pi den = (|u|^2 + W0 - Wq) den
    /// - u . X`.
    fn iside(s: &ISphere, q: &IPoint) -> i32 {
        let u = isub(&q.p, &s.p0);
        let l = idot(&u, &u).add(&s.w0).sub(&q.w);
        l.mul(&s.den).sub(&idot(&u, &s.x)).signum()
    }

    /// The orthogonal sphere centred in the affine hull (see the module
    /// documentation): `Ok(sphere)`, or `Err(())` when there is none.
    fn isphere_general(pts: &[IPoint]) -> Result<ISphere, ()> {
        if let Some(s) = isphere(pts) {
            return Ok(s);
        }
        let m = pts.len();
        for size in (2..m).rev() {
            // Subsets of `size` positions in lexicographic order (m <= 4).
            let mut subsets: Vec<Vec<usize>> = memory_phase::capacity_collect!((0u32..1 << m)
                .filter(|mask| mask.count_ones() as usize == size)
                .map(|mask| (0..m).filter(|&i| mask >> i & 1 == 1).collect()));
            subsets.sort();
            for idx in subsets {
                let sub: Vec<IPoint> =
                    memory_phase::capacity_collect!(idx.iter().map(|&i| pts[i].clone()));
                if let Some(s) = isphere(&sub) {
                    let consistent = (0..m)
                        .filter(|i| !idx.contains(i))
                        .all(|i| iside(&s, &pts[i]) == 0);
                    return if consistent { Ok(s) } else { Err(()) };
                }
            }
        }
        // No pair is independent, hence the sites coincide. The first
        // singleton works exactly when all their weights agree.
        let s = point_sphere(&pts[0]);
        if pts[1..].iter().all(|q| iside(&s, q) == 0) {
            Ok(s)
        } else {
            Err(())
        }
    }

    /// The correctly rounded power sphere (the exact path of
    /// [`super::sphere`]).
    pub(super) fn sphere(wps: &[WeightedPoint], want_center: bool, k: i32) -> Sphere {
        let refs: Vec<&WeightedPoint> = memory_phase::capacity_collect!(wps.iter());
        let e = grid(&refs);
        let pts: Vec<IPoint> = memory_phase::capacity_collect!(wps.iter().map(|q| ipoint(q, e)));
        let Ok(s) = isphere_general(&pts) else {
            return Sphere {
                center: wps[0].p,
                r2: f64::INFINITY,
            };
        };
        // r2 = N / (4 den) - W0 = (N - 4 den W0) / (4 den), times 2^(2e).
        let four_den = s.den.shl(2);
        let r2 = round_quotient(
            &s.num.sub(&four_den.mul(&s.w0)),
            &four_den,
            2 * e + i64::from(k),
        );
        // centre_c = (P0_c 2 den + X_c) / (2 den), times 2^e.
        let center = if want_center {
            let two_den = s.den.shl(1);
            [0, 1, 2].map(|c| round_quotient(&s.p0[c].mul(&two_den).add(&s.x[c]), &two_den, e))
        } else {
            wps[0].p
        };
        Sphere { center, r2 }
    }

    /// Whether the points have a common orthogonal sphere (always, unless
    /// they are affinely dependent with inconsistent weights).
    pub(super) fn has_sphere(wps: &[WeightedPoint]) -> bool {
        orthogonal_sphere(wps).is_ok()
    }

    pub(super) fn zero_radius(wps: &[WeightedPoint]) -> bool {
        orthogonal_sphere(wps).is_ok_and(|s| s.num == s.den.shl(2).mul(&s.w0))
    }

    fn orthogonal_sphere(wps: &[WeightedPoint]) -> Result<ISphere, ()> {
        let refs: Vec<&WeightedPoint> = memory_phase::capacity_collect!(wps.iter());
        let e = grid(&refs);
        let pts: Vec<IPoint> = memory_phase::capacity_collect!(wps.iter().map(|q| ipoint(q, e)));
        isphere_general(&pts)
    }

    /// The exact sign of [`super::power_side`].
    pub(super) fn side(facet: &[WeightedPoint], q: &WeightedPoint) -> i32 {
        let mut refs: Vec<&WeightedPoint> = memory_phase::capacity_collect!(facet.iter());
        refs.push(q);
        let e = grid(&refs);
        let pts: Vec<IPoint> = memory_phase::capacity_collect!(facet.iter().map(|p| ipoint(p, e)));
        match isphere_general(&pts) {
            Ok(s) => iside(&s, &ipoint(q, e)),
            Err(()) => 1,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn wp(x: f64, y: f64, z: f64, w: f64) -> WeightedPoint {
        WeightedPoint { p: [x, y, z], w }
    }

    fn dist2(a: &[f64; 3], b: &[f64; 3]) -> f64 {
        let d = sub3(a, b);
        dot(&d, &d)
    }

    #[test]
    fn one_point_is_itself_at_minus_its_weight() {
        let s = power_sphere(&[wp(1.0, 2.0, 3.0, 0.25)]).unwrap();
        assert_eq!(s.center, [1.0, 2.0, 3.0]);
        assert_eq!(s.r2, -0.25);
    }

    #[test]
    fn unweighted_tetrahedron_is_its_circumsphere() {
        let s = power_sphere(&[
            wp(1.0, 1.0, 1.0, 0.0),
            wp(1.0, -1.0, -1.0, 0.0),
            wp(-1.0, 1.0, -1.0, 0.0),
            wp(-1.0, -1.0, 1.0, 0.0),
        ])
        .unwrap();
        assert_eq!(s.r2, 3.0);
        assert_eq!(s.center, [0.0, 0.0, 0.0]);
    }

    #[test]
    fn orthogonal_to_weighted_points() {
        let pts = [
            wp(0.0, 0.0, 0.0, 0.1),
            wp(1.0, 0.0, 0.0, 0.3),
            wp(0.0, 1.0, 0.2, 0.0),
            wp(0.3, 0.2, 1.0, 0.05),
        ];
        for n in 1..=4 {
            let s = power_sphere(&pts[..n]).unwrap();
            for p in &pts[..n] {
                let r = dist2(&p.p, &s.center) - s.r2 - p.w;
                assert!(r.abs() < 1e-12, "n {n}: residual {r}");
            }
        }
    }

    /// Exactly collinear: the dependent point lies on the sphere of the
    /// others, which is then the orthogonal sphere centred on the line.
    #[test]
    fn collinear_triple_on_the_edge_sphere_is_consistent() {
        let s = power_sphere(&[
            wp(0.0, 0.0, 0.0, 0.0),
            wp(2.0, 0.0, 0.0, 0.0),
            wp(1.0, 0.0, 0.0, -1.0),
        ])
        .unwrap();
        assert_eq!((s.center, s.r2), ([1.0, 0.0, 0.0], 1.0));
    }

    /// Exactly collinear and not orthogonal: no sphere, `+inf`.
    #[test]
    fn collinear_triple_without_orthogonal_sphere_is_infinite() {
        let s = power_sphere(&[
            wp(0.0, 0.0, 0.0, 0.0),
            wp(2.0, 0.0, 0.0, 0.0),
            wp(1.0, 0.0, 0.0, 0.0),
        ])
        .unwrap();
        assert_eq!(s.r2, f64::INFINITY);
    }

    #[test]
    fn coincident_points_with_equal_weights_are_one_point() {
        let s = power_sphere(&[wp(0.5, 0.0, 0.0, 0.25), wp(0.5, 0.0, 0.0, 0.25)]).unwrap();
        assert_eq!((s.center, s.r2), ([0.5, 0.0, 0.0], -0.25));
    }

    #[test]
    fn power_side_signs() {
        let e = [wp(0.0, 0.0, 0.0, 0.0), wp(2.0, 0.0, 0.0, 0.0)];
        assert_eq!(power_side(&e, &wp(1.0, 1.0, 0.0, 0.0)), 0);
        assert_eq!(power_side(&e, &wp(1.0, 0.5, 0.0, 0.0)), -1);
        assert_eq!(power_side(&e, &wp(1.0, 2.0, 0.0, 0.0)), 1);
        let t = [
            wp(0.0, 0.0, 0.0, 0.0),
            wp(2.0, 0.0, 0.0, 0.0),
            wp(0.0, 2.0, 0.0, 0.0),
        ];
        // circumsphere centre (1, 1, 0), r2 = 2
        assert_eq!(power_side(&t, &wp(1.0, 1.0, 2.0, 1.0)), 1);
        assert_eq!(power_side(&t, &wp(1.0, 1.0, 1.0, 0.0)), -1);
        assert_eq!(power_side(&t, &wp(2.0, 2.0, 0.0, 0.0)), 0);
        assert_eq!(
            power_side(&[wp(0.0, 0.0, 0.0, 1.0)], &wp(1.0, 0.0, 0.0, 2.0)),
            0
        );
        assert_eq!(
            power_side(&[wp(0.0, 0.0, 0.0, 1.0)], &wp(1.0, 0.0, 0.0, 2.5)),
            -1
        );
    }

    /// Tier 2 alone against tier 3 on near-flat tetrahedra and
    /// near-collinear triangles, weighted and not, where tier 1 gives up:
    /// whenever tier 2 answers, it is within the bound of the correctly
    /// rounded value.
    #[test]
    fn tier_two_is_within_the_bound_of_the_exact_value() {
        let mut state = 0x2545_F491_4F6C_DD1Du64;
        let mut unit = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 11) as f64 / 9_007_199_254_740_992.0
        };
        let (mut answered, mut asked) = (0usize, 0usize);
        for trial in 0..3000 {
            let m = 3 + trial % 2;
            let mut p: Vec<WeightedPoint> =
                (0..m).map(|_| wp(unit(), unit(), unit(), 0.0)).collect();
            let (a, b) = (unit(), unit());
            let h = f64::powi(2.0, -(20 + (trial % 30) as i32));
            for c in 0..3 {
                let mut x = p[0].p[c] + a * (p[1].p[c] - p[0].p[c]);
                if m == 4 {
                    x += b * (p[2].p[c] - p[0].p[c]);
                }
                p[m - 1].p[c] = x + h * (unit() - 0.5);
            }
            if trial % 3 == 0 {
                for q in &mut p {
                    q.w = 0.01 * unit();
                }
            }
            asked += 1;
            let dd = match m {
                3 => dd_r2::<2>(&p, 0),
                _ => dd_r2::<3>(&p, 0),
            };
            let exact = exact::sphere(&p, false, 0).r2;
            if let Some(r2) = dd {
                answered += 1;
                assert!(
                    (r2 - exact).abs() <= R2_RELATIVE_BOUND * exact.abs(),
                    "trial {trial}: {r2:e} vs {exact:e}"
                );
            }
        }
        assert!(answered > asked / 2, "{answered} of {asked}");
    }

    /// Two vertices at a distance down to 2^-620: the squares of the area and
    /// the volume leave the normal range long before these do. Radii of every
    /// kernel and signs of the filter.
    #[test]
    fn needles_have_exact_signs_and_radii_within_the_bound() {
        let mut state = 0x9E6C_63D0_876A_3F1Bu64;
        let mut unit = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 11) as f64 / 9_007_199_254_740_992.0
        };
        let mut second = [0; 5];
        for trial in 0..60_000 {
            let (m, weighted) = (2 + trial % 3, trial / 3 % 2 == 1);
            let short = f64::powi(2.0, -((trial / 6 % 620) as i32));
            // (The other sides of every fourth simplex span a thin triangle.)
            let thin = if trial % 4 == 0 { 1e-14 } else { 1.0 };
            let scale = f64::powi(2.0, [0, 30, -90][trial / 7 % 3]);
            let mut p: Vec<WeightedPoint> = (0..m)
                .map(|_| {
                    let (x, w) = (unit(), if weighted { unit() - 0.5 } else { 0.0 });
                    wp(x, x + thin * unit(), 0.0, w)
                })
                .collect();
            let away = [0; 4].map(|_| short * (unit() - 0.5));
            p[0] = wp(0.0, 0.0, 0.0, 0.0);
            p[m - 1] = wp(
                away[0],
                away[1],
                away[2],
                [0.0, away[3]][usize::from(weighted)],
            );
            for q in &mut p {
                q.p = q.p.map(|x| x * scale);
                q.w *= scale * scale;
            }
            p.rotate_left(trial / 5 % m);
            let exact = |k: i32| exact::sphere(&p, false, k).r2;
            let near = |r2: f64, k: i32, what: &str| {
                let exact = exact(k);
                assert!(
                    r2 == exact || (r2 - exact).abs() <= R2_RELATIVE_BOUND * exact.abs(),
                    "{what}: {r2:e}, exact {exact:e}, {p:?}"
                );
            };
            near(power_sphere(&p).unwrap().r2, 0, "sphere");
            near(squared_radius_scaled(&p, 9), 9, "scaled");
            let dd = match m {
                2 => dd_r2::<1>(&p, 0),
                3 => dd_r2::<2>(&p, 0),
                _ => dd_r2::<3>(&p, 0),
            };
            if let Some(r2) = dd {
                second[m] += 1;
                near(r2, 0, "second tier");
            }
            let q = wp(unit() * scale, unit() * scale, unit() * scale, 0.0);
            match *p.as_slice() {
                [a, b] => {
                    near(alpha_kernels::edge_r2::<true>(&[a, b]), 0, "edge");
                    assert_eq!(power_side(&p, &q), exact::side(&p, &q), "{p:?} {q:?}");
                }
                [a, b, c] => {
                    near(
                        alpha_kernels::triangle_r2::<true>(&[a, b, c]),
                        0,
                        "triangle",
                    );
                    assert_eq!(power_side(&p, &q), exact::side(&p, &q), "{p:?} {q:?}");
                }
                _ => {
                    let t = [p[0], p[1], p[2], p[3]];
                    near(alpha_kernels::tetrahedron::<true>(&t).0, 0, "tetrahedron");
                }
            }
        }
        assert!(second[2..].iter().all(|&n| n > 5_000), "{second:?}");
    }

    /// The filtered signs (the weighted path's [`power_side`], the
    /// unweighted tetrahedron's barycentric signs and edge test) against the
    /// exact sign, on points placed on or within a few ulps of the sphere.
    #[test]
    fn filtered_signs_are_the_exact_signs() {
        let mut state = 0x9E37_79B9_7F4A_7C15u64;
        let mut unit = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 11) as f64 / 9_007_199_254_740_992.0
        };
        for trial in 0..4000 {
            let k = 1 + trial % 3;
            let weighted = trial % 4 == 0;
            let facet: Vec<WeightedPoint> = (0..k)
                .map(|_| {
                    wp(
                        unit(),
                        unit(),
                        unit(),
                        if weighted { 0.01 * unit() } else { 0.0 },
                    )
                })
                .collect();
            let s = power_sphere_exact(&facet);
            // A point at distance sqrt(r2 + w) from the centre, nudged.
            let dir = [unit() - 0.5, unit() - 0.5, unit() - 0.5];
            let n = dot(&dir, &dir).sqrt();
            let w = if weighted { 0.01 * unit() } else { 0.0 };
            let rad = (s.r2 + w).max(0.0).sqrt() * (1.0 + (trial % 7) as f64 * 1e-16);
            let q = wp(
                s.center[0] + rad * dir[0] / n,
                s.center[1] + rad * dir[1] / n,
                s.center[2] + rad * dir[2] / n,
                w,
            );
            assert_eq!(
                power_side(&facet, &q),
                exact::side(&facet, &q),
                "trial {trial}"
            );
            kernel_sides_are_exact(&facet, &q, &format!("trial {trial}"));
        }
    }

    #[test]
    fn integers_give_the_exact_signs() {
        use crate::triangulation::grid;
        let mut state = 0xA076_1D64_78BD_642Fu64;
        let mut bits = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state >> 11
        };
        let mut found = [[0; 3]; 3];
        for trial in 0..40_000 {
            // One coordinate in four is this far below the others: from 2^-40
            // on, its last bits are not on the grid.
            let small = [1.0, 2f64.powi(-40), 2f64.powi(-110)][trial % 3];
            // The largest integers that one digit is enough for, and the
            // next power of two.
            let large = trial % 5 == 0;
            let most = [511, 1023][trial / 5 % 2];
            let mut point = |weighted: bool| {
                let x = [0; 3].map(|_| {
                    let unit = [1.0, 1.0, 1.0, small][bits() as usize % 4];
                    let integer = match bits() % 3 {
                        2 if large => bits() % most,
                        k if large => k * most,
                        k => k,
                    };
                    match trial % 2 {
                        0 => integer as f64 * unit,
                        _ => bits() as f64 / 9_007_199_254_740_992.0 * unit,
                    }
                });
                let w = match bits() % 5 {
                    _ if !weighted => 0.0,
                    k if large => [-1.0, 1.0][k as usize % 2] * (most * most) as f64,
                    k => k as f64 * 0.5,
                };
                wp(x[0], x[1], x[2], w)
            };
            let k = 1 + trial / 6 % 3;
            let weighted = trial / 18 % 2 == 1;
            let facet: Vec<WeightedPoint> = (0..k).map(|_| point(weighted)).collect();
            let q = point(weighted);
            let want = exact::side(&facet, &q);
            assert_eq!(power_side_exact(&facet, &q), want);
            if let Some(sign) = grid::power_side(&facet, &q) {
                assert_eq!(sign, want, "{facet:?} {q:?}");
                found[k - 1][(sign + 1) as usize] += 1;
            } else {
                assert!(!independent(&facet));
            }
        }
        assert!(found.iter().flatten().all(|&n| n > 100), "{found:?}");
        assert_eq!(
            grid::power_side(&[wp(0.0, 0.0, 0.0, 0.0); 4], &wp(1.0, 0.0, 0.0, 0.0)),
            None
        );
    }

    /// Coordinates that are small integers times one power of two, whatever it
    /// is, some of them times another one, and weights of their squares' size
    /// or of any other, down to the smallest double.
    #[test]
    fn integers_give_the_exact_signs_over_the_whole_range_of_the_doubles() {
        let mut state = 0xD1B5_4A32_D192_ED03u64;
        let mut below = |n: i32| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 11) as i32 % n
        };
        let pow2 = |e: i32| crate::triangulation::times_pow2(1.0, e);
        let mut found = [[0; 3]; 3];
        for trial in 0..60_000 {
            let unit = [below(1574) - 1074, below(140) - 70][trial % 2];
            let other = [below(1574) - 1074, unit][usize::from(trial % 5 > 0)];
            let weight = [below(2074) - 1074, 2 * unit, -1074][trial / 2 % 3].max(-1074);
            let mut point = |weighted: bool| {
                let x = [0; 3].map(|_| {
                    let unit = [unit, other][usize::from(below(8) == 0)];
                    (below(4) - 1) as f64 * pow2(unit)
                });
                let w = match below(4) {
                    _ if !weighted => 0.0,
                    0 => 0.0,
                    1 => below(4) as f64 * pow2(weight),
                    _ => below(4) as f64 * 4.0 * pow2(2 * unit),
                };
                wp(x[0], x[1], x[2], w)
            };
            let (k, weighted) = (1 + trial / 6 % 3, trial / 18 % 4 > 0);
            let facet: Vec<WeightedPoint> = (0..k).map(|_| point(weighted)).collect();
            let q = point(weighted);
            let want = exact::side(&facet, &q);
            assert_eq!(power_side_exact(&facet, &q), want, "{facet:?} {q:?}");
            assert_eq!(power_side(&facet, &q), want, "{facet:?} {q:?}");
            found[k - 1][(want + 1) as usize] += 1;
        }
        assert!(found.iter().flatten().all(|&n| n > 500), "{found:?}");
    }

    /// The weight of the query point is the largest double and the point near
    /// the sphere: the square of its distance and the weight of the centre can
    /// add up to more than any double, and the power distance be negative.
    #[test]
    fn signs_are_exact_where_a_sum_leaves_the_range() {
        let a = wp(pow2(458), 0.0, 0.0, 3.5 * pow2(971));
        let q = wp(pow2(512) * (1.0 - 2.0 * U), 0.0, 0.0, f64::MAX);
        assert_eq!(power_side(&[a], &q), -1);
        let mut state = 0xC2B2_AE3D_27D4_EB4Fu64;
        let mut unit = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 11) as f64 / 9_007_199_254_740_992.0
        };
        let mut infinite = 0;
        for trial in 0..20_000 {
            let axes = 1 + trial % 3;
            let weight = unit() * pow2(1022 - (trial / 3 % 60) as i32);
            let radius = (f64::MAX - weight).sqrt();
            let mut direction = [0.0; 3];
            direction[..axes].fill_with(&mut unit);
            let length = dot(&direction, &direction).sqrt();
            let mut a = wp(0.0, 0.0, 0.0, weight);
            let mut q = wp(0.0, 0.0, 0.0, f64::MAX);
            for c in 0..axes {
                a.p[c] = (unit() - 0.5) * pow2(461 - (trial % 8) as i32);
                let units = (7.0 * unit()).floor() - 3.0;
                q.p[c] = radius * direction[c] / length * (1.0 + units * 2.0 * U);
            }
            assert_eq!(power_side(&[a], &q), exact::side(&[a], &q), "{a:?} {q:?}");
            infinite += usize::from((dist2(&q.p, &a.p) + a.w).is_infinite());
        }
        assert!(infinite > 8_000, "{infinite}");
    }

    /// Whether the points are affinely independent.
    fn independent(p: &[WeightedPoint]) -> bool {
        let v = |i: usize| sub3(&p[i].p, &p[0].p);
        (p.len() < 2 || v(1) != [0.0; 3]) && (p.len() < 3 || cross(&v(1), &v(2)) != [0.0; 3])
    }

    /// The alpha kernels' signs against [`exact::side`] for one facet and
    /// one point (with and without the weight terms where they apply).
    fn kernel_sides_are_exact(facet: &[WeightedPoint], q: &WeightedPoint, what: &str) {
        let weighted = facet.iter().chain([q]).any(|x| x.w != 0.0);
        match facet.len() {
            1 => assert_eq!(
                alpha_kernels::vertex_side(&facet[0], q),
                exact::side(facet, q),
                "vertex, {what}"
            ),
            2 => {
                let want = exact::side(facet, q);
                assert_eq!(
                    alpha_kernels::edge_side::<true>(&facet[0], &facet[1], q),
                    want,
                    "edge, {what}"
                );
                if !weighted {
                    assert_eq!(
                        alpha_kernels::edge_side::<false>(&facet[0], &facet[1], q),
                        want,
                        "edge, {what}"
                    );
                }
            }
            _ => {
                let t = [facet[0], facet[1], facet[2], *q];
                let mut got = vec![alpha_kernels::tetrahedron::<true>(&t).1];
                if !weighted {
                    got.push(alpha_kernels::tetrahedron::<false>(&t).1);
                }
                for sides in got {
                    for i in 0..4 {
                        let f: Vec<WeightedPoint> =
                            (0..4).filter(|&j| j != i).map(|j| t[j]).collect();
                        assert_eq!(sides[i], exact::side(&f, &t[i]), "tetrahedron, {what}");
                    }
                }
            }
        }
    }

    /// What the kernels for two tetrahedra or triangles decide is what the
    /// kernels for one return, to the bit; and on points in general position
    /// they decide nearly everything.
    #[test]
    fn two_at_a_time_are_the_single_kernels() {
        let mut state = 0xD1B5_4A32_D192_ED03u64;
        let mut unit = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 11) as f64 / 9_007_199_254_740_992.0
        };
        // Per kind: how many tetrahedra, facets known, angles known (of
        // four facets), triangles known, radii from the first and the second
        // tier, edges known.
        let mut counts = [[0u32; 7]; 10];
        for _ in 0..400_000 {
            let kinds = [0, 1].map(|_| (unit() * 10.0) as usize);
            let four = kinds.map(|kind| {
                let mut p: [[f64; 3]; 4] = std::array::from_fn(|_| std::array::from_fn(|_| unit()));
                match kind {
                    // Scales: well inside the plain range, and outside.
                    1 => p = p.map(|p| p.map(|x| x * 2f64.powi(-50))),
                    2 => p = p.map(|p| p.map(|x| x * 2f64.powi(64))),
                    3 => p = p.map(|p| p.map(|x| x * 2f64.powi(-200))),
                    // Flat, as flat as the second tier allows, and with a
                    // very short edge.
                    4 | 8 => {
                        let digits = if kind == 4 {
                            14.0 * unit()
                        } else {
                            7.0 + 1.5 * unit()
                        };
                        let height = 10f64.powf(-digits);
                        p[3] = [0, 1, 2].map(|c| p[0][c] + p[1][c] - p[2][c] + height * unit());
                    }
                    5 => p[2] = p[1].map(|x| x * (1.0 + 1e-15)),
                    // A lattice, and three points far closer to each other
                    // than to the first.
                    6 => p = p.map(|p| p.map(|x| (x * 4.0).floor())),
                    7 => {
                        for k in 1..4 {
                            p[k] = p[k].map(|x| x * 2f64.powi(-520));
                        }
                        p[0] = [1.0, 0.0, 0.0];
                    }
                    // A lattice again, along one axis shorter by up to 2^-530.
                    9 => {
                        let short = 2f64.powi(-(530.0 * unit()) as i32);
                        p = p.map(|p| p.map(|x| (x * 8.0).floor()));
                        p = p.map(|[x, y, z]| [x, y * short, z]);
                    }
                    _ => {}
                }
                p.map(|p| wp(p[0], p[1], p[2], 0.0))
            });
            let lanes: [[F64x2; 3]; 4] = std::array::from_fn(|k| {
                std::array::from_fn(|c| F64x2([four[0][k].p[c], four[1][k].p[c]]))
            });
            let found = alpha_kernels::two_tetrahedra(&lanes);
            let radii = alpha_kernels::two_radii(&lanes, found.value);
            let triangles = alpha_kernels::two_triangles(&[lanes[0], lanes[1], lanes[2]]);
            let edges = alpha_kernels::two_edges(&[lanes[0], lanes[1]]);
            for lane in 0..2 {
                let (p, value, bits) = (&four[lane], found.value.0[lane], found.bits.0[lane]);
                let has = |bit: u32| bits & u64::from(bit) != 0;
                let count = &mut counts[kinds[lane]];
                count[0] += 1;
                if has(alpha_kernels::FACETS_KNOWN) {
                    count[1] += 1;
                    let (r2, sides) = alpha_kernels::tetrahedron::<false>(p);
                    for k in 0..4 {
                        assert_eq!(has(1 << k), sides[k] < 0);
                    }
                    if has(alpha_kernels::RADIUS_KNOWN) {
                        count[4] += 1;
                        assert_eq!(value.to_bits(), r2.to_bits());
                    } else if radii.1 .0[lane] != 0 {
                        count[5] += 1;
                        assert_eq!(radii.0 .0[lane].to_bits(), r2.to_bits());
                    }
                }
                for k in (0..4).filter(|&k| has(alpha_kernels::angles_known(k))) {
                    count[2] += 1;
                    let f: Vec<usize> = (0..4).filter(|&j| j != k).collect();
                    for (l, a, b) in [(0, 1, 2), (1, 0, 2), (2, 0, 1)] {
                        let side = alpha_kernels::edge_side::<false>(&p[f[a]], &p[f[b]], &p[f[l]]);
                        assert!(side != 0);
                        assert_eq!(has(alpha_kernels::angle_bit(k, f[l])), side < 0);
                    }
                }
                if triangles.1 .0[lane] != 0 {
                    count[3] += 1;
                    let r2 = alpha_kernels::triangle_r2::<false>(&[p[0], p[1], p[2]]);
                    assert_eq!(triangles.0 .0[lane].to_bits(), r2.to_bits());
                }
                if edges.1 .0[lane] != 0 {
                    count[6] += 1;
                    let r2 = alpha_kernels::edge_r2::<false>(&[p[0], p[1]]);
                    assert_eq!(edges.0 .0[lane].to_bits(), r2.to_bits());
                }
            }
        }
        for (kind, [all, facets, angles, triangles, first, second, edges]) in
            counts.into_iter().enumerate()
        {
            match kind {
                // (A short edge of a large tetrahedron is in the range.)
                2 => assert!(edges * 100 < all, "{counts:?}"),
                3 => assert_eq!(edges, 0),
                // (Two points of a lattice may be one.)
                6 | 9 => assert!(edges < all, "{counts:?}"),
                _ => assert_eq!(edges, all),
            }
            let radii = first + second;
            let known = [facets, angles / 4, triangles, radii];
            match kind {
                0 | 1 => assert!(known.iter().all(|&x| x * 100 >= all * 99), "{counts:?}"),
                2 | 3 | 7 => assert_eq!((facets, triangles), (0, 0)),
                // Most of the flat ones need the second tier.
                4 => assert!(first < second && radii * 2 > all, "{counts:?}"),
                // A few may round either way.
                8 => {
                    let open = facets - radii;
                    assert!(0 < open && open * 100 < second, "{counts:?}");
                }
                _ => assert!(known.iter().any(|&x| x * 100 < all * 99), "{counts:?}"),
            }
        }
    }

    #[test]
    fn kernel_signs_on_lattices_are_exact_ties_included() {
        // Integer and dyadic lattice points: many signs are exact zeros
        // (cospherical and right-angled configurations).
        let mut state = 0x2545_F491_4F6C_DD1Du64;
        let mut below = |n: u64| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 11) % n
        };
        let mut zeros = 0;
        for trial in 0..20_000 {
            let span = [3, 5, 9, 70][trial % 4];
            let unit = [1.0, 0.125, 1024.0, 1.0][(trial / 4) % 4];
            let off = [0.0, 1e6, -37.0, 4.5e15][(trial / 16) % 4];
            let weighted = trial % 5 == 0;
            let mut pt = || {
                let w = if weighted {
                    (below(4) as f64) * unit * unit
                } else {
                    0.0
                };
                wp(
                    off + below(span) as f64 * unit,
                    off + below(span) as f64 * unit,
                    below(span) as f64 * unit,
                    w,
                )
            };
            let k = 1 + trial % 3;
            let facet: Vec<WeightedPoint> = (0..k).map(|_| pt()).collect();
            let q = pt();
            zeros += (exact::side(&facet, &q) == 0) as usize;
            kernel_sides_are_exact(&facet, &q, &format!("lattice trial {trial}"));
        }
        assert!(zeros > 500, "{zeros} ties");
    }

    #[test]
    fn refuses_zero_or_five_points() {
        let five = [WeightedPoint::default(); 5];
        for n in [0usize, 5] {
            assert_eq!(
                power_sphere(&five[..n]),
                Err(Error::InvalidInput(
                    "power_sphere: need 1 to 4 points".to_string()
                ))
            );
        }
    }
}

#[cfg(test)]
mod sphere_contracts {
    use super::*;
    #[test]
    fn zero_support_and_equal_power_on_orthogonal_axes() {
        let mut sites = [WeightedPoint::default(); 4];
        for n in 1..=4 {
            let s = power_sphere_exact(&sites[..n]);
            assert_eq!(s.center, [0.; 3]);
            assert_eq!(s.r2, 0.);
            assert_eq!(squared_radius_scaled(&sites[..n], -1024), 0.);
        }
        for i in 1..4 {
            sites[i].p[i - 1] = 2.;
        }
        // The intersection of the perpendicular bisectors has 1 in
        // each support direction and zero in the orthogonal complement.
        for (k, s) in [
            (1, fast::<1>(&sites)),
            (2, fast::<2>(&sites)),
            (3, fast::<3>(&sites)),
        ] {
            assert_eq!(s.r2, k as f64);
            for q in &sites[..=k] {
                let distance: f64 =
                    q.p.iter()
                        .zip(s.center)
                        .map(|(x, y)| (x - y) * (x - y))
                        .sum();
                assert_eq!(distance, s.r2);
            }
            assert_eq!(squared_radius_scaled(&sites[..=k], 1024), f64::INFINITY);
        }
        let edge = &sites[..2];
        let mut q = sites[1];
        for (x, sign) in [(2f64.next_down(), -1), (2., 0), (2f64.next_up(), 1)] {
            q.p[0] = x;
            assert_eq!(power_side(edge, &q), sign);
        }
        // A weight of one subtracts exactly the unit squared radius.
        sites[0].w = 1.;
        sites[1].w = 1.;
        assert_eq!(power_sphere_exact(&sites[..2]).r2, 0.);
    }
    #[test]
    #[should_panic(expected = "power_side: need 1 to 3 points, got 0")]
    fn empty_facet_has_no_bisector() {
        power_side(&[], &WeightedPoint::default());
    }

    #[test]
    fn coincident_sites_must_have_equal_weights() {
        let mut sites = [WeightedPoint {
            p: [1., -1., 2.],
            w: 2.,
        }; 4];
        for len in 2..=4 {
            let same = power_sphere_exact(&sites[..len]);
            assert_eq!(same.center, sites[0].p);
            assert_eq!(same.r2, -2.);
            sites[len - 1].w = 3.;
            assert_eq!(power_sphere_exact(&sites[..len]).r2, f64::INFINITY);
            sites[len - 1].w = 2.;
        }
        for f in [
            fast_triangle::<true>(&sites),
            fast_triangle::<false>(&sites),
            fast_tetrahedron::<true>(&sites),
            fast_tetrahedron::<false>(&sites),
        ] {
            assert!(!f.r2_ok && f.r2.is_nan());
            assert_eq!(f.side_a, f64::INFINITY);
        }
    }
}
