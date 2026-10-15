//! The exact fallback's in-sphere test for one quadruple and many points:
//! [`side4`] returns what [`exact::side4_3d`] returns, for every input.
//!
//! [`exact::side4_3d`] is `sign(Delta4) * sign(r)`, with `a_i = p_i - p0`
//! (i = 1..4, `p4` the query point), `Delta4 = det[a1; a2; a3]` and
//! `r = -det M`, `M` the 4x4 matrix of rows `[a_i, -|a_i|^2]`. Expanding
//! `det M` along the query point's row,
//!
//! ```text
//! det M = -b0 m0 + b1 m1 - b2 m2 + l m3,   b = x - p0,  l = -|b|^2,
//! ```
//!
//! where `m_j` is the 3x3 determinant of the quadruple's three rows without
//! column j (and `m3 = Delta4`). The minors depend on the quadruple only, so
//! [`Quadruple`] computes them once in expansion arithmetic and each point
//! costs four products. The floating-point filter is `side4_3d`'s own.
//!
//! # When the two evaluations agree
//!
//! Expansion arithmetic is exact only while no operation underflows or
//! overflows; the two evaluations group the degree-5 polynomial differently,
//! so where it is not exact they can return different signs (and both can be
//! wrong). Both scale the differences by a power of two first: `side4_3d` by
//! `2^-e`, `2^e <= big < 2^(e+1)`, `big` the largest `|fl(p_i[d] - p0[d])|`
//! over the four other points; [`Quadruple`] by the same power for the three
//! quadruple points alone, which is no smaller. Let `g` be the smallest
//! exponent of a lowest set bit over the components of the exact differences
//! (each `two_diff(p_i[d], p0[d])`, both parts). The exact stage of this
//! module runs only when
//!
//! * `2^-900 <= big(quadruple)` and `big(five points) < 2^900`, so no Dekker
//!   split overflows and `side4_3d`'s scale is not clamped (it clamps at
//!   `2^±1000` and, since #50, multiplies by the power of two without a
//!   split; any clamp of at least `2^±900` leaves this range alone), and
//! * `g - e >= -214`.
//!
//! Then every scaled component is a multiple of `2^(g - e) >= 2^-214`, every
//! product the two evaluations form has at most five factors, so every
//! intermediate value, Dekker's partial products included, is a multiple of
//! `2^-1070` and below `2^450` in magnitude; on such values IEEE arithmetic
//! with gradual underflow rounds exactly as an unbounded exponent range would,
//! Shewchuk's and Dekker's algorithms are exact, and both stages return the
//! exact sign, hence the same. Outside that range this module returns
//! `side4_3d` itself, so the two never differ.
//!
//! What the builder reaches. Before #50 it reached the outside of that
//! range: an exactly centred cloud of integer points on a sphere, moved
//! tangentially by about 1e-159 (or 1e-300), sent quintuples to the exact
//! stage whose true sign lives below the double range, and the per-quadruple
//! grouping refused or changed the mosaic where `side4_3d` answered
//! correctly (finding K1 of report 17; `tests.rs`
//! `the_quadruple_in_sphere_test_equals_side4_3d_at_mixed_magnitudes` keeps
//! those quintuples). Since #50 the builder refuses, right after centring,
//! points whose finest bit lies more than `2^177` below their largest
//! centred coordinate (`exact::check_exact_range`): every difference it
//! hands this module then has `g - e >= -178`, inside the range above, and
//! only the scale bound can still send a quintuple to `side4_3d` (largest
//! difference beyond `2^±900`; clouds that far out are mostly refused by the
//! affine-rank check, whose squared norms overflow or underflow).
//! `tests.rs` `clouds_beyond_the_exact_range_are_refused_up_front` holds the
//! K1 clouds and the cloud of finding K1b, which `side4_3d` itself refused
//! as exactly cospherical though no five of its points are.

use crate::triangulation::exact::{self, side4_filter};
use crate::triangulation::expansion::{two_diff, Expansion};

/// Bound on the scale exponent: the scale factor and every value Dekker's
/// split sees stay below `2^900`, so `(2^27 + 1) a` is finite, and
/// `exact::side4_3d`'s own scale is not clamped.
const MAX_SCALE_EXPONENT: i32 = 900;

/// The smallest grain, relative to the scale, at which products of five
/// scaled differences stay multiples of `2^-1074`: `5 * -214 = -1070`.
const MIN_RELATIVE_GRAIN: i32 = -214;

fn times_pow2(x: f64, k: i32) -> f64 {
    x * f64::from_bits(((1023 + k) as u64) << 52)
}

/// `e` with `2^e <= v < 2^(e+1)`, for a positive normal `v`.
fn exponent(v: f64) -> i32 {
    ((v.to_bits() >> 52) & 0x7ff) as i32 - 1023
}

/// The exponent of the lowest set bit of a finite non-zero `v`: `v` is an
/// integer multiple of `2^lsb_exponent(v)`.
fn lsb_exponent(v: f64) -> i32 {
    let bits = v.to_bits();
    let fraction = bits & ((1u64 << 52) - 1);
    let biased = ((bits >> 52) & 0x7ff) as i32;
    if biased == 0 {
        -1074 + fraction.trailing_zeros() as i32
    } else {
        biased - 1075 + (fraction | (1u64 << 52)).trailing_zeros() as i32
    }
}

/// The largest `|fl(x[d] - p0[d])|` (as `side4_3d` takes it) and the
/// smallest lowest-bit exponent over the components of the exact
/// differences, folded into `big` and `grain`; `false` if a difference is
/// not finite.
fn fold_differences(x: &[f64; 3], p0: &[f64; 3], big: &mut f64, grain: &mut i32) -> bool {
    for d in 0..3 {
        let (hi, lo) = two_diff(x[d], p0[d]);
        if !hi.is_finite() || !lo.is_finite() {
            return false;
        }
        *big = big.max(hi.abs());
        for part in [hi, lo] {
            if part != 0.0 {
                *grain = (*grain).min(lsb_exponent(part));
            }
        }
    }
    true
}

fn det3(a: &[Expansion; 3], b: &[Expansion; 3], c: &[Expansion; 3]) -> Expansion {
    let m1 = b[1].mul(&c[2]).sub(&b[2].mul(&c[1]));
    let m2 = a[1].mul(&c[2]).sub(&a[2].mul(&c[1]));
    let m3 = a[1].mul(&b[2]).sub(&a[2].mul(&b[1]));
    a[0].mul(&m1).sub(&b[0].mul(&m2)).add(&c[0].mul(&m3))
}

/// The exact stage of the in-sphere test of one quadruple, built on first
/// use (most quadruples are decided by the filter for every point).
pub(super) struct Quadruple {
    p0: [f64; 3],
    /// The largest difference and the grain of the quadruple (see the module
    /// documentation).
    big: f64,
    grain: i32,
    scale: f64,
    /// The minors m0..m3 of the module documentation, or `None` when no
    /// point can be in the exact range (every point then goes to
    /// `side4_3d`).
    minors: Option<[Expansion; 4]>,
}

impl Quadruple {
    pub(super) fn new(q: [&[f64; 3]; 4]) -> Quadruple {
        let p0 = *q[0];
        let mut big = 0.0f64;
        let mut grain = i32::MAX;
        let mut finite = true;
        for x in &q[1..] {
            finite &= fold_differences(x, &p0, &mut big, &mut grain);
        }
        // A point only enlarges `big` and lowers `grain`, so a quadruple
        // outside the range keeps every point outside.
        let in_range = finite
            && big >= times_pow2(1.0, -MAX_SCALE_EXPONENT)
            && big < times_pow2(1.0, MAX_SCALE_EXPONENT)
            && grain - exponent(big) >= MIN_RELATIVE_GRAIN;
        if !in_range {
            return Quadruple {
                p0,
                big,
                grain,
                scale: 1.0,
                minors: None,
            };
        }
        let scale = times_pow2(1.0, -exponent(big));
        // Rows [a_i, -|a_i|^2] of the quadruple, as columns c0..c3.
        let rows: Vec<[Expansion; 4]> = q[1..]
            .iter()
            .map(|x| {
                let a = [0, 1, 2].map(|d| Expansion::diff(x[d], p0[d]).scale(scale));
                let sq = a[0].mul(&a[0]).add(&a[1].mul(&a[1])).add(&a[2].mul(&a[2]));
                let [a0, a1, a2] = a;
                [a0, a1, a2, sq.negate()]
            })
            .collect();
        let without = |j: usize| -> Expansion {
            let pick = |r: &[Expansion; 4]| -> [Expansion; 3] {
                let mut it = (0..4).filter(|&c| c != j).map(|c| r[c].clone());
                [it.next().unwrap(), it.next().unwrap(), it.next().unwrap()]
            };
            det3(&pick(&rows[0]), &pick(&rows[1]), &pick(&rows[2]))
        };
        Quadruple {
            p0,
            big,
            grain,
            scale,
            minors: Some([without(0), without(1), without(2), without(3)]),
        }
    }

    /// `exact::side4_3d(q0, q1, q2, q3, x)` past the filter.
    fn exact_side(&self, q: [&[f64; 3]; 4], x: &[f64; 3]) -> i32 {
        let side4_3d = || exact::side4_3d([q[0], q[1], q[2], q[3], x]);
        let Some(m) = &self.minors else {
            return side4_3d();
        };
        let mut big = self.big;
        let mut grain = self.grain;
        if !fold_differences(x, &self.p0, &mut big, &mut grain)
            || !(big < times_pow2(1.0, MAX_SCALE_EXPONENT))
            || grain - exponent(big) < MIN_RELATIVE_GRAIN
        {
            return side4_3d();
        }
        let b = [0, 1, 2].map(|d| Expansion::diff(x[d], self.p0[d]).scale(self.scale));
        let l = b[0]
            .mul(&b[0])
            .add(&b[1].mul(&b[1]))
            .add(&b[2].mul(&b[2]))
            .negate();
        let det = b[1]
            .mul(&m[1])
            .add(&l.mul(&m[3]))
            .sub(&b[0].mul(&m[0]))
            .sub(&b[2].mul(&m[2]));
        // side4 = sign(Delta4) sign(r), Delta4 = m3, r = -det M.
        -(m[3].sign() * det.sign())
    }
}

/// `exact::side4_3d(q0, q1, q2, q3, x)` (Geogram's `PCK::side4_3d`), with
/// the exact stage of the quadruple built once in `cache`.
#[inline]
pub(super) fn side4(q: [&[f64; 3]; 4], x: &[f64; 3], cache: &mut Option<Quadruple>) -> i32 {
    if let Some(s) = side4_filter([q[0], q[1], q[2], q[3], x]) {
        return s;
    }
    cache
        .get_or_insert_with(|| Quadruple::new(q))
        .exact_side(q, x)
}
