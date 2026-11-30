//! The one sign the augmented arrangement decides exactly: `a1 b2 - a2 b1`
//! for two vectors `a = (a1, a2)` and `b = (b1, b2)` of the plane, each
//! coordinate the difference of two doubles (a direction's coordinate is
//! the difference with 0).
//!
//! A floating-point filter answers first, with Shewchuk's stage-A bound for
//! `orient2d`, which has the same shape (two products of rounded
//! differences); when it cannot, the expansion arithmetic of
//! [`crate::triangulation::expansion`] computes the sign exactly.
//!
//! Exactness needs the products to stay in range. Every product here pairs a
//! first-coordinate quantity with a second-coordinate one, so scaling the
//! two axes by powers of two (`2^sx`, `2^sy`) multiplies every determinant
//! by `2^(sx + sy)` and keeps every sign: [`Extent`] and [`exact_range`]
//! say when a set of values is in range, and the arrangement scales its
//! anchors so that they are.

use crate::triangulation::expansion::fixed::{diff, mul2, negate, sign, sum};
use crate::triangulation::{exponent, lowest_bit};

/// Unit roundoff of a double, 2^-53.
const U: f64 = 1.1102230246251565e-16;

/// Shewchuk's orient2d stage-A bound, (3 + 16 u) u.
const ERRBOUND: f64 = (3.0 + 16.0 * U) * U;

/// Below this permanent the relative bound may fail by underflow.
const TINY: f64 = 1e-200;

/// `a1 b2 - a2 b1` in double precision with a bound on its error, when the
/// bound holds (else `None`): the exact value lies within `bound` of
/// `value`. The same filter as [`cross`].
#[inline]
pub(super) fn cross_estimate(a1: Diff, a2: Diff, b1: Diff, b2: Diff) -> Option<(f64, f64)> {
    let l = (a1.0 - a1.1) * (b2.0 - b2.1);
    let r = (a2.0 - a2.1) * (b1.0 - b1.1);
    let perm = l.abs() + r.abs();
    (perm > TINY && perm.is_finite()).then_some((l - r, ERRBOUND * perm))
}

/// The difference `self.0 - self.1` of two doubles.
#[derive(Clone, Copy, Debug)]
pub(super) struct Diff(pub f64, pub f64);

fn sgn(x: f64) -> i32 {
    if x > 0.0 {
        1
    } else if x < 0.0 {
        -1
    } else {
        0
    }
}

/// The sign of `a1 b2 - a2 b1`, exact when every value involved is within
/// [`exact_range`].
#[inline]
pub(super) fn cross(a1: Diff, a2: Diff, b1: Diff, b2: Diff) -> i32 {
    let x1 = a1.0 - a1.1;
    let y1 = a2.0 - a2.1;
    let x2 = b1.0 - b1.1;
    let y2 = b2.0 - b2.1;
    let l = x1 * y2;
    let r = y1 * x2;
    let det = l - r;
    let perm = l.abs() + r.abs();
    let bound = ERRBOUND * perm;
    if perm > TINY && perm.is_finite() && (det > bound || -det > bound) {
        return sgn(det);
    }
    cross_exact(a1, a2, b1, b2)
}

/// The sign of `a1 b2 - a2 b1` in double precision only, for values outside
/// [`exact_range`].
#[inline]
pub(super) fn cross_inexact(a1: Diff, a2: Diff, b1: Diff, b2: Diff) -> i32 {
    sgn((a1.0 - a1.1) * (b2.0 - b2.1) - (a2.0 - a2.1) * (b1.0 - b1.1))
}

/// The sign of `a1 b2 - a2 b1` by expansion arithmetic.
pub(super) fn cross_exact(a1: Diff, a2: Diff, b1: Diff, b2: Diff) -> i32 {
    let mut ea1 = [0.0; 2];
    let mut ea2 = [0.0; 2];
    let mut eb1 = [0.0; 2];
    let mut eb2 = [0.0; 2];
    let na1 = diff(a1.0, a1.1, &mut ea1);
    let na2 = diff(a2.0, a2.1, &mut ea2);
    let nb1 = diff(b1.0, b1.1, &mut eb1);
    let nb2 = diff(b2.0, b2.1, &mut eb2);
    let mut p = [0.0; 8];
    let mut q = [0.0; 8];
    let mut tmp = [0.0; 8];
    let np = mul2(&ea1[..na1], &eb2[..nb2], &mut p, &mut tmp);
    let nq = mul2(&ea2[..na2], &eb1[..nb1], &mut q, &mut tmp);
    negate(&mut q[..nq]);
    let mut out = [0.0; 16];
    let n = sum(&p[..np], &q[..nq], &mut out);
    sign(&out[..n])
}

/// `x = m 2^e` exactly, for finite `x >= 0`.
fn parts(x: f64) -> (u128, i32) {
    let bits = x.to_bits();
    let e = ((bits >> 52) & 0x7ff) as i32;
    let m = bits & ((1u64 << 52) - 1);
    if e == 0 {
        (u128::from(m), -1074)
    } else {
        (u128::from(m | (1u64 << 52)), e - 1075)
    }
}

/// The exact order of the products `a b` and `c d` of finite non-negative
/// doubles (each product is a 106-bit integer times a power of two).
pub(super) fn product_cmp(a: f64, b: f64, c: f64, d: f64) -> std::cmp::Ordering {
    use std::cmp::Ordering;
    let ((ma, ea), (mb, eb)) = (parts(a), parts(b));
    let ((mc, ec), (md, ed)) = (parts(c), parts(d));
    let (p, f) = (ma * mb, ea + eb);
    let (q, g) = (mc * md, ec + ed);
    match (p == 0, q == 0) {
        (true, true) => return Ordering::Equal,
        (true, false) => return Ordering::Less,
        (false, true) => return Ordering::Greater,
        _ => {}
    }
    // Compare the positions of the leading bits, then the aligned values.
    let lp = 127 - p.leading_zeros() as i32 + f;
    let lq = 127 - q.leading_zeros() as i32 + g;
    if lp != lq {
        return lp.cmp(&lq);
    }
    if f >= g {
        (p << (f - g)).cmp(&q)
    } else {
        p.cmp(&(q << (g - f)))
    }
}

/// The largest binary exponent and the smallest lowest set bit among the
/// non-zero values of a set (zeros take no part).
#[derive(Clone, Copy, Debug, Default)]
pub(super) struct Extent {
    pub(super) top: i32,
    pub(super) low: i32,
    pub(super) any: bool,
}

impl Extent {
    pub(super) fn add(&mut self, v: f64) {
        if v == 0.0 {
            return;
        }
        let (t, l) = (exponent(v), lowest_bit(v));
        if self.any {
            self.top = self.top.max(t);
            self.low = self.low.min(l);
        } else {
            *self = Extent {
                top: t,
                low: l,
                any: true,
            };
        }
    }

    /// The extent of the values times `2^s`.
    pub(super) fn shifted(self, s: i32) -> Extent {
        Extent {
            top: self.top + s,
            low: self.low + s,
            any: self.any,
        }
    }

    pub(super) fn join(self, o: Extent) -> Extent {
        match (self.any, o.any) {
            (false, _) => o,
            (_, false) => self,
            _ => Extent {
                top: self.top.max(o.top),
                low: self.low.min(o.low),
                any: true,
            },
        }
    }
}

/// Whether [`cross_exact`] is exact on differences of first coordinates
/// within `x` and second coordinates within `y` (or values of them):
/// every value a normal or exact double after scaling, differences below
/// `2^(top + 1)`, so products below `2^(x.top + y.top + 2)`, which must
/// stay under `2^1020`, and Dekker's split needs factors under `2^996`;
/// every value a multiple of `2^low`, so every partial product a multiple of
/// `2^(x.low + y.low)`, which must not be below `2^-1074`.
pub(super) fn exact_range(x: Extent, y: Extent) -> bool {
    let fits = |e: Extent| !e.any || (e.top <= 990 && e.low >= -1074);
    if !fits(x) || !fits(y) {
        return false;
    }
    if !x.any || !y.any {
        return true;
    }
    x.top + y.top + 2 <= 1020 && x.low + y.low >= -1074
}

#[cfg(test)]
mod tests {
    use super::*;

    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            self.0
        }
        fn small(&mut self) -> f64 {
            (self.next() % 64) as f64 * 0.25 - 8.0
        }
    }

    #[test]
    fn the_filter_and_the_exact_path_agree_with_integer_arithmetic() {
        let mut rng = Rng(0x1234_5678_9abc_def1);
        for _ in 0..20000 {
            let v: Vec<f64> = (0..8).map(|_| rng.small()).collect();
            let a1 = Diff(v[0], v[1]);
            let a2 = Diff(v[2], v[3]);
            let b1 = Diff(v[4], v[5]);
            let b2 = Diff(v[6], v[7]);
            // Quarter-integers times 4 are integers: the exact sign in i64.
            let i = |x: f64| (x * 4.0) as i64;
            let det = (i(v[0]) - i(v[1])) * (i(v[6]) - i(v[7]))
                - (i(v[2]) - i(v[3])) * (i(v[4]) - i(v[5]));
            assert_eq!(cross(a1, a2, b1, b2), det.signum() as i32);
            assert_eq!(cross_exact(a1, a2, b1, b2), det.signum() as i32);
        }
    }

    #[test]
    fn near_degenerate_signs_are_exact() {
        // (1 + 2^-52) - 1 times (1 - 2^-53) against 2^-52 times
        // (1 - 2^-53): equal, so the sign is 0; one ulp off either way is
        // +-1, which the plain double expression cannot tell.
        let e = f64::EPSILON;
        let one_minus = 1.0 - e / 2.0;
        assert_eq!(
            cross(
                Diff(1.0 + e, 1.0),
                Diff(e, 0.0),
                Diff(one_minus, 0.0),
                Diff(one_minus, 0.0)
            ),
            0
        );
        assert_eq!(
            cross(
                Diff(1.0 + 2.0 * e, 1.0),
                Diff(e, 0.0),
                Diff(one_minus, 0.0),
                Diff(one_minus, 0.0)
            ),
            1
        );
        // Collinear points with coordinates that are not exact in binary.
        let p = [0.1, 0.2];
        let q = [0.3, 0.6];
        let r = [0.7, 1.4];
        let s = cross(
            Diff(q[0], p[0]),
            Diff(q[1], p[1]),
            Diff(r[0], p[0]),
            Diff(r[1], p[1]),
        );
        let exact = cross_exact(
            Diff(q[0], p[0]),
            Diff(q[1], p[1]),
            Diff(r[0], p[0]),
            Diff(r[1], p[1]),
        );
        assert_eq!(s, exact);
    }

    #[test]
    fn products_compare_exactly() {
        use std::cmp::Ordering;
        let tiny = f64::from_bits(1); // 2^-1074
        assert_eq!(product_cmp(tiny, tiny, 0.0, 5.0), Ordering::Greater);
        assert_eq!(product_cmp(3.0, 0.1, 0.1, 3.0), Ordering::Equal);
        // Beyond the range of double products: 2^1000 2^1000 = 2^999 2^1001.
        let (p999, p1000) = (2f64.powi(999), 2f64.powi(1000));
        assert_eq!(
            product_cmp(p1000, p1000, p999, 2.0 * p1000),
            Ordering::Equal
        );
        assert_eq!(product_cmp(p1000, p1000, p999, p1000), Ordering::Greater);
        assert_eq!(product_cmp(tiny, 3.0, tiny, 2.0), Ordering::Greater);
        let mut rng = Rng(0x0f1e_2d3c_4b5a_6978);
        for _ in 0..20000 {
            let v: Vec<f64> = (0..4).map(|_| (rng.next() % 4096) as f64 / 64.0).collect();
            // Multiples of 2^-6 below 64: products exact in double precision.
            assert_eq!(
                product_cmp(v[0], v[1], v[2], v[3]),
                (v[0] * v[1]).total_cmp(&(v[2] * v[3]))
            );
        }
        // Equal on paper, different in double precision: 1/3 * 3 against 1.
        let third = 1.0 / 3.0;
        assert_eq!(product_cmp(third, 3.0, 1.0, 1.0), Ordering::Less);
    }

    #[test]
    fn extents_bound_the_exact_range() {
        let mut x = Extent::default();
        let mut y = Extent::default();
        for v in [0.0, 1.5, -3.25, 1e-3] {
            x.add(v);
        }
        for v in [2.0, 7.0] {
            y.add(v);
        }
        assert!(exact_range(x, y));
        assert!(exact_range(x.shifted(400), y.shifted(400)));
        assert!(!exact_range(x.shifted(600), y.shifted(600)));
        let mut tiny = Extent::default();
        tiny.add(1e-300);
        assert!(!exact_range(tiny, tiny));
        assert!(exact_range(tiny, Extent::default()));
    }
}
