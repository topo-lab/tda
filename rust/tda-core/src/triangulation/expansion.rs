// J. R. Shewchuk, "Adaptive Precision Floating-Point Arithmetic and Fast Robust Geometric Predicates", Discrete Comput. Geom. 18 (1997) 305-363; the algorithms below are the paper's, which the author placed in the public domain.
//! Exact floating-point expansion arithmetic.
//!
//! An expansion is a sum of doubles, nonoverlapping and sorted by increasing
//! magnitude, that represents a real number exactly.
//!
//! Exactness holds as long as no intermediate result overflows or underflows
//! (no subnormal products). The predicates in `predicates.rs` send inputs
//! whose magnitudes could break that to the exact path only after their
//! filters, and document the range in which every sign is exact.
//!
//! `two_product` uses Dekker's split, not a fused multiply-add: Rust never
//! contracts `a * b + c`, and the split gives the same bits on every target
//! (wasm32 has no hardware FMA; `f64::mul_add` there is a software call).
//! The error-free transformations take one double or two lanes of them.
//!
//! [`Expansion`] is the allocating form, for code outside the hot paths (the
//! order-k mosaic's side tests, the tests' references). The `fixed` module
//! holds the same operations on caller-supplied buffers, used by the
//! predicates on every exact call.

use crate::lanes::Real;

/// 2^27 + 1, Dekker's splitter for 53-bit mantissas.
const SPLITTER: f64 = 134_217_729.0;

/// `a + b` as `(x, y)` with `x = fl(a + b)` and `x + y = a + b` exactly.
#[inline(always)]
pub fn two_sum<T: Real>(a: T, b: T) -> (T, T) {
    let x = a + b;
    let bv = x - a;
    let av = x - bv;
    let br = b - bv;
    let ar = a - av;
    (x, ar + br)
}

/// `a - b` as `(x, y)` with `x = fl(a - b)` and `x + y = a - b` exactly.
#[inline(always)]
pub fn two_diff<T: Real>(a: T, b: T) -> (T, T) {
    let x = a - b;
    let bv = a - x;
    let av = x + bv;
    let br = bv - b;
    let ar = a - av;
    (x, ar + br)
}

#[inline(always)]
fn split<T: Real>(a: T) -> (T, T) {
    let c = T::all(SPLITTER) * a;
    let abig = c - a;
    let hi = c - abig;
    (hi, a - hi)
}

/// `a * b` as `(x, y)` with `x = fl(a b)` and `x + y = a b` exactly.
#[inline(always)]
pub fn two_product(a: f64, b: f64) -> (f64, f64) {
    Factor::new(a).times(&Factor::new(b))
}

/// A factor of several products, split once for all of them.
#[derive(Clone, Copy, Debug)]
pub struct Factor<T> {
    pub x: T,
    hi: T,
    lo: T,
}

impl<T: Real> Factor<T> {
    #[inline(always)]
    pub fn new(x: T) -> Self {
        let (hi, lo) = split(x);
        Factor { x, hi, lo }
    }

    /// [`two_product`].
    #[inline(always)]
    pub fn times(&self, b: &Self) -> (T, T) {
        let x = self.x * b.x;
        let err1 = x - self.hi * b.hi;
        let err2 = err1 - self.lo * b.hi;
        let err3 = err2 - self.hi * b.lo;
        (x, self.lo * b.lo - err3)
    }
}

/// An exact real number as a nonoverlapping expansion (smallest component
/// first, no zero components). Every operation is exact.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Expansion(Vec<f64>);

impl Expansion {
    /// Zero.
    pub fn zero() -> Self {
        Expansion(Vec::new())
    }

    /// The double `a`.
    pub fn from_f64(a: f64) -> Self {
        if a == 0.0 {
            Expansion(Vec::new())
        } else {
            Expansion(vec![a])
        }
    }

    /// `a - b`, exactly.
    pub fn diff(a: f64, b: f64) -> Self {
        let (x, y) = two_diff(a, b);
        Self::from_pair(x, y)
    }

    /// `a * b`, exactly.
    pub fn product(a: f64, b: f64) -> Self {
        let (x, y) = two_product(a, b);
        Self::from_pair(x, y)
    }

    fn from_pair(x: f64, y: f64) -> Self {
        let mut v = memory_phase::capacity_vec!(2, 2u64);
        if y != 0.0 {
            v.push(y);
        }
        if x != 0.0 {
            v.push(x);
        }
        Expansion(v)
    }

    /// The components, smallest first.
    pub fn components(&self) -> &[f64] {
        &self.0
    }

    /// The sign of the value: -1, 0 or 1.
    pub fn sign(&self) -> i32 {
        fixed::sign(&self.0)
    }

    /// `-self`.
    pub fn negate(mut self) -> Self {
        fixed::negate(&mut self.0);
        self
    }

    /// `self + other`, exactly.
    pub fn add(&self, other: &Expansion) -> Expansion {
        let mut h = memory_phase::capacity_repeat!(
            0.0,
            self.0.len() + other.0.len(),
            (self.0.len()) as u64 + (other.0.len()) as u64
        );
        let n = fixed::sum(&self.0, &other.0, &mut h);
        h.truncate(n);
        Expansion(h)
    }

    /// `self - other`, exactly.
    pub fn sub(&self, other: &Expansion) -> Expansion {
        let neg: Vec<f64> = memory_phase::capacity_collect!(other.0.iter().map(|x| -x));
        let mut h = memory_phase::capacity_repeat!(
            0.0,
            self.0.len() + neg.len(),
            (self.0.len()) as u64 + (neg.len()) as u64
        );
        let n = fixed::sum(&self.0, &neg, &mut h);
        h.truncate(n);
        Expansion(h)
    }

    /// `self * b` for a double `b`, exactly.
    pub fn scale(&self, b: f64) -> Expansion {
        let mut h =
            memory_phase::capacity_repeat!(0.0, 2 * self.0.len(), 2u64 * (self.0.len()) as u64);
        let n = fixed::scale(&self.0, b, &mut h);
        h.truncate(n);
        Expansion(h)
    }

    /// `self * 2^k`, exact while every component stays in the normal range
    /// (no split, so no overflow of the splitter for large `k`).
    pub fn times_pow2(&self, k: i32) -> Expansion {
        let mut h = self.0.clone();
        for x in &mut h {
            let mut j = k;
            while j > 1000 {
                *x *= f64::from_bits(((1023 + 1000) as u64) << 52);
                j -= 1000;
            }
            while j < -1000 {
                *x *= f64::from_bits(((1023 - 1000) as u64) << 52);
                j += 1000;
            }
            *x *= f64::from_bits(((1023 + j) as u64) << 52);
        }
        h.retain(|&x| x != 0.0);
        Expansion(h)
    }

    /// `self * other`, exactly.
    pub fn mul(&self, other: &Expansion) -> Expansion {
        // Scale the longer one by each component of the shorter one and add.
        let (long, short) = if self.0.len() >= other.0.len() {
            (self, other)
        } else {
            (other, self)
        };
        let mut acc = Expansion::zero();
        for &b in &short.0 {
            acc = acc.add(&long.scale(b));
        }
        acc
    }

    /// The double nearest the value up to the rounding of the sum (for
    /// diagnostics; not used to decide anything).
    pub fn estimate(&self) -> f64 {
        self.0.iter().sum()
    }
}

/// Slice-based forms of the expansion operations for the hot exact paths:
/// the caller supplies output buffers sized for the worst case, so no heap
/// allocation happens per predicate. Each returns the number of components
/// written.
///
/// Preconditions, as in Shewchuk's `predicates.c`: `sum`
/// (`fast_expansion_sum_zeroelim`) needs strongly nonoverlapping inputs and
/// round-to-even arithmetic, and keeps its output strongly nonoverlapping;
/// `scale` (`scale_expansion_zeroelim`) keeps a strongly nonoverlapping
/// input so under round-to-even (the routines' comments there). Every
/// expansion here starts as a `diff` (two nonadjacent components, so
/// strongly nonoverlapping) and is built only with `scale`, `sum`, `mul2`
/// (two `scale`s and a `sum`) and `negate`, so every input of `sum` meets
/// the precondition; `predicates.c` composes the same two routines the same
/// way (e.g. `orient3dexact`, `insphereexact`). IEEE doubles round to even
/// on every Rust target.
pub(crate) mod fixed {
    use super::{split, two_diff, two_sum};

    /// h = e + f (Shewchuk's FAST-EXPANSION-SUM with zero elimination).
    /// `h` must hold `e.len() + f.len()` doubles.
    pub fn sum(e: &[f64], f: &[f64], h: &mut [f64]) -> usize {
        if e.is_empty() {
            h[..f.len()].copy_from_slice(f);
            return f.len();
        }
        if f.is_empty() {
            h[..e.len()].copy_from_slice(e);
            return e.len();
        }
        let (elen, flen) = (e.len(), f.len());
        let (mut ei, mut fi) = (0usize, 0usize);
        let mut enow = e[0];
        let mut fnow = f[0];
        let mut hi = 0usize;
        let mut q;
        if (fnow > enow) == (fnow > -enow) {
            q = enow;
            ei += 1;
            enow = if ei < elen { e[ei] } else { 0.0 };
        } else {
            q = fnow;
            fi += 1;
            fnow = if fi < flen { f[fi] } else { 0.0 };
        }
        if ei < elen && fi < flen {
            let qnew;
            let hh;
            if (fnow > enow) == (fnow > -enow) {
                qnew = enow + q;
                hh = q - (qnew - enow);
                ei += 1;
                enow = if ei < elen { e[ei] } else { 0.0 };
            } else {
                qnew = fnow + q;
                hh = q - (qnew - fnow);
                fi += 1;
                fnow = if fi < flen { f[fi] } else { 0.0 };
            }
            q = qnew;
            if hh != 0.0 {
                h[hi] = hh;
                hi += 1;
            }
            while ei < elen && fi < flen {
                let (qn, hh) = if (fnow > enow) == (fnow > -enow) {
                    let r = two_sum(q, enow);
                    ei += 1;
                    enow = if ei < elen { e[ei] } else { 0.0 };
                    r
                } else {
                    let r = two_sum(q, fnow);
                    fi += 1;
                    fnow = if fi < flen { f[fi] } else { 0.0 };
                    r
                };
                q = qn;
                if hh != 0.0 {
                    h[hi] = hh;
                    hi += 1;
                }
            }
        }
        while ei < elen {
            let (qn, hh) = two_sum(q, enow);
            ei += 1;
            enow = if ei < elen { e[ei] } else { 0.0 };
            q = qn;
            if hh != 0.0 {
                h[hi] = hh;
                hi += 1;
            }
        }
        while fi < flen {
            let (qn, hh) = two_sum(q, fnow);
            fi += 1;
            fnow = if fi < flen { f[fi] } else { 0.0 };
            q = qn;
            if hh != 0.0 {
                h[hi] = hh;
                hi += 1;
            }
        }
        if q != 0.0 {
            h[hi] = q;
            hi += 1;
        }
        hi
    }

    /// h = e * b (Shewchuk's SCALE-EXPANSION with zero elimination). `h`
    /// must hold `2 e.len()` doubles.
    pub fn scale(e: &[f64], b: f64, h: &mut [f64]) -> usize {
        if e.is_empty() || b == 0.0 {
            return 0;
        }
        let (bhi, blo) = split(b);
        let mul = |a: f64| -> (f64, f64) {
            let x = a * b;
            let (ahi, alo) = split(a);
            let err1 = x - ahi * bhi;
            let err2 = err1 - alo * bhi;
            let err3 = err2 - ahi * blo;
            (x, alo * blo - err3)
        };
        let mut hi = 0;
        let (mut q, hh) = mul(e[0]);
        if hh != 0.0 {
            h[hi] = hh;
            hi += 1;
        }
        for &enow in &e[1..] {
            let (p1, p0) = mul(enow);
            let (s, hh) = two_sum(q, p0);
            if hh != 0.0 {
                h[hi] = hh;
                hi += 1;
            }
            q = p1 + s;
            let hh = s - (q - p1);
            if hh != 0.0 {
                h[hi] = hh;
                hi += 1;
            }
        }
        if q != 0.0 {
            h[hi] = q;
            hi += 1;
        }
        hi
    }

    /// h = e * f for f of at most 2 components (a `diff` or product
    /// result). `h` and `tmp` must each hold `4 e.len()` doubles.
    pub fn mul2(e: &[f64], f: &[f64], h: &mut [f64], tmp: &mut [f64]) -> usize {
        match f.len() {
            0 => 0,
            1 => scale(e, f[0], h),
            _ => {
                let n = e.len();
                let (t0, t1) = tmp.split_at_mut(2 * n);
                let a = scale(e, f[0], t0);
                let b = scale(e, f[1], t1);
                sum(&t0[..a], &t1[..b], h)
            }
        }
    }

    /// h = e * f for an expansion `f` of any length: the sum over the
    /// components f_j of `scale(e, f_j)` (each is strongly nonoverlapping,
    /// so `sum` applies). `h` and `acc` must each hold `2 e.len() f.len()`
    /// doubles, `tmp` `2 e.len()`.
    pub fn mul(e: &[f64], f: &[f64], h: &mut [f64], acc: &mut [f64], tmp: &mut [f64]) -> usize {
        if f.is_empty() || e.is_empty() {
            return 0;
        }
        // Alternate between `h` and `acc` so that the result ends in `h`.
        let mut n = if f.len() % 2 == 1 {
            scale(e, f[0], h)
        } else {
            scale(e, f[0], acc)
        };
        for (j, &fj) in f.iter().enumerate().skip(1) {
            let t = scale(e, fj, tmp);
            // After component j the running sum is in `h` iff
            // (f.len() - 1 - j) is even.
            if (f.len() - 1 - j) % 2 == 0 {
                n = sum(&acc[..n], &tmp[..t], h);
            } else {
                n = sum(&h[..n], &tmp[..t], acc);
            }
        }
        n
    }

    /// The expansion `e` with fewer components (Shewchuk's COMPRESS), the
    /// same value; zero is the empty expansion. `e` must be nonoverlapping
    /// with increasing magnitudes; `h` must hold `e.len()` doubles.
    pub fn compress(e: &[f64], h: &mut [f64]) -> usize {
        if e.is_empty() {
            return 0;
        }
        let m = e.len();
        let mut bottom = m - 1;
        let mut q = e[m - 1];
        for i in (0..m - 1).rev() {
            let x = q + e[i];
            let small = e[i] - (x - q);
            if small != 0.0 {
                h[bottom] = x;
                bottom -= 1;
                q = small;
            } else {
                q = x;
            }
        }
        let mut top = 0;
        for i in bottom + 1..m {
            let x = h[i] + q;
            let small = q - (x - h[i]);
            if small != 0.0 {
                h[top] = small;
                top += 1;
            }
            q = x;
        }
        if q != 0.0 {
            h[top] = q;
            top += 1;
        }
        top
    }

    /// The difference `a - b` as an expansion of at most 2 components.
    #[inline]
    pub fn diff(a: f64, b: f64, h: &mut [f64; 2]) -> usize {
        let (x, y) = two_diff(a, b);
        let mut n = 0;
        if y != 0.0 {
            h[n] = y;
            n += 1;
        }
        if x != 0.0 {
            h[n] = x;
            n += 1;
        }
        n
    }

    /// The sign of an expansion: that of its largest component.
    ///
    /// Test and debug builds stop on a non-finite component: it means an
    /// exact intermediate overflowed (NaN would otherwise read as -1). The
    /// callers keep their inputs in range (`scaled_to_exact_range` in
    /// `mod.rs`), so release builds do not pay for the check.
    #[inline]
    pub fn sign(e: &[f64]) -> i32 {
        match e.last() {
            None => 0,
            Some(&x) => {
                #[cfg(any(test, debug_assertions))]
                assert!(
                    x.is_finite(),
                    "sign of a non-finite expansion: an exact intermediate overflowed"
                );
                if x > 0.0 {
                    1
                } else {
                    -1
                }
            }
        }
    }

    /// e = -e.
    pub fn negate(e: &mut [f64]) {
        for x in e {
            *x = -*x;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn exact_i128(e: &Expansion) -> i128 {
        // Every component is an integer in these tests.
        e.components().iter().map(|&x| x as i128).sum()
    }

    #[test]
    fn products_and_sums_are_exact_on_integers() {
        let mut s: u64 = 0x9e37_79b9_7f4a_7c15;
        let mut next = || {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            (s >> 11) as i64 - (1 << 52)
        };
        for _ in 0..20_000 {
            let (a, b, c, d) = (next(), next(), next(), next());
            let ea = Expansion::from_f64(a as f64);
            let eb = Expansion::from_f64(b as f64);
            let ec = Expansion::from_f64(c as f64);
            let ed = Expansion::from_f64(d as f64);
            let det = ea.mul(&ed).sub(&eb.mul(&ec));
            let want = (a as i128) * (d as i128) - (b as i128) * (c as i128);
            assert_eq!(exact_i128(&det), want);
            assert_eq!(det.sign(), want.signum() as i32);
            let s = ea.add(&eb).scale(3.0).negate();
            assert_eq!(exact_i128(&s), -3 * (a as i128 + b as i128));
        }
    }

    #[test]
    #[should_panic(expected = "non-finite")]
    fn the_sign_of_a_non_finite_expansion_is_refused_in_tests() {
        // An overflowed intermediate leaves NaN or infinity on top; its
        // "sign" would be a guess.
        fixed::sign(&[1.0, f64::NAN]);
    }

    #[test]
    #[should_panic(expected = "non-finite")]
    fn the_sign_of_an_infinite_expansion_is_refused_in_tests() {
        fixed::sign(&[f64::INFINITY]);
    }

    #[test]
    fn two_product_returns_the_exact_rounding_error() {
        // x + y = a b exactly. Integers below 2^40 have a nonzero low half
        // after the split, and their products need up to 80 bits, so i128
        // checks the low part. Doubles with fractions are checked against
        // the scale path, which computes the same product its own way.
        let mut s: u64 = 0x2545_f491_4f6c_dd1d;
        let mut next = || {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            s
        };
        for _ in 0..10_000 {
            let a = (next() >> 24) as i64 - (1 << 39);
            let b = (next() >> 24) as i64 - (1 << 39);
            let (x, y) = two_product(a as f64, b as f64);
            assert_eq!(x as i128 + y as i128, a as i128 * b as i128, "{a} * {b}");
            let (u, v) = (
                (next() >> 11) as f64 / (1u64 << 53) as f64 - 0.5,
                (next() >> 11) as f64 / (1u64 << 40) as f64,
            );
            let p = Expansion::product(u, v);
            let q = Expansion::from_f64(u).scale(v);
            assert_eq!(p, q, "{u} * {v}");
        }
    }

    #[test]
    fn diff_and_product_capture_rounding() {
        let a = 1.0 + f64::EPSILON;
        let e = Expansion::product(a, a);
        // (1 + 2^-52)^2 = 1 + 2^-51 + 2^-104
        assert_eq!(e.components().len(), 2);
        assert_eq!(e.components()[0], (2f64).powi(-104));
        let d = Expansion::diff(1e16, 1.0);
        assert_eq!(d.estimate(), 1e16 - 1.0);
        assert_eq!(
            d.components().iter().map(|&x| x as i128).sum::<i128>(),
            10_000_000_000_000_000 - 1
        );
        assert_eq!(Expansion::diff(0.5, 0.5).sign(), 0);
        assert_eq!(Expansion::zero().mul(&d).sign(), 0);
    }
}

#[test]
fn scaling_contracts() {
    let x = Expansion::from_f64(2f64.powi(-1001));
    let large = x.times_pow2(2002);
    assert_eq!(large.components(), [2f64.powi(1001)]);
    assert_eq!(large.times_pow2(-2002).components(), x.components());
}

#[test]
fn compression_contracts_merge_a_carry_that_becomes_exact_on_the_second_pass() {
    // At 2^52 the ulp is 1. The disjoint low bits sum to
    // 1 - 2^-54. First .5 ties down to the even high part, then
    // .5 + prev(.5) ties up to 1. That carry adds to 2^52 exactly.
    let high = 2f64.powi(52);
    let prev = f64::from_bits(0.5f64.to_bits() - 1);
    let mut out = [0.; 3];
    assert_eq!(fixed::compress(&[prev, 0.5, high], &mut out), 2);
    assert_eq!(&out[..2], &[-2f64.powi(-54), high + 1.]);
    assert_eq!(fixed::compress(&[-0.], &mut out), 0);
}
