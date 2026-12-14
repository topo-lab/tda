//! Signed integers of any size, and the correctly rounded double of a
//! quotient of two of them times a power of two: the exact fallback of the
//! power sphere ([`super::power_sphere`]). Only what that fallback needs:
//! addition, subtraction, multiplication, shifts, comparisons. Speed matters
//! little (the fallback runs on few simplices); clarity does.
//!
//! A double `x` is the integer `x / 2^e` for every `e` at or below the
//! exponent of its lowest set bit ([`Int::from_f64_at`]); so a set of doubles
//! is a set of integers on one common grid `2^e`, and polynomials in them are
//! exact.

use core::cmp::Ordering;

/// A signed integer: sign and magnitude, little-endian 32-bit limbs, no
/// leading zero limb (zero is the empty magnitude, never negative).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Int {
    neg: bool,
    mag: Vec<u32>,
}

fn trim(v: &mut Vec<u32>) {
    while v.last() == Some(&0) {
        v.pop();
    }
}

fn cmp_mag(a: &[u32], b: &[u32]) -> Ordering {
    if a.len() != b.len() {
        return a.len().cmp(&b.len());
    }
    for i in (0..a.len()).rev() {
        if a[i] != b[i] {
            return a[i].cmp(&b[i]);
        }
    }
    Ordering::Equal
}

fn add_mag(a: &[u32], b: &[u32]) -> Vec<u32> {
    let (a, b) = if a.len() >= b.len() { (a, b) } else { (b, a) };
    let mut out = memory_phase::capacity_vec!(a.len() + 1, (a.len()) as u64 + 1u64);
    let mut carry = 0u64;
    for i in 0..a.len() {
        let s = u64::from(a[i]) + u64::from(*b.get(i).unwrap_or(&0)) + carry;
        out.push(s as u32);
        carry = s >> 32;
    }
    if carry != 0 {
        out.push(carry as u32);
    }
    out
}

/// `a - b` for `a >= b`.
fn sub_mag(a: &[u32], b: &[u32]) -> Vec<u32> {
    let mut out = memory_phase::capacity_vec!(a.len(), (a.len()) as u64);
    let mut borrow = 0i64;
    for i in 0..a.len() {
        let mut d = i64::from(a[i]) - i64::from(*b.get(i).unwrap_or(&0)) - borrow;
        if d < 0 {
            d += 1 << 32;
            borrow = 1;
        } else {
            borrow = 0;
        }
        out.push(d as u32);
    }
    trim(&mut out);
    out
}

fn mul_mag(a: &[u32], b: &[u32]) -> Vec<u32> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = memory_phase::capacity_repeat!(
        0u32,
        a.len() + b.len(),
        (a.len()) as u64 + (b.len()) as u64
    );
    for i in 0..a.len() {
        let mut carry = 0u64;
        let ai = u64::from(a[i]);
        for j in 0..b.len() {
            let t = ai * u64::from(b[j]) + u64::from(out[i + j]) + carry;
            out[i + j] = t as u32;
            carry = t >> 32;
        }
        let mut k = i + b.len();
        while carry != 0 {
            let t = u64::from(out[k]) + carry;
            out[k] = t as u32;
            carry = t >> 32;
            k += 1;
        }
    }
    trim(&mut out);
    out
}

impl Int {
    /// Zero.
    pub fn zero() -> Int {
        Int::default()
    }

    /// The integer `m`.
    pub fn from_u64(m: u64) -> Int {
        let mut mag = vec![m as u32, (m >> 32) as u32];
        trim(&mut mag);
        Int { neg: false, mag }
    }

    /// `x / 2^e`, which must be an integer (`e` at or below the exponent of
    /// the lowest set bit of `x`, [`low_exponent`]); `x` finite.
    pub fn from_f64_at(x: f64, e: i64) -> Int {
        let (m, xe) = decompose(x);
        if m == 0 {
            return Int::zero();
        }
        debug_assert!(xe >= e, "from_f64_at: not an integer on the grid");
        let mut v = Int::from_u64(m).shl((xe - e) as u64);
        v.neg = x < 0.0;
        v
    }

    /// -1, 0 or 1.
    pub fn signum(&self) -> i32 {
        if self.mag.is_empty() {
            0
        } else if self.neg {
            -1
        } else {
            1
        }
    }

    /// Whether this is zero.
    pub fn is_zero(&self) -> bool {
        self.mag.is_empty()
    }

    /// The number of bits of the magnitude (0 for zero).
    pub fn bits(&self) -> u64 {
        match self.mag.last() {
            None => 0,
            Some(&top) => 32 * self.mag.len() as u64 - u64::from(top.leading_zeros()),
        }
    }

    /// `-self`.
    pub fn negated(mut self) -> Int {
        if !self.mag.is_empty() {
            self.neg = !self.neg;
        }
        self
    }

    /// `|self|`.
    pub fn abs(mut self) -> Int {
        self.neg = false;
        self
    }

    /// `self + o`.
    pub fn add(&self, o: &Int) -> Int {
        if self.neg == o.neg {
            return Int {
                neg: self.neg,
                mag: add_mag(&self.mag, &o.mag),
            };
        }
        match cmp_mag(&self.mag, &o.mag) {
            Ordering::Equal => Int::zero(),
            Ordering::Greater => Int {
                neg: self.neg,
                mag: sub_mag(&self.mag, &o.mag),
            },
            Ordering::Less => Int {
                neg: o.neg,
                mag: sub_mag(&o.mag, &self.mag),
            },
        }
    }

    /// `self - o`.
    pub fn sub(&self, o: &Int) -> Int {
        self.add(&o.clone().negated())
    }

    /// `self * o`.
    pub fn mul(&self, o: &Int) -> Int {
        let mag = mul_mag(&self.mag, &o.mag);
        let neg = !mag.is_empty() && self.neg != o.neg;
        Int { neg, mag }
    }

    /// `self * 2^k`.
    pub fn shl(&self, k: u64) -> Int {
        if self.mag.is_empty() {
            return Int::zero();
        }
        let limbs = (k / 32) as usize;
        let bits = (k % 32) as u32;
        let mut mag = memory_phase::capacity_repeat!(0u32, limbs, (limbs) as u64);
        if bits == 0 {
            mag.extend_from_slice(&self.mag);
        } else {
            let mut carry = 0u32;
            for &l in &self.mag {
                mag.push((l << bits) | carry);
                carry = l >> (32 - bits);
            }
            if carry != 0 {
                mag.push(carry);
            }
        }
        Int { neg: self.neg, mag }
    }

    /// Compares the values.
    pub fn compare(&self, o: &Int) -> Ordering {
        match (self.signum(), o.signum()) {
            (a, b) if a != b => a.cmp(&b),
            (0, _) => Ordering::Equal,
            (1, _) => cmp_mag(&self.mag, &o.mag),
            _ => cmp_mag(&o.mag, &self.mag),
        }
    }

    /// The top bits of the magnitude: `(t, s)` with `|self| = t 2^s + r`,
    /// `0 <= r < 2^s`, `t < 2^64` (`t` exact when `s = 0`).
    fn top64(&self) -> (u64, u64) {
        let b = self.bits();
        if b <= 64 {
            let mut t = 0u64;
            for (i, &l) in self.mag.iter().enumerate() {
                t |= u64::from(l) << (32 * i);
            }
            return (t, 0);
        }
        let s = b - 64;
        let mut t = 0u64;
        for i in 0..64u64 {
            let bit = s + i;
            let l = self.mag[(bit / 32) as usize];
            if (l >> (bit % 32)) & 1 == 1 {
                t |= 1 << i;
            }
        }
        (t, s)
    }
}

/// `x = m 2^e` with `m` an odd integer (or `(0, 0)` for zero), `x` finite.
fn decompose(x: f64) -> (u64, i64) {
    if x == 0.0 {
        return (0, 0);
    }
    let bits = x.to_bits();
    let exp = ((bits >> 52) & 0x7ff) as i64;
    let frac = bits & ((1u64 << 52) - 1);
    let (m, e) = if exp == 0 {
        (frac, -1074)
    } else {
        (frac | (1u64 << 52), exp - 1075)
    };
    let tz = m.trailing_zeros();
    (m >> tz, e + i64::from(tz))
}

/// The exponent of the lowest set bit of a finite nonzero `x` (`i64::MAX`
/// for zero): `x / 2^e` is an integer for every `e` up to it.
pub fn low_exponent(x: f64) -> i64 {
    if x == 0.0 {
        i64::MAX
    } else {
        decompose(x).1
    }
}

/// `x 2^e` for an integer `x < 2^54` when the result is a double (or beyond
/// the range): every step is exact or overflows.
fn exact_ldexp(x: f64, e: i64) -> f64 {
    let mut v = x;
    let mut e = e;
    while e > 0 {
        let k = e.min(600);
        v *= f64::from_bits(((1023 + k) as u64) << 52);
        e -= k;
        if v.is_infinite() {
            return v;
        }
    }
    while e < 0 {
        let k = (-e).min(600);
        v *= f64::from_bits(((1023 - k) as u64) << 52);
        e += k;
    }
    v
}

/// The double nearest to `num / den * 2^e` (ties to even; `+-inf` beyond
/// the range, as IEEE-754 rounding gives), `den > 0`.
pub fn round_quotient(num: &Int, den: &Int, e: i64) -> f64 {
    debug_assert!(den.signum() > 0);
    if num.is_zero() {
        return 0.0;
    }
    let a = num.clone().abs();
    // q = floor(a 2^k / den) with 2^55 <= q < 2^57.
    let k = 56 - (a.bits() as i64 - den.bits() as i64);
    let (an, dn) = if k >= 0 {
        (a.shl(k as u64), den.clone())
    } else {
        (a, den.shl((-k) as u64))
    };
    let (at, as_) = an.top64();
    let (dt, ds) = dn.top64();
    let approx = (at as f64 / dt as f64) * f64::powi(2.0, (as_ as i64 - ds as i64) as i32);
    let mut q = approx as u64;
    // r = an - q dn; correct q until 0 <= r < dn.
    let mut r = an.sub(&dn.mul(&Int::from_u64(q)));
    while r.signum() < 0 {
        q -= 1;
        r = r.add(&dn);
    }
    while r.compare(&dn) != Ordering::Less {
        q += 1;
        r = r.sub(&dn);
    }
    let sticky = !r.is_zero();
    // value = (q + frac) 2^(e - k), q has 56 or 57 bits.
    let qbits = 64 - u64::from(q.leading_zeros()) as i64;
    let low = i128::from(e) - i128::from(k); // exponent of q's unit bit
    let lead = low + i128::from(qbits) - 1; // exponent of the leading bit
                                            // Keep the bits at or above 2^keep_low.
    let keep_low = if lead >= -1022 { lead - 52 } else { -1074 };
    let drop = keep_low - low; // >= 3 when normal
    if drop >= 64 {
        // value < 2^(low + 57) <= 2^(keep_low - 7): below half an ulp
        return if num.signum() < 0 { -0.0 } else { 0.0 };
    }
    // q has 56 or 57 bits. Keeping the leading 53 (or fewer
    // for subnormals) always discards at least three bits.
    let d = drop as u32;
    let mut kept = q >> d;
    let rest = q & ((1u64 << d) - 1);
    let half = 1u64 << (d - 1);
    if rest > half || (rest == half && (sticky || kept & 1 == 1)) {
        kept += 1;
    }
    let v = exact_ldexp(kept as f64, keep_low.min(1024) as i64);
    let v = if v > f64::MAX { f64::INFINITY } else { v };
    if num.signum() < 0 {
        -v
    } else {
        v
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn int(x: i64) -> Int {
        let v = Int::from_u64(x.unsigned_abs());
        if x < 0 {
            v.negated()
        } else {
            v
        }
    }

    #[test]
    fn arithmetic_matches_i128() {
        let xs: [i64; 9] = [
            0,
            1,
            -1,
            7,
            -12345,
            1 << 40,
            -(1 << 50) + 3,
            i64::MAX,
            i64::MIN + 1,
        ];
        for &a in &xs {
            for &b in &xs {
                let (ia, ib) = (int(a), int(b));
                let want = |v: i128| {
                    let m = Int::from_u64(0);
                    let _ = m;
                    v
                };
                let to_i128 = |v: &Int| -> i128 {
                    let mut t: i128 = 0;
                    for (i, &l) in v.mag.iter().enumerate() {
                        t += (l as i128) << (32 * i);
                    }
                    if v.neg {
                        -t
                    } else {
                        t
                    }
                };
                assert_eq!(to_i128(&ia.add(&ib)), want(a as i128 + b as i128));
                assert_eq!(to_i128(&ia.sub(&ib)), want(a as i128 - b as i128));
                if (a as i128 * b as i128).abs() < (1i128 << 126) {
                    assert_eq!(to_i128(&ia.mul(&ib)), a as i128 * b as i128);
                }
                assert_eq!(ia.compare(&ib), a.cmp(&b));
            }
        }
    }

    #[test]
    fn doubles_round_trip() {
        for &x in &[
            1.0,
            -0.375,
            3.0e-300,
            5e-324,
            1.7976931348623157e308,
            0.1,
            -123456.789,
        ] {
            let e = low_exponent(x);
            let v = Int::from_f64_at(x, e - 3);
            assert_eq!(round_quotient(&v, &Int::from_u64(1), e - 3), x);
            assert_eq!(
                round_quotient(&v.shl(10), &Int::from_u64(1 << 10), e - 3),
                x
            );
        }
    }

    #[test]
    fn quotients_round_to_nearest_even() {
        // 1/3, 2/3, 1/10 as f64 division (correctly rounded by IEEE-754).
        for (n, d) in [
            (1u64, 3u64),
            (2, 3),
            (1, 10),
            (22, 7),
            (1 << 53 | 1, 1 << 1),
            (3, 1 << 60),
        ] {
            let q = round_quotient(&Int::from_u64(n), &Int::from_u64(d), 0);
            assert_eq!(q, n as f64 / d as f64, "{n}/{d}");
        }
        // Halfway: (2^53 + 1) is a tie between 2^53 and 2^53 + 2: even wins.
        assert_eq!(
            round_quotient(&Int::from_u64((1 << 53) + 1), &Int::from_u64(1), 0),
            9007199254740992.0
        );
        assert_eq!(
            round_quotient(&Int::from_u64((1 << 53) + 3), &Int::from_u64(1), 0),
            9007199254740996.0
        );
        // Subnormal and below half the smallest subnormal.
        assert_eq!(
            round_quotient(&Int::from_u64(3), &Int::from_u64(2), -1074),
            2.0 * 5e-324
        );
        assert_eq!(
            round_quotient(&Int::from_u64(1), &Int::from_u64(2), -1074),
            0.0
        );
        assert_eq!(
            round_quotient(&Int::from_u64(3), &Int::from_u64(4), -1074),
            5e-324
        );
        assert_eq!(
            round_quotient(&int(-1), &Int::from_u64(1), 2000),
            f64::NEG_INFINITY
        );
        assert_eq!(
            round_quotient(&int(1), &Int::from_u64(1), 1023),
            f64::powi(2.0, 1023)
        );
    }
}

#[test]
fn quotient_contracts() {
    assert_eq!(Int::zero().bits(), 0);
    assert!(Int::zero().shl(1025).is_zero());
    let one = Int::from_u64(1);
    assert_eq!(round_quotient(&one, &one, i64::MIN), 0.);
    assert_eq!(round_quotient(&one, &one, i64::MAX), f64::INFINITY);
    assert_eq!(
        round_quotient(&Int::from_u64(3), &one, -1075),
        f64::from_bits(2)
    );
    assert_eq!(
        round_quotient(&Int::from_u64(5), &one, -1075),
        f64::from_bits(2)
    );
}
