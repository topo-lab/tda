//! Coefficient fields Z/2 and Z/p.
//!
//! The reduction code is generic over [`Field`]; with [`Z2`] the element type
//! is `()`, so heap entries are bare 64-bit keys and the cancellation of
//! equal keys is a parity count.

/// A prime field. `Z2` short-circuits all arithmetic.
pub(crate) trait Field {
    /// Field element. `()` for Z/2 (every stored entry is 1).
    type E: Copy + PartialEq + core::fmt::Debug;
    /// True for Z/2.
    const IS_Z2: bool;
    /// The multiplicative identity.
    fn one(&self) -> Self::E;
    /// `+1` or `-1`.
    fn sign(&self, negative: bool) -> Self::E;
    /// `a + b`.
    fn add(&self, a: Self::E, b: Self::E) -> Self::E;
    /// `a * b`.
    fn mul(&self, a: Self::E, b: Self::E) -> Self::E;
    /// `-a`.
    fn neg(&self, a: Self::E) -> Self::E;
    /// `a^-1` for `a != 0`.
    fn inv(&self, a: Self::E) -> Self::E;
    /// `a == 0`.
    fn is_zero(&self, a: Self::E) -> bool;
    /// `a` as an integer in `(-p/2, p/2]` (1 for every element of Z/2 but 0,
    /// which is never stored).
    fn signed(&self, a: Self::E) -> i32;
}

/// The field with two elements.
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct Z2;

impl Field for Z2 {
    type E = ();
    const IS_Z2: bool = true;
    #[inline(always)]
    fn one(&self) {}
    #[inline(always)]
    fn sign(&self, _negative: bool) {}
    #[inline(always)]
    fn add(&self, _a: (), _b: ()) {}
    #[inline(always)]
    fn mul(&self, _a: (), _b: ()) {}
    #[inline(always)]
    fn neg(&self, _a: ()) {}
    #[inline(always)]
    fn inv(&self, _a: ()) {}
    #[inline(always)]
    fn is_zero(&self, _a: ()) -> bool {
        false
    }
    #[inline(always)]
    fn signed(&self, _a: ()) -> i32 {
        1
    }
}

/// Z/p for an odd prime `p <= MAX_MODULUS`, with a table of inverses.
/// Elements are `u32` below `p`; a product of two is below `(p - 1)^2 < 2^32`,
/// so `mul` never overflows.
#[derive(Clone, Debug)]
pub(crate) struct Zp {
    p: u32,
    inverse: Vec<u32>,
}

impl Zp {
    /// `p` must be an odd prime `<= MAX_MODULUS` (checked by the callers).
    pub(crate) fn new(p: u32) -> Self {
        let mut inverse = vec![0u32; p as usize];
        for a in 1..p {
            // a^(p-2) mod p by repeated squaring.
            let (mut base, mut exp, mut acc) = (a, p - 2, 1u32);
            while exp > 0 {
                if exp & 1 == 1 {
                    acc = acc * base % p;
                }
                base = base * base % p;
                exp >>= 1;
            }
            inverse[a as usize] = acc;
        }
        Zp { p, inverse }
    }
}

impl Field for Zp {
    type E = u32;
    const IS_Z2: bool = false;
    #[inline(always)]
    fn one(&self) -> u32 {
        1
    }
    #[inline(always)]
    fn sign(&self, negative: bool) -> u32 {
        if negative {
            self.p - 1
        } else {
            1
        }
    }
    #[inline(always)]
    fn add(&self, a: u32, b: u32) -> u32 {
        let s = a + b;
        if s >= self.p {
            s - self.p
        } else {
            s
        }
    }
    #[inline(always)]
    fn mul(&self, a: u32, b: u32) -> u32 {
        a * b % self.p
    }
    #[inline(always)]
    fn neg(&self, a: u32) -> u32 {
        if a == 0 {
            0
        } else {
            self.p - a
        }
    }
    #[inline(always)]
    fn inv(&self, a: u32) -> u32 {
        self.inverse[a as usize]
    }
    #[inline(always)]
    fn is_zero(&self, a: u32) -> bool {
        a == 0
    }
    #[inline(always)]
    fn signed(&self, a: u32) -> i32 {
        // p <= 46337, so both branches fit an i32.
        if a > self.p / 2 {
            a as i32 - self.p as i32
        } else {
            a as i32
        }
    }
}

/// Trial division; the moduli of interest are tiny.
pub(crate) fn is_prime(p: u32) -> bool {
    if p < 2 {
        return false;
    }
    let mut d = 2;
    while d * d <= p {
        if p % d == 0 {
            return false;
        }
        d += 1;
    }
    true
}

/// Largest coefficient modulus: GUDHI's limit (the largest prime `p` with
/// `(p - 1) * p` inside an `i32`, `Field_Zp::init`), so every field GUDHI's
/// cohomology takes is taken here too.
pub const MAX_MODULUS: u32 = 46337;

/// Validates a coefficient modulus: a prime in `[2, MAX_MODULUS]`.
pub(crate) fn check_modulus(p: u32) -> Result<(), crate::Error> {
    if p > MAX_MODULUS || !is_prime(p) {
        return Err(crate::Error::InvalidInput(format!(
            "modulus must be a prime in [2, {MAX_MODULUS}], got {p}"
        )));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn inverses_are_inverses() {
        for p in [3u32, 5, 7, 11, 13, 251, 257, 46337] {
            let f = Zp::new(p);
            for a in 1..p {
                assert_eq!(f.mul(a, f.inv(a)), 1, "p={p} a={a}");
            }
            assert_eq!(f.add(f.sign(true), f.one()), 0);
            assert_eq!(f.signed(f.sign(true)), -1);
            assert_eq!(f.signed(f.one()), 1);
            for a in 0..p {
                let s = f.signed(a);
                assert!(2 * s > -(p as i32) && 2 * s <= p as i32, "p={p} a={a}");
                assert_eq!((s + p as i32) as u32 % p, a);
            }
        }
    }

    #[test]
    fn modulus_check() {
        assert!(check_modulus(2).is_ok());
        assert!(check_modulus(251).is_ok());
        assert!(check_modulus(257).is_ok());
        assert!(check_modulus(46337).is_ok());
        assert!(check_modulus(0).is_err());
        assert!(check_modulus(1).is_err());
        assert!(check_modulus(4).is_err());
        assert!(check_modulus(46341).is_err()); // 211^2
        assert!(check_modulus(46349).is_err()); // prime, past the limit
        assert_eq!(
            check_modulus(46349).unwrap_err().to_string(),
            "invalid input: modulus must be a prime in [2, 46337], got 46349"
        );
    }
}
