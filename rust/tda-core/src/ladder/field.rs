//! The prime field GF(p).
//!
//! Every homology group, every representation and every rank in this crate is
//! over GF(p) for a prime `p < 2^31`, so that a product of two reduced
//! elements fits in a `u64`. Elements are stored reduced in `0..p`.

use crate::ladder::error::LadderError;

/// The prime field GF(p).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Field {
    p: u32,
}

/// Largest supported characteristic (exclusive): products stay below 2^62.
pub const MAX_PRIME_EXCLUSIVE: u64 = 1 << 31;

fn is_prime(p: u64) -> bool {
    if p < 2 {
        return false;
    }
    if p < 4 {
        return true;
    }
    if p % 2 == 0 {
        return false;
    }
    let mut d = 3u64;
    while d * d <= p {
        if p % d == 0 {
            return false;
        }
        d += 2;
    }
    true
}

impl Field {
    /// GF(p). Fails unless `p` is a prime below 2^31.
    pub fn new(p: u32) -> Result<Self, LadderError> {
        if (p as u64) >= MAX_PRIME_EXCLUSIVE || !is_prime(p as u64) {
            return Err(LadderError::invalid(format!(
                "the coefficient field must be GF(p) for a prime p < 2^31, got p = {p}"
            )));
        }
        Ok(Field { p })
    }

    /// GF(2).
    pub fn gf2() -> Self {
        Field { p: 2 }
    }

    /// The characteristic.
    #[inline]
    pub fn p(self) -> u32 {
        self.p
    }

    #[inline]
    pub(crate) fn add(self, a: u32, b: u32) -> u32 {
        let s = a as u64 + b as u64;
        let p = self.p as u64;
        (if s >= p { s - p } else { s }) as u32
    }

    #[inline]
    pub(crate) fn sub(self, a: u32, b: u32) -> u32 {
        if a >= b {
            a - b
        } else {
            (a as u64 + self.p as u64 - b as u64) as u32
        }
    }

    #[inline]
    pub(crate) fn neg(self, a: u32) -> u32 {
        if a == 0 {
            0
        } else {
            self.p - a
        }
    }

    #[inline]
    pub(crate) fn mul(self, a: u32, b: u32) -> u32 {
        ((a as u64 * b as u64) % self.p as u64) as u32
    }

    /// The multiplicative inverse of a non-zero element.
    ///
    /// # Panics
    /// When `a ≡ 0`; callers only invert pivots, which are non-zero.
    pub(crate) fn inv(self, a: u32) -> u32 {
        let a = a % self.p;
        assert!(a != 0, "inverse of zero in GF({})", self.p);
        let (mut old_r, mut r) = (a as i64, self.p as i64);
        let (mut old_s, mut s) = (1i64, 0i64);
        while r != 0 {
            let q = old_r / r;
            (old_r, r) = (r, old_r - q * r);
            (old_s, s) = (s, old_s - q * s);
        }
        debug_assert_eq!(old_r, 1);
        old_s.rem_euclid(self.p as i64) as u32
    }

    /// The image of an integer.
    #[inline]
    pub(crate) fn of_i64(self, x: i64) -> u32 {
        x.rem_euclid(self.p as i64) as u32
    }

    /// The sign `(-1)^k` as a field element.
    #[inline]
    pub(crate) fn sign(self, k: usize) -> u32 {
        if k % 2 == 0 {
            1
        } else {
            self.p - 1
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rejects_non_primes() {
        for p in [0u32, 1, 4, 9, 15, 32768, 1 << 31] {
            assert!(Field::new(p).is_err(), "{p}");
        }
        for p in [2u32, 3, 5, 7, 32749, 2_147_483_647] {
            assert!(Field::new(p).is_ok(), "{p}");
        }
    }

    #[test]
    fn inverses() {
        for p in [2u32, 3, 5, 7, 11, 13, 32749, 2_147_483_647] {
            let f = Field::new(p).unwrap();
            for a in 1..p.min(500) {
                assert_eq!(f.mul(a, f.inv(a)), 1, "p={p} a={a}");
            }
            assert_eq!(f.add(f.neg(1), 1), 0);
            assert_eq!(f.sub(0, 1), p - 1);
            assert_eq!(f.of_i64(-1), p - 1);
        }
    }
}
