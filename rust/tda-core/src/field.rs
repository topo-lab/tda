//! Coefficient fields Z/2 and Z/p.
//!
//! The reduction code is generic over [`Field`]; with [`Z2`] the element type
//! is `()`, so heap entries are bare 64-bit keys and the cancellation of
//! equal keys is a parity count.

/// A prime field. `Z2` short-circuits all arithmetic.
pub(crate) trait Field {
    /// Field element. `()` for Z/2 (every stored entry is 1).
    type E: Copy + Default + PartialEq + core::fmt::Debug;
    /// True for Z/2.
    const IS_Z2: bool;
    /// The prime modulus `p`.
    fn modulus(&self) -> u32;
    /// The additive identity (`()` for Z/2, `0` for Z/p).
    ///
    /// Over `Z2`, `()` is a zero-sized unit and never represents zero in a
    /// stored list; generic callers must branch on [`Field::IS_Z2`].
    fn zero(&self) -> Self::E;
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
    ///
    /// Only valid when `!Self::IS_Z2`: over `Z2`, `()` never stands for zero
    /// in a stored list, so generic callers must branch on [`Field::IS_Z2`]
    /// instead of calling `is_zero`.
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
    fn modulus(&self) -> u32 {
        2
    }
    #[inline(always)]
    fn zero(&self) {}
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
        debug_assert!(
            false,
            "Z2::is_zero must not be called; branch on Field::IS_Z2 instead"
        );
        false
    }
    #[inline(always)]
    fn signed(&self, _a: ()) -> i32 {
        1
    }
}

/// Z/p for an odd prime `p <= MAX_MODULUS`.
///
/// Elements are `u32` below `p`. Why every operation is exact for every
/// `p <= 2^31 - 1`:
/// * `add`: `a + b <= 2p - 2 <= 2^32 - 4`, inside a `u32`;
/// * `mul`: `a * b <= (p - 1)^2 < 2^62`, computed in a `u64`;
/// * `neg`, `sign`: `p - a` and `p - 1` for `a < p`;
/// * `inv`: a table of the `p - 1` inverses for `p < INVERSE_TABLE_LIMIT`
///   (at most 256 KiB), else Fermat's `a^(p - 2)` by square and multiply
///   with the `u64` product of `mul`;
/// * `signed`: `a - p` with `a, p < 2^31`, inside an `i32`.
///
/// The JavaScript API reaches the engines through `i32` arguments (the
/// coefficient field of the wasm-bindgen module), whose largest value is
/// `2^31 - 1` (a prime), so that is the bound.
#[derive(Clone, Debug)]
pub(crate) struct Zp {
    p: u32,
    /// `inverse[a]` for `p < INVERSE_TABLE_LIMIT`, empty above.
    inverse: Vec<u32>,
}

/// Fields below this get a table of inverses (4 bytes an element).
const INVERSE_TABLE_LIMIT: u32 = 1 << 16;

/// `a^e mod p` by square and multiply in `u64`.
fn pow_mod(a: u32, mut e: u32, p: u32) -> u32 {
    let p64 = u64::from(p);
    let (mut base, mut acc) = (u64::from(a) % p64, 1u64);
    while e > 0 {
        if e & 1 == 1 {
            acc = acc * base % p64;
        }
        base = base * base % p64;
        e >>= 1;
    }
    acc as u32
}

impl Zp {
    /// `p` must be an odd prime `<= MAX_MODULUS` (checked by the callers).
    pub(crate) fn new(p: u32) -> Self {
        let inverse = if p < INVERSE_TABLE_LIMIT {
            inverse_table(p)
        } else {
            Vec::new()
        };
        Zp { p, inverse }
    }
}

/// The inverses of `1 .. p` for a prime `p < INVERSE_TABLE_LIMIT`, `t[0] = 0`,
/// by the recurrence `p = (p / i) * i + p % i`, so `i^-1 = -(p / i) * (p % i)^-1 (mod p)`, one product per entry
/// (Fermat's `a^(p - 2)` costs about 2 log2(p) of them). In `u64`: every
/// product is below `p^2 < 2^32`.
fn inverse_table(p: u32) -> Vec<u32> {
    let q = u64::from(p);
    let mut t = memory_phase::capacity_repeat!(0u32, p as usize, (p as usize) as u64);
    if p > 1 {
        t[1] = 1;
    }
    for i in 2..p {
        let r = u64::from(t[(p % i) as usize]);
        t[i as usize] = ((q - u64::from(p / i) * r % q) % q) as u32;
    }
    t
}

impl Field for Zp {
    type E = u32;
    const IS_Z2: bool = false;
    #[inline(always)]
    fn modulus(&self) -> u32 {
        self.p
    }
    #[inline(always)]
    fn zero(&self) -> u32 {
        0
    }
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
        (u64::from(a) * u64::from(b) % u64::from(self.p)) as u32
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
        match self.inverse.get(a as usize) {
            Some(&i) => i,
            None => pow_mod(a, self.p - 2, self.p),
        }
    }
    #[inline(always)]
    fn is_zero(&self, a: u32) -> bool {
        a == 0
    }
    #[inline(always)]
    fn signed(&self, a: u32) -> i32 {
        // p <= 2^31 - 1, so both branches fit an i32.
        if a > self.p / 2 {
            a as i32 - self.p as i32
        } else {
            a as i32
        }
    }
}

/// Trial division up to `sqrt(p)` (at most 46,340 divisions up to
/// `MAX_MODULUS`; `d * d` in `u64`).
pub(crate) fn is_prime(p: u32) -> bool {
    if p < 2 {
        return false;
    }
    let mut d = 2u32;
    while u64::from(d) * u64::from(d) <= u64::from(p) {
        if p % d == 0 {
            return false;
        }
        d += 1;
    }
    true
}

/// Largest coefficient modulus: `2^31 - 1`, a prime, the largest `i32` the
/// module's coefficient argument carries; see `Zp` for why every operation is exact up
/// to it.
pub const MAX_MODULUS: u32 = 2_147_483_647;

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

    /// The field axioms the reductions use, on every element for small `p`
    /// and on the extremes for large `p`.
    fn check(p: u32, elements: &[u32]) {
        let f = Zp::new(p);
        for &a in elements {
            if a != 0 {
                assert_eq!(f.mul(a, f.inv(a)), 1, "p={p} a={a}");
            }
            assert_eq!(f.add(a, f.neg(a)), 0, "p={p} a={a}");
            let s = f.signed(a);
            assert!(
                2 * i64::from(s) > -i64::from(p) && 2 * i64::from(s) <= i64::from(p),
                "p={p} a={a}"
            );
            assert_eq!(
                (i64::from(s) + i64::from(p)) as u64 % u64::from(p),
                u64::from(a)
            );
            for &b in elements {
                let want = (u128::from(a) * u128::from(b) % u128::from(p)) as u32;
                assert_eq!(f.mul(a, b), want, "p={p} a={a} b={b}");
                let want = ((u64::from(a) + u64::from(b)) % u64::from(p)) as u32;
                assert_eq!(f.add(a, b), want, "p={p} a={a} b={b}");
            }
        }
        assert_eq!(f.add(f.sign(true), f.one()), 0);
        assert_eq!(f.signed(f.sign(true)), -1);
        assert_eq!(f.signed(f.one()), 1);
    }

    #[test]
    fn small_fields_on_every_element() {
        for p in [3u32, 5, 7, 11, 13, 251, 257] {
            check(p, &(0..p).collect::<Vec<_>>());
        }
        let f = Zp::new(46337);
        for a in 1..46337 {
            assert_eq!(f.mul(a, f.inv(a)), 1, "a={a}");
        }
    }

    #[test]
    fn the_largest_field_and_the_table_limit() {
        // 65521 is the largest prime with a table, 65537 the smallest without
        // one, 2147483647 = 2^31 - 1 the largest field (a Mersenne prime).
        for p in [65521u32, 65537, 1_000_000_007, MAX_MODULUS] {
            let mut e = vec![0, 1, 2, 3, p / 2, p / 2 + 1, p - 3, p - 2, p - 1];
            let mut x = 0x2545_F491u64;
            for _ in 0..40 {
                // Wrapping, as release builds (the CI test profile) compute it.
                x = x.wrapping_mul(6_364_136_223_846_793_005) % (1 << 61) + 1;
                e.push((x % u64::from(p)) as u32);
            }
            check(p, &e);
        }
        assert!(Zp::new(65537).inverse.is_empty());
        assert_eq!(Zp::new(65521).inverse.len(), 65521);
    }

    #[test]
    fn the_table_is_fermats() {
        // The recurrence gives Fermat's inverse for every element, up to the
        // last prime with a table; past it there is no table and inv() is
        // Fermat's.
        for p in [3u32, 5, 7, 11, 13, 251, 257, 46337, 65521] {
            let f = Zp::new(p);
            assert_eq!(f.inverse.len(), p as usize, "p={p}");
            assert_eq!(f.inverse[0], 0);
            for a in 1..p {
                assert_eq!(f.inverse[a as usize], pow_mod(a, p - 2, p), "p={p} a={a}");
            }
        }
        for p in [65537u32, MAX_MODULUS] {
            let f = Zp::new(p);
            assert!(f.inverse.is_empty(), "p={p}");
            for a in [1, 2, 3, p / 2, p - 2, p - 1] {
                assert_eq!(f.inv(a), pow_mod(a, p - 2, p), "p={p} a={a}");
            }
        }
    }

    #[test]
    fn modulus_check() {
        assert!(check_modulus(2).is_ok());
        assert!(check_modulus(251).is_ok());
        assert!(check_modulus(257).is_ok());
        assert!(check_modulus(46337).is_ok());
        assert!(check_modulus(46349).is_ok()); // above GUDHI's 32-bit limit
        assert!(check_modulus(MAX_MODULUS).is_ok());
        assert!(check_modulus(0).is_err());
        assert!(check_modulus(1).is_err());
        assert!(check_modulus(4).is_err());
        assert!(check_modulus(46341).is_err()); // 211^2
        assert!(check_modulus(MAX_MODULUS - 2).is_err()); // 2147483645 = 5 * 429496729
        assert!(check_modulus(2_147_483_659).is_err()); // prime, past the limit
        assert!(check_modulus(u32::MAX).is_err());
        assert_eq!(
            check_modulus(2_147_483_659).unwrap_err().to_string(),
            "invalid input: modulus must be a prime in [2, 2147483647], got 2147483659"
        );
    }
}

#[test]
fn binary_storage_contracts() {
    assert_eq!(inverse_table(1), [0]);
    assert_eq!(inverse_table(2), [0, 1]);
    assert_eq!(Z2.modulus(), 2);
    // The binary sparse representation has no coefficient storage.
    Z2.zero();
    Z2.one();
    Z2.sign(true);
    assert_eq!(Z2.signed(()), 1);
    let called = std::panic::catch_unwind(|| Z2.is_zero(()));
    if cfg!(debug_assertions) {
        assert!(called.is_err());
    } else {
        assert!(!called.unwrap());
    }
}
