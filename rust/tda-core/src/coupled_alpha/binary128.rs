//! IEEE 754 binary128 ("quadruple precision") in software, for the coupled
//! alpha complex, whose C++ original computed in `long double`: binary128
//! under Emscripten, emulated there by the compiler's soft-float routines.
//! Stable Rust has no `f128` (it is unstable in 1.98.1, error E0658), so this
//! module provides the operations the coupled alpha builder uses on a `u128`
//! bit pattern.
//!
//! Every operation is correctly rounded with round-to-nearest-even, the only
//! rounding mode WebAssembly has, so its result is the one IEEE 754 defines
//! and equals, bit for bit, what the module computed before the port. There
//! `+ - * /` were `__addtf3`, `__subtf3`, `__multf3` and `__divtf3` from
//! Rust's `compiler_builtins` (scripts/build_ph.sh links the Rust static
//! library ahead of Emscripten's compiler-rt, so these symbols resolved to
//! it), the conversion from `f64` is exact and the one to `f64` correctly
//! rounded, and square root was musl's correctly rounded `sqrtl`.
//! Results that are NaN follow the same conventions: an invalid operation
//! returns the positive quiet NaN `0x7fff8000…0`; a NaN operand comes back
//! with its quiet bit set, and from `+`, `−` and square root also with its
//! sign cleared (`compiler_builtins` clears it; compiler-rt keeps it). No NaN
//! reaches the builder's output either way. Floating-point exception flags
//! are not kept.
//!
//! [`F128::hypot`] is a transcription of musl's `hypotl` for a 113-bit
//! significand (`src/math/hypotl.c`, MIT, see THIRD_PARTY_LICENSES.md), the
//! `std::hypot(long double, long double)` that Emscripten links. It is not
//! correctly rounded, so it follows musl's operation order exactly.
//!
//! Addition and multiplication follow the structure of compiler-rt's
//! `fp_add_impl.inc` and `fp_mul_impl.inc` (Apache-2.0 WITH LLVM-exception,
//! see THIRD_PARTY_LICENSES.md): alignment with a sticky bit, a 113 × 128-bit
//! product, one rounding. Division (long division with 15-bit digits estimated
//! by a 64-bit division) and square root (digit by digit) are written here.
//! `tests/coupled_alpha.rs` and the differential driver
//! (`examples/coupled_alpha_differential.rs`, with the Emscripten oracles in
//! `archive/cpp:test/native/coupled_alpha_oracle/`) compared them with the
//! module, bit for bit, on 22,000,000 operands; main keeps a sample of 6,720
//! (`tests/fixtures/coupled_alpha/binary128_ops.txt`).

use core::cmp::Ordering;

const SIG_BITS: u32 = 112;
const BIAS: i32 = 16383;
const MAX_EXP: i32 = 0x7fff;
const IMPLICIT: u128 = 1 << SIG_BITS;
const SIG_MASK: u128 = IMPLICIT - 1;
const SIGN: u128 = 1 << 127;
const ABS: u128 = !SIGN;
const INF: u128 = (MAX_EXP as u128) << SIG_BITS;
const QUIET: u128 = 1 << (SIG_BITS - 1);
const QNAN: u128 = INF | QUIET;

/// A binary128 value, stored as its bit pattern.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct F128(u128);

impl F128 {
    /// +0.
    pub const ZERO: F128 = F128(0);
    /// 1.
    pub const ONE: F128 = F128((BIAS as u128) << SIG_BITS);
    /// 2.
    pub const TWO: F128 = F128(((BIAS + 1) as u128) << SIG_BITS);
    /// +∞.
    pub const INFINITY: F128 = F128(INF);

    /// The value with this bit pattern.
    pub const fn from_bits(bits: u128) -> F128 {
        F128(bits)
    }

    /// The bit pattern.
    pub const fn to_bits(self) -> u128 {
        self.0
    }

    /// Whether the value is neither infinite nor NaN.
    #[inline]
    pub fn is_finite(self) -> bool {
        self.0 & ABS < INF
    }

    /// The absolute value (`fabsl`: clears the sign bit, NaN included).
    #[inline]
    pub fn abs(self) -> F128 {
        F128(self.0 & ABS)
    }

    /// The exact binary128 value of a double (`__extenddftf2`).
    pub fn from_f64(d: f64) -> F128 {
        let bits = d.to_bits();
        let sign = ((bits >> 63) as u128) << 127;
        let exp = ((bits >> 52) & 0x7ff) as i32;
        let frac = bits & ((1u64 << 52) - 1);
        if exp == 0x7ff {
            // Infinity, or NaN with its payload (and quiet bit) kept.
            return F128(sign | INF | ((frac as u128) << (SIG_BITS - 52)));
        }
        if exp == 0 {
            if frac == 0 {
                return F128(sign);
            }
            // Subnormal double: normalize. Its top set bit is bit `top`.
            let top = 63 - frac.leading_zeros() as i32;
            let e = top - 1074 + BIAS;
            let sig = ((frac as u128) << (SIG_BITS as i32 - top)) & SIG_MASK;
            return F128(sign | ((e as u128) << SIG_BITS) | sig);
        }
        let e = exp - 1023 + BIAS;
        F128(sign | ((e as u128) << SIG_BITS) | ((frac as u128) << (SIG_BITS - 52)))
    }

    /// The double nearest to this value, ties to even (`__trunctfdf2`).
    pub fn to_f64(self) -> f64 {
        const SHIFT: u32 = SIG_BITS - 52; // 60
        const ROUND_MASK: u128 = (1 << SHIFT) - 1;
        const HALF: u128 = 1 << (SHIFT - 1);
        // Smallest normal double and double +∞, as binary128 bit patterns.
        const UNDERFLOW: u128 = ((BIAS - 1022) as u128) << SIG_BITS;
        const OVERFLOW: u128 = ((BIAS + 1024) as u128) << SIG_BITS;
        let a = self.0;
        let a_abs = a & ABS;
        let sign = ((a >> 127) as u64) << 63;
        let abs_result: u64;
        if a_abs.wrapping_sub(UNDERFLOW) < a_abs.wrapping_sub(OVERFLOW) {
            // A normal double: rebias and round.
            let mut r = (a_abs >> SHIFT) as u64;
            r = r.wrapping_sub(((BIAS - 1023) as u64) << 52);
            let round = a_abs & ROUND_MASK;
            if round > HALF {
                r += 1;
            } else if round == HALF {
                r += r & 1;
            }
            abs_result = r;
        } else if a_abs > INF {
            // NaN: quiet, with the top of the payload.
            let payload = ((a_abs & (QUIET - 1)) >> SHIFT) as u64;
            abs_result = (0x7ffu64 << 52) | (1u64 << 51) | payload;
        } else if a_abs >= OVERFLOW {
            abs_result = 0x7ffu64 << 52;
        } else {
            // A subnormal double or zero.
            let a_exp = (a_abs >> SIG_BITS) as i32;
            let shift = (BIAS - 1023) - a_exp + 1;
            let sig = (a_abs & SIG_MASK) | IMPLICIT;
            if shift > SIG_BITS as i32 {
                abs_result = 0;
            } else {
                let shift = shift as u32;
                let sticky = (sig << (128 - shift) != 0) as u128;
                let denormal = (sig >> shift) | sticky;
                let mut r = (denormal >> SHIFT) as u64;
                let round = denormal & ROUND_MASK;
                if round > HALF {
                    r += 1;
                } else if round == HALF {
                    r += r & 1;
                }
                abs_result = r;
            }
        }
        f64::from_bits(abs_result | sign)
    }

    /// The IEEE comparison: `None` when either operand is NaN; −0 equals +0.
    #[inline]
    pub fn compare(self, other: F128) -> Option<Ordering> {
        let a_abs = self.0 & ABS;
        let b_abs = other.0 & ABS;
        if a_abs > INF || b_abs > INF {
            return None;
        }
        if a_abs | b_abs == 0 {
            return Some(Ordering::Equal);
        }
        let a = self.0 as i128;
        let b = other.0 as i128;
        if a & b >= 0 {
            // At least one is non-negative: two's-complement order is the order.
            Some(a.cmp(&b))
        } else {
            // Both negative: the larger magnitude is the smaller number.
            Some(b.cmp(&a))
        }
    }

    /// `self < other` (false with a NaN).
    #[inline]
    pub fn lt(self, other: F128) -> bool {
        self.compare(other) == Some(Ordering::Less)
    }

    /// `self > other` (false with a NaN).
    #[inline]
    pub fn gt(self, other: F128) -> bool {
        self.compare(other) == Some(Ordering::Greater)
    }

    /// `self >= other` (false with a NaN).
    #[inline]
    pub fn ge(self, other: F128) -> bool {
        matches!(
            self.compare(other),
            Some(Ordering::Greater | Ordering::Equal)
        )
    }

    /// The IEEE `self == other` (false with a NaN; −0 equals +0). `==` on
    /// [`F128`] itself compares bit patterns.
    #[inline]
    pub fn equals(self, other: F128) -> bool {
        self.compare(other) == Some(Ordering::Equal)
    }

    /// `self + other`, correctly rounded.
    fn sum(self, other: F128) -> F128 {
        let mut a = self.0;
        let mut b = other.0;
        let a_abs = a & ABS;
        let b_abs = b & ABS;
        if a_abs.wrapping_sub(1) >= INF - 1 || b_abs.wrapping_sub(1) >= INF - 1 {
            // Zero, infinity or NaN in at least one operand. A NaN comes back
            // quiet and positive, as compiler_builtins' `__addtf3` returns it
            // (see the module notes).
            if a_abs > INF {
                return F128(a_abs | QUIET);
            }
            if b_abs > INF {
                return F128(b_abs | QUIET);
            }
            if a_abs == INF {
                // ∞ − ∞ is invalid.
                return if a ^ b == SIGN { F128(QNAN) } else { F128(a) };
            }
            if b_abs == INF {
                return F128(b);
            }
            if a_abs == 0 {
                // +0 + −0 = +0; −0 + −0 = −0.
                return if b_abs == 0 { F128(a & b) } else { F128(b) };
            }
            if b_abs == 0 {
                return F128(a);
            }
        }
        if b_abs > a_abs {
            core::mem::swap(&mut a, &mut b);
        }
        let mut a_exp = ((a >> SIG_BITS) & MAX_EXP as u128) as i32;
        let mut b_exp = ((b >> SIG_BITS) & MAX_EXP as u128) as i32;
        let mut a_sig = a & SIG_MASK;
        let mut b_sig = b & SIG_MASK;
        if a_exp == 0 {
            a_exp = normalize(&mut a_sig);
        }
        if b_exp == 0 {
            b_exp = normalize(&mut b_sig);
        }
        let sign = a & SIGN;
        let subtract = (a ^ b) & SIGN != 0;
        // Three extra low bits: guard, round and sticky.
        a_sig = (a_sig | IMPLICIT) << 3;
        b_sig = (b_sig | IMPLICIT) << 3;
        let align = (a_exp - b_exp) as u32;
        if align != 0 {
            if align < 128 {
                let sticky = (b_sig << (128 - align) != 0) as u128;
                b_sig = (b_sig >> align) | sticky;
            } else {
                b_sig = 1;
            }
        }
        if subtract {
            a_sig -= b_sig;
            if a_sig == 0 {
                // x − x is +0 when rounding to nearest.
                return F128(0);
            }
            if a_sig < IMPLICIT << 3 {
                let shift = a_sig.leading_zeros() - (IMPLICIT << 3).leading_zeros();
                a_sig <<= shift;
                a_exp -= shift as i32;
            }
        } else {
            a_sig += b_sig;
            if a_sig & (IMPLICIT << 4) != 0 {
                let sticky = a_sig & 1;
                a_sig = (a_sig >> 1) | sticky;
                a_exp += 1;
            }
        }
        if a_exp >= MAX_EXP {
            return F128(INF | sign);
        }
        if a_exp <= 0 {
            // A subnormal result (exact: the sum of two binary128 numbers is
            // a multiple of the smallest subnormal), so the shift is < 128.
            let shift = (1 - a_exp) as u32;
            a_sig = shift_right_sticky(a_sig, shift);
            a_exp = 0;
        }
        round_pack(sign, a_exp, a_sig)
    }

    /// `self × other`, correctly rounded.
    fn product(self, other: F128) -> F128 {
        let a = self.0;
        let b = other.0;
        let mut a_exp = ((a >> SIG_BITS) & MAX_EXP as u128) as i32;
        let mut b_exp = ((b >> SIG_BITS) & MAX_EXP as u128) as i32;
        let sign = (a ^ b) & SIGN;
        let mut a_sig = a & SIG_MASK;
        let mut b_sig = b & SIG_MASK;
        let mut scale = 0;
        if (a_exp - 1) as u32 >= (MAX_EXP - 1) as u32 || (b_exp - 1) as u32 >= (MAX_EXP - 1) as u32
        {
            let a_abs = a & ABS;
            let b_abs = b & ABS;
            if a_abs > INF {
                return F128(a | QUIET);
            }
            if b_abs > INF {
                return F128(b | QUIET);
            }
            if a_abs == INF {
                return if b_abs != 0 {
                    F128(INF | sign)
                } else {
                    F128(QNAN)
                };
            }
            if b_abs == INF {
                return if a_abs != 0 {
                    F128(INF | sign)
                } else {
                    F128(QNAN)
                };
            }
            if a_abs == 0 || b_abs == 0 {
                return F128(sign);
            }
            if a_exp == 0 {
                scale += normalize(&mut a_sig);
                a_exp = 0;
            }
            if b_exp == 0 {
                scale += normalize(&mut b_sig);
                b_exp = 0;
            }
        }
        a_sig |= IMPLICIT;
        b_sig |= IMPLICIT;
        // 113 × 128 bits: the product is in [2^239, 2^241).
        let (mut hi, mut lo) = wide_mul(a_sig, b_sig << 15);
        let mut e = a_exp + b_exp - BIAS + scale;
        if hi & IMPLICIT != 0 {
            e += 1;
        } else {
            hi = (hi << 1) | (lo >> 127);
            lo <<= 1;
        }
        if e >= MAX_EXP {
            return F128(INF | sign);
        }
        if e <= 0 {
            let shift = (1 - e) as u32;
            if shift >= 128 {
                // Below half the smallest subnormal.
                return F128(sign);
            }
            // 1 <= shift < 128: shift the 256-bit (hi, lo) right, sticky in lo.
            let sticky = (lo << (128 - shift) != 0) as u128;
            lo = (hi << (128 - shift)) | (lo >> shift) | sticky;
            hi >>= shift;
        } else {
            hi = (hi & SIG_MASK) | ((e as u128) << SIG_BITS);
        }
        hi |= sign;
        if lo > SIGN {
            hi += 1;
        } else if lo == SIGN {
            hi += hi & 1;
        }
        F128(hi)
    }

    /// `self ÷ other`, correctly rounded.
    fn quotient(self, other: F128) -> F128 {
        let a = self.0;
        let b = other.0;
        let mut a_exp = ((a >> SIG_BITS) & MAX_EXP as u128) as i32;
        let mut b_exp = ((b >> SIG_BITS) & MAX_EXP as u128) as i32;
        let sign = (a ^ b) & SIGN;
        let mut a_sig = a & SIG_MASK;
        let mut b_sig = b & SIG_MASK;
        let mut scale = 0;
        if (a_exp - 1) as u32 >= (MAX_EXP - 1) as u32 || (b_exp - 1) as u32 >= (MAX_EXP - 1) as u32
        {
            let a_abs = a & ABS;
            let b_abs = b & ABS;
            if a_abs > INF {
                return F128(a | QUIET);
            }
            if b_abs > INF {
                return F128(b | QUIET);
            }
            if a_abs == INF {
                return if b_abs == INF {
                    F128(QNAN)
                } else {
                    F128(a_abs | sign)
                };
            }
            if b_abs == INF {
                return F128(sign);
            }
            if a_abs == 0 {
                return if b_abs == 0 { F128(QNAN) } else { F128(sign) };
            }
            if b_abs == 0 {
                return F128(INF | sign);
            }
            if a_exp == 0 {
                scale += normalize(&mut a_sig);
                a_exp = 0;
            }
            if b_exp == 0 {
                scale -= normalize(&mut b_sig);
                b_exp = 0;
            }
        }
        a_sig |= IMPLICIT;
        b_sig |= IMPLICIT;
        let mut e = a_exp - b_exp + scale + BIAS;
        if a_sig < b_sig {
            a_sig <<= 1;
            e -= 1;
        }
        // Now 1 <= a_sig / b_sig < 2: 115 quotient bits (113 + 2), then a
        // sticky bit for the remainder.
        let q = div_bits(a_sig, b_sig);
        let mut m = q.0 << 1 | (q.1 as u128);
        if e >= MAX_EXP {
            return F128(INF | sign);
        }
        if e <= 0 {
            let shift = (1 - e) as u32;
            m = if shift >= 128 {
                (m != 0) as u128
            } else {
                shift_right_sticky(m, shift)
            };
            e = 0;
        }
        round_pack(sign, e, m)
    }

    /// The square root, correctly rounded (`sqrtl`).
    pub fn sqrt(self) -> F128 {
        let a = self.0;
        let a_abs = a & ABS;
        if a_abs == 0 {
            return self; // ±0
        }
        if a_abs > INF {
            // musl returns (x − x) / (x − x): positive, as `add` makes it.
            return F128(a_abs | QUIET);
        }
        if a & SIGN != 0 {
            return F128(QNAN);
        }
        if a_abs == INF {
            return self;
        }
        let mut e = (a_abs >> SIG_BITS) as i32;
        let mut sig = a_abs & SIG_MASK;
        if e == 0 {
            e = normalize(&mut sig);
        }
        sig |= IMPLICIT;
        // value = sig · 2^(k − 112) with k = e − bias. Make the exponent even:
        // m · 2^(2h − 112) with m in [2^112, 2^114), and the root is
        // sqrt(m · 2^−112) · 2^h with sqrt(…) in [1, 2).
        let k = e - BIAS;
        let m = if k & 1 != 0 { sig << 1 } else { sig };
        let h = k >> 1;
        // s = floor(sqrt(m · 2^116)): 115 bits (113 + 2), sticky = remainder ≠ 0.
        let (s, inexact) = sqrt_bits(m);
        let r = s << 1 | (inexact as u128);
        round_pack(0, h + BIAS, r)
    }

    /// `hypotl` as musl computes it for a 113-bit significand
    /// (`src/math/hypotl.c`), operation for operation.
    pub fn hypot(self, other: F128) -> F128 {
        let ux = self.abs();
        let uy = other.abs();
        let exp_x = (ux.0 >> SIG_BITS) as i32;
        let exp_y = (uy.0 >> SIG_BITS) as i32;
        let (mut x, mut y, ex, ey) = if exp_x < exp_y {
            (uy, ux, exp_y, exp_x)
        } else {
            (ux, uy, exp_x, exp_y)
        };
        if ex == MAX_EXP && y.0 == INF {
            return y;
        }
        if ex == MAX_EXP || y.equals(F128::ZERO) {
            return x;
        }
        if ex - ey > 113 {
            return x + y;
        }
        let mut z = F128::ONE;
        // 2^10000 and 2^−10000.
        const P10000: F128 = F128(((BIAS + 10000) as u128) << SIG_BITS);
        const M10000: F128 = F128(((BIAS - 10000) as u128) << SIG_BITS);
        if ex > 0x3fff + 8000 {
            z = P10000;
            x = x * M10000;
            y = y * M10000;
        } else if ey < 0x3fff - 8000 {
            z = M10000;
            x = x * P10000;
            y = y * P10000;
        }
        let (hx, lx) = hypot_sq(x);
        let (hy, ly) = hypot_sq(y);
        z * (ly + lx + hy + hx).sqrt()
    }
}

impl core::ops::Neg for F128 {
    type Output = F128;
    /// Flips the sign bit, NaN included.
    #[inline]
    fn neg(self) -> F128 {
        F128(self.0 ^ SIGN)
    }
}

impl core::ops::Add for F128 {
    type Output = F128;
    #[inline]
    fn add(self, other: F128) -> F128 {
        self.sum(other)
    }
}

impl core::ops::Sub for F128 {
    type Output = F128;
    /// `self + (−other)`, as compiler-rt and compiler_builtins define it.
    #[inline]
    fn sub(self, other: F128) -> F128 {
        self.sum(-other)
    }
}

impl core::ops::Mul for F128 {
    type Output = F128;
    #[inline]
    fn mul(self, other: F128) -> F128 {
        self.product(other)
    }
}

impl core::ops::Div for F128 {
    type Output = F128;
    #[inline]
    fn div(self, other: F128) -> F128 {
        self.quotient(other)
    }
}

/// musl's `SPLIT` for a 113-bit significand, `0x1p57L + 1`.
const SPLIT: F128 = F128((((BIAS + 57) as u128) << SIG_BITS) | (1u128 << (SIG_BITS - 57)));

/// musl's `sq`: x² as hi + lo, with Dekker's split at 2^57 + 1.
#[inline]
fn hypot_sq(x: F128) -> (F128, F128) {
    let xc = x * SPLIT;
    let xh = x - xc + xc;
    let xl = x - xh;
    let hi = x * x;
    let lo = xh * xh - hi + F128::TWO * xh * xl + xl * xl;
    (hi, lo)
}

/// Shifts a subnormal significand up to the implicit bit; returns the exponent
/// (1 − shift) that keeps the value.
#[inline]
fn normalize(sig: &mut u128) -> i32 {
    let shift = sig.leading_zeros() - IMPLICIT.leading_zeros();
    *sig <<= shift;
    1 - shift as i32
}

/// `x >> shift` with the bits shifted out OR-ed into bit 0 (0 < shift < 128).
#[inline]
fn shift_right_sticky(x: u128, shift: u32) -> u128 {
    let sticky = (x << (128 - shift) != 0) as u128;
    (x >> shift) | sticky
}

/// Packs a significand with three extra low bits (guard, round, sticky) and a
/// biased exponent (0 for a subnormal), rounding to nearest, ties to even. A
/// carry out of the significand moves into the exponent, up to +∞.
#[inline]
fn round_pack(sign: u128, e: i32, m: u128) -> F128 {
    let rgs = (m & 7) as u32;
    let mut r = ((m >> 3) & SIG_MASK) | ((e as u128) << SIG_BITS) | sign;
    if rgs > 4 {
        r += 1;
    } else if rgs == 4 {
        r += r & 1;
    }
    F128(r)
}

/// The 128-bit product of two 64-bit integers. WebAssembly has no 64 × 64 →
/// 128-bit multiply, and the `u128` product would call `__multi3`; four
/// 32-bit products inline ([`mul_64x64_halves`]) are faster there. Elsewhere
/// the native product.
#[inline]
fn mul_64x64(a: u64, b: u64) -> u128 {
    #[cfg(target_arch = "wasm32")]
    {
        mul_64x64_halves(a, b)
    }
    #[cfg(not(target_arch = "wasm32"))]
    {
        u128::from(a) * u128::from(b)
    }
}

/// The 128-bit product of two 64-bit integers from four 32-bit products
/// (tested natively against the `u128` product).
#[inline]
#[cfg_attr(not(any(target_arch = "wasm32", test)), allow(dead_code))]
fn mul_64x64_halves(a: u64, b: u64) -> u128 {
    const LO: u64 = 0xffff_ffff;
    let (a0, a1) = (a & LO, a >> 32);
    let (b0, b1) = (b & LO, b >> 32);
    let p00 = a0 * b0;
    let p01 = a0 * b1;
    let p10 = a1 * b0;
    let p11 = a1 * b1;
    let mid = (p00 >> 32) + (p01 & LO) + (p10 & LO);
    let lo = (p00 & LO) | (mid << 32);
    let hi = p11 + (p01 >> 32) + (p10 >> 32) + (mid >> 32);
    (u128::from(hi) << 64) | u128::from(lo)
}

/// The 256-bit product of two 128-bit integers as (high, low).
#[inline]
fn wide_mul(a: u128, b: u128) -> (u128, u128) {
    let (a0, a1) = (a as u64, (a >> 64) as u64);
    let (b0, b1) = (b as u64, (b >> 64) as u64);
    let p00 = mul_64x64(a0, b0);
    let p01 = mul_64x64(a0, b1);
    let p10 = mul_64x64(a1, b0);
    let p11 = mul_64x64(a1, b1);
    let mid = (p00 >> 64) + (p01 as u64 as u128) + (p10 as u64 as u128);
    let lo = (p00 as u64 as u128) | (mid << 64);
    let hi = p11 + (p01 >> 64) + (p10 >> 64) + (mid >> 64);
    (hi, lo)
}

/// floor(a · 2^114 / b) and whether the division is inexact, for
/// b <= a < 2b, b in [2^112, 2^113): 115 quotient bits.
///
/// Long division, 15 bits at a time after the leading 1: each digit is
/// estimated from the top 64 bits of the partial remainder by a 64-bit
/// division by (the top 49 bits of b) + 1, which never overestimates and
/// falls short by at most 2, then corrected exactly.
#[inline]
fn div_bits(a: u128, b: u128) -> (u128, bool) {
    let (b_lo, b_hi) = (b as u64, (b >> 64) as u64);
    let divisor = b_hi + 1;
    let mut q: u128 = 1;
    let mut r = a - b; // < b < 2^113
    for k in [15, 15, 15, 15, 15, 15, 15, 9] {
        let t = r << k; // < 2^128
        let mut d = ((t >> 64) as u64) / divisor;
        // d · b, with d < 2^15 and b_hi < 2^49.
        let mut t = t - (mul_64x64(d, b_lo) + (u128::from(d * b_hi) << 64));
        while t >= b {
            t -= b;
            d += 1;
        }
        q = (q << k) | u128::from(d);
        r = t;
    }
    (q, r != 0)
}

/// floor(sqrt(m · 2^116)) and whether the root is inexact, for m in
/// [2^112, 2^114): 115 root bits, digit by digit.
#[inline]
fn sqrt_bits(m: u128) -> (u128, bool) {
    let mut s: u128 = 0;
    let mut r: u128 = 0;
    // m · 2^116 has its bits 2i + 1, 2i in m's bits 2i − 115, 2i − 116.
    for i in (0..115u32).rev() {
        let pair = if 2 * i >= 116 {
            (m >> (2 * i - 116)) & 3
        } else {
            0
        };
        r = (r << 2) | pair;
        let t = (s << 2) | 1;
        if r >= t {
            r -= t;
            s = (s << 1) | 1;
        } else {
            s <<= 1;
        }
    }
    (s, r != 0)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn q(x: f64) -> F128 {
        F128::from_f64(x)
    }

    #[test]
    fn small_exact_identities() {
        assert_eq!(q(1.5) + q(2.25), q(3.75));
        assert_eq!(q(1.5) - q(2.25), q(-0.75));
        assert_eq!(q(1.5) * q(-2.25), q(-3.375));
        assert_eq!(q(3.375) / q(1.5), q(2.25));
        assert_eq!(q(6.25).sqrt(), q(2.5));
        assert_eq!(q(3.0).hypot(q(4.0)), q(5.0));
        assert_eq!((q(1.0) - q(1.0)).to_bits(), 0);
        assert_eq!((q(-0.0) + q(-0.0)).to_bits(), SIGN);
    }

    #[test]
    fn conversions_round_trip_doubles() {
        for &x in &[
            0.0,
            -0.0,
            1.0,
            -3.5,
            f64::MAX,
            f64::MIN_POSITIVE,
            5e-324,
            1e-310,
            f64::INFINITY,
            0.1,
        ] {
            assert_eq!(q(x).to_f64().to_bits(), x.to_bits(), "{x}");
        }
        // 1/3 in binary128 rounds to the double nearest 1/3.
        assert_eq!((q(1.0) / q(3.0)).to_f64(), 1.0 / 3.0);
        assert!(q(f64::NAN).to_f64().is_nan());
    }

    #[test]
    fn halves_product_is_the_product() {
        let mut x: u64 = 0x9e37_79b9_7f4a_7c15;
        let mut next = || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        let edges = [
            0,
            1,
            0xffff_ffff,
            0x1_0000_0000,
            u64::MAX,
            u64::MAX - 1,
            1 << 63,
        ];
        for &a in &edges {
            for &b in &edges {
                assert_eq!(mul_64x64_halves(a, b), u128::from(a) * u128::from(b));
            }
        }
        for _ in 0..100_000 {
            let (a, b) = (next(), next() >> (next() % 64));
            assert_eq!(mul_64x64_halves(a, b), u128::from(a) * u128::from(b));
        }
    }

    #[test]
    fn split_is_the_modules() {
        // The bits the Emscripten build stores for musl's 0x1p57L + 1.
        assert_eq!(SPLIT.to_bits(), 0x4038_0000_0000_0000_0080_0000_0000_0000);
        assert_eq!(SPLIT, q(2f64.powi(57)) + F128::ONE);
    }

    #[test]
    fn special_values() {
        assert_eq!((F128::INFINITY - F128::INFINITY).to_bits(), QNAN);
        assert_eq!((F128::ZERO / F128::ZERO).to_bits(), QNAN);
        assert_eq!((F128::INFINITY * F128::ZERO).to_bits(), QNAN);
        assert_eq!(q(-1.0).sqrt().to_bits(), QNAN);
        assert_eq!(q(1.0) / F128::ZERO, F128::INFINITY);
        assert!(q(-0.0).equals(q(0.0)));
        assert!(!q(f64::NAN).equals(q(f64::NAN)));
        assert!(q(-2.0).lt(q(-1.0)) && q(-1.0).lt(q(0.0)) && q(0.0).lt(q(1.0)));
    }
}
