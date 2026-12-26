//! Two doubles at a time, in plain arrays and scalar operations that the
//! compiler turns into one 128-bit register and one instruction each (NEON,
//! SSE2, WebAssembly's simd128). They are the same IEEE operations in the
//! same order as one at a time, so they give the same bits.

use std::ops::{Add, Div, Mul, Neg, Sub};

/// What a kernel needs of a number, one double or two lanes of them: the
/// same source gives the same bits in both.
pub(crate) trait Real:
    Copy + Add<Output = Self> + Sub<Output = Self> + Mul<Output = Self> + Div<Output = Self>
{
    /// Every lane `x`.
    fn all(x: f64) -> Self;
    /// `|x|` per lane.
    fn abs(self) -> Self;
    /// `if a > b { a } else { b }` per lane (`b` where either is NaN).
    fn max(self, o: Self) -> Self;
}

impl Real for f64 {
    #[inline(always)]
    fn all(x: f64) -> f64 {
        x
    }
    #[inline(always)]
    fn abs(self) -> f64 {
        f64::abs(self)
    }
    #[inline(always)]
    fn max(self, o: f64) -> f64 {
        if self > o {
            self
        } else {
            o
        }
    }
}

/// Two lanes of doubles.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct F64x2(pub [f64; 2]);

impl Add for F64x2 {
    type Output = Self;
    #[inline(always)]
    fn add(self, o: Self) -> Self {
        Self([self.0[0] + o.0[0], self.0[1] + o.0[1]])
    }
}

impl Sub for F64x2 {
    type Output = Self;
    #[inline(always)]
    fn sub(self, o: Self) -> Self {
        Self([self.0[0] - o.0[0], self.0[1] - o.0[1]])
    }
}

impl Mul for F64x2 {
    type Output = Self;
    #[inline(always)]
    fn mul(self, o: Self) -> Self {
        Self([self.0[0] * o.0[0], self.0[1] * o.0[1]])
    }
}

impl Div for F64x2 {
    type Output = Self;
    #[inline(always)]
    fn div(self, o: Self) -> Self {
        Self([self.0[0] / o.0[0], self.0[1] / o.0[1]])
    }
}

impl Neg for F64x2 {
    type Output = Self;
    #[inline(always)]
    fn neg(self) -> Self {
        Self([-self.0[0], -self.0[1]])
    }
}

impl Real for F64x2 {
    #[inline(always)]
    fn all(x: f64) -> Self {
        Self([x, x])
    }
    #[inline(always)]
    fn abs(self) -> Self {
        Self([self.0[0].abs(), self.0[1].abs()])
    }
    #[inline(always)]
    fn max(self, o: Self) -> Self {
        Self([Real::max(self.0[0], o.0[0]), Real::max(self.0[1], o.0[1])])
    }
}

impl F64x2 {
    /// The result of `f` per lane.
    #[inline(always)]
    pub fn map(self, f: impl Fn(f64) -> f64) -> Self {
        Self([f(self.0[0]), f(self.0[1])])
    }
}

#[test]
fn lanes_are_the_scalar_operations() {
    let x = [1.5, -0.1, f64::NAN, 1e300, -0.0];
    for a in x {
        for b in x {
            let (p, q) = (F64x2([a, b]), F64x2([b, a]));
            let same = |r: F64x2, u: f64, v: f64| {
                assert_eq!(r.0.map(f64::to_bits), [u.to_bits(), v.to_bits()]);
            };
            same(p + q, a + b, b + a);
            same(p - q, a - b, b - a);
            same(p * q, a * b, b * a);
            same(-p, -a, -b);
            same(p.abs(), a.abs(), b.abs());
            same(
                p.max(q),
                if a > b { a } else { b },
                if b > a { b } else { a },
            );
            same(p.map(f64::sqrt), a.sqrt(), b.sqrt());
            same(p / q, a / b, b / a);
            same(F64x2::all(a), a, a);
        }
    }
}
