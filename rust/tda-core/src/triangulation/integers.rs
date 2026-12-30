//! Exact signs of the predicates' polynomials for any finite doubles.
//!
//! On a grid ([`super::grid`]) all numbers of a test have the same digits, which
//! is quick while the bits of all coordinates lie close together. Here every
//! number is an integer of its own length times its own power of 2^64: digits
//! that are 0 at either end are neither kept nor multiplied. So a test takes
//! the work that its numbers' bits ask for, whatever lies between the largest
//! coordinate and the smallest one. A double is read by its bits, without
//! arithmetic that could round it or lose it below the smallest double. All
//! numbers of a test lie in one buffer, its only allocation.

use super::grid::{self, Lifted};
use crate::geometry::power_sphere::WeightedPoint;

/// The digits of all numbers of a test, one number after the other.
struct Digits(Vec<u64>);

/// The number with the digits `from .. from + len`, the least first, in units
/// of 2^(64 `low`) and of its degree ([`Digits::of`]). Its first and its last
/// digit are not 0; the number 0 has none.
#[derive(Clone, Copy, Default)]
struct Number {
    from: usize,
    len: usize,
    low: usize,
    negative: bool,
}

impl Number {
    fn signum(self) -> i32 {
        if self.len == 0 {
            0
        } else {
            1 - 2 * i32::from(self.negative)
        }
    }

    /// `-self`.
    fn minus(mut self) -> Self {
        self.negative = !self.negative;
        self
    }
}

impl Digits {
    fn new() -> Self {
        // (Enough for a test whose differences have three digits.)
        Digits(memory_phase::capacity_vec!(1024, 1024))
    }

    /// The digits so far, and room for `len` more, which are 0.
    fn room(&mut self, len: usize) -> (&[u64], &mut [u64]) {
        let from = self.0.len();
        crate::grow::resize(&mut self.0, from + len, 0);
        let (digits, room) = self.0.split_at_mut(from);
        (digits, room)
    }

    /// The number in the last `len` digits.
    fn last(&mut self, len: usize, low: usize, negative: bool) -> Number {
        let from = self.0.len() - len;
        let digits = &self.0[from..];
        let len = digits.iter().rposition(|&d| d != 0).map_or(0, |i| i + 1);
        let zeros = digits[..len].iter().take_while(|&&d| d == 0).count();
        self.0.truncate(from + len);
        Number {
            from: from + zeros,
            len: len - zeros,
            low: low + zeros,
            negative,
        }
    }

    /// A finite double as a factor of `degree` coordinates, in units of
    /// 2^(-1074 `degree`): every double is an integer in the first one.
    fn of(&mut self, x: f64, degree: usize) -> Number {
        let exponent = (x.to_bits() >> 52 & 2047) as usize;
        debug_assert!(exponent < 2047, "a finite double");
        // (Below the normal doubles the exponent stays and the leading bit goes.)
        let mantissa = x.to_bits() & ((1 << 52) - 1) | u64::from(exponent != 0) << 52;
        let place = exponent.max(1) - 1 + 1074 * (degree - 1);
        let shift = place % 64;
        let digits = [mantissa << shift, mantissa >> 1 >> (63 - shift)];
        crate::grow::extend(&mut self.0, &digits);
        self.last(2, place / 64, x < 0.0)
    }

    fn sum(&mut self, a: Number, b: Number) -> Number {
        if a.len == 0 {
            return b;
        }
        if b.len == 0 {
            return a;
        }
        let low = a.low.min(b.low);
        // One more for a carry or the sign.
        let len = (a.low + a.len).max(b.low + b.len) + 1 - low;
        let (digits, sum) = self.room(len);
        sum[a.low - low..][..a.len].copy_from_slice(&digits[a.from..][..a.len]);
        // |a| + |b|, or |a| - |b| in two's complement.
        let flip = if a.negative == b.negative {
            0
        } else {
            u64::MAX
        };
        let mut carry = flip != 0;
        let mut digits = digits[b.from..][..b.len].iter();
        for s in &mut sum[b.low - low..] {
            let digit = digits.next().map_or(0, |&d| d) ^ flip;
            let (x, over) = s.overflowing_add(digit);
            let (x, again) = x.overflowing_add(u64::from(carry));
            (*s, carry) = (x, over | again);
        }
        let below = flip != 0 && sum[len - 1] != 0;
        if below {
            let mut carry = true;
            for s in sum {
                (*s, carry) = (!*s).overflowing_add(u64::from(carry));
            }
        }
        self.last(len, low, a.negative != below)
    }

    fn difference(&mut self, a: Number, b: Number) -> Number {
        self.sum(a, b.minus())
    }

    fn product(&mut self, a: Number, b: Number) -> Number {
        let len = a.len + b.len;
        let (digits, product) = self.room(len);
        let (x, y) = (&digits[a.from..][..a.len], &digits[b.from..][..b.len]);
        for (i, &x) in x.iter().enumerate() {
            let mut carry = 0;
            for (r, &y) in product[i..].iter_mut().zip(y) {
                (*r, carry) = grid::product(x, y, *r, carry);
            }
            product[i + y.len()] = carry;
        }
        self.last(len, a.low + b.low, a.negative != b.negative)
    }

    /// `a b - c d`.
    fn minor(&mut self, a: Number, b: Number, c: Number, d: Number) -> Number {
        let (ab, cd) = (self.product(a, b), self.product(c, d));
        self.difference(ab, cd)
    }

    fn dot(&mut self, a: &[Number; 3], b: &[Number; 3]) -> Number {
        let mut sum = Number::default();
        for (&a, &b) in a.iter().zip(b) {
            let ab = self.product(a, b);
            sum = self.sum(sum, ab);
        }
        sum
    }

    fn cross(&mut self, a: &[Number; 3], b: &[Number; 3]) -> [Number; 3] {
        [(1, 2), (2, 0), (0, 1)].map(|(i, j)| self.minor(a[i], b[j], a[j], b[i]))
    }

    /// The points after the first about it: up to three coordinates.
    fn rows<const N: usize>(&mut self, points: &[&[f64]]) -> [[Number; 3]; N] {
        let mut about = |p: &[f64], origin: [Number; 3]| {
            let mut row = origin;
            for (x, &p) in row.iter_mut().zip(p) {
                let p = self.of(p, 1);
                *x = self.difference(p, *x);
            }
            row
        };
        let origin = about(points[0], [Number::default(); 3]);
        std::array::from_fn(|k| points.get(k + 1).map_or(origin, |p| about(p, origin)))
    }

    /// `|a|^2 - (w - w0)`.
    fn height(&mut self, a: &[Number; 3], w: f64, w0: f64) -> Number {
        let (w, w0) = (self.of(w, 2), self.of(w0, 2));
        let (square, w) = (self.dot(a, a), self.difference(w, w0));
        self.difference(square, w)
    }
}

/// The signs of the lifted test in space or in a plane, from the coordinates
/// `p` in which the simplex is full and the points `q` (`[x, y, z, w]`).
pub(crate) fn lifted<const K: usize>(p: &[&[f64]], q: &[&[f64; 4]]) -> Lifted<K> {
    let mut d = [0; K];
    let (r, first) = lifted_signs(p, q, &mut d);
    Lifted::new(r, first, d)
}

/// The signs of `r`, of `-dr/dh_0` and of the cofactors of the heights.
fn lifted_signs(p: &[&[f64]], q: &[&[f64; 4]], signs: &mut [i32]) -> (i32, i32) {
    let mut n = Digits::new();
    let a: [_; 4] = n.rows(p);
    let b: [_; 4] = if signs.len() == 4 {
        a
    } else {
        let mut q = q.iter().map(|q| &q[..3]);
        let q: [&[f64]; 4] = std::array::from_fn(|_| q.next().unwrap_or(&[]));
        n.rows(&q)
    };
    // The minors of the last two coordinates.
    let (x, y) = (signs.len() - 3, signs.len() - 2);
    let mut minors = [[Number::default(); 4]; 4];
    for s in 1..signs.len() {
        for r in 0..s {
            minors[r][s] = n.minor(a[r][x], a[s][y], a[r][y], a[s][x]);
        }
    }
    let (mut r, mut first) = (Number::default(), Number::default());
    for (k, sign) in signs.iter_mut().enumerate() {
        // The determinant of the other rows.
        let [i, j, l] = [0, 1, 2].map(|i| i + usize::from(i >= k));
        let d = if x == 0 {
            minors[i][j]
        } else {
            let d = n.minor(a[i][0], minors[j][l], a[j][0], minors[i][l]);
            let last = n.product(a[l][0], minors[i][j]);
            n.sum(d, last)
        };
        *sign = d.signum();
        let height = n.height(&b[k], q[k + 1][3], q[0][3]);
        let term = n.product(d, height);
        let signed = |x: Number| if k % 2 == 0 { x.minus() } else { x };
        (r, first) = (n.sum(r, signed(term)), n.sum(first, signed(d)));
    }
    (r.signum(), first.signum())
}

/// The sign of the power distance of `q` to the smallest sphere orthogonal to
/// the points `facet`. `None` for more than three points and for dependent
/// ones.
pub(crate) fn power_side(facet: &[WeightedPoint], q: &WeightedPoint) -> Option<i32> {
    let mut n = Digits::new();
    // The rows of the facet, then that of `q`; with fewer points it repeats.
    let point = |k: usize| facet.get(k).unwrap_or(q);
    let v: [_; 3] = n.rows(&[0, 1, 2, 3].map(|k| &point(k).p[..]));
    let l = [0, 1, 2].map(|k| n.height(&v[k], point(k + 1).w, point(0).w));
    let (square, r) = match facet.len() {
        1 => return Some(l[0].signum()),
        2 => {
            // l_1 |v_0|^2 - l_0 (v_0 . v_1)
            let (square, along) = (n.dot(&v[0], &v[0]), n.dot(&v[0], &v[1]));
            (square, n.minor(l[1], square, l[0], along))
        }
        3 => {
            // |n|^2 l_2 - (l_0 v_1 - l_1 v_0) . (n x v_2), n = v_0 x v_1.
            let normal = n.cross(&v[0], &v[1]);
            let square = n.dot(&normal, &normal);
            let t = [0, 1, 2].map(|c| n.minor(l[0], v[1][c], l[1], v[0][c]));
            let turned = n.cross(&normal, &v[2]);
            let (a, b) = (n.product(square, l[2]), n.dot(&t, &turned));
            (square, n.difference(a, b))
        }
        _ => return None,
    };
    (square.signum() != 0).then_some(r.signum())
}

/// The same from the definition, in [`Int`]s on the finest grid of a test's
/// numbers.
#[cfg(test)]
pub(crate) mod reference {
    use super::Lifted;
    use crate::geometry::exact_int::{low_exponent, Int};

    /// [`super::lifted`].
    pub fn lifted<const K: usize>(p: &[&[f64]], q: &[&[f64; 4]]) -> Lifted<K> {
        // Every coordinate is a multiple of 2^e, every weight of 2^(2 e).
        let exponent = |(k, &x): (usize, &f64)| match k {
            3 => low_exponent(x).div_euclid(2),
            _ => low_exponent(x),
        };
        let e = q.iter().flat_map(|q| q.iter().enumerate().map(exponent));
        let e = e.min().expect("some points");
        let row = |p: &[f64], first: &[f64]| -> Vec<Int> {
            let difference = |(&x, &y)| Int::from_f64_at(x, e).sub(&Int::from_f64_at(y, e));
            p.iter().zip(first).map(difference).collect()
        };
        let rows: Vec<Vec<Int>> = p[1..].iter().map(|x| row(x, p[0])).collect();
        let (mut r, mut first, mut signs) = (Int::zero(), Int::zero(), [0; K]);
        for (k, sign) in signs.iter_mut().enumerate() {
            let others = rows.iter().enumerate().filter(|x| x.0 != k);
            let mut d = det(&others.map(|x| &x.1[..]).collect::<Vec<_>>());
            *sign = d.signum();
            let square = row(&q[k + 1][..3], &q[0][..3])
                .iter()
                .fold(Int::zero(), |sum, x| sum.add(&x.mul(x)));
            let [w, w0] = [q[k + 1], q[0]].map(|q| Int::from_f64_at(q[3], 2 * e));
            if k % 2 == 0 {
                d = d.negated();
            }
            r = r.add(&d.mul(&square.sub(&w.sub(&w0))));
            first = first.add(&d);
        }
        Lifted::new(r.signum(), first.signum(), signs)
    }

    /// By the first column.
    fn det(rows: &[&[Int]]) -> Int {
        if let [row] = rows {
            return row[0].clone();
        }
        let mut sum = Int::zero();
        for (k, row) in rows.iter().enumerate() {
            let others = rows.iter().enumerate().filter(|x| x.0 != k);
            let minor = det(&others.map(|x| &x.1[1..]).collect::<Vec<_>>());
            let term = row[0].mul(&minor);
            sum = sum.add(&if k % 2 == 0 { term } else { term.negated() });
        }
        sum
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geometry::exact_int::Int;

    /// In units of 2^-1074 for every degree.
    fn value(n: &Digits, x: Number) -> Int {
        let digits = &n.0[x.from..][..x.len];
        assert!(digits.first() != Some(&0) && digits.last() != Some(&0));
        let value = digits.iter().rev().fold(Int::zero(), |value, &d| {
            value.shl(64).add(&Int::from_u64(d))
        });
        let value = value.shl(64 * x.low as u64);
        if x.negative {
            value.negated()
        } else {
            value
        }
    }

    #[test]
    fn numbers_are_the_integers_of_any_doubles() {
        let mut state = 0x9E37_79B9_7F4A_7C15u64;
        let mut bits = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state >> 8
        };
        let mut zeros = 0;
        for i in 0..40_000 {
            let mut n = Digits::new();
            // Any double, or close to the last one, or a power of two or 0, so
            // that sums cancel, leave a digit out or carry over many.
            let mut last = 0;
            let mut x = [0.0; 4].map(|_| {
                let sign = (bits() % 2) << 63;
                last = match bits() % 5 {
                    0 => last ^ 1 << (bits() % 52),
                    1 => (bits() % 2047) << 52,
                    2 => last ^ 1 << 63,
                    3 => bits() % 3,
                    _ => (bits() % 2047) << 52 | bits() >> 4 | sign,
                };
                f64::from_bits(last)
            });
            if i % 3 == 0 {
                x[3] = x[2];
            }
            let of = |x: f64, degree: i64| Int::from_f64_at(x, -1074 * degree);
            let ([a, b, c, d], [p, q, r, s]) = (x.map(|x| n.of(x, 1)), x.map(|x| of(x, 1)));
            assert_eq!(value(&n, a), p, "{x:?}");
            assert_eq!(a.signum(), p.signum());
            assert_eq!(value(&n, a.minus()), p.clone().negated());
            let weight = n.of(x[1], 2);
            assert_eq!(value(&n, weight), of(x[1], 2), "{x:?}");
            let sum = n.sum(a, b);
            assert_eq!(value(&n, sum), p.add(&q), "{x:?}");
            let difference = n.difference(sum, c);
            assert_eq!(value(&n, difference), p.add(&q).sub(&r), "{x:?}");
            let product = n.product(sum, difference);
            let want = p.add(&q).mul(&p.add(&q).sub(&r));
            assert_eq!(value(&n, product), want, "{x:?}");
            let minor = n.minor(a, d, b, c);
            assert_eq!(value(&n, minor), p.mul(&s).sub(&q.mul(&r)), "{x:?}");
            let (u, v) = ([a, b, c], [d, sum, difference]);
            let dot = n.dot(&u, &v);
            let want = p.mul(&s).add(&q.mul(&p.add(&q)));
            let want = want.add(&r.mul(&p.add(&q).sub(&r)));
            assert_eq!(value(&n, dot), want, "{x:?}");
            zeros += usize::from(minor.len == 0 && a.len * d.len != 0);
        }
        assert!(zeros > 500, "{zeros}");
    }
}
