//! Exact signs of the predicates' polynomials in integers of a fixed size.
//!
//! A double is an integer times a power of two. When the coordinates of a few
//! points are below 1 and have no bits below 2^-61, they are integers of one
//! digit of 64 bits times that unit, and so are their differences. The size
//! of a polynomial in them is known in advance, so its exact value needs no
//! allocation and a few hundred instructions ([`Wide`]). The points of a
//! lattice differ by a few times a power of two: in that unit, everything is
//! an integer of one digit ([`Grid::coarser`]).
//!
//! A coordinate far smaller than the largest one, such as the cosine of a
//! right angle, is not on that grid. The lifted test in space, of which a
//! triangulation has the most, then tries a finer one of 2^-125 with
//! differences of two digits. All other points go to integers of any size
//! ([`integers`]), which take a few times longer. Every number is compared
//! with its integer times the unit, so a number that a grid would round is
//! never taken for a point of it.
//!
//! In units of the grid with differences of `A` digits, a coordinate is below
//! 2^(64 A - 3), so a difference `a` is below 2^(64 A - 2); a weight is below
//! 2^(128 A - 5), so `l = |a|^2 - (w - w_0)` is below (3 + 1) 2^(128 A - 4) =
//! 2^(128 A - 2). The comments below give the bounds for `A` = 1; every number
//! of digits doubles with `A`, and so do their logarithms, but for the
//! constant factors.

use super::integers;
use crate::geometry::power_sphere::WeightedPoint;

/// A signed integer of `N` digits of 64 bits in two's complement, the least
/// first.
#[derive(Clone, Copy)]
struct Wide<const N: usize>([u64; N]);

const TWO_62: f64 = (1u64 << 62) as f64;

impl<const N: usize> Wide<N> {
    const ZERO: Self = Wide([0; N]);

    /// An integer below 2^(64 N - 1); anything for another double.
    #[inline(always)]
    fn of(y: f64) -> Self {
        if N == 1 {
            Wide([y as i64 as u64; N])
        } else {
            Self::of_large(y)
        }
    }

    #[inline(never)]
    fn of_large(y: f64) -> Self {
        if y.abs() < TWO_62 {
            let x = y as i64;
            return Wide(std::array::from_fn(
                |i| if i == 0 { x } else { x >> 63 } as u64,
            ));
        }
        // Its 53 bits, `shift` > 9 places up.
        let bits = y.to_bits();
        let mantissa = (bits & ((1 << 52) - 1)) | 1 << 52;
        let shift = (bits >> 52 & 2047) as usize - 1075;
        let size = Wide(std::array::from_fn(|i| match i.wrapping_sub(shift / 64) {
            0 => mantissa << (shift % 64),
            1 => mantissa >> 1 >> (63 - shift % 64),
            _ => 0,
        }));
        if y < 0.0 {
            Self::ZERO.sub(size)
        } else {
            size
        }
    }

    #[inline(always)]
    fn add(mut self, o: Self) -> Self {
        add(&mut self.0, &o.0, 0);
        self
    }

    #[inline(always)]
    fn sub(mut self, o: Self) -> Self {
        add(&mut self.0, &o.0, u64::MAX);
        self
    }

    #[inline(always)]
    fn signum(&self) -> i32 {
        let any = self.0.iter().fold(0, |any, d| any | d);
        i32::from(any != 0) - 2 * i32::from((self.0[N - 1] as i64) < 0)
    }
}

/// Results of `n` digits are computed in place, others by a function that is
/// compiled once: these are the steps of the lifted test in space on the
/// coarse grid, by far the most frequent.
const fn in_place(n: usize) -> bool {
    n <= 3 || n == 5
}

/// `a + b`, or `a - b` with `flip` all ones.
#[inline(always)]
fn add<const N: usize>(a: &mut [u64; N], b: &[u64; N], flip: u64) {
    #[inline(always)]
    fn digits(a: &mut [u64], b: &[u64], flip: u64) {
        let mut carry = flip != 0;
        for (a, b) in a.iter_mut().zip(b) {
            let (x, over) = a.overflowing_add(b ^ flip);
            let (x, again) = x.overflowing_add(u64::from(carry));
            (*a, carry) = (x, over | again);
        }
    }
    #[inline(never)]
    fn long(a: &mut [u64], b: &[u64], flip: u64) {
        digits(a, b, flip);
    }
    if in_place(N) {
        digits(a, b, flip);
    } else {
        long(a, b, flip);
    }
}

/// `x y + z + carry` as its two digits.
#[inline(always)]
pub(crate) fn product(x: u64, y: u64, z: u64, carry: u64) -> (u64, u64) {
    #[cfg(target_arch = "wasm32")]
    return product_by_halves(x, y, z, carry);
    #[cfg(not(target_arch = "wasm32"))]
    {
        let sum = u128::from(x) * u128::from(y) + u128::from(z) + u128::from(carry);
        (sum as u64, (sum >> 64) as u64)
    }
}

/// The same from the digits' halves: WebAssembly has no product of two
/// digits, and the compiler's takes four digits from memory.
#[cfg(any(test, target_arch = "wasm32"))]
#[inline(always)]
fn product_by_halves(x: u64, y: u64, z: u64, carry: u64) -> (u64, u64) {
    const LOW: u64 = u32::MAX as u64;
    let (x, y) = ([x & LOW, x >> 32], [y & LOW, y >> 32]);
    // Each sum is at most (2^32 - 1)^2 + 2 (2^32 - 1) = 2^64 - 1.
    let low = x[0] * y[0] + (z & LOW) + (carry & LOW);
    let a = x[1] * y[0] + (z >> 32) + (low >> 32);
    let b = x[0] * y[1] + (a & LOW) + (carry >> 32);
    (b << 32 | low & LOW, x[1] * y[1] + (a >> 32) + (b >> 32))
}

/// `a b`, modulo 2^(64 N), for `N <= A + B`.
#[inline(always)]
fn mul<const A: usize, const B: usize, const N: usize>(a: &Wide<A>, b: &Wide<B>) -> Wide<N> {
    #[inline(always)]
    fn digits(a: &[u64], b: &[u64], r: &mut [u64]) {
        // As unsigned integers. Read so, a negative factor is 2^64 to its
        // number of digits too large.
        for (i, &x) in a.iter().enumerate() {
            let mut carry = 0;
            for (&y, r) in b.iter().zip(&mut r[i..]) {
                (*r, carry) = product(x, y, *r, carry);
            }
            if let Some(r) = r.get_mut(i + b.len()) {
                *r = carry;
            }
        }
        for (factor, other) in [(a, b), (b, a)] {
            let negative = ((factor[factor.len() - 1] as i64) >> 63) as u64;
            let mut borrow = false;
            for (r, x) in r[factor.len()..].iter_mut().zip(other) {
                let (x, under) = r.overflowing_sub(x & negative);
                let (x, again) = x.overflowing_sub(u64::from(borrow));
                (*r, borrow) = (x, under | again);
            }
        }
    }
    #[inline(never)]
    fn long(a: &[u64], b: &[u64], r: &mut [u64]) {
        digits(a, b, r);
    }
    let mut r = [0; N];
    if in_place(N) {
        digits(&a.0, &b.0, &mut r);
    } else {
        long(&a.0, &b.0, &mut r);
    }
    Wide(r)
}

/// `a b - c d`.
#[inline(always)]
fn minor<const A: usize, const B: usize, const N: usize>(
    a: &Wide<A>,
    b: &Wide<B>,
    c: &Wide<A>,
    d: &Wide<B>,
) -> Wide<N> {
    mul(a, b).sub(mul(c, d))
}

#[inline(always)]
fn dot<const A: usize, const B: usize, const N: usize>(
    a: &[Wide<A>; 3],
    b: &[Wide<B>; 3],
) -> Wide<N> {
    mul(&a[0], &b[0])
        .add(mul(&a[1], &b[1]))
        .add(mul(&a[2], &b[2]))
}

#[inline(always)]
fn cross<const A: usize, const B: usize, const N: usize>(
    a: &[Wide<A>; 3],
    b: &[Wide<B>; 3],
) -> [Wide<N>; 3] {
    [(1, 2), (2, 0), (0, 1)].map(|(i, j)| minor(&a[i], &b[j], &a[j], &b[i]))
}

/// The grid with differences of `A` digits for points of some size.
struct Grid<const A: usize> {
    /// The grid's unit, a power of two, and one over it.
    unit: f64,
    scale: f64,
    /// Every number so far was on the grid.
    exact: bool,
}

/// The least `e` such that the coordinates are below 2^(e + 1) and the
/// weights below 2^(2 e + 3). (Between bounds that keep the units and one over
/// them normal doubles.)
#[inline(always)]
fn size<'a>(
    coordinates: impl Iterator<Item = &'a f64>,
    weights: impl Iterator<Item = &'a f64>,
) -> i32 {
    let largest = |bits: u64, x: &f64| bits.max(x.to_bits() << 1);
    let exponent = |bits: u64| (bits >> 53) as i32 - 1023;
    let (x, w) = (coordinates.fold(0, largest), weights.fold(0, largest));
    exponent(x).max((exponent(w) - 1) >> 1).clamp(-400, 400)
}

impl<const A: usize> Grid<A> {
    #[inline(always)]
    fn new(size: i32) -> Self {
        let scale = 64 * A as i32 - 4 - size;
        let power = |e: i32| f64::from_bits(((1023 + e) as u64) << 52);
        Grid {
            unit: power(-scale),
            scale: power(scale),
            exact: true,
        }
    }

    /// `x` over the unit to the power `DEGREE` if that is an integer below
    /// 2^`bits`.
    #[inline(always)]
    fn integer<const N: usize, const DEGREE: usize>(&mut self, x: f64, bits: usize) -> Wide<N> {
        let y = (0..DEGREE).fold(x, |y, _| y * self.scale);
        let below = y.abs() < f64::from_bits((1023 + bits as u64) << 52);
        // (Every double of that size is an integer.)
        let integer = (y as i64 as f64 == y) | (y.abs() >= TWO_62);
        // A product below the least double is rounded, to 0 at last, which is
        // an integer but not `x`.
        let whole = (0..DEGREE).fold(y, |y, _| y * self.unit) == x;
        self.exact &= below & integer & whole;
        Wide::of(y)
    }

    /// `p - origin`.
    #[inline(always)]
    fn row<const C: usize>(&mut self, p: &[f64; C], origin: &[Wide<A>; C]) -> [Wide<A>; C] {
        std::array::from_fn(|c| self.integer::<A, 1>(p[c], 64 * A - 3).sub(origin[c]))
    }

    /// The rows `a` of the points after the first about it.
    #[inline(always)]
    fn rows<const C: usize, const N: usize>(
        &mut self,
        first: &[f64; C],
        rest: [&[f64; C]; N],
    ) -> [[Wide<A>; C]; N] {
        let origin = self.row(first, &[Wide::ZERO; C]);
        rest.map(|p| self.row(p, &origin))
    }

    /// The `l` of the rows `a` in `L` digits. The weights, of the first point
    /// and of the others, are below 2^`bits`.
    #[inline(always)]
    fn heights<const L: usize, const N: usize>(
        &mut self,
        a: &[[Wide<A>; 3]; N],
        w: Option<(f64, [f64; N])>,
        bits: usize,
    ) -> [Wide<L>; N] {
        let mut l = a.map(|a| dot(&a, &a));
        if let Some((w0, w)) = w {
            let mut weight = |w: f64| self.integer::<L, 2>(w, bits);
            let w0 = weight(w0);
            for (l, w) in l.iter_mut().zip(w) {
                *l = l.sub(weight(w).sub(w0));
            }
        }
        l
    }

    /// The grid whose unit is the largest power of two that divides all the
    /// differences `a`, 2^z of this one's, and `z`, if they have at most
    /// `bits` bits and a sign there. (On the finer grid the differences of
    /// points that are not on the coarse one have more.)
    #[inline(always)]
    fn coarser<const C: usize, const N: usize>(
        &self,
        a: &[[Wide<A>; C]; N],
        bits: u32,
    ) -> Option<(Grid<1>, u32)> {
        let (mut any, mut size) = (0, 0);
        for x in a.as_flattened() {
            any |= x.0[0];
            size |= x.0[0] ^ (x.0[0] as i64 >> 63) as u64;
        }
        let z = any.trailing_zeros() % 64;
        let power = f64::from_bits(u64::from(1023 + z) << 52);
        let coarser = || Grid {
            unit: self.unit * power,
            scale: self.scale / power,
            exact: self.exact,
        };
        (A == 1 && size >> z >> bits == 0).then(|| (coarser(), z))
    }
}

/// Differences over 2^z.
#[inline(always)]
fn over<const A: usize, const C: usize, const N: usize>(
    a: &[[Wide<A>; C]; N],
    z: u32,
) -> [[Wide<1>; C]; N] {
    a.map(|a| a.map(|x| Wide([(x.0[0] as i64 >> z) as u64])))
}

/// The signs that the lifted test of a point against a simplex needs
/// ([`super::predicates`], [`super::predicates2`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Lifted<const K: usize> {
    /// Of the determinant `r` of the lifted rows.
    pub r: i32,
    /// Of `-dr/dh_k` for each point of the simplex.
    pub minus_dr: [i32; K],
    /// Of the orientation of the simplex.
    pub oriented: i32,
}

impl<const K: usize> Lifted<K> {
    /// From the signs of `r`, of `-dr/dh_0` and of the cofactors.
    pub fn new(r: i32, first: i32, d: [i32; K]) -> Self {
        Lifted {
            r,
            minus_dr: std::array::from_fn(|k| match k {
                0 => first,
                k if k % 2 == 1 => d[k - 1],
                k => -d[k - 1],
            }),
            oriented: d[K - 1],
        }
    }
}

/// The sign of `det [p_k - p_0]`, `k` = 1..3; `None` for points that are not
/// on the coarse grid.
pub(crate) fn orient3(p: [&[f64; 3]; 4]) -> Option<i32> {
    let mut g = Grid::<1>::new(size(p.into_iter().flatten(), [].iter()));
    let a = g.rows(p[0], [p[1], p[2], p[3]]);
    let normal: [Wide<2>; 3] = cross(&a[1], &a[2]);
    // Below 6 2^186.
    g.exact.then(|| dot::<1, 2, 3>(&a[0], &normal).signum())
}

/// The lifted test in space, on the coarse grid; `w` are the weights if they
/// matter. `None` for points that are not on it.
pub(crate) fn lifted3_coarse(p: [&[f64; 3]; 5], w: Option<&[f64; 5]>) -> Option<Lifted<4>> {
    let size = size(p.into_iter().flatten(), w.into_iter().flatten());
    // |r| < 4 (6 2^186) 2^126.
    lifted3_on::<1, 2, 3, 2, 5>(p, w, size)
}

/// The same for all other points.
pub(crate) fn lifted3(p: [&[f64; 3]; 5], w: Option<&[f64; 5]>) -> Lifted<4> {
    let size = size(p.into_iter().flatten(), w.into_iter().flatten());
    lifted3_on::<2, 4, 6, 4, 10>(p, w, size).unwrap_or_else(|| {
        let w = w.unwrap_or(&[0.0; 5]);
        let q: [[f64; 4]; 5] = std::array::from_fn(|k| [p[k][0], p[k][1], p[k][2], w[k]]);
        integers::lifted(&p.map(|p| &p[..]), &q.each_ref())
    })
}

/// With differences of `A` digits, and `M`, `D`, `L` and `R` digits for the
/// minors, the cofactors of the heights, `l` and `r`.
fn lifted3_on<const A: usize, const M: usize, const D: usize, const L: usize, const R: usize>(
    p: [&[f64; 3]; 5],
    w: Option<&[f64; 5]>,
    size: i32,
) -> Option<Lifted<4>> {
    let mut g = Grid::<A>::new(size);
    let a = g.rows(p[0], [p[1], p[2], p[3], p[4]]);
    if !g.exact {
        return None;
    }
    let w = w.map(|w| (w[0], [w[1], w[2], w[3], w[4]]));
    // |r| < 4 (6 2^33) (5 2^22).
    if let Some((mut g, z)) = g.coarser(&a, 11) {
        let a = over(&a, z);
        let l = g.heights(&a, w, 22);
        if g.exact {
            return Some(signs3::<1, 1, 1, 1, 1>(&a, &l));
        }
    }
    let l = g.heights(&a, w, 128 * A - 5);
    g.exact.then(|| signs3::<A, M, D, L, R>(&a, &l))
}

#[inline(always)]
fn signs3<const A: usize, const M: usize, const D: usize, const L: usize, const R: usize>(
    a: &[[Wide<A>; 3]; 4],
    l: &[Wide<L>; 4],
) -> Lifted<4> {
    let m = |r: usize, s: usize| -> Wide<M> { minor(&a[r][1], &a[s][2], &a[r][2], &a[s][1]) };
    let (m01, m02, m03) = (m(0, 1), m(0, 2), m(0, 3));
    let (m12, m13, m23) = (m(1, 2), m(1, 3), m(2, 3));
    // The determinant of rows r, s, t, from its minors.
    let det = |[r, s, t]: [usize; 3], st: &Wide<M>, rt: &Wide<M>, rs: &Wide<M>| -> Wide<D> {
        minor(&a[r][0], st, &a[s][0], rt).add(mul(&a[t][0], rs))
    };
    let d = [
        det([1, 2, 3], &m23, &m13, &m12),
        det([0, 2, 3], &m23, &m03, &m02),
        det([0, 1, 3], &m13, &m03, &m01),
        det([0, 1, 2], &m12, &m02, &m01),
    ];
    // h_0 - h_k is -l_k and a linear function of the row, which adds nothing.
    let term = |k: usize| -> Wide<R> { mul(&d[k], &l[k]) };
    let r = term(1).add(term(3)).sub(term(0).add(term(2)));
    let first = d[1].add(d[3]).sub(d[0].add(d[2]));
    Lifted::new(r.signum(), first.signum(), d.map(|d| d.signum()))
}

/// The lifted test in a plane, of points `q` of a plane in space (`[x, y, z,
/// w]`) with two of their coordinates in `p`.
pub(crate) fn lifted2(p: [&[f64; 2]; 4], q: [&[f64; 4]; 4], weighted: bool) -> Lifted<3> {
    lifted2_coarse(p, q, weighted).unwrap_or_else(|| integers::lifted(&p.map(|p| &p[..]), &q))
}

/// `None` for points that are not on the coarse grid.
fn lifted2_coarse(p: [&[f64; 2]; 4], q: [&[f64; 4]; 4], weighted: bool) -> Option<Lifted<3>> {
    let weights = q.iter().filter(|_| weighted).map(|q| &q[3]);
    let mut g = Grid::<1>::new(size(q.iter().flat_map(|q| &q[..3]), weights));
    let [q0, q1, q2, q3] = q.map(|q| q.first_chunk().expect("three of four"));
    let (b, a) = (g.rows(q0, [q1, q2, q3]), g.rows(p[0], [p[1], p[2], p[3]]));
    let w = weighted.then(|| (q[0][3], [q[1][3], q[2][3], q[3][3]]));
    // |r| < 3 (2 2^28) (5 2^28).
    if let Some((mut g, z)) = g.coarser(&b, 14) {
        let l = g.heights(&over(&b, z), w, 28);
        if g.exact {
            return Some(signs2::<1, 1>(&over(&a, z), &l));
        }
    }
    // |r| < 3 (2 2^124) 2^126.
    let l = g.heights(&b, w, 123);
    g.exact.then(|| signs2::<2, 4>(&a, &l))
}

/// With `D` digits for `l` and the cofactors of the heights, `R` for `r`.
#[inline(always)]
fn signs2<const D: usize, const R: usize>(a: &[[Wide<1>; 2]; 3], l: &[Wide<D>; 3]) -> Lifted<3> {
    let det = |r: usize, s: usize| -> Wide<D> { minor(&a[r][0], &a[s][1], &a[r][1], &a[s][0]) };
    let d = [det(1, 2), det(0, 2), det(0, 1)];
    let term = |k: usize| -> Wide<R> { mul(&d[k], &l[k]) };
    let r = term(1).sub(term(0).add(term(2)));
    let first = d[1].sub(d[0].add(d[2]));
    Lifted::new(r.signum(), first.signum(), d.map(|d| d.signum()))
}

/// The sign of the power distance of `q` to the smallest sphere orthogonal to
/// the points `facet`. `None` for more than three points and for dependent
/// ones.
pub(crate) fn power_side(facet: &[WeightedPoint], q: &WeightedPoint) -> Option<i32> {
    power_side_coarse(facet, q).or_else(|| integers::power_side(facet, q))
}

/// `None` also for points that are not on the coarse grid.
fn power_side_coarse(facet: &[WeightedPoint], q: &WeightedPoint) -> Option<i32> {
    // The rows of the facet, then that of `q`; with fewer points it repeats.
    let point = |k: usize| facet.get(k).unwrap_or(q);
    let all = || facet.iter().chain([q]);
    let mut g = Grid::<1>::new(size(all().flat_map(|p| &p.p), all().map(|p| &p.w)));
    let v = g.rows(&point(0).p, [1, 2, 3].map(|k| &point(k).p));
    let w = Some((point(0).w, [1, 2, 3].map(|k| point(k).w)));
    // |r| < 180 2^54 with three points.
    if let Some((mut g, z)) = g.coarser(&v, 9) {
        let v = over(&v, z);
        let l = g.heights(&v, w, 18);
        if g.exact {
            return power_sign::<1, 1, 1, 1>(facet.len(), &v, &l);
        }
    }
    // |r| < 9 2^376 with three points.
    let l = g.heights(&v, w, 123);
    if !g.exact {
        return None;
    }
    power_sign::<2, 3, 4, 6>(facet.len(), &v, &l)
}

/// From the rows and `l`, for a facet of `len` points. With `L`, `T`, `Q` and
/// `R` digits for `l` and the normal, the vectors of the last product, the
/// square of the normal and the result.
#[inline(always)]
fn power_sign<const L: usize, const T: usize, const Q: usize, const R: usize>(
    len: usize,
    v: &[[Wide<1>; 3]; 3],
    l: &[Wide<L>; 3],
) -> Option<i32> {
    let (square, r) = match len {
        1 => return Some(l[0].signum()),
        2 => {
            // l_1 |v_0|^2 - l_0 (v_0 . v_1), below 2^253.
            let (square, along): (Wide<L>, Wide<L>) = (dot(&v[0], &v[0]), dot(&v[0], &v[1]));
            let r: Wide<Q> = minor(&l[1], &square, &l[0], &along);
            (square.signum(), r.signum())
        }
        3 => {
            // |n|^2 l_2 - (l_0 v_1 - l_1 v_0) . (n x v_2), n = v_0 x v_1.
            let n: [Wide<L>; 3] = cross(&v[0], &v[1]);
            let square: Wide<Q> = dot(&n, &n);
            let t = [0, 1, 2].map(|c| -> Wide<T> { minor(&l[0], &v[1][c], &l[1], &v[0][c]) });
            let turned: [Wide<T>; 3] = cross(&n, &v[2]);
            let r: Wide<R> = mul(&square, &l[2]).sub(dot(&t, &turned));
            (square.signum(), r.signum())
        }
        _ => return None,
    };
    (square != 0).then_some(r)
}

#[cfg(test)]
mod tests {
    use super::super::expansion::Expansion;
    use super::super::integers::reference;
    use super::super::{predicates, predicates2};
    use super::*;

    struct Rng(u64);
    impl Rng {
        fn bits(&mut self) -> u64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            self.0
        }
        /// In (-1, 1), all bits of the mantissa in use.
        fn unit(&mut self) -> f64 {
            (self.bits() as i64 >> 10) as f64 / (1u64 << 53) as f64
        }
        /// One of `N` rows of coordinates of a kind: small integers, full
        /// mantissas, nearly on a sphere, some far smaller than the others,
        /// and the largest of one exponent.
        fn rows<const N: usize>(&mut self, kind: usize) -> [[f64; 3]; N] {
            std::array::from_fn(|_| match kind {
                0 => [0; 3].map(|_| (self.bits() % 4) as f64),
                1 => [0; 3].map(|_| self.unit()),
                2 => {
                    let v = [0; 3].map(|_| self.unit());
                    let s = v.iter().map(|x| x * x).sum::<f64>().sqrt();
                    v.map(|x| x / s)
                }
                3 => [0; 3].map(|_| match self.bits() % 3 {
                    0 => self.unit() * 2f64.powi(-60),
                    1 => 0.0,
                    _ => (self.bits() % 3) as f64 - 1.0,
                }),
                _ => [0; 3].map(|_| match self.bits() % 3 {
                    0 => LARGEST,
                    1 => -LARGEST,
                    _ => self.unit(),
                }),
            })
        }
        fn weights<const N: usize>(&mut self, kind: usize) -> [f64; N] {
            std::array::from_fn(|_| match kind {
                0 => (self.bits() % 3) as f64 * 0.25,
                // (The largest for coordinates below 2.)
                4 => [7.999999999999999, -7.999999999999999][self.bits() as usize % 2],
                _ => self.unit(),
            })
        }
    }
    const LARGEST: f64 = 2.0 - f64::EPSILON;
    const KINDS: usize = 5;

    fn signs<const K: usize, const J: usize>(d: &[Expansion; K], r: &Expansion) -> Lifted<J> {
        // -dr/dh_0 is the sum of the cofactors with the signs - + - +.
        let first = d.iter().enumerate().fold(Expansion::zero(), |sum, (k, d)| {
            if k % 2 == 0 {
                sum.sub(d)
            } else {
                sum.add(d)
            }
        });
        Lifted {
            r: r.sign(),
            minus_dr: std::array::from_fn(|k| match k {
                0 => first.sign(),
                k => d[k - 1].sign() * [1, -1][(k - 1) % 2],
            }),
            oriented: d[K - 1].sign(),
        }
    }

    #[test]
    fn digits_are_integers() {
        let mut rng = Rng(5);
        let int = |x: Wide<2>| (u128::from(x.0[1]) << 64 | u128::from(x.0[0])) as i128;
        for _ in 0..20_000 {
            let shift = rng.bits() % 63;
            let [a, b, c, d] = [0; 4].map(|_| rng.bits() as i64 >> shift);
            let of = |x: i64| Wide::<1>([x as u64]);
            let product = |a: i64, b: i64| i128::from(a) * i128::from(b);
            let ab: Wide<2> = mul(&of(a), &of(b));
            assert_eq!(int(ab), product(a, b));
            assert_eq!(i128::from(ab.signum()), product(a, b).signum());
            if shift > 1 {
                let want = product(a, b) - product(c, d);
                assert_eq!(int(minor(&of(a), &of(b), &of(c), &of(d))), want);
                // (a b) c over three digits against its low two and its size.
                let abc: Wide<3> = mul(&ab, &of(c));
                assert_eq!(
                    int(Wide([abc.0[0], abc.0[1]])),
                    product(a, b).wrapping_mul(c.into())
                );
                assert_eq!(abc.signum(), ab.signum() * c.signum() as i32);
            }
            let digit = |k: u64, x: i64| [x as u64, x as u64, 0, u64::MAX][(k % 4) as usize];
            let kinds = rng.bits();
            let [a, b, c, d] = [(0, a), (2, b), (4, c), (6, d)].map(|(k, x)| digit(kinds >> k, x));
            assert_eq!(product_by_halves(a, b, c, d), super::product(a, b, c, d));
            let y = rng.unit() * 2f64.powi((rng.bits() % 127) as i32);
            let y = y.trunc();
            assert_eq!(int(Wide::of(y)), y as i128, "{y}");
        }
        assert_eq!(int(Wide::of(-TWO_62)), -(1 << 62));
    }

    #[test]
    fn signs_are_those_of_the_definition() {
        let mut rng = Rng(77);
        let (mut ties, mut fine, mut coarse) = (0, 0, 0);
        for i in 0..40_000 {
            let kind = i % KINDS;
            let p: [[f64; 3]; 5] = rng.rows(kind);
            let w: Option<[f64; 5]> = (i / KINDS % 2 == 1).then(|| rng.weights(kind));
            // (Another size changes nothing.)
            let size = [0, 7, -200, 300][i / 2 % 4];
            let r = p.map(|p| p.map(|x| x * 2f64.powi(size)));
            let s = w.map(|w| w.map(|x| x * 2f64.powi(2 * size)));
            let corner = [&p[0], &p[1], &p[2], &p[3]];
            let want = predicates::reference::orient3d(corner[0], corner[1], corner[2], corner[3]);
            let sign = orient3([&r[0], &r[1], &r[2], &r[3]]);
            assert_eq!(sign.unwrap_or(want), want, "{p:?}");
            coarse += usize::from(sign.is_some());
            let (d, det) = predicates::reference::side4h_terms(p.each_ref(), w.unwrap_or([0.0; 5]));
            let want = signs(&d, &det);
            assert_eq!(lifted3(r.each_ref(), s.as_ref()), want, "{p:?} {w:?}");
            let on_grid = lifted3_coarse(r.each_ref(), s.as_ref());
            assert_eq!(on_grid.unwrap_or(want), want, "{p:?} {w:?}");
            fine += usize::from(on_grid.is_none());
            let (sites, corners) = (weighted(&r, s), r.each_ref().map(|p| &p[..]));
            let got = integers::lifted(&corners, &sites.each_ref());
            assert_eq!(got, want, "{p:?} {w:?}");
            assert_eq!(reference::lifted(&corners, &sites.each_ref()), want);
            ties += usize::from(want.r == 0 && want.oriented != 0);

            // In one of the planes z = 0, z = x and z = -y.
            let sites = |p: &[[f64; 3]; 5], w: Option<[f64; 5]>| -> [[f64; 4]; 4] {
                std::array::from_fn(|k| {
                    let [x, y, _] = p[k];
                    [x, y, [0.0, x, -y][i % 3], w.map_or(0.0, |w| w[k])]
                })
            };
            let plane = |q: &[[f64; 4]; 4]| q.map(|q| [q[0], q[1]]);
            let q = sites(&p, w);
            let (d, det) = predicates2::reference::side3h_terms(plane(&q).each_ref(), q.each_ref());
            let q = sites(&r, s);
            let (p, want) = (plane(&q), signs(&d, &det));
            let got = lifted2(p.each_ref(), q.each_ref(), w.is_some());
            assert_eq!(got, want, "{q:?}");
            let on_grid = lifted2_coarse(p.each_ref(), q.each_ref(), w.is_some());
            assert_eq!(on_grid.unwrap_or(want), want, "{q:?}");
            let corners = p.each_ref().map(|p| &p[..]);
            assert_eq!(integers::lifted(&corners, &q.each_ref()), want, "{q:?}");
            assert_eq!(reference::lifted(&corners, &q.each_ref()), want);
        }
        assert!(
            ties > 200 && fine > 2_000 && coarse > 20_000,
            "{ties} ties, {fine} off the coarse grid, {coarse} on it"
        );
    }

    /// The points as `[x, y, z, w]`.
    fn weighted(p: &[[f64; 3]; 5], w: Option<[f64; 5]>) -> [[f64; 4]; 5] {
        std::array::from_fn(|k| [p[k][0], p[k][1], p[k][2], w.map_or(0.0, |w| w[k])])
    }

    /// Differences of up to `BITS` bits of some unit, the largest and the
    /// least ones often, and weights to match: the signs are those of the
    /// definition, and one digit is enough unless a weight is on no such grid.
    /// With one bit more it is not.
    #[test]
    fn differences_of_a_few_bits_need_one_digit() {
        let mut rng = Rng(29);
        let mut small = [[0; 2]; 2];
        let mut halves = 0;
        for i in 0..40_000 {
            let (space, more) = (i % 2, i / 2 % 2);
            let bits = [14, 11][space] + more as u32;
            let unit = 2f64.powi([-3, -40, 5][i / 4 % 3]);
            // (Far from the origin: only the differences are small.)
            let corner = [0; 3].map(|_| (rng.bits() % (1 << 20)) as f64);
            let mut step = |bits: u32| match rng.bits() % 4 {
                0 => 0.0,
                1 | 2 => ((1u64 << bits) - 1) as f64,
                _ => (rng.bits() % (1 << bits)) as f64,
            };
            let p: [[f64; 3]; 5] = [(); 5].map(|()| corner.map(|x| (x + step(bits)) * unit));
            let half = i % 7 == 0;
            let w = (i / 12 % 2 == 1).then(|| {
                [(); 5].map(|()| {
                    let sign = [1.0, -1.0][step(1) as usize % 2];
                    let w = sign * step(2 * bits);
                    unit * unit * if half { w + 0.5 } else { w }
                })
            });
            let size = size(p.iter().flatten(), w.iter().flatten());
            let mut g = Grid::<1>::new(size);
            let a = g.rows(&p[0], [&p[1], &p[2], &p[3], &p[4]]);
            let coarser = g.coarser(&a, bits - more as u32);
            // (Without an odd difference there is a coarser grid still.)
            assert!(g.exact && (coarser.is_some() || more == 1), "{p:?}");
            small[space][more] += usize::from(coarser.is_some());
            halves += usize::from(half && w.is_some() && coarser.is_some());
            if space == 1 {
                let (d, det) =
                    predicates::reference::side4h_terms(p.each_ref(), w.unwrap_or([0.0; 5]));
                assert_eq!(
                    lifted3(p.each_ref(), w.as_ref()),
                    signs(&d, &det),
                    "{p:?} {w:?}"
                );
            } else {
                // In the plane z = x.
                let q: [[f64; 4]; 4] =
                    std::array::from_fn(|k| [p[k][0], p[k][1], p[k][0], w.map_or(0.0, |w| w[k])]);
                let p = q.map(|q| [q[0], q[1]]);
                let (d, det) = predicates2::reference::side3h_terms(p.each_ref(), q.each_ref());
                assert_eq!(
                    lifted2(p.each_ref(), q.each_ref(), w.is_some()),
                    signs(&d, &det),
                    "{q:?}"
                );
            }
        }
        assert!(
            small.iter().all(|s| s[0] == 10_000 && s[1] < 5_000) && halves > 500,
            "{small:?} {halves}"
        );
    }

    /// Coordinates that are small integers times one power of two, whatever it
    /// is, some of them times another one, and weights of their squares' size
    /// or of any other, down to the smallest double: a number that a grid
    /// would round or lose must not be taken for one of its integers.
    #[test]
    fn signs_are_exact_over_the_whole_range_of_the_doubles() {
        let mut rng = Rng(1074);
        let mut lost = 0;
        for i in 0..200_000 {
            let mut power = |low: i32, high: i32| low + (rng.bits() % (high - low) as u64) as i32;
            // (A sum of squares of such coordinates is finite.)
            let unit = [power(-1074, 500), power(-70, 70)][i % 2];
            let other = [power(-1074, 500), unit][usize::from(i % 5 > 0)];
            let weight = [power(-1074, 1000), 2 * unit, -1074][i / 2 % 3].max(-1074);
            let pow2 = |e: i32| crate::triangulation::times_pow2(1.0, e);
            let mut small = |of: u64| (rng.bits() % of) as f64;
            let p: [[f64; 3]; 5] = [(); 5].map(|()| {
                [(); 3]
                    .map(|()| (small(4) - 1.0) * pow2(if small(8) == 0.0 { other } else { unit }))
            });
            let square = 4.0 * pow2(2 * unit);
            let w = [(); 5].map(|()| match small(4) as u32 {
                0 => 0.0,
                1 => small(4) * pow2(weight),
                _ => small(4) * square,
            });
            let q = weighted(&p, Some(w));
            let want = reference::lifted(&p.each_ref().map(|p| &p[..]), &q.each_ref());
            assert_eq!(lifted3(p.each_ref(), Some(&w)), want, "{p:?} {w:?}");
            let on_grid = lifted3_coarse(p.each_ref(), Some(&w));
            assert_eq!(on_grid.unwrap_or(want), want, "{p:?} {w:?}");
            // In one of the planes z = 0, z = x and z = -y.
            let q: [[f64; 4]; 4] = std::array::from_fn(|k| {
                let [x, y, _, w] = q[k];
                [x, y, [0.0, x, -y][i % 3], w]
            });
            let p = q.map(|q| [q[0], q[1]]);
            let want = reference::lifted(&p.each_ref().map(|p| &p[..]), &q.each_ref());
            assert_eq!(lifted2(p.each_ref(), q.each_ref(), true), want, "{q:?}");
            lost += usize::from(w.iter().any(|&w| w != 0.0 && w * pow2(-2 * unit) == 0.0));
        }
        assert!(lost > 1_000, "{lost}");
    }

    #[test]
    fn points_off_the_grids_are_refused() {
        let unit = [[0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let mut p = [unit[0], unit[1], unit[2], unit[3], [1.0, 1.0, 1.0]];
        // The last bits on the grids for points below 2, and the next ones.
        let (coarse, fine) = (2f64.powi(-60), 2f64.powi(-124));
        for bit in [coarse, coarse / 2.0, fine, fine / 2.0, f64::from_bits(1)] {
            p[4][0] = bit;
            assert_eq!(lifted3_fine(&p, None).is_some(), bit >= fine);
            assert_eq!(lifted3_coarse(p.each_ref(), None).is_some(), bit >= coarse);
            assert_eq!(
                orient3([&p[4], &p[1], &p[2], &p[3]]).is_some(),
                bit >= coarse
            );
            let q = p.map(|p| [p[0], p[1], p[2], 0.0]);
            let q = [&q[4], &q[1], &q[2], &q[3]];
            let p = q.map(|q| [q[0], q[1]]);
            let plane = lifted2_coarse(p.each_ref(), q, false);
            assert_eq!(plane.is_some(), bit >= coarse);
        }
        // Weights need a grid as coarse as their size.
        p[4][0] = 1.0;
        let weighted = |w: f64| lifted3_fine(&p, Some(&[w, 0.0, 0.0, 0.0, 0.0]));
        assert!(weighted(2f64.powi(100)).is_some());
        assert!(weighted(2f64.powi(900)).is_none());
        assert!(weighted(f64::NAN).is_none());
        p[4][0] = f64::INFINITY;
        assert_eq!(lifted3_fine(&p, None), None);
    }

    fn lifted3_fine(p: &[[f64; 3]; 5], w: Option<&[f64; 5]>) -> Option<Lifted<4>> {
        let size = size(p.iter().flatten(), w.into_iter().flatten());
        lifted3_on::<2, 4, 6, 4, 10>(p.each_ref(), w, size)
    }

    /// Three coordinates in four are small integers times a unit that no grid
    /// holds next to the others.
    #[test]
    fn points_off_the_grids_go_to_integers_of_any_size() {
        let mut rng = Rng(13);
        let (mut off, mut ties) = (0, 0);
        for i in 0..20_000 {
            let unit = 2f64.powi([-130, -340][i as usize / 2 % 2] - (i % 40));
            let mut x =
                || (rng.bits() % 3) as f64 * [unit, unit, unit, 1.0][rng.bits() as usize % 4];
            let p: [[f64; 3]; 5] = [[(); 3]; 5].map(|p| p.map(|()| x()));
            let w = (i % 2 == 1).then(|| [(); 5].map(|()| x() * unit));
            let q = weighted(&p, w);
            let want = reference::lifted(&p.each_ref().map(|p| &p[..]), &q.each_ref());
            assert_eq!(lifted3(p.each_ref(), w.as_ref()), want, "{p:?} {w:?}");
            off += usize::from(lifted3_fine(&p, w.as_ref()).is_none());
            ties += usize::from(want.r == 0 && want.oriented != 0);
            let q: [[f64; 4]; 4] = std::array::from_fn(|k| [q[k][0], q[k][1], 0.0, q[k][3]]);
            let p = q.map(|q| [q[0], q[1]]);
            let want = reference::lifted(&p.each_ref().map(|p| &p[..]), &q.each_ref());
            assert_eq!(
                lifted2(p.each_ref(), q.each_ref(), w.is_some()),
                want,
                "{q:?}"
            );
        }
        assert!(
            off > 10_000 && ties > 20,
            "{off} off the grids, {ties} ties"
        );
    }
}
