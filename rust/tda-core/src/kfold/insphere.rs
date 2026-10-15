//! The exact fallback's in-sphere test for one quadruple and many points.
//!
//! [`exact::side4_3d`] is `sign(Delta4) * sign(r)`, with `a_i = p_i - p0`
//! (i = 1..4, `p4` the query point), `Delta4 = det[a1; a2; a3]` and
//! `r = -det M`, `M` the 4x4 matrix of rows `[a_i, -|a_i|^2]`. Expanding
//! `det M` along the query point's row,
//!
//! ```text
//! det M = -b0 m0 + b1 m1 - b2 m2 + l m3,   b = x - p0,  l = -|b|^2,
//! ```
//!
//! where `m_j` is the 3x3 determinant of the quadruple's three rows without
//! column j (and `m3 = Delta4`). The minors depend on the quadruple only, so
//! [`Quadruple`] computes them once, exactly, and each point costs four
//! products. Signs are exact, so they are the signs `side4_3d` returns: the
//! same floating-point filter is tried first, and the exact stage evaluates
//! the same determinant another way.
//!
//! Exactness: every difference is exact (two-term expansions) and scaled by
//! one power of two that brings the quadruple's largest difference into
//! [1, 2), so no product underflows or overflows for clouds within the range
//! `side4_3d` handles; a point whose scaled differences leave
//! `[2^-120, 2^120]` (far outside the quadruple's scale) is passed to
//! `side4_3d` itself.

use crate::triangulation::exact::{self, side4_filter};
use crate::triangulation::expansion::Expansion;

fn times_pow2(x: f64, k: i32) -> f64 {
    x * f64::from_bits(((1023 + k) as u64) << 52)
}

fn det3(a: &[Expansion; 3], b: &[Expansion; 3], c: &[Expansion; 3]) -> Expansion {
    let m1 = b[1].mul(&c[2]).sub(&b[2].mul(&c[1]));
    let m2 = a[1].mul(&c[2]).sub(&a[2].mul(&c[1]));
    let m3 = a[1].mul(&b[2]).sub(&a[2].mul(&b[1]));
    a[0].mul(&m1).sub(&b[0].mul(&m2)).add(&c[0].mul(&m3))
}

/// The exact stage of the in-sphere test of one quadruple, built on first
/// use (most quadruples are decided by the filter for every point).
pub(super) struct Quadruple {
    p0: [f64; 3],
    scale: f64,
    /// The minors m0..m3 of the module documentation.
    minors: [Expansion; 4],
}

impl Quadruple {
    pub(super) fn new(q: [&[f64; 3]; 4]) -> Quadruple {
        let p0 = *q[0];
        let mut big = 0.0f64;
        for x in &q[1..] {
            for d in 0..3 {
                big = big.max((x[d] - p0[d]).abs());
            }
        }
        let scale = if big > 0.0 && big.is_finite() {
            let e = ((big.to_bits() >> 52) & 0x7ff) as i32 - 1023;
            times_pow2(1.0, (-e).clamp(-1000, 1000))
        } else {
            1.0
        };
        // Rows [a_i, -|a_i|^2] of the quadruple, as columns c0..c3.
        let rows: Vec<[Expansion; 4]> = q[1..]
            .iter()
            .map(|x| {
                let a = [0, 1, 2].map(|d| Expansion::diff(x[d], p0[d]).scale(scale));
                let sq = a[0].mul(&a[0]).add(&a[1].mul(&a[1])).add(&a[2].mul(&a[2]));
                let [a0, a1, a2] = a;
                [a0, a1, a2, sq.negate()]
            })
            .collect();
        let without = |j: usize| -> Expansion {
            let pick = |r: &[Expansion; 4]| -> [Expansion; 3] {
                let mut it = (0..4).filter(|&c| c != j).map(|c| r[c].clone());
                [it.next().unwrap(), it.next().unwrap(), it.next().unwrap()]
            };
            det3(&pick(&rows[0]), &pick(&rows[1]), &pick(&rows[2]))
        };
        Quadruple {
            p0,
            scale,
            minors: [without(0), without(1), without(2), without(3)],
        }
    }

    /// `exact::side4_3d(q0, q1, q2, q3, x)` past the filter.
    fn exact_side(&self, q: [&[f64; 3]; 4], x: &[f64; 3]) -> i32 {
        let mut lo = f64::INFINITY;
        let mut hi = 0.0f64;
        for d in 0..3 {
            let v = ((x[d] - self.p0[d]) * self.scale).abs();
            hi = hi.max(v);
            if v > 0.0 {
                lo = lo.min(v);
            }
        }
        if !(hi <= times_pow2(1.0, 120)) || lo < times_pow2(1.0, -120) {
            return exact::side4_3d([q[0], q[1], q[2], q[3], x]);
        }
        let b = [0, 1, 2].map(|d| Expansion::diff(x[d], self.p0[d]).scale(self.scale));
        let l = b[0]
            .mul(&b[0])
            .add(&b[1].mul(&b[1]))
            .add(&b[2].mul(&b[2]))
            .negate();
        let m = &self.minors;
        let det = b[1]
            .mul(&m[1])
            .add(&l.mul(&m[3]))
            .sub(&b[0].mul(&m[0]))
            .sub(&b[2].mul(&m[2]));
        // side4 = sign(Delta4) sign(r), Delta4 = m3, r = -det M.
        -(m[3].sign() * det.sign())
    }
}

/// `exact::side4_3d(q0, q1, q2, q3, x)` (Geogram's `PCK::side4_3d`), with
/// the exact stage of the quadruple built once in `cache`.
#[inline]
pub(super) fn side4(q: [&[f64; 3]; 4], x: &[f64; 3], cache: &mut Option<Quadruple>) -> i32 {
    if let Some(s) = side4_filter([q[0], q[1], q[2], q[3], x]) {
        return s;
    }
    cache
        .get_or_insert_with(|| Quadruple::new(q))
        .exact_side(q, x)
}
