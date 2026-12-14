//! The smallest enclosing ball of points in any dimension (Welzl).
//! Recorded outputs are in `tests/fixtures/{cech_dcech,geometry_witness}/`.
//!
//! * Welzl's recursion over the points in their given order; a ball is
//!   computed from its support (at most `dim + 1` points) by
//!   `circumsphere`: the sphere through the support with its center in
//!   their affine hull, from the `k x k` Gram system of `v_i = p_i - p_0`
//!   solved by Gaussian elimination with partial pivoting.
//! * When a pivot falls to `1e-12` of its column's scale or below, the point
//!   of that column is suspected to be affinely dependent and dropped; if the
//!   reduced sphere misses that point's constraint by more than `1e-6` of the
//!   scale, the system had full rank and is solved again with tolerance 0
//!   (only an exactly zero pivot then fails, and the reduced sphere stands).
//! * A support whose ball fails one of its own points (a dropped point
//!   outside) is replaced by the smallest ball through a subset of it that
//!   contains all of it.
//! * Containment has a relative slack: `d2 <= r2 + 1e-10 * (d2 + |r2|)`.
//! * Everything is computed relative to the first point, so clouds far from
//!   the origin keep the low digits the radius lives in.
//!
//! Dimensions 1 to 4 run on stack arrays of their size; larger ones on
//! vectors. The two use the same arithmetic in the same order.
//! [`min_enclosing_ball_generic`] runs the vector form in every dimension,
//! and the tests compare the two.

use super::cpp_max;

/// Dimensions with a stack-only implementation.
const MAX_FIXED: usize = 4;
/// Most support points of a ball in those dimensions.
const SUPPORT_CAP: usize = MAX_FIXED + 1;
/// Point sets up to this size are copied to the stack.
const STACK_POINTS: usize = 16;

/// The smallest ball enclosing `points` (flat, `dim` coordinates per point):
/// writes its center to `center` (`dim` values) and returns its squared
/// radius.
///
/// Requires `dim >= 1`, a non-empty `points` whose length is a multiple of
/// `dim`, and `center.len() == dim` (the callers in this crate check their
/// input; here it is asserted).
pub fn min_enclosing_ball(points: &[f64], dim: usize, center: &mut [f64]) -> f64 {
    assert!(dim >= 1 && !points.is_empty() && points.len() % dim == 0 && center.len() == dim);
    match dim {
        1 => fixed::<1>(points, center),
        2 => fixed::<2>(points, center),
        3 => fixed::<3>(points, center),
        4 => fixed::<4>(points, center),
        _ => generic::min_enclosing_ball(points, dim, center),
    }
}

/// [`min_enclosing_ball`] through the vector implementation in every
/// dimension. The same ball, bit for bit; the
/// tests and the native differential compare the two.
#[doc(hidden)]
pub fn min_enclosing_ball_generic(points: &[f64], dim: usize, center: &mut [f64]) -> f64 {
    assert!(dim >= 1 && !points.is_empty() && points.len() % dim == 0 && center.len() == dim);
    generic::min_enclosing_ball(points, dim, center)
}

/// The enclosing ball of the points `support` as given
/// (not relative to anything): the circumsphere, or the smallest ball through
/// a subset that contains them all when the circumsphere does not. Writes the
/// center, returns the squared radius (`-1` for no point). Through the stack
/// form for at most `dim + 1` points in dimensions 1 to 4, unless `generic`.
/// For the native differential, which checks degenerate supports directly.
#[doc(hidden)]
pub fn ball_of_support(support: &[f64], dim: usize, generic: bool, center: &mut [f64]) -> f64 {
    assert!(dim >= 1 && support.len() % dim == 0 && center.len() == dim);
    let count = support.len() / dim;
    if !generic && dim <= MAX_FIXED && count <= dim + 1 {
        return match dim {
            1 => support_fixed::<1>(support, center),
            2 => support_fixed::<2>(support, center),
            3 => support_fixed::<3>(support, center),
            _ => support_fixed::<4>(support, center),
        };
    }
    let rows: Vec<&[f64]> = memory_phase::capacity_collect!(support.chunks_exact(dim));
    let ball = generic::ball_of_support(&rows, dim);
    center.copy_from_slice(&ball.center);
    ball.r2
}

fn support_fixed<const D: usize>(support: &[f64], center: &mut [f64]) -> f64 {
    let mut pts = [[0.0f64; D]; SUPPORT_CAP];
    let count = support.len() / D;
    for (i, row) in pts.iter_mut().take(count).enumerate() {
        row.copy_from_slice(&support[i * D..(i + 1) * D]);
    }
    let refs: [&[f64; D]; SUPPORT_CAP] = core::array::from_fn(|i| &pts[i]);
    let ball = ball_of_support_f(&refs[..count]);
    center.copy_from_slice(&ball.center);
    ball.r2
}

// ---------------------------------------------------------------------------
// Dimensions 1 to 4: stack arrays.
// ---------------------------------------------------------------------------

#[derive(Clone, Copy)]
struct Ball<const D: usize> {
    center: [f64; D],
    r2: f64,
}

#[inline(always)]
fn dist2_f<const D: usize>(a: &[f64; D], b: &[f64; D]) -> f64 {
    let mut s = 0.0f64;
    for d in 0..D {
        let diff = a[d] - b[d];
        s += diff * diff;
    }
    s
}

#[inline(always)]
fn contains_f<const D: usize>(b: &Ball<D>, p: &[f64; D]) -> bool {
    let d2 = dist2_f(p, &b.center);
    d2 <= b.r2 + 1e-10 * (d2 + b.r2.abs())
}

/// Gaussian elimination with partial pivoting on the leading `K x K` block,
/// rows swapped in place. `None` on success (`x` written), or the column
/// whose pivot vanished relative to that column's scale. `K` is a constant,
/// so the loops unroll; the operations
/// and their order are those of the loop over a runtime `k`.
#[inline(always)]
fn solve_f<const D: usize, const K: usize>(
    a: &mut [[f64; D]; D],
    b: &mut [f64; D],
    col_scale: &[f64; D],
    x: &mut [f64; D],
    tol_factor: f64,
) -> Option<usize> {
    for col in 0..K {
        let mut piv = col;
        for r in col + 1..K {
            if a[r][col].abs() > a[piv][col].abs() {
                piv = r;
            }
        }
        if piv != col {
            a.swap(col, piv);
            b.swap(col, piv);
        }
        let p = a[col][col];
        let scale = if col_scale[col] > 0.0 {
            col_scale[col]
        } else {
            1.0
        };
        if p.abs() <= tol_factor * scale {
            return Some(col);
        }
        for r in col + 1..K {
            let f = a[r][col] / p;
            for c in col..K {
                let t = f * a[col][c];
                a[r][c] -= t;
            }
            let t = f * b[col];
            b[r] -= t;
        }
    }
    for xi in x.iter_mut().take(K) {
        *xi = 0.0;
    }
    for col in (0..K).rev() {
        let mut s = b[col];
        for c in col + 1..K {
            s -= a[col][c] * x[c];
        }
        x[col] = s / a[col][col];
    }
    None
}

struct Gram<const D: usize> {
    a: [[f64; D]; D],
    b: [f64; D],
    col_scale: [f64; D],
}

#[inline(always)]
fn fill_f<const D: usize, const K: usize>(v: &[[f64; D]; D], g: &mut Gram<D>) {
    for i in 0..K {
        for j in 0..K {
            let mut dot = 0.0f64;
            for d in 0..D {
                dot += v[i][d] * v[j][d];
            }
            g.a[i][j] = 2.0 * dot;
        }
        g.b[i] = g.a[i][i] / 2.0;
        g.col_scale[i] = g.a[i][i];
    }
}

#[inline(always)]
fn make_ball_f<const D: usize, const K: usize>(
    p0: &[f64; D],
    v: &[[f64; D]; D],
    lambda: &[f64; D],
) -> Ball<D> {
    let mut center = *p0;
    for i in 0..K {
        for d in 0..D {
            center[d] += lambda[i] * v[i][d];
        }
    }
    let r2 = dist2_f(&center, p0);
    Ball { center, r2 }
}

/// `detail_nd::circumsphere` on 1 to `D + 1` support points: dispatched on
/// the number of points to [`circumsphere_k`].
fn circumsphere_f<const D: usize>(support: &[&[f64; D]]) -> Ball<D> {
    match support.len() - 1 {
        0 => Ball {
            center: *support[0],
            r2: 0.0,
        },
        1 => circumsphere_k::<D, 1>(support),
        2 => circumsphere_k::<D, 2>(support),
        3 => circumsphere_k::<D, 3>(support),
        _ => circumsphere_k::<D, 4>(support),
    }
}

/// [`circumsphere_f`] on `K + 1` support points (`1 <= K <= D`).
#[inline(always)]
fn circumsphere_k<const D: usize, const K: usize>(support: &[&[f64; D]]) -> Ball<D> {
    debug_assert!(K <= D && support.len() == K + 1);
    let p0 = support[0];
    let mut v = [[0.0f64; D]; D];
    for i in 0..K {
        for d in 0..D {
            v[i][d] = support[i + 1][d] - p0[d];
        }
    }
    let mut g = Gram {
        a: [[0.0f64; D]; D],
        b: [0.0f64; D],
        col_scale: [0.0f64; D],
    };
    let mut lambda = [0.0f64; D];
    fill_f::<D, K>(&v, &mut g);
    let bad_col = match solve_f::<D, K>(&mut g.a, &mut g.b, &g.col_scale, &mut lambda, 1e-12) {
        None => return make_ball_f::<D, K>(p0, &v, &lambda),
        Some(c) => c,
    };

    // A vanishing pivot: drop the suspect point; if the reduced sphere
    // misses its constraint, the system had full rank, so solve it again
    // with tolerance 0.
    let mut reduced: [&[f64; D]; SUPPORT_CAP] = [p0; SUPPORT_CAP];
    let mut reduced_count = 0;
    for (i, &p) in support.iter().enumerate() {
        if i != bad_col + 1 {
            reduced[reduced_count] = p;
            reduced_count += 1;
        }
    }
    let s = circumsphere_f(&reduced[..reduced_count]);
    let residual = dist2_f(support[bad_col + 1], &s.center) - s.r2;
    let mut scale = s.r2.abs();
    for &c in g.col_scale.iter().take(K) {
        scale = cpp_max(scale, c);
    }
    if residual.abs() <= 1e-6 * (if scale > 0.0 { scale } else { 1.0 }) {
        return s;
    }
    fill_f::<D, K>(&v, &mut g);
    if solve_f::<D, K>(&mut g.a, &mut g.b, &g.col_scale, &mut lambda, 0.0).is_none() {
        return make_ball_f::<D, K>(p0, &v, &lambda);
    }
    s
}

/// `detail_nd::ball_of_support`.
fn ball_of_support_f<const D: usize>(support: &[&[f64; D]]) -> Ball<D> {
    if support.is_empty() {
        return Ball {
            center: [0.0; D],
            r2: -1.0,
        };
    }
    let mut ball = circumsphere_f(support);
    let ok = support.iter().all(|p| contains_f(&ball, p));
    if !ok && support.len() > 1 {
        let mut found = false;
        let m = support.len();
        for mask in 1u32..(1u32 << m) {
            let mut sub: [&[f64; D]; SUPPORT_CAP] = [support[0]; SUPPORT_CAP];
            let mut sub_count = 0;
            for (i, &p) in support.iter().enumerate() {
                if mask & (1 << i) != 0 {
                    sub[sub_count] = p;
                    sub_count += 1;
                }
            }
            let cand = circumsphere_f(&sub[..sub_count]);
            let cand_ok = support.iter().all(|p| contains_f(&cand, p));
            if cand_ok && (!found || cand.r2 < ball.r2) {
                ball = cand;
                found = true;
            }
        }
    }
    ball
}

/// With the support fixed, the ball of prefix i is the first recursive
/// result for prefix i+1. Visit prefixes in that order, recurring only
/// when a point joins the support. This bounds the depth by D+2.
fn welzl_f<'a, const D: usize>(
    pts: &'a [[f64; D]],
    support: &mut [&'a [f64; D]; SUPPORT_CAP],
    count: usize,
) -> Ball<D> {
    let mut ball = ball_of_support_f(&support[..count]);
    if count <= D {
        for (i, p) in pts.iter().enumerate() {
            if !contains_f(&ball, p) {
                support[count] = p;
                ball = welzl_f(&pts[..i], support, count + 1);
            }
        }
    }
    ball
}

fn fixed<const D: usize>(points: &[f64], center: &mut [f64]) -> f64 {
    let n = points.len() / D;
    let mut stack = [[0.0f64; D]; STACK_POINTS];
    let mut heap: Vec<[f64; D]> = Vec::new();
    let local: &mut [[f64; D]] = if n <= STACK_POINTS {
        &mut stack[..n]
    } else {
        memory_phase::capacity_resize!(heap, n, (n) as u64, [0.0; D]);
        &mut heap[..]
    };
    for (i, row) in local.iter_mut().enumerate() {
        for d in 0..D {
            row[d] = points[i * D + d] - points[d];
        }
    }
    let local: &[[f64; D]] = local;
    let mut support: [&[f64; D]; SUPPORT_CAP] = [&local[0]; SUPPORT_CAP];
    let ball = welzl_f(local, &mut support, 0);
    for d in 0..D {
        center[d] = ball.center[d] + points[d];
    }
    ball.r2
}

// ---------------------------------------------------------------------------
// Any dimension: vectors.
// ---------------------------------------------------------------------------

mod generic {
    use super::super::{cpp_max, dist2};

    pub(super) struct Ball {
        pub center: Vec<f64>,
        pub r2: f64,
    }

    /// Partial pivoting through a row permutation. `None` on success.
    fn solve(
        a: &mut [f64],
        b: &mut [f64],
        col_scale: &[f64],
        x: &mut Vec<f64>,
        k: usize,
        tol_factor: f64,
    ) -> Option<usize> {
        let mut perm: Vec<usize> = memory_phase::capacity_collect!(0..k);
        for col in 0..k {
            let mut piv = col;
            for r in col + 1..k {
                if a[perm[r] * k + col].abs() > a[perm[piv] * k + col].abs() {
                    piv = r;
                }
            }
            perm.swap(col, piv);
            let pc = perm[col];
            let p = a[pc * k + col];
            let scale = if col_scale[col] > 0.0 {
                col_scale[col]
            } else {
                1.0
            };
            if p.abs() <= tol_factor * scale {
                return Some(col);
            }
            for r in col + 1..k {
                let pr = perm[r];
                let f = a[pr * k + col] / p;
                for c in col..k {
                    let t = f * a[pc * k + c];
                    a[pr * k + c] -= t;
                }
                let t = f * b[pc];
                b[pr] -= t;
            }
        }
        x.clear();
        memory_phase::capacity_resize!(x, k, (k) as u64, 0.0);
        for col in (0..k).rev() {
            let pc = perm[col];
            let mut s = b[pc];
            for c in col + 1..k {
                s -= a[pc * k + c] * x[c];
            }
            x[col] = s / a[pc * k + col];
        }
        None
    }

    pub(super) fn circumsphere(support: &[&[f64]], dim: usize) -> Ball {
        let k = support.len() - 1;
        let p0 = support[0];
        if k == 0 {
            return Ball {
                center: p0.to_vec(),
                r2: 0.0,
            };
        }
        let mut v = memory_phase::capacity_repeat!(0.0f64, k * dim, (k) as u64 * (dim) as u64);
        for i in 0..k {
            for d in 0..dim {
                v[i * dim + d] = support[i + 1][d] - p0[d];
            }
        }
        let mut a = memory_phase::capacity_repeat!(0.0f64, k * k, (k) as u64 * (k) as u64);
        let mut b = memory_phase::capacity_repeat!(0.0f64, k, (k) as u64);
        let mut col_scale = memory_phase::capacity_repeat!(0.0f64, k, (k) as u64);
        let mut lambda: Vec<f64> = Vec::new();
        let fill = |a: &mut [f64], b: &mut [f64], col_scale: &mut [f64]| {
            for i in 0..k {
                for j in 0..k {
                    let mut dot = 0.0f64;
                    for d in 0..dim {
                        dot += v[i * dim + d] * v[j * dim + d];
                    }
                    a[i * k + j] = 2.0 * dot;
                }
                b[i] = a[i * k + i] / 2.0;
                col_scale[i] = a[i * k + i];
            }
        };
        let make_ball = |lambda: &[f64]| {
            let mut center = p0.to_vec();
            for i in 0..k {
                for d in 0..dim {
                    center[d] += lambda[i] * v[i * dim + d];
                }
            }
            let r2 = dist2(&center, p0);
            Ball { center, r2 }
        };

        fill(&mut a, &mut b, &mut col_scale);
        let bad_col = match solve(&mut a, &mut b, &col_scale, &mut lambda, k, 1e-12) {
            None => return make_ball(&lambda),
            Some(c) => c,
        };
        let mut reduced: Vec<&[f64]> = support.to_vec();
        reduced.remove(bad_col + 1);
        let s = circumsphere(&reduced, dim);
        let residual = dist2(support[bad_col + 1], &s.center) - s.r2;
        let mut scale = s.r2.abs();
        for &c in &col_scale {
            scale = cpp_max(scale, c);
        }
        if residual.abs() <= 1e-6 * (if scale > 0.0 { scale } else { 1.0 }) {
            return s;
        }
        fill(&mut a, &mut b, &mut col_scale);
        if solve(&mut a, &mut b, &col_scale, &mut lambda, k, 0.0).is_none() {
            return make_ball(&lambda);
        }
        s
    }

    #[inline(always)]
    fn contains(ball: &Ball, p: &[f64]) -> bool {
        let d2 = dist2(p, &ball.center);
        d2 <= ball.r2 + 1e-10 * (d2 + ball.r2.abs())
    }

    pub(super) fn ball_of_support(support: &[&[f64]], dim: usize) -> Ball {
        if support.is_empty() {
            return Ball {
                center: memory_phase::capacity_repeat!(0.0, dim, (dim) as u64),
                r2: -1.0,
            };
        }
        let mut ball = circumsphere(support, dim);
        let ok = support.iter().all(|p| contains(&ball, p));
        if !ok && support.len() > 1 {
            let mut found = false;
            let m = support.len();
            let mut sub: Vec<&[f64]> = memory_phase::capacity_vec!(m, (m) as u64);
            // `1u << m`: a 32-bit shift whose count is taken modulo 32.
            // It differs from 2^m only for a support of 32 or more points
            // (dimension 31 and up).
            for mask in 1u32..1u32.wrapping_shl(m as u32) {
                sub.clear();
                for (i, &p) in support.iter().enumerate() {
                    if mask & 1u32.wrapping_shl(i as u32) != 0 {
                        sub.push(p);
                    }
                }
                let cand = circumsphere(&sub, dim);
                let cand_ok = support.iter().all(|p| contains(&cand, p));
                if cand_ok && (!found || cand.r2 < ball.r2) {
                    ball = cand;
                    found = true;
                }
            }
        }
        ball
    }

    // The direct recursion is faster for small point sets. Only the
    // top-level call can choose it, with a bounded number of frames.
    fn short<'a>(pts: &[&'a [f64]], n: usize, support: &mut Vec<&'a [f64]>, dim: usize) -> Ball {
        if n == 0 || support.len() == dim + 1 {
            return ball_of_support(support, dim);
        }
        let ball = short(pts, n - 1, support, dim);
        if contains(&ball, pts[n - 1]) {
            return ball;
        }
        support.push(pts[n - 1]);
        let with_pt = short(pts, n - 1, support, dim);
        support.pop();
        with_pt
    }

    // Same prefix order as welzl_f above.
    fn welzl<'a>(pts: &[&'a [f64]], support: &mut Vec<&'a [f64]>, dim: usize) -> Ball {
        let mut ball = ball_of_support(support, dim);
        if support.len() <= dim {
            for (i, &p) in pts.iter().enumerate() {
                if !contains(&ball, p) {
                    support.push(p);
                    ball = welzl(&pts[..i], support, dim);
                    support.pop();
                }
            }
        }
        ball
    }

    pub(super) fn min_enclosing_ball(points: &[f64], dim: usize, center: &mut [f64]) -> f64 {
        let mut local = memory_phase::capacity_repeat!(0.0f64, points.len(), (points.len()) as u64);
        for i in 0..points.len() / dim {
            for d in 0..dim {
                local[i * dim + d] = points[i * dim + d] - points[d];
            }
        }
        let ptrs: Vec<&[f64]> = memory_phase::capacity_collect!(local.chunks_exact(dim));
        let mut support: Vec<&[f64]> = memory_phase::capacity_vec!(dim + 1, (dim) as u64 + 1u64);
        let ball = if ptrs.len() < 512 {
            short(&ptrs, ptrs.len(), &mut support, dim)
        } else {
            welzl(&ptrs, &mut support, dim)
        };
        for d in 0..dim {
            center[d] = ball.center[d] + points[d];
        }
        ball.r2
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn both_prefix_orders_agree_across_the_cutoff() {
        for n in [511, 512, 513] {
            let pts: Vec<_> = (0..n * 3)
                .map(|i| f64::from((i * i + 3 * i) % 101))
                .collect();
            let mut expected = [0.; 3];
            let mut got = [0.; 3];
            let a = min_enclosing_ball(&pts, 3, &mut expected);
            let b = min_enclosing_ball_generic(&pts, 3, &mut got);
            assert_eq!(a.to_bits(), b.to_bits());
            assert_eq!(expected.map(f64::to_bits), got.map(f64::to_bits));
        }
    }

    #[test]
    fn a_large_cloud_uses_only_the_support_stack() {
        for dim in [3, 5] {
            let n = 100_000;
            let mut cloud = vec![0.; n * dim];
            cloud[0] = -1.;
            cloud[(n - 1) * dim] = 1.;
            let mut center = vec![0.; dim];
            assert_eq!(min_enclosing_ball(&cloud, dim, &mut center), 1.);
            assert_eq!(center, vec![0.; dim]);
        }
    }

    fn xorshift(seed: u64) -> impl FnMut() -> f64 {
        let mut s = seed;
        move || {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            (s >> 11) as f64 / 9007199254740992.0
        }
    }

    fn ball(points: &[f64], dim: usize) -> (Vec<f64>, f64) {
        let mut c = vec![0.0; dim];
        let r2 = min_enclosing_ball(points, dim, &mut c);
        (c, r2)
    }

    #[test]
    fn regular_tetrahedron() {
        let (c, r2) = ball(
            &[
                1.0, 1.0, 1.0, 1.0, -1.0, -1.0, -1.0, 1.0, -1.0, -1.0, -1.0, 1.0,
            ],
            3,
        );
        assert!((r2 - 3.0).abs() < 1e-12);
        assert!(c.iter().all(|x| x.abs() < 1e-12));
    }

    #[test]
    fn obtuse_triangle_is_its_long_edge() {
        let (c, r2) = ball(&[0.0, 0.0, 4.0, 0.0, 2.0, 0.5], 2);
        assert_eq!(r2, 4.0);
        assert_eq!(c, vec![2.0, 0.0]);
    }

    #[test]
    fn cross_polytope_4d_and_10d() {
        for dim in [4usize, 10] {
            let mut pts = Vec::new();
            for d in 0..dim {
                for s in [-1.0, 1.0] {
                    let mut p = vec![0.0; dim];
                    p[d] = s;
                    pts.extend_from_slice(&p);
                }
            }
            let (_, r2) = ball(&pts, dim);
            assert!((r2 - 1.0).abs() < 1e-12, "dim {dim}: {r2}");
        }
    }

    /// The stack form and the vector form give the same bits, on random and
    /// degenerate input (repeated points, lattices, flats).
    #[test]
    fn stack_and_vector_forms_agree_bit_for_bit() {
        let mut u = xorshift(17);
        for dim in 1..=MAX_FIXED {
            for n in 1..=20 {
                for kind in 0..4 {
                    let pts: Vec<f64> = (0..n * dim)
                        .map(|i| match kind {
                            0 => u(),
                            1 => (u() * 4.0).floor() / 4.0,
                            2 => {
                                if i % dim == 0 {
                                    u()
                                } else {
                                    0.5
                                }
                            }
                            _ => 1e6 + u(),
                        })
                        .collect();
                    let mut a = vec![0.0; dim];
                    let mut b = vec![0.0; dim];
                    let ra = min_enclosing_ball(&pts, dim, &mut a);
                    let rb = min_enclosing_ball_generic(&pts, dim, &mut b);
                    assert_eq!(ra.to_bits(), rb.to_bits(), "dim {dim} n {n} kind {kind}");
                    for d in 0..dim {
                        assert_eq!(a[d].to_bits(), b[d].to_bits());
                    }
                }
            }
        }
    }

    #[test]
    fn contains_every_point_and_no_support_ball_is_smaller() {
        let mut u = xorshift(7);
        for dim in 2..=9 {
            for n in 1..=9 {
                let pts: Vec<f64> = (0..n * dim).map(|_| u()).collect();
                let (c, r2) = ball(&pts, dim);
                for p in pts.chunks_exact(dim) {
                    let d2 = super::super::dist2(p, &c);
                    assert!(d2 <= r2 + 1e-10 * (d2 + r2.abs()));
                }
                let rows: Vec<&[f64]> = pts.chunks_exact(dim).collect();
                for mask in 1u32..(1 << n) {
                    if mask.count_ones() as usize > dim + 1 {
                        continue;
                    }
                    let sub: Vec<&[f64]> = (0..n)
                        .filter(|i| mask & (1 << i) != 0)
                        .map(|i| rows[i])
                        .collect();
                    let cand = generic::circumsphere(&sub, dim);
                    let inside = rows.iter().all(|p| {
                        let d2 = super::super::dist2(p, &cand.center);
                        d2 <= cand.r2 + 1e-10 * (d2 + cand.r2.abs())
                    });
                    if inside {
                        assert!(r2 <= cand.r2 * (1.0 + 1e-9) + 1e-15);
                    }
                }
            }
        }
    }
}
