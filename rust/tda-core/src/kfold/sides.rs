//! The circumsphere of an interval maximum's `A_on` and the `A_I` side
//! tests.
//!
//! `circumsphere` is the power sphere of `src/geom/spheres.hpp` for 1 to 4
//! points of weight 0, operation for operation (the same code as
//! `power_sphere` of the Čech/witness port, PR #38, which is not on this
//! branch; the two can become one once both have landed).

use crate::triangulation::exact;

/// `std::max(a, b)` on doubles: `a < b ? b : a` (keeps a NaN in `a` and
/// returns `a` of `-0.0` and `+0.0`).
#[inline(always)]
pub(super) fn cpp_max(a: f64, b: f64) -> f64 {
    if a < b {
        b
    } else {
        a
    }
}

/// `std::min(a, b)` on doubles: `b < a ? b : a`.
#[inline(always)]
pub(super) fn cpp_min(a: f64, b: f64) -> f64 {
    if b < a {
        b
    } else {
        a
    }
}

#[inline(always)]
fn dot(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline(always)]
fn sub(a: &[f64; 3], b: &[f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

#[inline(always)]
fn dist2(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    let d = sub(a, b);
    dot(&d, &d)
}

/// Gaussian elimination with partial pivoting on the leading `k x k` block,
/// rows swapped in place; `None` on success, else the column whose pivot is
/// at most `tol_factor` times its scale.
fn solve(
    a: &mut [[f64; 3]; 3],
    b: &mut [f64; 3],
    k: usize,
    col_scale: &[f64; 3],
    x: &mut [f64; 3],
    tol_factor: f64,
) -> Option<usize> {
    for col in 0..k {
        let mut piv = col;
        for r in col + 1..k {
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
        for r in col + 1..k {
            let f = a[r][col] / p;
            for c in col..k {
                let t = f * a[col][c];
                a[r][c] -= t;
            }
            let t = f * b[col];
            b[r] -= t;
        }
    }
    for col in (0..k).rev() {
        let mut s = b[col];
        for c in col + 1..k {
            s -= a[col][c] * x[c];
        }
        x[col] = s / a[col][col];
    }
    None
}

/// A point with a weight (the power sphere's input; the k-fold cover passes
/// weight 0).
#[derive(Clone, Copy, Debug, Default)]
pub(super) struct WeightedPoint {
    pub(super) p: [f64; 3],
    pub(super) w: f64,
}

/// The sphere orthogonal to 1 to 4 weighted points, centre in their affine
/// hull: `(centre, r2)`. For weight 0 the circumsphere (the diametral ball of
/// an edge, the point itself). A pivot at `1e-12` of its column's scale or
/// below marks a dependent point, which is dropped unless the reduced sphere
/// misses its constraint by more than `1e-6` of the scale (a sliver, solved
/// again with tolerance 0).
pub(super) fn power_sphere(wps: &[WeightedPoint]) -> ([f64; 3], f64) {
    let count = wps.len();
    debug_assert!((1..=4).contains(&count));
    let k = count - 1;
    let p0 = &wps[0].p;
    if k == 0 {
        return (*p0, -wps[0].w);
    }
    let mut v = [[0.0f64; 3]; 3];
    for i in 0..k {
        v[i] = sub(&wps[i + 1].p, p0);
    }
    let mut a = [[0.0f64; 3]; 3];
    let mut b = [0.0f64; 3];
    let mut lambda = [0.0f64; 3];
    let mut col_scale = [0.0f64; 3];
    let fill = |a: &mut [[f64; 3]; 3], b: &mut [f64; 3], col_scale: &mut [f64; 3]| {
        for i in 0..k {
            for j in 0..k {
                a[i][j] = 2.0 * dot(&v[i], &v[j]);
            }
            b[i] = dot(&v[i], &v[i]) - wps[i + 1].w + wps[0].w;
            col_scale[i] = a[i][i];
        }
    };
    let make_ball = |lambda: &[f64; 3]| {
        let mut centre = *p0;
        for i in 0..k {
            for c in 0..3 {
                centre[c] += lambda[i] * v[i][c];
            }
        }
        let r2 = dist2(&centre, p0) - wps[0].w;
        (centre, r2)
    };

    fill(&mut a, &mut b, &mut col_scale);
    let bad_col = match solve(&mut a, &mut b, k, &col_scale, &mut lambda, 1e-12) {
        None => return make_ball(&lambda),
        Some(c) => c,
    };
    let mut reduced = [WeightedPoint::default(); 3];
    let mut reduced_count = 0;
    for (i, wp) in wps.iter().enumerate() {
        if i != bad_col + 1 {
            reduced[reduced_count] = *wp;
            reduced_count += 1;
        }
    }
    let (s_centre, s_r2) = power_sphere(&reduced[..reduced_count]);
    let dropped = &wps[bad_col + 1];
    let residual = dist2(&dropped.p, &s_centre) - s_r2 - dropped.w;
    let mut scale = s_r2.abs() + dropped.w.abs();
    for &c in col_scale.iter().take(k) {
        scale = cpp_max(scale, c);
    }
    if residual.abs() <= 1e-6 * (if scale > 0.0 { scale } else { 1.0 }) {
        return (s_centre, s_r2);
    }
    fill(&mut a, &mut b, &mut col_scale);
    if solve(&mut a, &mut b, k, &col_scale, &mut lambda, 0.0).is_none() {
        return make_ball(&lambda);
    }
    (s_centre, s_r2)
}

/// Relative guard on the double side values before the exact path.
pub(super) const SIGN_GUARD: f64 = 1e-12;

/// The sign of `(b - a) . (c - a)` ("is the angle at a acute"): in double
/// when it clears the guard, exactly otherwise. The `|A_on| = 3` side test.
pub(super) fn dot_diff_sign(a: &[f64; 3], b: &[f64; 3], c: &[f64; 3]) -> i32 {
    let mut sum = 0.0f64;
    let mut mag = 0.0f64;
    for d in 0..3 {
        let t = (b[d] - a[d]) * (c[d] - a[d]);
        sum += t;
        mag += t.abs();
    }
    if sum.abs() > SIGN_GUARD * mag {
        return if sum > 0.0 { 1 } else { -1 };
    }
    exact::dot_diff_sign(a, b, c)
}

#[inline(always)]
fn cross(a: &[f64; 3], b: &[f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// The `|A_on| = 4` side test's polynomial in double: with
/// `u_i = q_{i+1} - q0`, `w0 = u1 x u2`, `w1 = u2 x u0`, `w2 = u0 x u1`,
/// `n = w0 + w1 + w2` and `det = u0 . w0`, the circumcentre of the four
/// points is on q0's side of the plane of the others iff
/// `2 det^2 - G > 0`, `G = sum_i |u_i|^2 (w_i . n)`. Returns the value and
/// the sum of the magnitudes of its terms.
pub(super) fn circumcentre_side_value(q: [&[f64; 3]; 4]) -> (f64, f64) {
    let u = [sub(q[1], q[0]), sub(q[2], q[0]), sub(q[3], q[0])];
    let w = [
        cross(&u[1], &u[2]),
        cross(&u[2], &u[0]),
        cross(&u[0], &u[1]),
    ];
    let mut n = [0.0f64; 3];
    for d in 0..3 {
        n[d] = w[0][d] + w[1][d] + w[2][d];
    }
    let det = dot(&u[0], &w[0]);
    let mut g = 0.0f64;
    let mut mag = 0.0f64;
    for i in 0..3 {
        let t = dot(&u[i], &u[i]) * dot(&w[i], &n);
        g += t;
        mag += t.abs();
    }
    (2.0 * det * det - g, 2.0 * det * det + mag)
}
