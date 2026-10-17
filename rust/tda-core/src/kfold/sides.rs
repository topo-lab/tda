//! The `A_I` side tests of the interval sweep. (The circumsphere of an
//! interval maximum's `A_on` is [`crate::geometry::power_sphere`]'s, within
//! its accuracy contract since 2026-10-17; until then the same arithmetic as
//! the C++ `archive/cpp:test/native/spheres.hpp`.)

use crate::triangulation::exact;

#[inline(always)]
fn dot(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline(always)]
fn sub(a: &[f64; 3], b: &[f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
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

/// Absolute-value program for the degree-six polynomial, including the
/// coordinate subtractions and cancellation inside cross and dot products.
/// Used for large-radius supports, where the final terms' magnitudes alone
/// can underestimate the roundoff of an almost-flat configuration.
pub(super) fn circumcentre_side_magnitude(q: [&[f64; 3]; 4]) -> f64 {
    let u: [[f64; 3]; 3] =
        std::array::from_fn(|i| std::array::from_fn(|d| q[i + 1][d].abs() + q[0][d].abs()));
    let cross_mag = |a: &[f64; 3], b: &[f64; 3]| {
        [
            a[1] * b[2] + a[2] * b[1],
            a[2] * b[0] + a[0] * b[2],
            a[0] * b[1] + a[1] * b[0],
        ]
    };
    let w = [
        cross_mag(&u[1], &u[2]),
        cross_mag(&u[2], &u[0]),
        cross_mag(&u[0], &u[1]),
    ];
    let n = std::array::from_fn(|d| w[0][d] + w[1][d] + w[2][d]);
    let det = dot(&u[0], &w[0]);
    2.0 * det * det
        + (0..3)
            .map(|i| dot(&u[i], &u[i]) * dot(&w[i], &n))
            .sum::<f64>()
}
