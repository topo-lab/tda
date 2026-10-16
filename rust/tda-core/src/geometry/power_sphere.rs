//! The power sphere of 1 to 4 weighted points in 3D, ported from
//! `src/geom/spheres.hpp` (later `test/native/spheres.hpp`, the oracle;
//! `archive/cpp:test/native/spheres.hpp` since 2026-10-16, its recorded
//! outputs in `tests/fixtures/alpha_native/` and `geometry_witness/`)
//! operation for operation. Until 2026-10-16 the C++ weighted alpha and
//! k-fold oracles called it through the C ABI (`tda_power_sphere`).
//!
//! The sphere orthogonal to the points, center in their affine hull:
//! `|c - p_i|^2 = r2 + w_i` for every point (a weight acts as a squared
//! radius, as in GUDHI's and CGAL's weighted alpha complexes; `r2` may be
//! negative). For weight 0 it is the circumsphere, the diametral ball of an
//! edge, or the point itself. With `v_i = p_i - p_0` it solves
//! `2 (v_i . v_j) lambda_j = |v_i|^2 - w_i + w_0` by Gaussian elimination with
//! partial pivoting. A pivot at `1e-12` of its column's scale or below marks
//! the point of that column as dependent; it is dropped unless the reduced
//! sphere misses its constraint by more than `1e-6` of the scale, in which
//! case the system had full rank (a sliver: huge but well-defined) and is
//! solved again with tolerance 0. The 3D smallest enclosing ball of the same
//! header had no caller in the module and was not ported (it stays in the
//! oracle).

use super::cpp_max;
use crate::Error;

/// A point with a weight (a squared radius). `#[repr(C)]`: four doubles, the
/// layout of the C++ `WeightedPoint`.
#[repr(C)]
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct WeightedPoint {
    /// Coordinates.
    pub p: [f64; 3],
    /// Weight.
    pub w: f64,
}

/// A sphere: center and squared radius (may be negative). `#[repr(C)]`: four
/// doubles, the layout of the C++ `Ball`.
#[repr(C)]
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Sphere {
    /// Center.
    pub center: [f64; 3],
    /// Squared radius.
    pub r2: f64,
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

/// Elimination with partial pivoting on the leading `K x K` block, rows
/// swapped in place; `None` on success. `K` is a constant, as the C++'s
/// `solve_k<K>`, so the loops unroll; the operations and their order are
/// those of a loop over a runtime `k`.
#[inline(always)]
fn solve<const K: usize>(
    a: &mut [[f64; 3]; 3],
    b: &mut [f64; 3],
    col_scale: &[f64; 3],
    x: &mut [f64; 3],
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
    for col in (0..K).rev() {
        let mut s = b[col];
        for c in col + 1..K {
            s -= a[col][c] * x[c];
        }
        x[col] = s / a[col][col];
    }
    None
}

/// The power sphere of 1 to 4 weighted points (see the module
/// documentation). Refuses any other count with the C++ message.
pub fn power_sphere(wps: &[WeightedPoint]) -> Result<Sphere, Error> {
    if wps.is_empty() || wps.len() > 4 {
        return Err(Error::InvalidInput(
            "power_sphere: need 1 to 4 points".to_string(),
        ));
    }
    Ok(sphere(wps))
}

/// [`power_sphere`] without the count check (1 to 4 points, else a panic):
/// for the weighted alpha sweep, which only asks for simplices of 1 to 4
/// vertices.
pub(crate) fn sphere(wps: &[WeightedPoint]) -> Sphere {
    match wps.len() - 1 {
        0 => Sphere {
            center: wps[0].p,
            r2: -wps[0].w,
        },
        1 => sphere_k::<1>(wps),
        2 => sphere_k::<2>(wps),
        _ => sphere_k::<3>(wps),
    }
}

/// [`sphere`] of `K + 1` points (`1 <= K <= 3`).
#[inline(always)]
fn sphere_k<const K: usize>(wps: &[WeightedPoint]) -> Sphere {
    let p0 = &wps[0].p;
    let mut v = [[0.0f64; 3]; 3];
    for i in 0..K {
        v[i] = sub(&wps[i + 1].p, p0);
    }
    let mut a = [[0.0f64; 3]; 3];
    let mut b = [0.0f64; 3];
    let mut lambda = [0.0f64; 3];
    let mut col_scale = [0.0f64; 3];
    let fill = |a: &mut [[f64; 3]; 3], b: &mut [f64; 3], col_scale: &mut [f64; 3]| {
        for i in 0..K {
            for j in 0..K {
                a[i][j] = 2.0 * dot(&v[i], &v[j]);
            }
            b[i] = dot(&v[i], &v[i]) - wps[i + 1].w + wps[0].w;
            col_scale[i] = a[i][i];
        }
    };
    let make_ball = |lambda: &[f64; 3]| {
        let mut center = *p0;
        for i in 0..K {
            for c in 0..3 {
                center[c] += lambda[i] * v[i][c];
            }
        }
        let r2 = dist2(&center, p0) - wps[0].w;
        Sphere { center, r2 }
    };

    fill(&mut a, &mut b, &mut col_scale);
    let bad_col = match solve::<K>(&mut a, &mut b, &col_scale, &mut lambda, 1e-12) {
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
    let s = sphere(&reduced[..reduced_count]);
    let dropped = &wps[bad_col + 1];
    let residual = dist2(&dropped.p, &s.center) - s.r2 - dropped.w;
    let mut scale = s.r2.abs() + dropped.w.abs();
    for &c in col_scale.iter().take(K) {
        scale = cpp_max(scale, c);
    }
    if residual.abs() <= 1e-6 * (if scale > 0.0 { scale } else { 1.0 }) {
        return s;
    }
    fill(&mut a, &mut b, &mut col_scale);
    if solve::<K>(&mut a, &mut b, &col_scale, &mut lambda, 0.0).is_none() {
        return make_ball(&lambda);
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    fn wp(x: f64, y: f64, z: f64, w: f64) -> WeightedPoint {
        WeightedPoint { p: [x, y, z], w }
    }

    #[test]
    fn one_point_is_itself_at_minus_its_weight() {
        let s = power_sphere(&[wp(1.0, 2.0, 3.0, 0.25)]).unwrap();
        assert_eq!(s.center, [1.0, 2.0, 3.0]);
        assert_eq!(s.r2, -0.25);
    }

    #[test]
    fn unweighted_tetrahedron_is_its_circumsphere() {
        let s = power_sphere(&[
            wp(1.0, 1.0, 1.0, 0.0),
            wp(1.0, -1.0, -1.0, 0.0),
            wp(-1.0, 1.0, -1.0, 0.0),
            wp(-1.0, -1.0, 1.0, 0.0),
        ])
        .unwrap();
        assert!((s.r2 - 3.0).abs() < 1e-12);
        assert!(s.center.iter().all(|c| c.abs() < 1e-12));
    }

    #[test]
    fn orthogonal_to_weighted_points() {
        let pts = [
            wp(0.0, 0.0, 0.0, 0.1),
            wp(1.0, 0.0, 0.0, 0.3),
            wp(0.0, 1.0, 0.2, 0.0),
            wp(0.3, 0.2, 1.0, 0.05),
        ];
        for n in 1..=4 {
            let s = power_sphere(&pts[..n]).unwrap();
            for p in &pts[..n] {
                let r = dist2(&p.p, &s.center) - s.r2 - p.w;
                assert!(r.abs() < 1e-12, "n {n}: residual {r}");
            }
        }
    }

    /// A dependent third point whose weight dominates: the reduced sphere
    /// (of the first two) misses the dropped point's constraint by 1.5,
    /// within `1e-6` of `|r2| + |w|` (about 2e6) but not of `|r2|` or of a
    /// column scale (at most 8). The point is dropped; scaling by `|r2|`
    /// alone (mutant P2 of report 07) solves the nearly singular system
    /// again and returns a sphere about 2.5e6 away.
    #[test]
    fn the_dropped_weight_counts_in_the_residual_scale() {
        let p0 = wp(0.0, 0.0, 0.0, 1e6);
        let p1 = wp(1.0, 0.0, 0.0, 1e6);
        let reduced = power_sphere(&[p0, p1]).unwrap();
        assert_eq!((reduced.center, reduced.r2), ([0.5, 0.0, 0.0], -999_999.75));
        let mut p2 = wp(2.0, 1e-7, 0.0, 0.0);
        p2.w = dist2(&p2.p, &reduced.center) - reduced.r2 - 1.5;
        assert_eq!(dist2(&p2.p, &reduced.center) - reduced.r2 - p2.w, 1.5);
        let s = power_sphere(&[p0, p1, p2]).unwrap();
        assert_eq!(s, reduced);
    }

    #[test]
    fn collinear_triple_drops_the_dependent_point() {
        let s = power_sphere(&[
            wp(0.0, 0.0, 0.0, 0.0),
            wp(2.0, 0.0, 0.0, 0.0),
            wp(1.0, 0.0, 0.0, 0.0),
        ])
        .unwrap();
        assert_eq!(s.center, [1.0, 0.0, 0.0]);
        assert_eq!(s.r2, 1.0);
    }

    #[test]
    fn refuses_zero_or_five_points() {
        let five = [WeightedPoint::default(); 5];
        for n in [0usize, 5] {
            assert_eq!(
                power_sphere(&five[..n]),
                Err(Error::InvalidInput(
                    "power_sphere: need 1 to 4 points".to_string()
                ))
            );
        }
    }
}
