//! Affine rank detection, shared by the weighted alpha and Delaunay–Čech
//! builders (`alpha_complex.hpp`'s `affine_frame`, operation for operation).

use crate::geometry::cpp_max;
use crate::Error;

/// The affine hull of a cloud as the triangulation stage sees it: its rank
/// (0 to 3), the centroid `c`, and orthonormal directions `e1` (rank >= 1)
/// and `e2` (rank >= 2). Directions thinner than ~1e-11 of the cloud extent
/// count as flat (exactly representable planes and lines have residual 0;
/// genuinely 3D slivers above this survive on the 3D path).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct AffineFrame {
    /// Affine rank, 0 to 3.
    pub rank: u32,
    /// Centroid, summed in index order.
    pub c: [f64; 3],
    /// First direction (rank >= 1).
    pub e1: [f64; 3],
    /// Second direction (rank >= 2).
    pub e2: [f64; 3],
}

impl AffineFrame {
    /// Coordinate `d` of point `i` of `coords` (`[x, y, z, w]` per point),
    /// centred.
    #[inline(always)]
    pub fn centered(&self, coords: &[f64], i: usize, d: usize) -> f64 {
        coords[4 * i + d] - self.c[d]
    }

    /// The coordinate of point `i` along `e1`, as the 2D and 1D paths
    /// triangulate it.
    #[inline(always)]
    pub fn along_e1(&self, coords: &[f64], i: usize) -> f64 {
        self.centered(coords, i, 0) * self.e1[0]
            + self.centered(coords, i, 1) * self.e1[1]
            + self.centered(coords, i, 2) * self.e1[2]
    }

    /// The coordinate of point `i` along `e2`.
    #[inline(always)]
    pub fn along_e2(&self, coords: &[f64], i: usize) -> f64 {
        self.centered(coords, i, 0) * self.e2[0]
            + self.centered(coords, i, 1) * self.e2[1]
            + self.centered(coords, i, 2) * self.e2[2]
    }
}

/// C's `ilogb` for a finite non-zero `x`: the exponent of its leading bit.
fn ilogb(x: f64) -> i32 {
    let bits = x.to_bits();
    let e = ((bits >> 52) & 0x7ff) as i32;
    if e > 0 {
        e - 1023
    } else {
        let m = bits & ((1u64 << 52) - 1);
        -1074 + (63 - m.leading_zeros() as i32)
    }
}

/// C's `ldexp(x, k)` for the shifts of [`affine_frame`] (`-1023 <= k <=
/// 1074`, results at most 2 in magnitude): one multiplication by an exact
/// power of two (two when `k > 1023`, each exact), so the result is `x * 2^k`
/// rounded once, as `ldexp` gives it.
fn ldexp(x: f64, k: i32) -> f64 {
    let pow2 = |k: i32| {
        if k >= -1022 {
            f64::from_bits(((k + 1023) as u64) << 52)
        } else {
            f64::from_bits(1u64 << (k + 1074))
        }
    };
    if k > 1023 {
        x * pow2(k - 1023) * pow2(1023)
    } else {
        x * pow2(k)
    }
}

/// Affine rank detection on centred coordinates (`[x, y, z, w]` per point,
/// at least one point; the weights are not read). Refuses a centring that
/// overflows.
///
/// The rank is decided on the centred coordinates times one power of two
/// that brings the largest into `[1, 2)` (since 2026-10-16, as the C++: the
/// squared norms overflowed from about 2^512 and underflowed below about
/// 2^-537 on unscaled coordinates); a power-of-two scale commutes with every
/// rounding in the normal range, so where nothing overflowed or underflowed
/// the decision and the directions are the bits of the unscaled computation.
pub fn affine_frame(coords: &[f64]) -> Result<AffineFrame, Error> {
    let n = coords.len() / 4;
    let mut fr = AffineFrame::default();
    for i in 0..n {
        for d in 0..3 {
            fr.c[d] += coords[4 * i + d];
        }
    }
    for d in 0..3 {
        fr.c[d] /= n as f64;
    }
    let c = fr.c;
    let mut largest = 0.0f64;
    for i in 0..n {
        for d in 0..3 {
            let x = coords[4 * i + d] - c[d];
            if !x.is_finite() {
                return Err(Error::InvalidInput(
                    "input outside the range of the exact predicates: centring the coordinates overflowed \
                     (coordinates near the largest double)"
                        .into(),
                ));
            }
            largest = cpp_max(largest, x.abs());
        }
    }
    let shift = if largest > 0.0 { -ilogb(largest) } else { 0 };
    let centered = |i: usize, d: usize| ldexp(coords[4 * i + d] - c[d], shift);

    // The largest squared residual after projecting out e1 and e2 (when
    // given), and the first point that attains it (n if none is positive).
    let largest_residual = |e1: Option<&[f64; 3]>, e2: Option<&[f64; 3]>, arg: &mut usize| {
        let mut best = 0.0f64;
        *arg = n;
        for i in 0..n {
            let mut q = [centered(i, 0), centered(i, 1), centered(i, 2)];
            if let Some(e1) = e1 {
                let p = q[0] * e1[0] + q[1] * e1[1] + q[2] * e1[2];
                for d in 0..3 {
                    q[d] -= p * e1[d];
                }
            }
            if let Some(e2) = e2 {
                let p = q[0] * e2[0] + q[1] * e2[1] + q[2] * e2[2];
                for d in 0..3 {
                    q[d] -= p * e2[d];
                }
            }
            let norm2 = q[0] * q[0] + q[1] * q[1] + q[2] * q[2];
            if norm2 > best {
                best = norm2;
                *arg = i;
            }
        }
        best
    };

    let mut arg = 0usize;
    let extent2 = largest_residual(None, None, &mut arg);
    let tol2 = 1e-22 * extent2;

    let mut rank = 0;
    if extent2 > 0.0 {
        rank = 1;
        let mut norm = extent2.sqrt();
        for d in 0..3 {
            fr.e1[d] = centered(arg, d) / norm;
        }
        let e1 = fr.e1;
        let r2 = largest_residual(Some(&e1), None, &mut arg);
        if r2 > tol2 {
            rank = 2;
            let mut q = [centered(arg, 0), centered(arg, 1), centered(arg, 2)];
            let p = q[0] * e1[0] + q[1] * e1[1] + q[2] * e1[2];
            for d in 0..3 {
                q[d] -= p * e1[d];
            }
            norm = (q[0] * q[0] + q[1] * q[1] + q[2] * q[2]).sqrt();
            for d in 0..3 {
                fr.e2[d] = q[d] / norm;
            }
            let e2 = fr.e2;
            if largest_residual(Some(&e1), Some(&e2), &mut arg) > tol2 {
                rank = 3;
            }
        }
    }
    fr.rank = rank;
    Ok(fr)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn pad(points: &[[f64; 3]]) -> Vec<f64> {
        points
            .iter()
            .flat_map(|p| [p[0], p[1], p[2], 0.0])
            .collect()
    }

    #[test]
    fn ranks_of_simple_clouds() {
        assert_eq!(affine_frame(&pad(&[[1.0, 2.0, 3.0]; 4])).unwrap().rank, 0);
        assert_eq!(
            affine_frame(&pad(&[[0.0, 0.0, 0.0], [1.0, 2.0, 3.0], [2.0, 4.0, 6.0]]))
                .unwrap()
                .rank,
            1
        );
        assert_eq!(
            affine_frame(&pad(&[
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [1.0, 1.0, 0.0]
            ]))
            .unwrap()
            .rank,
            2
        );
        assert_eq!(
            affine_frame(&pad(&[
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [0.0, 0.0, 1.0]
            ]))
            .unwrap()
            .rank,
            3
        );
        // Thinner than 1e-11 of the extent: flat.
        assert_eq!(
            affine_frame(&pad(&[
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [0.5, 0.5, 1e-13]
            ]))
            .unwrap()
            .rank,
            2
        );
        assert_eq!(
            affine_frame(&pad(&[
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [0.5, 0.5, 1e-9]
            ]))
            .unwrap()
            .rank,
            3
        );
    }

    #[test]
    fn a_nan_coordinate_is_refused() {
        // Its centred coordinates are NaN: refused as a centring that
        // overflowed, as the C++ since 2026-10-16 (the builders refuse
        // non-finite input before they get here).
        let mut c = pad(&[
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
        ]);
        c[5] = f64::NAN;
        assert!(affine_frame(&c).is_err());
    }
}
