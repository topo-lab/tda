//! Affine rank detection, shared by the weighted alpha and Delaunay–Čech
//! builders (`archive/cpp:test/native/alpha_complex.hpp`'s `affine_frame`,
//! operation for operation).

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
/// 1074`): one multiplication by an exact power of two (two when `k > 1023`,
/// the first exact), so the result is `x * 2^k` rounded once (or infinite),
/// as `ldexp` gives it.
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

/// Affine rank detection (`[x, y, z, w]` per point, at least one point; the
/// weights are not read). Refuses a centring that overflows.
///
/// The frame of the C++ builders ([`frame_about`] the centroid): the rank is
/// decided on the centred coordinates times one power of two that brings the
/// largest into `[1, 2)` (since 2026-10-16, as the C++: the squared norms
/// overflowed from about 2^512 and underflowed below about 2^-537 on unscaled
/// coordinates); a power-of-two scale commutes with every rounding in the
/// normal range, so where nothing overflowed or underflowed the decision and
/// the directions are the bits of the unscaled computation.
///
/// Far from the origin the rounding of the centroid itself (about
/// `ulp(|x|)`) can exceed the flatness tolerance (`1e-22` of the squared
/// extent): three points 1e8 from the origin with an extent of 1 lie about
/// 1e-8 off any plane through the rounded centroid, and were called full
/// rank, so the triangulation had no tetrahedron and the builders refused
/// ("unexpected"), or two points a plane, which lost their edge. Since
/// 2026-10-16, when the centroid's rounding (at most `n * eps * max |x|` per
/// coordinate) can reach a hundredth of the tolerance, the rank is measured a
/// second time about point 0 (through which the affine hull passes exactly;
/// the differences `x_i - x_0` round relative to themselves), with the same
/// scale and the same tolerance, and capped at `n - 1`; where that rank
/// differs, the frame about point 0 is used. Everywhere else (the rounding
/// far below the tolerance, the two ranks equal, or a difference that
/// overflows) the centroid frame is kept, and with it every output of the
/// C++ builders, bit for bit.
pub fn affine_frame(coords: &[f64]) -> Result<AffineFrame, Error> {
    let n = coords.len() / 4;
    let mut c = [0.0f64; 3];
    for i in 0..n {
        for d in 0..3 {
            c[d] += coords[4 * i + d];
        }
    }
    for d in 0..3 {
        c[d] /= n as f64;
    }
    let mut largest = 0.0f64;
    let mut magnitude = 0.0f64;
    for i in 0..n {
        for d in 0..3 {
            let x = coords[4 * i + d] - c[d];
            if !x.is_finite() {
                return Err(centring_overflowed());
            }
            largest = cpp_max(largest, x.abs());
            magnitude = cpp_max(magnitude, coords[4 * i + d].abs());
        }
    }
    let shift = if largest > 0.0 { -ilogb(largest) } else { 0 };
    let (centroid, extent2) = frame_about(coords, c, shift, None);
    // The centroid's rounding, on the scale of the decision.
    let noise = ldexp(n as f64 * f64::EPSILON * magnitude, shift);
    if !(3.0 * noise * noise >= 1e-2 * (1e-22 * extent2)) {
        return Ok(centroid);
    }
    let anchor = [coords[0], coords[1], coords[2]];
    let (mut anchored, anchored_extent2) = frame_about(coords, anchor, shift, Some(extent2));
    anchored.rank = anchored.rank.min(n.saturating_sub(1) as u32);
    if anchored.rank == centroid.rank || !anchored_extent2.is_finite() {
        Ok(centroid)
    } else {
        Ok(anchored)
    }
}

fn centring_overflowed() -> Error {
    Error::InvalidInput(
        "input outside the range of the exact predicates: centring the coordinates overflowed \
         (coordinates near the largest double)"
            .into(),
    )
}

/// [`affine_frame`] for points on the x axis: every y and z coordinate is
/// `+0.0` (the bits 0), as in the padded input of the 1D Delaunay–Čech
/// builder. The same result, bit for bit (rank, centroid, directions, or the
/// same refusal), with the same operations on x and none on y and z, whose
/// terms are all `+0`. One pass less per frame: on such input the residual
/// after projecting out `e1 = (±1, +0, +0)` is `+0` for every point, so the
/// rank is 1 whenever a point lies off the centre and the residual pass is
/// skipped. That needs `|e1[0]| = 1` exactly, which holds (`sqrt(x * x) =
/// |x|` in binary floating point without underflow or overflow) and is
/// checked: otherwise the general [`frame_about`] runs.
pub fn affine_frame_x_axis(coords: &[f64]) -> Result<AffineFrame, Error> {
    let n = coords.len() / 4;
    debug_assert!(
        (0..n).all(|i| coords[4 * i + 1].to_bits() == 0 && coords[4 * i + 2].to_bits() == 0)
    );
    let mut cx = 0.0f64;
    for i in 0..n {
        cx += coords[4 * i];
    }
    // y and z: sums of +0 divided by n, +0.
    let c = [cx / n as f64, 0.0, 0.0];
    let mut largest = 0.0f64;
    let mut magnitude = 0.0f64;
    for i in 0..n {
        let x = coords[4 * i] - c[0];
        if !x.is_finite() {
            return Err(centring_overflowed());
        }
        // y and z add max(., +0), which changes nothing.
        largest = cpp_max(largest, x.abs());
        magnitude = cpp_max(magnitude, coords[4 * i].abs());
    }
    let shift = if largest > 0.0 { -ilogb(largest) } else { 0 };
    let (centroid, extent2) = frame_about_x_axis(coords, c, shift, None)
        .unwrap_or_else(|| frame_about(coords, c, shift, None));
    let noise = ldexp(n as f64 * f64::EPSILON * magnitude, shift);
    if !(3.0 * noise * noise >= 1e-2 * (1e-22 * extent2)) {
        return Ok(centroid);
    }
    let anchor = [coords[0], coords[1], coords[2]];
    let (mut anchored, anchored_extent2) = frame_about_x_axis(coords, anchor, shift, Some(extent2))
        .unwrap_or_else(|| frame_about(coords, anchor, shift, Some(extent2)));
    anchored.rank = anchored.rank.min(n.saturating_sub(1) as u32);
    if anchored.rank == centroid.rank || !anchored_extent2.is_finite() {
        Ok(centroid)
    } else {
        Ok(anchored)
    }
}

/// [`frame_about`] for points on the x axis about a centre `c` on it (`c[1]`
/// and `c[2]` are `+0`): the same frame and extent, or `None` where
/// `|e1[0]| != 1` (then the caller runs [`frame_about`]).
fn frame_about_x_axis(
    coords: &[f64],
    c: [f64; 3],
    shift: i32,
    extent2: Option<f64>,
) -> Option<(AffineFrame, f64)> {
    let n = coords.len() / 4;
    let mut fr = AffineFrame {
        c,
        ..AffineFrame::default()
    };
    let centered = |i: usize| ldexp(coords[4 * i] - c[0], shift);
    // The squared norm q0 * q0 + (+0) + (+0) is q0 * q0.
    let mut own_extent2 = 0.0f64;
    let mut arg = n;
    for i in 0..n {
        let q = centered(i);
        let norm2 = q * q;
        if norm2 > own_extent2 {
            own_extent2 = norm2;
            arg = i;
        }
    }
    let tol2 = 1e-22 * extent2.unwrap_or(own_extent2);
    debug_assert!(tol2 >= 0.0);
    if own_extent2 > 0.0 {
        let norm = own_extent2.sqrt();
        // centered(arg, 1) and centered(arg, 2) are +0, so e1 = (x, +0, +0).
        fr.e1 = [centered(arg) / norm, 0.0, 0.0];
        if fr.e1[0].abs() != 1.0 {
            return None;
        }
        // With e1 = (s, +0, +0), s = ±1: p = q0 * s exactly and q0 - p * s
        // = +0, the other two components +0 - (±0) = +0; every residual is
        // +0, not above tol2 >= 0, so the rank is 1 and e2 stays zero.
        fr.rank = 1;
    }
    Some((fr, own_extent2))
}

/// The frame about the point `c`: the directions of largest spread of the
/// points relative to `c`, on the differences times `2^shift`, and the
/// affine rank by the flatness tolerance (`1e-22` times the squared extent,
/// the largest squared scaled distance from `c`, or `extent2` when given).
/// Returns the frame (with `c` as its centre) and the extent it measured.
/// With the centroid and its shift this is the C++ builders' `affine_frame`,
/// operation for operation.
pub fn frame_about(
    coords: &[f64],
    c: [f64; 3],
    shift: i32,
    extent2: Option<f64>,
) -> (AffineFrame, f64) {
    let n = coords.len() / 4;
    let mut fr = AffineFrame {
        c,
        ..AffineFrame::default()
    };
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
    let own_extent2 = largest_residual(None, None, &mut arg);
    let tol2 = 1e-22 * extent2.unwrap_or(own_extent2);

    let mut rank = 0;
    if own_extent2 > 0.0 {
        rank = 1;
        let mut norm = own_extent2.sqrt();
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
    (fr, own_extent2)
}

/// The exact affine rank (0 to 3) of `[x, y, z, w]` rows (weights not
/// read), by exact predicates: rank 0 if every point is equal; rank 1 if
/// every point is on the line through point 0 and the first point that
/// differs from it (all three coordinate-plane orientations zero); rank 3 if
/// some point is off the plane through a non-collinear triple (`orient3d`).
/// No tolerance: the reference the rank detection above is checked against.
pub fn exact_affine_rank(coords: &[f64]) -> u32 {
    use crate::triangulation::orient2d;
    use crate::triangulation::predicates::orient3d;
    let n = coords.len() / 4;
    let p = |i: usize| [coords[4 * i], coords[4 * i + 1], coords[4 * i + 2]];
    let Some(a) = (1..n).find(|&i| p(i) != p(0)) else {
        return 0;
    };
    let collinear = |i: usize, j: usize, k: usize| {
        let (u, v, w) = (p(i), p(j), p(k));
        [(0, 1), (0, 2), (1, 2)]
            .iter()
            .all(|&(x, y)| orient2d(&[u[x], u[y]], &[v[x], v[y]], &[w[x], w[y]]) == 0)
    };
    let Some(b) = (1..n).find(|&k| !collinear(0, a, k)) else {
        return 1;
    };
    if (1..n).any(|k| orient3d(&p(0), &p(a), &p(b), &p(k)) != 0) {
        3
    } else {
        2
    }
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

    fn xorshift(seed: u64) -> impl FnMut() -> f64 {
        let mut s = seed;
        move || {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            (s >> 11) as f64 / 9007199254740992.0
        }
    }

    #[test]
    fn few_points_far_from_the_origin_get_their_exact_rank() {
        // Two or three points near 1e7 to 1.5e8 with an extent of about 1,
        // padded to 3D (z = 0 for 2D input) or tilted: the rank must be the
        // exact one, which is at most n - 1. Until 2026-10-16 the rounded
        // centroid made it 2 or 3.
        let mut u = xorshift(7);
        let mut fixed = 0;
        for off in [1e7, 3e7, 6.6e7, 1e8, 1.5e8] {
            for _ in 0..200 {
                for n in [2usize, 3] {
                    for planar in [false, true] {
                        let mut c = Vec::new();
                        for _ in 0..n {
                            let (x, y) = (off + u(), off + u());
                            let z = if planar { 0.0 } else { off + u() };
                            c.extend([x, y, z, 0.0]);
                        }
                        let exact = exact_affine_rank(&c);
                        assert!(exact < n as u32);
                        let fr = affine_frame(&c).unwrap();
                        assert_eq!(fr.rank, exact, "off {off} n {n} planar {planar}: {c:?}");
                        let mut cc = [0.0f64; 3];
                        for i in 0..n {
                            for d in 0..3 {
                                cc[d] += c[4 * i + d];
                            }
                        }
                        for d in 0..3 {
                            cc[d] /= n as f64;
                        }
                        if frame_about(&c, cc, 0, None).0.rank != exact {
                            fixed += 1;
                        }
                    }
                }
            }
        }
        // The centroid alone gets many of them wrong (the defect).
        assert!(fixed > 100, "{fixed}");
    }

    #[test]
    fn exactly_flat_dyadic_clouds_far_from_the_origin() {
        // Collinear and coplanar by construction (dyadic steps, exact sums).
        for off in [0.0, 1e4, 1e7, 1e8, 1.5e8] {
            let line: Vec<f64> = (0..6)
                .flat_map(|k| {
                    let k = f64::from(k);
                    [
                        off + 0.25 * k,
                        2.0 * off + 0.5 * k,
                        3.0 * off + 0.75 * k,
                        0.0,
                    ]
                })
                .collect();
            assert_eq!(exact_affine_rank(&line), 1);
            assert_eq!(affine_frame(&line).unwrap().rank, 1, "line at {off}");
            let plane: Vec<f64> = (0..5)
                .flat_map(|k| {
                    let (s, t) = (f64::from(k % 3), f64::from(k / 3));
                    [off + s, off + t, off + 0.5 * s + 0.25 * t, 0.0]
                })
                .collect();
            assert_eq!(exact_affine_rank(&plane), 2);
            assert_eq!(affine_frame(&plane).unwrap().rank, 2, "plane at {off}");
        }
    }

    #[test]
    fn thin_full_rank_clouds_stay_full_rank_and_thinner_ones_are_flat() {
        // A tetrahedron of extent about 1 (four points) or a cloud of 40,
        // with its last point (or a jitter) t off the plane: rank 3 for t
        // twice the flatness tolerance (1e-11 of the extent) and above, rank 2
        // below half of it, at every offset where t is representable. The
        // tolerance is the same on both sides of the fix; what changed is
        // that far from the origin the rounding of the centroid can no
        // longer decide it.
        for off in [0.0, 1e3, 1e5, 1e7, 1e8] {
            let ulp = if off == 0.0 { 0.0 } else { off * f64::EPSILON };
            for t in [1e-12, 4e-12, 3e-11, 1e-10, 1e-8, 1e-6, 1e-3] {
                if t < 64.0 * ulp {
                    continue;
                }
                let pts = [
                    [off, off, off],
                    [off + 1.0, off, off],
                    [off, off + 1.0, off],
                    [off + 0.25, off + 0.25, off + t],
                ];
                let c: Vec<f64> = pts.iter().flat_map(|p| [p[0], p[1], p[2], 0.0]).collect();
                assert_eq!(exact_affine_rank(&c), 3);
                let rank = affine_frame(&c).unwrap().rank;
                if t >= 2e-11 {
                    assert_eq!(rank, 3, "off {off} t {t}");
                } else if t <= 5e-12 {
                    assert_eq!(rank, 2, "off {off} t {t}");
                }
            }
        }
    }

    /// Bit-for-bit equality of two frames or of two refusals.
    fn same(a: &Result<AffineFrame, Error>, b: &Result<AffineFrame, Error>) -> bool {
        match (a, b) {
            (Ok(a), Ok(b)) => {
                let bits = |f: &AffineFrame| {
                    let mut v: Vec<u64> = vec![u64::from(f.rank)];
                    v.extend(f.c.iter().chain(&f.e1).chain(&f.e2).map(|x| x.to_bits()));
                    v
                };
                bits(a) == bits(b)
            }
            (Err(a), Err(b)) => a == b,
            _ => false,
        }
    }

    #[test]
    fn the_x_axis_frame_is_the_general_frame_bit_for_bit() {
        let mut u = xorshift(19);
        let mut anchored = 0;
        let mut cases = 0;
        for n in [1usize, 2, 3, 5, 64, 1000, 100_000] {
            for kind in 0..10 {
                let xs: Vec<f64> = (0..n)
                    .map(|i| match kind {
                        // distinct, around 0
                        0 => u() - 0.5,
                        // one position repeated (the centroid rounds off it)
                        1 => 0.1,
                        2 => 1e8 + 0.1,
                        // two positions
                        3 => [0.1, 0.3][i % 2],
                        // far from the origin, small extent
                        4 => 1.5e8 + u(),
                        5 => 6.6e7 + (u() * 8.0).floor() / 4.0,
                        // wide and tiny ranges, both signs, -0
                        6 => (u() - 0.5) * 1e300,
                        7 => (u() - 0.5) * 1e-300,
                        8 => [-0.0, 0.0, 5e-324, -5e-324][i % 4],
                        // the centring overflows: refused
                        _ => [1.7e308, -1.7e308, 1.7e308][i % 3],
                    })
                    .collect();
                let coords: Vec<f64> = xs.iter().flat_map(|&x| [x, 0.0, 0.0, 0.0]).collect();
                let want = affine_frame(&coords);
                let got = affine_frame_x_axis(&coords);
                assert!(
                    same(&got, &want),
                    "n {n} kind {kind}: {got:?} against {want:?}"
                );
                if let Ok(f) = want {
                    let mut centroid = 0.0f64;
                    for &x in &xs {
                        centroid += x;
                    }
                    if f.c[0].to_bits() != (centroid / n as f64).to_bits() {
                        anchored += 1;
                    }
                }
                cases += 1;
            }
        }
        // Some of them took the frame about point 0.
        assert!(anchored > 0, "{anchored} of {cases}");
    }
}
