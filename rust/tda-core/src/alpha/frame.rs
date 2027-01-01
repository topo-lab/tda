//! The exact affine rank of a cloud and the coordinates its lower-rank
//! triangulations use, shared by the weighted alpha and Delaunay–Čech
//! builders.
//!
//! The rank is exact, by exact predicates, and a coplanar (collinear) cloud is triangulated in two
//! (one) of its own coordinates, with the heights of the points in space:
//! no projection is rounded.

use crate::geometry::exact_int::{low_exponent, Int};
use crate::triangulation::orient2d;
use crate::triangulation::predicates::orient3d;

/// The affine hull of a cloud, exactly: its rank (0 to 3) and, for rank 1
/// and 2, the coordinates the lower-rank triangulation reads.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct ExactFrame {
    /// Affine rank, 0 to 3.
    pub rank: u32,
    /// Rank 2: the two coordinates (of 0, 1, 2) in which the plane is the
    /// graph of an affine function, the dropped one being where the normal
    /// has its largest component, so that the projection onto them is one
    /// to one on the plane. Rank 1: `axes[0]` is the coordinate that varies
    /// most along the line (it is then a monotone affine parameter of the
    /// line). Unused otherwise.
    pub axes: [usize; 2],
}

/// Exact orientation tests on the input's points: in doubles scaled by a
/// power of two (the predicates' expansions are exact there, as in the
/// triangulations' `exact_range_scale`), or in arbitrary-precision integers
/// when the scaled coordinates' lowest set bits are too far apart for that.
enum Points {
    Scaled(Vec<[f64; 3]>),
    Integers(Vec<[Int; 3]>),
}

impl Points {
    fn new(coords: &[f64]) -> Points {
        use crate::triangulation::{exponent, lowest_bit, times_pow2};
        let n = coords.len() / 4;
        let raw = |i: usize| [coords[4 * i], coords[4 * i + 1], coords[4 * i + 2]];
        let mut max = 0.0f64;
        let mut low = [i32::MAX; 3];
        for i in 0..n {
            for (d, &x) in raw(i).iter().enumerate() {
                max = max.max(x.abs());
                if x != 0.0 {
                    low[d] = low[d].min(lowest_bit(x));
                }
            }
        }
        let s = if max > 0.0 { -exponent(max) } else { 0 };
        let low: Vec<i32> = memory_phase::capacity_collect!(low
            .iter()
            .map(|&b| if b == i32::MAX { 0 } else { b + s }));
        // Every scaled coordinate exact, and every product of three
        // coordinate differences (or of two) representable.
        if low.iter().all(|&b| b >= -1074) && low.iter().sum::<i32>() >= -1074 {
            Points::Scaled(memory_phase::capacity_collect!(
                (0..n).map(|i| raw(i).map(|x| times_pow2(x, s)))
            ))
        } else {
            let e = (0..n)
                .flat_map(raw)
                .filter(|&x| x != 0.0)
                .map(low_exponent)
                .min()
                .unwrap_or(0);
            Points::Integers(memory_phase::capacity_collect!(
                (0..n).map(|i| raw(i).map(|x| Int::from_f64_at(x, e)))
            ))
        }
    }

    /// The sign of the 2D orientation of points i, j, k on coordinates
    /// (x, y).
    fn orient2(&self, (x, y): (usize, usize), i: usize, j: usize, k: usize) -> i32 {
        match self {
            Points::Scaled(p) => orient2d(
                &[p[i][x], p[i][y]],
                &[p[j][x], p[j][y]],
                &[p[k][x], p[k][y]],
            ),
            Points::Integers(p) => {
                let (a, b) = (p[j][x].sub(&p[i][x]), p[j][y].sub(&p[i][y]));
                let (c, d) = (p[k][x].sub(&p[i][x]), p[k][y].sub(&p[i][y]));
                a.mul(&d).sub(&b.mul(&c)).signum()
            }
        }
    }

    /// Whether some point is off the plane through points i, j, k (not
    /// collinear). In doubles, the normal n = (p_j - p_i) x (p_k - p_i) is
    /// computed once as expansions. If it is along an axis, that coordinate
    /// decides. Else the filtered orientation decides most points off the
    /// plane at once; for the others (all of them on a coplanar cloud) the
    /// exact sign of n . (p - p_i) costs less than an exact orientation.
    fn off_plane(&self, i: usize, j: usize, k: usize, n: usize) -> bool {
        use crate::triangulation::expansion::fixed::{diff, mul2, negate, sign, sum};
        let Points::Scaled(p) = self else {
            return (0..n).any(|l| self.orient3(i, j, k, l) != 0);
        };
        let d = |q: usize, c: usize| {
            let mut e = [0.0; 2];
            let m = diff(p[q][c], p[i][c], &mut e);
            (e, m)
        };
        // n_c = u_a v_b - u_b v_a for (a, b) the other two axes, in cyclic order.
        let mut normal = [([0.0f64; 16], 0usize); 3];
        for (c, &(x, y)) in [(1usize, 2usize), (2, 0), (0, 1)].iter().enumerate() {
            let (ux, nux) = d(j, x);
            let (uy, nuy) = d(j, y);
            let (vx, nvx) = d(k, x);
            let (vy, nvy) = d(k, y);
            let (mut t1, mut t2, mut tmp) = ([0.0; 8], [0.0; 8], [0.0; 8]);
            let a = mul2(&ux[..nux], &vy[..nvy], &mut t1, &mut tmp);
            let b = mul2(&uy[..nuy], &vx[..nvx], &mut t2, &mut tmp);
            negate(&mut t2[..b]);
            normal[c].1 = sum(&t1[..a], &t2[..b], &mut normal[c].0);
        }
        // (Every cloud given in two coordinates is on such a plane.)
        let zero = |c: usize| sign(&normal[c].0[..normal[c].1]) == 0;
        if let Some(axis) = (0..3).find(|&axis| (0..3).all(|c| c == axis || zero(c))) {
            return p.iter().any(|q| q[axis] != p[i][axis]);
        }
        (0..n).any(|l| {
            if let Some(s) =
                crate::triangulation::predicates::orient3d_filter(&p[i], &p[j], &p[k], &p[l])
            {
                return s != 0;
            }
            let mut terms = [([0.0f64; 64], 0usize); 3];
            let mut tmp = [0.0f64; 64];
            for c in 0..3 {
                let (e, m) = d(l, c);
                terms[c].1 = mul2(
                    &normal[c].0[..normal[c].1],
                    &e[..m],
                    &mut terms[c].0,
                    &mut tmp,
                );
            }
            let mut s12 = [0.0f64; 128];
            let n12 = sum(
                &terms[0].0[..terms[0].1],
                &terms[1].0[..terms[1].1],
                &mut s12,
            );
            let mut all = [0.0f64; 192];
            let na = sum(&s12[..n12], &terms[2].0[..terms[2].1], &mut all);
            sign(&all[..na]) != 0
        })
    }

    /// The sign of the 3D orientation of points i, j, k, l.
    fn orient3(&self, i: usize, j: usize, k: usize, l: usize) -> i32 {
        match self {
            Points::Scaled(p) => orient3d(&p[i], &p[j], &p[k], &p[l]),
            Points::Integers(p) => {
                let r = |q: usize| -> [Int; 3] { std::array::from_fn(|d| p[q][d].sub(&p[i][d])) };
                let (a, b, c) = (r(j), r(k), r(l));
                let m1 = b[1].mul(&c[2]).sub(&b[2].mul(&c[1]));
                let m2 = a[1].mul(&c[2]).sub(&a[2].mul(&c[1]));
                let m3 = a[1].mul(&b[2]).sub(&a[2].mul(&b[1]));
                a[0].mul(&m1)
                    .sub(&b[0].mul(&m2))
                    .add(&c[0].mul(&m3))
                    .signum()
            }
        }
    }
}

fn point(coords: &[f64], i: usize) -> [f64; 3] {
    [coords[4 * i], coords[4 * i + 1], coords[4 * i + 2]]
}

/// The exact affine rank of `[x, y, z, w]` rows (weights not read), by
/// exact predicates, and the coordinates of the lower-rank paths (see
/// [`ExactFrame`]): rank 0 if every point is equal; rank 1 if every point
/// is on the line through point 0 and the first point that differs from it
/// (all three coordinate-plane orientations zero); rank 3 if some point is
/// off the plane through point 0 and the first triple that is not
/// collinear (`orient3d`), else 2. On a full-rank cloud this usually
/// stops at its fourth point; a coplanar cloud costs one exact sign per
/// point, or one comparison if its plane is across an axis.
pub fn exact_frame(coords: &[f64]) -> ExactFrame {
    let n = coords.len() / 4;
    let p = |i: usize| point(coords, i);
    let Some(a) = (1..n).find(|&i| p(i) != p(0)) else {
        return ExactFrame::default();
    };
    let pts = Points::new(coords);
    // The 2D orientation of (p0, pa, q) on the coordinates other than `k`.
    const OTHER: [(usize, usize); 3] = [(1, 2), (2, 0), (0, 1)];
    let minor = |k: usize, q: usize| pts.orient2(OTHER[k], 0, a, q);
    let Some(b) = (1..n).find(|&i| (0..3).any(|k| minor(k, i) != 0)) else {
        // A line: the coordinate along which it varies most.
        let (p0, pa) = (p(0), p(a));
        let d: Vec<f64> = memory_phase::capacity_collect!((0..3).map(|k| (pa[k] - p0[k]).abs()));
        let axis = (0..3).fold(0, |m, k| if d[k] > d[m] { k } else { m });
        return ExactFrame {
            rank: 1,
            axes: [axis, (axis + 1) % 3],
        };
    };
    if pts.off_plane(0, a, b, n) {
        return ExactFrame {
            rank: 3,
            axes: [0, 1],
        };
    }
    // A plane: drop the coordinate where the normal (pa - p0) x (pb - p0)
    // has its largest component, by an estimate in doubles (on the scaled
    // differences, which do not underflow), taking the first in that order
    // whose exact minor is nonzero (one is).
    let (p0, pa, pb) = match &pts {
        Points::Scaled(q) => (q[0], q[a], q[b]),
        Points::Integers(_) => (p(0), p(a), p(b)),
    };
    let u = [pa[0] - p0[0], pa[1] - p0[1], pa[2] - p0[2]];
    let v = [pb[0] - p0[0], pb[1] - p0[1], pb[2] - p0[2]];
    let normal = [
        (u[1] * v[2] - u[2] * v[1]).abs(),
        (u[2] * v[0] - u[0] * v[2]).abs(),
        (u[0] * v[1] - u[1] * v[0]).abs(),
    ];
    let mut by_size = [0usize, 1, 2];
    by_size.sort_by(|&i, &j| normal[j].total_cmp(&normal[i]).then(i.cmp(&j)));
    let dropped = by_size
        .into_iter()
        .find(|&k| minor(k, b) != 0)
        .expect("a non-collinear triple has a nonzero minor");
    let (x, y) = OTHER[dropped];
    ExactFrame {
        rank: 2,
        axes: if x < y { [x, y] } else { [y, x] },
    }
}

/// [`exact_frame`] for points on the x axis (every y and z `+0`, as the 1D
/// Delaunay–Čech builder pads them): rank 0 when every x is equal, else
/// rank 1 along x. No orientation test.
pub fn exact_frame_x_axis(coords: &[f64]) -> ExactFrame {
    let n = coords.len() / 4;
    debug_assert!(
        (0..n).all(|i| coords[4 * i + 1].to_bits() == 0 && coords[4 * i + 2].to_bits() == 0)
    );
    if (1..n).any(|i| coords[4 * i] != coords[0]) {
        ExactFrame {
            rank: 1,
            axes: [0, 1],
        }
    } else {
        ExactFrame::default()
    }
}

/// The exact affine rank (0 to 3) of `[x, y, z, w]` rows: the rank of
/// [`exact_frame`].
pub fn exact_affine_rank(coords: &[f64]) -> u32 {
    exact_frame(coords).rank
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
        assert_eq!(exact_affine_rank(&pad(&[[1.0, 2.0, 3.0]; 4])), 0);
        assert_eq!(
            exact_affine_rank(&pad(&[[0.0, 0.0, 0.0], [1.0, 2.0, 3.0], [2.0, 4.0, 6.0]])),
            1
        );
        let square = pad(&[
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [1.0, 1.0, 0.0],
        ]);
        assert_eq!(exact_frame(&square).rank, 2);
        assert_eq!(exact_frame(&square).axes, [0, 1]);
        assert_eq!(
            exact_affine_rank(&pad(&[
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [0.0, 0.0, 1.0]
            ])),
            3
        );
        // A plane across each axis, its last point on it and just off it.
        for axis in 0..3 {
            for (last, rank) in [(0.1, 2), (0.1f64.next_up(), 3)] {
                let points = [[0.0, 0.0], [1.0, 0.3], [0.2, 0.7], [0.5, 0.9], [3.0, 2.0]];
                let mut cloud = points.map(|[u, v]| [0.1, u, v]);
                cloud[4][0] = last;
                cloud.iter_mut().for_each(|p| p.rotate_right(axis));
                assert_eq!(exact_affine_rank(&pad(&cloud)), rank, "{cloud:?}");
            }
        }
        // However thin: full rank.
        for t in [1e-13, 1e-30, 1e-300] {
            assert_eq!(
                exact_affine_rank(&pad(&[
                    [0.0, 0.0, 0.0],
                    [1.0, 0.0, 0.0],
                    [0.0, 1.0, 0.0],
                    [0.5, 0.5, t]
                ])),
                3
            );
        }
    }

    #[test]
    fn the_axes_of_a_plane_drop_the_largest_normal_component() {
        // z = x + 2 y: normal (1, 2, -1), drop y.
        let p = pad(&[
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 1.0],
            [0.0, 1.0, 2.0],
            [1.0, 1.0, 3.0],
        ]);
        assert_eq!(
            exact_frame(&p),
            ExactFrame {
                rank: 2,
                axes: [0, 2]
            }
        );
        // x = 3 (normal along x): drop x.
        let p = pad(&[
            [3.0, 0.0, 0.0],
            [3.0, 1.0, 0.0],
            [3.0, 0.0, 1.0],
            [3.0, 5.0, 7.0],
        ]);
        assert_eq!(
            exact_frame(&p),
            ExactFrame {
                rank: 2,
                axes: [1, 2]
            }
        );
        // A line mostly along z.
        let l = pad(&[[0.0, 0.0, 0.0], [1.0, 2.0, 3.0], [2.0, 4.0, 6.0]]);
        assert_eq!(exact_frame(&l).axes[0], 2);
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
            let plane: Vec<f64> = (0..5)
                .flat_map(|k| {
                    let (s, t) = (f64::from(k % 3), f64::from(k / 3));
                    [off + s, off + t, off + 0.5 * s + 0.25 * t, 0.0]
                })
                .collect();
            assert_eq!(exact_affine_rank(&plane), 2, "plane at {off}");
        }
    }

    #[test]
    fn the_projection_of_a_plane_is_one_to_one() {
        // Random planes through integer points: the first non-collinear
        // triple keeps a nonzero orientation on the chosen axes.
        let mut u = xorshift(5);
        for trial in 0..=2000 {
            let n = if trial == 2000 {
                [0., 0., 1.]
            } else {
                [
                    (u() * 7.0).floor() - 3.0,
                    (u() * 7.0).floor() - 3.0,
                    (u() * 7.0).floor() - 3.0,
                ]
            };
            if n == [0.0; 3] {
                continue;
            }
            // Points (s, t) of a lattice in the plane n . p = 0, spanned by
            // two integer vectors orthogonal to n.
            let e = if n[0] != 0.0 || n[1] != 0.0 {
                [-n[1], n[0], 0.0]
            } else {
                [1.0, 0.0, 0.0]
            };
            let f = [
                n[1] * e[2] - n[2] * e[1],
                n[2] * e[0] - n[0] * e[2],
                n[0] * e[1] - n[1] * e[0],
            ];
            let pts: Vec<[f64; 3]> = (0..6)
                .map(|_| {
                    let (s, t) = ((u() * 9.0).floor() - 4.0, (u() * 9.0).floor() - 4.0);
                    // One extra trial samples a single line in the plane.
                    let t = if trial == 2000 { 0. } else { t };
                    [
                        s * e[0] + t * f[0],
                        s * e[1] + t * f[1],
                        s * e[2] + t * f[2],
                    ]
                })
                .collect();
            let c = pad(&pts);
            let fr = exact_frame(&c);
            if fr.rank != 2 {
                assert!(fr.rank < 2);
                continue;
            }
            let [x, y] = fr.axes;
            // Some triple is non-degenerate in the projection, and the
            // dropped coordinate's normal component is nonzero.
            let dropped = 3 - x - y;
            assert_ne!(n[dropped], 0.0, "{n:?} {fr:?}");
        }
    }

    #[test]
    fn few_points_far_from_the_origin_get_their_exact_rank() {
        let mut u = xorshift(7);
        for off in [1e7, 3e7, 6.6e7, 1e8, 1.5e8] {
            for _ in 0..200 {
                for n in [2usize, 3] {
                    let mut c = Vec::new();
                    for _ in 0..n {
                        c.extend([off + u(), off + u(), off + u(), 0.0]);
                    }
                    assert!(exact_affine_rank(&c) < n as u32);
                }
            }
        }
    }

    #[test]
    fn the_x_axis_frame_is_the_general_frame() {
        let mut u = xorshift(19);
        for n in [1usize, 2, 3, 5, 64, 1000] {
            for kind in 0..6 {
                let xs: Vec<f64> = (0..n)
                    .map(|i| match kind {
                        0 => u() - 0.5,
                        1 => 0.1,
                        2 => [0.1, 0.3][i % 2],
                        3 => 1.5e8 + u(),
                        4 => [-0.0, 0.0][i % 2],
                        _ => (u() - 0.5) * 1e300,
                    })
                    .collect();
                let coords: Vec<f64> = xs.iter().flat_map(|&x| [x, 0.0, 0.0, 0.0]).collect();
                let want = exact_frame(&coords);
                let got = exact_frame_x_axis(&coords);
                assert_eq!(got.rank, want.rank, "n {n} kind {kind}");
                if got.rank == 1 {
                    assert_eq!(got.axes[0], want.axes[0]);
                }
            }
        }
    }
}

#[cfg(test)]
mod orientation_contracts {
    use super::*;
    #[test]
    fn exact_orientation_across_the_binary64_range() {
        let origin = Points::new(&[0.; 16]);
        assert_eq!(origin.orient3(0, 1, 2, 3), 0);
        for (x, y, z) in [
            (2., 3., 4.),
            (2f64.powi(900), f64::from_bits(1), 2f64.powi(-900)),
        ] {
            let coords = [0., 0., 0., 0., x, 0., 0., 0., 0., y, 0., 0., 0., 0., z, 0.];
            let p = Points::new(&coords);
            // The nonzero minor is x*y and the determinant x*y*z.
            assert_eq!(p.orient2((0, 1), 0, 1, 2), 1);
            assert_eq!(p.orient3(0, 1, 2, 3), 1);
            assert_eq!(p.orient3(0, 2, 1, 3), -1);
            assert_eq!(exact_frame(&coords).rank, 3);
            let plane = exact_frame(&coords[..12]);
            assert_eq!(plane.rank, 2);
            assert_eq!(plane.axes, [0, 1]);
        }
    }
}
