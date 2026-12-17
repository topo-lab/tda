//! Opt-in flattening of nearly flat clouds (`relativeProjectionTolerance`).
//!
//! The alpha and Delaunay–Čech builders triangulate every cloud at its exact
//! affine rank. A cloud that is flat only up to rounding (points `o + s a +
//! t b` with decimal `a`, `b`) is then a 3D complex with very thin
//! tetrahedra. With a tolerance the caller may ask for the complex of its
//! projection instead:
//!
//! * only a cloud of full exact rank (3 in space, 2 in the plane) is
//!   considered; an exactly flat cloud keeps the exact lower-rank path;
//! * in double, on the coordinates scaled by a power of two (exact): the
//!   centroid `c`, the covariance of `p_i - c` and its eigenvectors by
//!   cyclic Jacobi rotations, `e1, e2, ...` by decreasing eigenvalue;
//! * the line along `e1`, then (in space) the plane of `e1, e2`: the
//!   projected coordinates `t_i = (p_i - c) . e1` (and `u_i`, `v_i`), and
//!   the distance each point moves, `|p_i - c - t_i e1|` (`|p_i - c - u_i
//!   e1 - v_i e2|`); the first with `max_i distance <= tolerance * extent`,
//!   `extent = max_i |p_i - c|`, is taken;
//! * the builders then build the exact complex of the projected points, in
//!   the projected coordinates (the weights unchanged).
//!
//! So the result is the exact complex of the projected points `(u_i, v_i)`
//! (or `t_i`) as computed here, not of the input and not of its exact
//! orthogonal projection. Every step is a fixed sequence of double
//! operations, so it is a pure function of the input.

use super::frame::exact_frame;

/// What [`project`] did.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ProjectionInfo {
    /// The dimension of the fitted line (1) or plane (2).
    pub rank: usize,
    /// The largest distance a point moved (in the input's units, rounded).
    pub max_distance: f64,
}

/// A projection onto the fitted line or plane.
#[derive(Clone, Debug, PartialEq)]
pub struct Projection {
    /// 1 (a line) or 2 (a plane).
    pub rank: usize,
    /// `rank` coordinates per point: `t_i`, or `u_i, v_i`.
    pub coords: Vec<f64>,
    /// The largest distance a point moved.
    pub max_distance: f64,
    /// The largest distance of a point from the centroid.
    pub extent: f64,
}

impl Projection {
    /// The projected points as `[x, y, z, w]` rows (`[u, v, 0, w]` or
    /// `[t, 0, 0, w]`), with the weights of `coords4`.
    pub fn rows(&self, coords4: &[f64]) -> Vec<f64> {
        let n = coords4.len() / 4;
        let mut out = memory_phase::capacity_repeat!(0.0, 4 * n, 4u64 * (n) as u64);
        for i in 0..n {
            out[4 * i..4 * i + self.rank]
                .copy_from_slice(&self.coords[self.rank * i..self.rank * (i + 1)]);
            out[4 * i + 3] = coords4[4 * i + 3];
        }
        out
    }

    /// What was done.
    pub fn projection_info(&self) -> ProjectionInfo {
        ProjectionInfo {
            rank: self.rank,
            max_distance: self.max_distance,
        }
    }
}

/// Validates a tolerance: a finite number `>= 0`.
pub fn check_tolerance(tolerance: f64) -> Result<(), crate::Error> {
    if tolerance.is_finite() && tolerance >= 0.0 {
        Ok(())
    } else {
        Err(crate::Error::InvalidInput(format!(
            "relativeProjectionTolerance must be a finite non-negative number, got {}",
            crate::geometry::cpp_to_string(tolerance)
        )))
    }
}

/// The projection of `coords4` (`[x, y, z, w]` rows of a `dim`-dimensional
/// cloud, 2 or 3, the coordinates after `dim` zero) onto its least-squares
/// line or plane, if the cloud has full exact rank and the projection moves
/// no point farther than `tolerance * extent`; `None` otherwise.
pub fn project(coords4: &[f64], dim: usize, tolerance: f64) -> Option<Projection> {
    let n = coords4.len() / 4;
    if !(2..=3).contains(&dim) || n < 2 {
        return None;
    }
    // Scale by a power of two so that squares neither overflow nor underflow
    // for the largest coordinates.
    let big = (0..n)
        .flat_map(|i| (0..dim).map(move |d| coords4[4 * i + d].abs()))
        .fold(0.0f64, f64::max);
    if !(big > 0.0) || !big.is_finite() || exact_frame(coords4).rank as usize != dim {
        return None;
    }
    // The binary exponent of `big` (subnormal: -1023).
    let e = ((big.to_bits() >> 52) & 0x7ff) as i32 - 1023;
    let down = |x: f64| scale(x, -e);
    let mut c = [0.0f64; 3];
    for i in 0..n {
        for d in 0..dim {
            c[d] += down(coords4[4 * i + d]);
        }
    }
    for d in 0..dim {
        c[d] /= n as f64;
    }
    let q = |i: usize| -> [f64; 3] {
        let mut v = [0.0; 3];
        for d in 0..dim {
            v[d] = down(coords4[4 * i + d]) - c[d];
        }
        v
    };
    let mut a = [[0.0f64; 3]; 3];
    let mut extent2 = 0.0f64;
    for i in 0..n {
        let v = q(i);
        for r in 0..dim {
            for s in r..dim {
                a[r][s] += v[r] * v[s];
            }
        }
        extent2 = extent2.max(dot(&v, &v));
    }
    for r in 0..dim {
        for s in 0..r {
            a[r][s] = a[s][r];
        }
    }
    let axes = eigenvectors(a, dim);
    let extent = extent2.sqrt();
    let limit = tolerance * extent;
    for rank in 1..dim {
        let mut coords =
            memory_phase::capacity_repeat!(0.0f64, rank * n, (rank) as u64 * (n) as u64);
        let mut worst = 0.0f64;
        for i in 0..n {
            let v = q(i);
            let mut r = v;
            for k in 0..rank {
                let t = dot(&v, &axes[k]);
                coords[rank * i + k] = t;
                for d in 0..3 {
                    r[d] -= t * axes[k][d];
                }
            }
            worst = worst.max(dot(&r, &r).sqrt());
        }
        if worst <= limit {
            let up = |x: f64| scale(x, e);
            let coords: Vec<f64> = memory_phase::capacity_collect!(coords.into_iter().map(up));
            let max_distance = up(worst);
            if coords.iter().all(|x| x.is_finite()) && max_distance.is_finite() {
                return Some(Projection {
                    rank,
                    coords,
                    max_distance,
                    extent: up(extent),
                });
            }
            return None;
        }
    }
    None
}

#[inline(always)]
fn dot(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// `x * 2^e`, exactly when the result is normal.
fn scale(x: f64, e: i32) -> f64 {
    // Two steps keep each factor a normal double for |e| up to 2,046.
    let h = e / 2;
    x * 2f64.powi(h) * 2f64.powi(e - h)
}

/// The eigenvectors of the symmetric `dim x dim` matrix `a` (the leading
/// block of `a`), by decreasing eigenvalue, by cyclic Jacobi rotations
/// (at most 64 sweeps; each stops at an exactly zero off-diagonal).
fn eigenvectors(mut a: [[f64; 3]; 3], dim: usize) -> [[f64; 3]; 3] {
    let mut v = [[0.0f64; 3]; 3];
    for d in 0..dim {
        v[d][d] = 1.0;
    }
    let pairs: &[(usize, usize)] = if dim == 3 {
        &[(0, 1), (0, 2), (1, 2)]
    } else {
        &[(0, 1)]
    };
    for _ in 0..64 {
        if pairs.iter().all(|&(p, q)| a[p][q] == 0.0) {
            break;
        }
        for &(p, q) in pairs {
            if a[p][q] == 0.0 {
                continue;
            }
            let theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
            let t = if theta == 0.0 {
                1.0
            } else {
                theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt())
            };
            let cs = 1.0 / (t * t + 1.0).sqrt();
            let sn = t * cs;
            for k in 0..dim {
                let (akp, akq) = (a[k][p], a[k][q]);
                a[k][p] = cs * akp - sn * akq;
                a[k][q] = sn * akp + cs * akq;
            }
            for k in 0..dim {
                let (apk, aqk) = (a[p][k], a[q][k]);
                a[p][k] = cs * apk - sn * aqk;
                a[q][k] = sn * apk + cs * aqk;
            }
            for k in 0..dim {
                let (vkp, vkq) = (v[k][p], v[k][q]);
                v[k][p] = cs * vkp - sn * vkq;
                v[k][q] = sn * vkp + cs * vkq;
            }
        }
    }
    let mut order = [0usize, 1, 2];
    order[..dim].sort_by(|&x, &y| a[y][y].total_cmp(&a[x][x]).then(x.cmp(&y)));
    let mut out = [[0.0f64; 3]; 3];
    for (k, &j) in order[..dim].iter().enumerate() {
        for d in 0..dim {
            out[k][d] = v[d][j];
        }
    }
    out
}

#[test]
fn projection_extent_contracts_exclude_zero_and_infinite_spans() {
    for x in [0., f64::INFINITY] {
        let mut points = [0.; 12];
        points[4] = x;
        assert!(project(&points, 2, 1.).is_none());
    }
}
