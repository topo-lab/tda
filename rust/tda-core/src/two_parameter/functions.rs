//! RIVET's built-in functions on a finite metric space, the values of its
//! `--function` flag (RIVET 1.1 documentation, "Function-Rips
//! bifiltration"): for a point `x` of `P`,
//!
//! * ball density: `C · #{y in P : d(x, y) <= r}`, `x` itself counted;
//! * Gaussian density: `C · Σ_{y in P} exp(−d(x, y)² / (2σ²))`;
//! * eccentricity: `(Σ_{y in P} d(x, y)^p / |P|)^(1/p)`;
//!
//! with `C` the constant that makes the values sum to 1. Without a
//! parameter, `r` and `σ` are RIVET 1.1's 20th percentile of the distances:
//! entry `⌊M / 5⌋ − 1` of the distances of all `M` pairs in increasing order,
//! zeros (coincident points) and repeated values counted. It is 0 when the
//! entry is a zero or `M < 5`, and then both densities count, at each point,
//! the points at distance 0. `p` defaults to 1 and may be any real number at
//! least 1, as RIVET's documentation defines it (RIVET 1.1 itself truncates
//! it to an integer). The values returned are the function's own; the
//! direction of the filtration is the caller's.

use crate::rips::graph::{euclidean, point};
use crate::Error;

/// One of RIVET's built-in functions.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PointFunction {
    /// `balldensity[r]`.
    BallDensity,
    /// `gaussian[σ]`.
    Gaussian,
    /// `eccentricity[p]`.
    Eccentricity,
}

/// The values of `function` on a point cloud (`points` row-major, `dim`
/// coordinates per point), distances as the Rips complex computes them.
pub fn point_function_points(
    points: &[f64],
    dim: usize,
    function: PointFunction,
    parameter: Option<f64>,
) -> Result<Vec<f64>, Error> {
    if dim == 0 {
        return Err(Error::InvalidInput("dimension must be positive".into()));
    }
    if points.is_empty() || points.len() % dim != 0 {
        return Err(Error::InvalidInput(format!(
            "points length {} is not a positive multiple of dimension {dim}",
            points.len()
        )));
    }
    if let Some(i) = points.iter().position(|x| !x.is_finite()) {
        return Err(Error::InvalidInput(format!(
            "coordinate {i} is not finite ({})",
            points[i]
        )));
    }
    let n = points.len() / dim;
    // The smaller index is the first operand, as in the Rips complex.
    let d = |u: usize, v: usize| {
        let (a, b) = if u < v { (u, v) } else { (v, u) };
        euclidean(point(points, dim, a), point(points, dim, b))
    };
    values(n, &d, function, parameter)
}

/// The values of `function` on the metric space of a dense row-major
/// `n x n` distance matrix, of which only the strict lower triangle is read
/// (`matrix[i * n + j]`, `i > j`), as the Rips complex reads it.
pub fn point_function_matrix(
    matrix: &[f64],
    n: usize,
    function: PointFunction,
    parameter: Option<f64>,
) -> Result<Vec<f64>, Error> {
    if n == 0 {
        return Err(Error::InvalidInput("need at least one point".into()));
    }
    if n.checked_mul(n) != Some(matrix.len()) {
        return Err(Error::InvalidInput(format!(
            "matrix must hold {n} x {n} entries, got {}",
            matrix.len()
        )));
    }
    for u in 1..n {
        for v in 0..u {
            let x = matrix[u * n + v];
            if !(x >= 0.0 && x.is_finite()) {
                return Err(Error::InvalidInput(format!(
                    "distance ({u}, {v}) must be a non-negative number, got {x}"
                )));
            }
        }
    }
    let d = |u: usize, v: usize| {
        let (a, b) = if u > v { (u, v) } else { (v, u) };
        matrix[a * n + b]
    };
    values(n, &d, function, parameter)
}

/// Entry `⌊M / 5⌋ − 1` of the distances of all `M` pairs in increasing
/// order, zeros and repeated values counted, as RIVET 1.1 takes its 20th
/// percentile; 0 when `M < 5`.
fn percentile_20(n: usize, d: &dyn Fn(usize, usize) -> f64) -> f64 {
    let mut all = Vec::with_capacity(n * (n - 1) / 2);
    for u in 1..n {
        for v in 0..u {
            all.push(d(u, v));
        }
    }
    let k = all.len() / 5;
    if k == 0 {
        return 0.0;
    }
    let (_, x, _) = all.select_nth_unstable_by(k - 1, f64::total_cmp);
    *x
}

fn values(
    n: usize,
    d: &dyn Fn(usize, usize) -> f64,
    function: PointFunction,
    parameter: Option<f64>,
) -> Result<Vec<f64>, Error> {
    let name = match function {
        PointFunction::BallDensity => "balldensity radius",
        PointFunction::Gaussian => "gaussian standard deviation",
        PointFunction::Eccentricity => "eccentricity exponent",
    };
    if let Some(t) = parameter {
        let ok = match function {
            PointFunction::Eccentricity => t >= 1.0 && t.is_finite(),
            _ => t > 0.0 && t.is_finite(),
        };
        if !ok {
            let want = match function {
                PointFunction::Eccentricity => "a finite number at least 1",
                _ => "a finite positive number",
            };
            return Err(Error::InvalidInput(format!(
                "{name} must be {want}, got {t}"
            )));
        }
    }
    let t = match (parameter, function) {
        (Some(t), _) => t,
        (None, PointFunction::Eccentricity) => 1.0,
        (None, _) => percentile_20(n, d),
    };
    let mut out = vec![0.0; n];
    match function {
        PointFunction::BallDensity => {
            for u in 0..n {
                // d(u, u) = 0 <= r: the point counts itself.
                out[u] += 1.0;
                for v in 0..u {
                    if d(u, v) <= t {
                        out[u] += 1.0;
                        out[v] += 1.0;
                    }
                }
            }
        }
        PointFunction::Gaussian => {
            let s = 2.0 * t * t;
            for u in 0..n {
                out[u] += 1.0;
                for v in 0..u {
                    let x = d(u, v);
                    // σ = 0 (the default below every distance): the limit, 1 at distance 0.
                    let w = if s == 0.0 {
                        f64::from(x == 0.0)
                    } else {
                        musl_math::exp(-(x * x) / s)
                    };
                    out[u] += w;
                    out[v] += w;
                }
            }
        }
        PointFunction::Eccentricity => {
            for u in 0..n {
                for v in 0..u {
                    let x = d(u, v);
                    let w = if t == 1.0 { x } else { musl_math::pow(x, t) };
                    out[u] += w;
                    out[v] += w;
                }
            }
            let inv = 1.0 / t;
            for x in &mut out {
                let mean = *x / n as f64;
                *x = if t == 1.0 {
                    mean
                } else {
                    musl_math::pow(mean, inv)
                };
            }
            return Ok(out);
        }
    }
    let total: f64 = out.iter().sum();
    for x in &mut out {
        *x /= total;
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    const LINE: [f64; 5] = [0.0, 1.0, 3.0, 3.5, 7.0];

    fn matrix(xs: &[f64]) -> Vec<f64> {
        xs.iter()
            .flat_map(|a| xs.iter().map(move |b| (a - b).abs()))
            .collect()
    }

    #[test]
    fn the_three_functions_on_a_line() {
        let ball = point_function_points(&LINE, 1, PointFunction::BallDensity, Some(1.2)).unwrap();
        let ninth = 1.0 / 9.0;
        assert_eq!(
            ball,
            vec![2.0 * ninth, 2.0 * ninth, 2.0 * ninth, 2.0 * ninth, ninth]
        );
        let ecc = point_function_points(&LINE, 1, PointFunction::Eccentricity, None).unwrap();
        for (a, b) in ecc.iter().zip([2.9, 2.3, 1.9, 2.0, 4.1]) {
            assert!((a - b).abs() < 1e-15, "{ecc:?}");
        }
        let g = point_function_points(&LINE, 1, PointFunction::Gaussian, Some(2.0)).unwrap();
        assert!((g.iter().sum::<f64>() - 1.0).abs() < 1e-15);
        let m = matrix(&LINE);
        for f in [
            PointFunction::BallDensity,
            PointFunction::Gaussian,
            PointFunction::Eccentricity,
        ] {
            assert_eq!(
                point_function_points(&LINE, 1, f, None).unwrap(),
                point_function_matrix(&m, 5, f, None).unwrap(),
                "{f:?}"
            );
        }
    }

    #[test]
    fn the_default_is_entry_m_over_5_minus_1() {
        // Ten pairs, entry 1 of 0.5, 1, 2, ... is 1.
        let d = |f| point_function_points(&LINE, 1, f, None).unwrap();
        let given = |f, t| point_function_points(&LINE, 1, f, Some(t)).unwrap();
        assert_eq!(
            d(PointFunction::BallDensity),
            given(PointFunction::BallDensity, 1.0)
        );
        assert_eq!(
            d(PointFunction::Gaussian),
            given(PointFunction::Gaussian, 1.0)
        );
        // 0, 0, 0, 5, 9: entry 1 is a zero; each point counts the points at its place.
        let z = point_function_points(&[0.0, 0.0, 0.0, 5.0, 9.0], 1, PointFunction::Gaussian, None)
            .unwrap();
        assert_eq!(
            z,
            vec![3.0 / 11.0, 3.0 / 11.0, 3.0 / 11.0, 1.0 / 11.0, 1.0 / 11.0]
        );
        // Fewer than five pairs: the same.
        let three =
            point_function_points(&[0.0, 1.0, 5.0], 1, PointFunction::BallDensity, None).unwrap();
        assert_eq!(three, vec![1.0 / 3.0; 3]);
    }

    #[test]
    fn parameters_out_of_range_are_refused() {
        for (f, t) in [
            (PointFunction::BallDensity, 0.0),
            (PointFunction::Gaussian, f64::INFINITY),
            (PointFunction::Eccentricity, 0.5),
        ] {
            assert!(
                point_function_points(&LINE, 1, f, Some(t)).is_err(),
                "{f:?} {t}"
            );
        }
        assert!(
            point_function_matrix(&[0.0, -1.0, -1.0, 0.0], 2, PointFunction::Gaussian, None)
                .is_err()
        );
    }
}

#[test]
fn point_function_contracts() {
    let f = PointFunction::BallDensity;
    for (pts, d, reason) in [
        (&[0.][..], 0, "positive"),
        (&[], 1, "multiple"),
        (&[0.], 2, "multiple"),
        (&[0., f64::INFINITY], 2, "coordinate 1"),
    ] {
        assert!(
            matches!(point_function_points(pts,d,f,None), Err(Error::InvalidInput(m)) if m.contains(reason))
        );
    }
    for (n, reason) in [(0, "at least one"), (2, "2 x 2"), (usize::MAX, "entries")] {
        assert!(
            matches!(point_function_matrix(&[],n,f,None),Err(Error::InvalidInput(m)) if m.contains(reason))
        );
    }
    for bad in [-1., f64::NAN, f64::INFINITY] {
        assert!(
            matches!(point_function_matrix(&[0.,0.,bad,0.],2,f,None),Err(Error::InvalidInput(m)) if m.contains("(1, 0)"))
        );
    }
}
