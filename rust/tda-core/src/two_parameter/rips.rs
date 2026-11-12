//! The function-Rips bifiltration: the Vietoris–Rips complex of a point
//! cloud or a distance matrix with a function on the points. A simplex is
//! present at `(a, r)` when its vertices have function value `<= a` and
//! pairwise distance `<= r`: its grade is `[largest function value,
//! diameter]` (Carlsson and Zomorodian, "The theory of multidimensional
//! persistence", Discrete Comput. Geom. 42, 2009, section 1).

use super::Bifiltration;
use crate::complex::Complex;
use crate::Error;

fn with_function(mut complex: Complex, function: &[f64]) -> Result<Bifiltration, Error> {
    if let Some(i) = function.iter().position(|v| !v.is_finite()) {
        return Err(Error::InvalidInput(format!(
            "function-Rips: the function value of point {i} is not finite"
        )));
    }
    complex.prepare(true, true)?;
    let offsets = complex.offsets();
    let vertices = complex.vertices();
    let mut x = Vec::with_capacity(complex.len());
    for k in 0..complex.len() {
        let mut top = f64::NEG_INFINITY;
        for &v in &vertices[offsets[k] as usize..offsets[k + 1] as usize] {
            let Some(&value) = function.get(v as usize) else {
                return Err(Error::InvalidInput(format!(
                    "function-Rips: {} function values, but the complex has a vertex {v}",
                    function.len()
                )));
            };
            top = top.max(value);
        }
        x.push(top);
    }
    Bifiltration::from_complex(&mut complex, &x)
}

/// The function-Rips bifiltration of a point cloud (`points` row-major,
/// `dim` coordinates per point; `function[i]` the value at point `i`):
/// simplices up to dimension `max_dim` and diameter `threshold`, distances
/// as [`Complex::flag_from_points`] computes them.
pub fn function_rips_points(
    points: &[f64],
    dim: usize,
    function: &[f64],
    threshold: f64,
    max_dim: usize,
) -> Result<Bifiltration, Error> {
    if dim != 0 && points.len() / dim != function.len() {
        return Err(Error::InvalidInput(format!(
            "function-Rips: {} function values for {} points",
            function.len(),
            points.len() / dim
        )));
    }
    with_function(
        Complex::flag_from_points(points, dim, threshold, max_dim)?,
        function,
    )
}

/// The function-Rips bifiltration of a dense row-major `n x n` distance
/// matrix (read as [`Complex::flag_from_matrix`] reads it).
pub fn function_rips_matrix(
    matrix: &[f64],
    n: usize,
    function: &[f64],
    threshold: f64,
    max_dim: usize,
) -> Result<Bifiltration, Error> {
    if function.len() != n {
        return Err(Error::InvalidInput(format!(
            "function-Rips: {} function values for {n} points",
            function.len()
        )));
    }
    with_function(
        Complex::flag_from_matrix(matrix, n, threshold, max_dim)?,
        function,
    )
}
