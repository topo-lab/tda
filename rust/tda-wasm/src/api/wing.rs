//! The wing complex and the wings for drawing: the bindings
//! `wingComplexFlat`, `wingPipeline` and `computeWingGeometry` (the Embind
//! entry points of the same names until 2026-10-16, with
//! `archive/cpp:rust/tda-core-c/src/wing.rs` under them).

use super::geometry::{pipeline, Pipeline};
use super::{simplices_of, status, Failure, Out, Simplices};
use tda_core::complex::Complex;
use tda_core::wing;
use tda_core::Error;

/// The C ABI's rules: the engine's refusal verbatim (a `RangeError`), a
/// size limit with the core's prefix (an `Error`).
fn failure(e: Error) -> Failure {
    match e {
        e @ Error::Allocation(_) => super::status(e),
        Error::InvalidInput(m) => Failure::range(m),
        e @ Error::TooLarge(_) => status(e),
    }
}

fn build(
    points: &[f64],
    q: f64,
    theta: f64,
    normals_or_k: &[f64],
    max_simplex_dim: i32,
    max_eps: f64,
) -> Out<Complex> {
    wing::complex(points, q, theta, normals_or_k, max_simplex_dim, max_eps).map_err(failure)
}

/// `wingComplexFlat`: `normals_or_k` is `[k]` or the supplied normals.
pub fn wing_complex(
    points: &[f64],
    q: f64,
    theta: f64,
    normals_or_k: &[f64],
    max_simplex_dim: i32,
    max_eps: f64,
) -> Out<Simplices> {
    simplices_of(build(
        points,
        q,
        theta,
        normals_or_k,
        max_simplex_dim,
        max_eps,
    )?)
}

/// `wingPipeline`.
#[allow(clippy::too_many_arguments)]
pub fn wing_pipeline(
    points: &[f64],
    q: f64,
    theta: f64,
    normals_or_k: &[f64],
    max_simplex_dim: i32,
    max_eps: f64,
    coeff_field: i32,
    with_simplices: bool,
) -> Out<Pipeline> {
    let c = build(points, q, theta, normals_or_k, max_simplex_dim, max_eps)?;
    pipeline(c, coeff_field, with_simplices)
}

/// `computeWingGeometry`: 19 doubles a point.
pub fn wing_geometry(points: &[f64], q: f64, theta: f64, normals_or_k: &[f64]) -> Out<Vec<f64>> {
    wing::geometry(points, q, theta, normals_or_k).map_err(failure)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn refusals_carry_the_engine_text_without_a_prefix() {
        let pts = [0.0, 0.0, 1.0, 0.0];
        let zero = [0.0, 0.0, 1.0, 0.0];
        let e = wing_geometry(&pts, 0.5, 1.0, &zero).unwrap_err();
        assert_eq!(
            e,
            Failure::range("resolve_wing_normals: normal must be a finite nonzero vector")
        );
        let s = wing_complex(&pts, 0.5, 1.0, &[2.0], 2, f64::INFINITY).unwrap();
        let p = wing_pipeline(&pts, 0.5, 1.0, &[2.0], 2, f64::INFINITY, 2, true).unwrap();
        assert_eq!(p.simplices, Some(s));
    }
}
