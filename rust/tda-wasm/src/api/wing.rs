//! The wing complex and the wings for drawing: the bindings
//! `wingComplexFlat`, `wingPipeline` and `computeWingGeometry`.

use super::geometry::{pipeline, Pipeline};
use super::{simplices_of, status, Failure, Out, Simplices};
use tda_core::complex::Complex;
use tda_core::wing;
use tda_core::Error;

/// The engine's refusal verbatim (a `RangeError`), a size limit with the
/// core's prefix (a `RangeError`).
fn failure(e: Error) -> Failure {
    match e {
        Error::InvalidInput(m) => Failure::range(m),
        e @ Error::TooLarge(_) => status(e),
        // A refusal this binding does not know yet: an engine failure.
        e => Failure::error(e.to_string()),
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
        // The crate's one call gives the binding's pairs.
        let pts = [0.0, 0.0, 1.0, 0.1, 2.0, 0.0, 1.0, 1.5, 0.2, 0.9];
        let p = wing_pipeline(&pts, 0.5, 1.0, &[3.0], 2, f64::INFINITY, 2, false).unwrap();
        let one = wing::persistence(&pts, 0.5, 1.0, &[3.0], 2, f64::INFINITY, 2).unwrap();
        assert_eq!(p.pairs, Some(tda_core::flatten_pairs(&one)));
    }
}
