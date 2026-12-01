//! The fitted ellipsoids and both ellipsoid complexes: the bindings
//! `ellipsoidRipsComplexFlat`, `ellipsoidRipsPipeline`,
//! `ellipsoidCechComplexFlat`, `ellipsoidCechPipeline` and
//! `computeEllipsoidGeometry`.

use super::geometry::{pipeline, Pipeline};
use super::{simplices_of, too_large, Failure, Out, Simplices};
use tda_core::ellipsoid::{self, Error};

/// The engine's message verbatim: an invalid argument a `RangeError`, a
/// size limit a `RangeError` with its prefix, a failed fit an `Error`.
fn failure(e: Error) -> Failure {
    match e {
        Error::Invalid(m) => Failure::range(m),
        Error::TooLarge(m) => too_large(m),
        Error::Failed(m) => Failure::error(m),
        // A refusal this binding does not know yet: an engine failure.
        e => Failure::error(e.to_string()),
    }
}

/// `ellipsoidRipsComplexFlat`: `axes_ratio <= 0` is the singular-value
/// profile, `max_filtration <= 0` no cutoff.
pub fn rips_complex(
    points: &[f64],
    dimension: i32,
    neighborhood_size: i32,
    axes_ratio: f64,
    max_simplex_dim: i32,
    max_filtration: f64,
) -> Out<Simplices> {
    simplices_of(
        ellipsoid::rips_complex(
            points,
            dimension,
            neighborhood_size,
            axes_ratio,
            max_simplex_dim,
            max_filtration,
        )
        .map_err(failure)?,
    )
}

/// `ellipsoidRipsPipeline`.
#[allow(clippy::too_many_arguments)]
pub fn rips_pipeline(
    points: &[f64],
    dimension: i32,
    neighborhood_size: i32,
    axes_ratio: f64,
    max_simplex_dim: i32,
    max_filtration: f64,
    coeff_field: i32,
    with_simplices: bool,
) -> Out<Pipeline> {
    let c = ellipsoid::rips_complex(
        points,
        dimension,
        neighborhood_size,
        axes_ratio,
        max_simplex_dim,
        max_filtration,
    )
    .map_err(failure)?;
    pipeline(c, coeff_field, with_simplices)
}

/// `ellipsoidCechComplexFlat`: values are the radius; `max_radius <= 0` no
/// cutoff.
pub fn cech_complex(
    points: &[f64],
    dimension: i32,
    neighborhood_size: i32,
    axes_ratio: f64,
    max_simplex_dim: i32,
    max_radius: f64,
) -> Out<Simplices> {
    simplices_of(
        ellipsoid::cech::complex(
            points,
            dimension,
            neighborhood_size,
            axes_ratio,
            max_simplex_dim,
            max_radius,
        )
        .map_err(failure)?,
    )
}

/// `ellipsoidCechPipeline`.
#[allow(clippy::too_many_arguments)]
pub fn cech_pipeline(
    points: &[f64],
    dimension: i32,
    neighborhood_size: i32,
    axes_ratio: f64,
    max_simplex_dim: i32,
    max_radius: f64,
    coeff_field: i32,
    with_simplices: bool,
) -> Out<Pipeline> {
    let c = ellipsoid::cech::complex(
        points,
        dimension,
        neighborhood_size,
        axes_ratio,
        max_simplex_dim,
        max_radius,
    )
    .map_err(failure)?;
    pipeline(c, coeff_field, with_simplices)
}

/// `computeEllipsoidGeometry`: per point the centre, the frame row-major and
/// the semi-axis profile.
pub fn geometry(
    points: &[f64],
    dimension: i32,
    neighborhood_size: i32,
    axes_ratio: f64,
) -> Out<Vec<f64>> {
    ellipsoid::geometry(points, dimension, neighborhood_size, axes_ratio).map_err(failure)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn refusals_keep_the_engine_text_and_kind() {
        let e = rips_complex(&[0.0; 8], 4, 3, 2.0, 2, 0.0).unwrap_err();
        assert!(e.range, "{e:?}");
        let pts = [0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 1.0, 0.5, 0.3];
        let s = rips_complex(&pts, 2, 3, 2.0, 2, 0.0).unwrap();
        let p = rips_pipeline(&pts, 2, 3, 2.0, 2, 0.0, 2, true).unwrap();
        assert_eq!(p.simplices, Some(s));
        assert_eq!(geometry(&pts, 2, 3, 2.0).unwrap().len(), 5 * 8);
        // The crate's one calls give the bindings' pairs.
        let one = ellipsoid::rips_persistence(&pts, 2, 3, 2.0, 2, 0.0, 3).unwrap();
        let p = rips_pipeline(&pts, 2, 3, 2.0, 2, 0.0, 3, false).unwrap();
        assert_eq!(p.pairs, Some(tda_core::flatten_pairs(&one)));
        let one = ellipsoid::cech::persistence(&pts, 2, 3, 0.0, 2, 1.0, 3).unwrap();
        let p = cech_pipeline(&pts, 2, 3, 0.0, 2, 1.0, 3, false).unwrap();
        assert_eq!(p.pairs, Some(tda_core::flatten_pairs(&one)));
    }

    #[test]
    fn a_size_limit_is_a_range_error_with_its_prefix_and_a_failed_fit_an_error() {
        let budget = failure(Error::TooLarge(
            "ellipsoid_cech_complex: more than 12 simplices; use a smaller maxRadius or maxSimplexDim"
                .into(),
        ));
        assert!(budget.range);
        assert_eq!(
            budget.message,
            "input too large: ellipsoid_cech_complex: more than 12 simplices; use a smaller maxRadius or maxSimplexDim"
        );
        assert!(!failure(Error::Failed("ellipsoid_complex: too thin".into())).range);
    }
}
