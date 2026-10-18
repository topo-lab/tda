//! The fitted ellipsoids and both ellipsoid complexes: the bindings
//! `ellipsoidRipsComplexFlat`, `ellipsoidRipsPipeline`,
//! `ellipsoidCechComplexFlat`, `ellipsoidCechPipeline` and
//! `computeEllipsoidGeometry` (the Embind entry points of the same names
//! until 2026-10-16, with `archive/cpp:rust/tda-core-c/src/ellipsoid.rs`
//! under them).

use super::geometry::{pipeline, Pipeline};
use super::{simplices_of, Failure, Out, Simplices};
use tda_core::ellipsoid::{self, Error};

/// The C ABI's statuses: the engine's message verbatim, an invalid argument
/// a `RangeError`, a failed fit or a size limit an `Error`.
fn failure(e: Error) -> Failure {
    match e {
        Error::Allocation(a) => super::status(tda_core::Error::Allocation(a)),
        Error::Invalid(m) => Failure::range(m),
        Error::Failed(m) | Error::TooLarge(m) => Failure::error(m),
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
    }
}
