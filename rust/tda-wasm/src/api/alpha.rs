//! The weighted alpha and Delaunay–Čech complexes: the bindings
//! `weightedAlphaComplexFlat`, `weightedAlphaPipeline`,
//! `delaunayCechComplexFlat` and `cechPipeline` for points in dimension 1 to
//! 3 (the Embind entry points of the same names until 2026-10-16, with
//! `archive/cpp:rust/tda-core-c/src/alpha.rs` under them).

use super::geometry::Pipeline;
use super::{diagram_values, payload, Failure, Out, Simplices};
use tda_core::alpha::flatten::Flattened;
use tda_core::alpha::{self, Bulk};
use tda_core::Error;

/// `verbatim` of tda-core-c's alpha module: the C++ builders' texts without
/// a prefix, an invalid input a `RangeError` (status 1), a size limit an
/// `Error` (status 2).
fn verbatim(e: Error) -> Failure {
    match e {
        e @ Error::Allocation(_) => super::status(e),
        Error::InvalidInput(m) => Failure::range(m),
        Error::TooLarge(m) => Failure::error(m),
    }
}

/// `flatabi::simplicesOf(rustcore::Bulk&)`: the kept simplices in the
/// documented order.
fn simplices(b: &Bulk) -> Simplices {
    Simplices::of_flat(b.flat())
}

/// `flatabi::bulkPipelineResult`: the persistence over Z/`coeff_field`
/// (`tda_bulk_persistence`: the reducer's refusals as for every complex), or
/// `pairs: None` for an empty complex, and the simplices when asked for. The
/// glue made the flat arrays before the reduction and kept them during it;
/// making them cannot fail, so here they are made after it, and the two never
/// share wasm memory.
fn pipeline(b: Bulk, coeff_field: i32, with_simplices: bool) -> Out<Pipeline> {
    let pairs = if b.is_empty() {
        None
    } else {
        Some(diagram_values(
            &b.persistence(coeff_field).map_err(payload)?,
        )?)
    };
    Ok(Pipeline {
        simplices: with_simplices.then(|| simplices(&b)),
        pairs,
    })
}

/// The flattening tolerance of the bindings: NaN (an omitted argument) is
/// off; anything else is checked by the builder (a finite number `>= 0`).
fn tolerance(flat_tolerance: f64) -> Option<f64> {
    (!flat_tolerance.is_nan()).then_some(flat_tolerance)
}

/// `weightedAlphaComplexFlat`: `coords` as `[x, y, z, weight]` per point;
/// a non-positive `max_squared_radius` keeps everything; `flat_tolerance`
/// as [`tolerance`]. Returns what was flattened beside the simplices.
pub fn weighted_alpha_complex(
    coords: &[f64],
    max_squared_radius: f64,
    flat_tolerance: f64,
) -> Out<(Simplices, Option<Flattened>)> {
    let (b, f) = alpha::alpha_bulk_flat(coords, max_squared_radius, tolerance(flat_tolerance))
        .map_err(verbatim)?;
    Ok((simplices(&b), f))
}

/// `weightedAlphaPipeline`.
pub fn weighted_alpha_pipeline(
    coords: &[f64],
    max_squared_radius: f64,
    coeff_field: i32,
    with_simplices: bool,
    flat_tolerance: f64,
) -> Out<(Pipeline, Option<Flattened>)> {
    let (b, f) = alpha::alpha_bulk_flat(coords, max_squared_radius, tolerance(flat_tolerance))
        .map_err(verbatim)?;
    Ok((pipeline(b, coeff_field, with_simplices)?, f))
}

/// `delaunayCechComplexFlat`.
pub fn delaunay_cech_complex(
    points: &[f64],
    dimension: i32,
    max_radius: f64,
    max_simplex_dimension: i32,
    flat_tolerance: f64,
) -> Out<(Simplices, Option<Flattened>)> {
    let (b, f) = alpha::delaunay_cech_bulk_flat(
        points,
        dimension,
        max_radius,
        max_simplex_dimension,
        tolerance(flat_tolerance),
    )
    .map_err(verbatim)?;
    Ok((simplices(&b), f))
}

/// `cechPipeline` for points in dimension 1 to 3 (`buildCechAsDelaunayCech`
/// of the glue): the Čech checks and messages first, then the Delaunay–Čech
/// complex, whose persistence is the Čech complex's.
pub fn cech_as_delaunay_cech_pipeline(
    points: &[f64],
    dimension: i32,
    max_radius: f64,
    max_simplex_dimension: i32,
    coeff_field: i32,
    with_simplices: bool,
) -> Out<Pipeline> {
    let b = alpha::delaunay_cech_bulk(points, dimension, max_radius, max_simplex_dimension, true)
        .map_err(verbatim)?;
    pipeline(b, coeff_field, with_simplices)
}

#[cfg(test)]
mod tests {
    use super::*;

    const TETRA: [f64; 20] = [
        0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 1.0, 1.0,
        1.0, 0.25,
    ];

    #[test]
    fn refusals_keep_the_cpp_texts_without_a_prefix() {
        let e = weighted_alpha_complex(&[0.0, 0.0, 0.0], 0.0, f64::NAN).unwrap_err();
        assert!(e.range, "{e:?}");
        assert!(e
            .message
            .starts_with("coords length must be a multiple of 4"));
        let e = delaunay_cech_complex(&[0.0, 0.0], 4, 1.0, 2, f64::NAN).unwrap_err();
        assert!(e.range && e.message.starts_with("Delaunay–Čech complex needs"));
    }

    #[test]
    fn the_pipeline_is_the_complex_and_its_persistence() {
        let (s, _) = weighted_alpha_complex(&TETRA, 0.0, f64::NAN).unwrap();
        let (p, _) = weighted_alpha_pipeline(&TETRA, 0.0, 2, true, f64::NAN).unwrap();
        assert_eq!(p.simplices.as_ref(), Some(&s));
        let flat =
            super::super::persistence(s.vertices(), s.offsets(), s.filtrations(), 2).unwrap();
        assert_eq!(p.pairs, Some(flat));
        // The field is checked by the reducer, after the build.
        let e = weighted_alpha_pipeline(&TETRA, 0.0, 4, false, f64::NAN).unwrap_err();
        assert_eq!(
            e,
            Failure::range("coefficient field must be a prime, got 4")
        );
    }
}
