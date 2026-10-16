//! The weighted alpha and Delaunay–Čech complexes: the Embind entry points
//! `weightedAlphaComplexFlat`, `weightedAlphaPipeline`,
//! `delaunayCechComplexFlat` and `cechPipeline` for points in dimension 1 to
//! 3, with `rust/tda-core-c/src/alpha.rs` under them.

use super::geometry::Pipeline;
use super::{diagram_values, payload, Failure, Out, Simplices};
use tda_core::alpha::{self, Bulk};
use tda_core::Error;

/// `verbatim` of tda-core-c's alpha module: the C++ builders' texts without
/// a prefix, an invalid input a `RangeError` (status 1), a size limit an
/// `Error` (status 2).
fn verbatim(e: Error) -> Failure {
    match e {
        Error::InvalidInput(m) => Failure::range(m),
        Error::TooLarge(m) => Failure::error(m),
    }
}

/// `flatabi::simplicesOf(rustcore::Bulk&)`: the kept simplices in the
/// documented order.
fn simplices(b: &Bulk) -> Simplices {
    let flat = b.flat();
    Simplices {
        vertices: flat.vertices,
        offsets: flat.offsets,
        filtrations: flat.values,
    }
}

/// `flatabi::bulkPipelineResult`: the simplices when asked for, then the
/// persistence over Z/`coeff_field` (`tda_bulk_persistence`: the reducer's
/// refusals as for every complex), or `pairs: None` for an empty complex.
fn pipeline(b: Bulk, coeff_field: i32, with_simplices: bool) -> Out<Pipeline> {
    let simplices = with_simplices.then(|| simplices(&b));
    if b.is_empty() {
        return Ok(Pipeline {
            simplices,
            pairs: None,
        });
    }
    let dg = b.persistence(coeff_field).map_err(payload)?;
    Ok(Pipeline {
        simplices,
        pairs: Some(diagram_values(&dg)),
    })
}

/// `weightedAlphaComplexFlat`: `coords` as `[x, y, z, weight]` per point;
/// a non-positive `max_squared_radius` keeps everything.
pub fn weighted_alpha_complex(coords: &[f64], max_squared_radius: f64) -> Out<Simplices> {
    let b = alpha::alpha_bulk(coords, max_squared_radius).map_err(verbatim)?;
    Ok(simplices(&b))
}

/// `weightedAlphaPipeline`.
pub fn weighted_alpha_pipeline(
    coords: &[f64],
    max_squared_radius: f64,
    coeff_field: i32,
    with_simplices: bool,
) -> Out<Pipeline> {
    let b = alpha::alpha_bulk(coords, max_squared_radius).map_err(verbatim)?;
    pipeline(b, coeff_field, with_simplices)
}

/// `delaunayCechComplexFlat`.
pub fn delaunay_cech_complex(
    points: &[f64],
    dimension: i32,
    max_radius: f64,
    max_simplex_dimension: i32,
) -> Out<Simplices> {
    let b = alpha::delaunay_cech_bulk(points, dimension, max_radius, max_simplex_dimension, false)
        .map_err(verbatim)?;
    Ok(simplices(&b))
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
        let e = weighted_alpha_complex(&[0.0, 0.0, 0.0], 0.0).unwrap_err();
        assert!(e.range, "{e:?}");
        assert!(e
            .message
            .starts_with("coords length must be a multiple of 4"));
        let e = delaunay_cech_complex(&[0.0, 0.0], 4, 1.0, 2).unwrap_err();
        assert!(e.range && e.message.starts_with("Delaunay–Čech complex needs"));
    }

    #[test]
    fn the_pipeline_is_the_complex_and_its_persistence() {
        let s = weighted_alpha_complex(&TETRA, 0.0).unwrap();
        let p = weighted_alpha_pipeline(&TETRA, 0.0, 2, true).unwrap();
        assert_eq!(p.simplices.as_ref(), Some(&s));
        let flat = super::super::persistence(&s.vertices, &s.offsets, &s.filtrations, 2).unwrap();
        assert_eq!(p.pairs, Some(flat));
        // The field is checked by the reducer, after the build.
        let e = weighted_alpha_pipeline(&TETRA, 0.0, 4, false).unwrap_err();
        assert_eq!(
            e,
            Failure::range("coefficient field must be a prime, got 4")
        );
    }
}
