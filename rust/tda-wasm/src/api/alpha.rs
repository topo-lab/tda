//! The weighted alpha and Delaunay–Čech complexes: the bindings
//! `weightedAlphaComplexFlat`, `weightedAlphaPipeline` and
//! `delaunayCechComplexFlat`, and the fused result of a bulk complex
//! (`cechPipeline` for points in dimension 1 to 3).

use super::geometry::Pipeline;
use super::{diagram_values, payload, too_large, Failure, Out, Simplices};
use tda_core::alpha::flatten::Flattened;
use tda_core::alpha::{self, Bulk};
use tda_core::Error;

/// Builder messages: invalid input without a prefix, a size limit with its
/// prefix, both a `RangeError`.
pub(crate) fn verbatim(e: Error) -> Failure {
    match e {
        Error::InvalidInput(m) => Failure::range(m),
        Error::TooLarge(m) => too_large(m),
        // A refusal this binding does not know yet: an engine failure.
        e => Failure::error(e.to_string()),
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
pub(crate) fn pipeline(b: Bulk, coeff_field: i32, with_simplices: bool) -> Out<Pipeline> {
    let pairs = if b.is_empty() {
        None
    } else {
        Some(diagram_values(
            &b.persistence(coeff_field).map_err(payload)?,
        ))
    };
    Ok(Pipeline {
        simplices: with_simplices.then(|| simplices(&b)),
        pairs,
    })
}

/// The flattening tolerance of the bindings: NaN (an omitted argument) is
/// off; anything else is checked by the builder (a finite number `>= 0`).
pub(crate) fn tolerance(flat_tolerance: f64) -> Option<f64> {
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

/// Diagram-only path shared by flat triples and the grouped JavaScript result.
pub(crate) fn alpha_diagram(
    coords: &[f64],
    cutoff: f64,
    field: i32,
    flat: f64,
) -> Out<(Option<tda_core::persistence::Diagram>, Option<Flattened>)> {
    use tda_core::persistence::FilteredCells;
    let (view, flattened) =
        alpha::alpha_boundary_flat(coords, cutoff, tolerance(flat)).map_err(verbatim)?;
    let diagram = if view.num_cells() == 0 {
        None
    } else {
        Some(view.into_diagram(field).map_err(payload)?)
    };
    Ok((diagram, flattened))
}

/// `weightedAlphaPipeline`.
pub fn weighted_alpha_pipeline(
    coords: &[f64],
    max_squared_radius: f64,
    coeff_field: i32,
    with_simplices: bool,
    flat_tolerance: f64,
) -> Out<(Pipeline, Option<Flattened>)> {
    if !with_simplices {
        let (diagram, flattened) =
            alpha_diagram(coords, max_squared_radius, coeff_field, flat_tolerance)?;
        let pairs = diagram.as_ref().map(diagram_values);
        return Ok((
            Pipeline {
                simplices: None,
                pairs,
            },
            flattened,
        ));
    }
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
    fn the_crate_s_one_call_is_the_binding() {
        for tolerance in [None, Some(0.5)] {
            let (p, f) =
                weighted_alpha_pipeline(&TETRA, 0.0, 2, false, tolerance.unwrap_or(f64::NAN))
                    .unwrap();
            let (one, g) = alpha::alpha_persistence(&TETRA, 0.0, tolerance, 2).unwrap();
            assert_eq!(p.pairs, Some(tda_core::flatten_pairs(&one)));
            assert_eq!(f, g);
        }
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
