//! The weighted alpha and Delaunay–Čech complexes: the bindings
//! `weightedAlphaComplexFlat`, `weightedAlphaPipeline` and
//! `delaunayCechComplexFlat`, and the fused result of a bulk complex
//! (`cechPipeline` for points in dimension 1 to 3).

use super::geometry::Pipeline;
use super::{diagram_values, payload, Out, Simplices};
use tda_core::alpha::flatten::ProjectionInfo;
use tda_core::alpha::{self, Bulk};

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
fn tolerance(relative_projection_tolerance: f64) -> Option<f64> {
    (!relative_projection_tolerance.is_nan()).then_some(relative_projection_tolerance)
}

/// `weightedAlphaComplexFlat`: `coords` as `[x, y, z, weight]` per point;
/// a non-positive `max_squared_radius` keeps everything; `relative_projection_tolerance`
/// as [`tolerance`]. Returns the optional projection information alongside the simplices.
pub fn weighted_alpha_complex(
    coords: &[f64],
    max_squared_radius: f64,
    relative_projection_tolerance: f64,
) -> Out<(Simplices, Option<ProjectionInfo>)> {
    let (b, f) = alpha::alpha_bulk_flat(
        coords,
        max_squared_radius,
        tolerance(relative_projection_tolerance),
    )
    .map_err(super::builder_failure)?;
    Ok((simplices(&b), f))
}

/// Build a diagram without retaining simplex vertex tuples.
pub(crate) fn alpha_diagram(
    coords: &[f64],
    cutoff: f64,
    field: i32,
    flat: f64,
) -> Out<(tda_core::persistence::Diagram, Option<ProjectionInfo>)> {
    let (view, projection_info) = alpha::alpha_boundary_flat(coords, cutoff, tolerance(flat))
        .map_err(super::builder_failure)?;
    // At least one site of maximum weight survives and its value is
    // nonpositive. A positive cutoff (or no cutoff) always retains it.
    let diagram = view.into_diagram(field).map_err(payload)?;
    Ok((diagram, projection_info))
}

/// Build a diagram and expose the simplex rows to the output adapter.
pub(crate) fn alpha_with_complex(
    coords: &[f64],
    cutoff: f64,
    field: i32,
    flat: f64,
) -> Out<alpha::AlphaDiagramAndComplex> {
    alpha::alpha_diagram_and_complex(coords, cutoff, tolerance(flat), field)
        .map_err(super::builder_failure)
}

/// `delaunayCechComplexFlat`.
pub fn delaunay_cech_complex(
    points: &[f64],
    dimension: i32,
    max_radius: f64,
    max_simplex_dimension: i32,
    relative_projection_tolerance: f64,
) -> Out<(Simplices, Option<ProjectionInfo>)> {
    let (b, f) = alpha::delaunay_cech_bulk_flat(
        points,
        dimension,
        max_radius,
        max_simplex_dimension,
        tolerance(relative_projection_tolerance),
    )
    .map_err(super::builder_failure)?;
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
    fn both_alpha_calls_report_radius_range_errors() {
        for s in [2f64.powi(-600), 2f64.powi(530)] {
            let points = [0., 0., 0., 0., s, 0., 0., 0.];
            let e = weighted_alpha_complex(&points, 1., f64::NAN).unwrap_err();
            assert!(
                e.range && e.message.ends_with("rescale the points"),
                "{e:?}"
            );
            let p = alpha_diagram(&points, 1., 2, f64::NAN).unwrap_err();
            assert_eq!(
                alpha_with_complex(&points, 1., 2, f64::NAN).err().unwrap(),
                e
            );
            assert_eq!(e, p);
        }
    }

    #[test]
    fn the_crate_s_one_call_is_the_binding() {
        for tolerance in [None, Some(0.5)] {
            let (diagram, f) =
                alpha_diagram(&TETRA, 0.0, 2, tolerance.unwrap_or(f64::NAN)).unwrap();
            let (one, g) = alpha::alpha_persistence(&TETRA, 0.0, tolerance, 2).unwrap();
            assert_eq!(diagram.to_pairs(), one);
            assert_eq!(f, g);
        }
    }

    #[test]
    fn fused_rows_and_diagram_match_the_separate_calls() {
        let (s, _) = weighted_alpha_complex(&TETRA, 0.0, f64::NAN).unwrap();
        let expected =
            super::super::persistence(s.vertices(), s.offsets(), s.filtrations(), 2).unwrap();
        let fused = alpha_with_complex(&TETRA, 0.0, 2, f64::NAN).unwrap();
        assert_eq!(fused.rows().len(), s.len());
        for (i, (row, value)) in fused.rows().enumerate() {
            let vertices = &s.vertices()[s.offsets()[i] as usize..s.offsets()[i + 1] as usize];
            assert!(row.iter().map(|&v| v as i32).eq(vertices.iter().copied()));
            assert_eq!(value.to_bits(), s.filtrations()[i].to_bits());
        }
        assert_eq!(diagram_values(&fused.diagram), expected);
    }

    #[test]
    fn invalid_field_is_a_range_error() {
        let e = alpha_diagram(&TETRA, 0.0, 4, f64::NAN).unwrap_err();
        assert_eq!(
            alpha_with_complex(&TETRA, 0.0, 4, f64::NAN).err(),
            Some(e.clone())
        );
        assert_eq!(
            e,
            super::super::Failure::range("coefficient field must be a prime, got 4")
        );
    }
}

#[test]
fn empty_bulk_contracts_preserve_the_absent_diagram() {
    // As in the flat ABI an empty complex bypasses field validation.
    for keep in [true, false] {
        let r = pipeline(Bulk::default(), 4, keep).unwrap();
        assert_eq!(r.pairs, None);
        assert_eq!(r.simplices.is_some(), keep);
        if let Some(s) = r.simplices {
            assert!(s.is_empty());
            assert_eq!(s.offsets(), [0]);
        }
    }
}
