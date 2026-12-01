//! The box filtration: the bindings `boxFiltrationFlat` and
//! `boxFiltrationPipeline`.

use super::geometry::{pipeline, Pipeline};
use super::{simplices_of, too_large, Failure, Out, Simplices};
use tda_core::boxes::{self, Error};
use tda_core::complex::Complex;

/// The builder's numbers (`addExtras` of the glue for `BoxBuilt`), in the
/// glue's key order; the `int` fields are exact integers.
#[derive(Debug, Clone, PartialEq)]
pub struct BoxExtras {
    /// `boxExtents`, when asked for.
    pub box_extents: Option<Vec<f64>>,
    /// `dimension`.
    pub dimension: f64,
    /// `numBoxes`.
    pub num_boxes: f64,
    /// `numSteps`.
    pub num_steps: f64,
    /// `stepSize`.
    pub step_size: f64,
    /// `alpha`.
    pub alpha: f64,
    /// `maxBirthStep`.
    pub max_birth_step: f64,
    /// `numEdges`.
    pub num_edges: f64,
    /// `numExpansions`.
    pub num_expansions: f64,
    /// `numDescentSteps`.
    pub num_descent_steps: f64,
    /// `numIterationCapHits`.
    pub num_iteration_cap_hits: f64,
}

/// Box filtration: the builder's message without a prefix, an invalid
/// argument a `RangeError`, a size limit an `Error`.
fn build(
    points: &[f64],
    dimension: i32,
    step_size: f64,
    alpha: f64,
    max_steps: i32,
    max_simplex_dim: i32,
    keep_extents: bool,
) -> Out<(Complex, BoxExtras)> {
    let b = boxes::box_filtration(
        points,
        dimension,
        step_size,
        alpha,
        max_steps,
        max_simplex_dim,
        keep_extents,
    )
    .map_err(|e| match e {
        Error::Invalid(_) => Failure::range(e.message()),
        Error::TooLarge(_) => too_large(e.message()),
        // A refusal this binding does not know yet: an engine failure.
        _ => Failure::error(e.message()),
    })?;
    // tda-core-c appends the numbers to the extents' own buffer; a failed
    // reservation there is the core's out-of-memory refusal.
    let mut extents = b.box_extents;
    if keep_extents && extents.try_reserve_exact(10).is_err() {
        return Err(too_large(format!(
            "input too large: box_filtration: the boxes of {} points at {} steps do not fit in memory; \
             use a larger stepSize or a smaller maxSteps",
            b.num_boxes,
            i64::from(b.num_steps) + 1
        )));
    }
    let extras = BoxExtras {
        box_extents: keep_extents.then_some(extents),
        dimension: f64::from(b.dimension),
        num_boxes: f64::from(b.num_boxes),
        num_steps: f64::from(b.num_steps),
        step_size: b.step_size,
        alpha: b.alpha,
        max_birth_step: f64::from(b.max_birth_step),
        num_edges: b.num_edges as f64,
        num_expansions: b.num_expansions as f64,
        num_descent_steps: b.num_descent_steps as f64,
        num_iteration_cap_hits: b.num_iteration_cap_hits as f64,
    };
    Ok((b.complex, extras))
}

/// `boxFiltrationFlat`: the complex, then the extras.
pub fn box_complex(
    points: &[f64],
    dimension: i32,
    step_size: f64,
    alpha: f64,
    max_steps: i32,
    max_simplex_dim: i32,
    include_box_extents: bool,
) -> Out<(Simplices, BoxExtras)> {
    let (c, extras) = build(
        points,
        dimension,
        step_size,
        alpha,
        max_steps,
        max_simplex_dim,
        include_box_extents,
    )?;
    Ok((simplices_of(c)?, extras))
}

/// `boxFiltrationPipeline`: the extras, then the fused result.
#[allow(clippy::too_many_arguments)]
pub fn box_pipeline(
    points: &[f64],
    dimension: i32,
    step_size: f64,
    alpha: f64,
    max_steps: i32,
    max_simplex_dim: i32,
    include_box_extents: bool,
    coeff_field: i32,
    with_simplices: bool,
) -> Out<(BoxExtras, Pipeline)> {
    let (c, extras) = build(
        points,
        dimension,
        step_size,
        alpha,
        max_steps,
        max_simplex_dim,
        include_box_extents,
    )?;
    Ok((extras, pipeline(c, coeff_field, with_simplices)?))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn refusals_keep_the_cpp_text_and_kind() {
        let pts = [0.0, 0.0, 1.0, 0.0];
        let e = box_complex(&pts, 2, 1e-10, 0.5, 0, 1, false).unwrap_err();
        assert_eq!(
            e,
            Failure::range("box_filtration: step size too small for this point cloud")
        );
        let e = box_complex(&pts, 2, 2.5e-8, 0.5, 0, 1, false).unwrap_err();
        assert!(
            e.range
                && e.message
                    .ends_with("use a larger stepSize or a smaller maxSteps")
        );
    }

    #[test]
    fn the_numbers_and_the_extents() {
        let pts = [0.0, 0.0, 1.0, 0.0, 0.0, 1.0];
        let (s, x) = box_complex(&pts, 2, 0.5, 1.0, 0, 2, true).unwrap();
        assert_eq!(x.box_extents.as_ref().map(Vec::len), Some(4 * 3 * 4));
        assert_eq!((x.dimension, x.num_boxes, x.num_steps), (2.0, 3.0, 3.0));
        let (y, p) = box_pipeline(&pts, 2, 0.5, 1.0, 0, 2, true, 2, true).unwrap();
        assert_eq!(x, y);
        assert_eq!(p.simplices, Some(s));
        // The crate's one call gives the binding's pairs.
        let one = boxes::box_filtration_persistence(&pts, 2, 0.5, 1.0, 0, 2, 2).unwrap();
        assert_eq!(p.pairs, Some(tda_core::flatten_pairs(&one)));
    }
}
