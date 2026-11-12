//! Adapters for [`crate::api::two_parameter`].

use crate::api::two_parameter as t;
use crate::{copy_f64, copy_u32, object, throw};
use wasm_bindgen::prelude::*;

/// `{ xs, ys, generators, relations, offsets, rows }`.
fn presentation(f: t::Flat) -> Result<JsValue, JsValue> {
    #[cfg(target_arch = "wasm32")]
    memory_phase::set(15);
    Ok(object(&[
        ("xs", copy_f64(&f.xs)?),
        ("ys", copy_f64(&f.ys)?),
        ("generators", copy_u32(&f.generators)?),
        ("relations", copy_u32(&f.relations)?),
        ("offsets", copy_u32(&f.offsets)?),
        ("rows", copy_u32(&f.rows)?),
    ]))
}

#[wasm_bindgen(js_name = functionRipsPresentationFlat)]
pub fn function_rips_presentation_flat(
    points: &[f64],
    dimension: i32,
    function: &[f64],
    threshold: f64,
    degree: i32,
) -> Result<JsValue, JsValue> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(46, 5);
    t::function_rips_points(points, dimension, function, threshold, degree)
        .map_err(throw)
        .and_then(presentation)
}

#[wasm_bindgen(js_name = functionRipsPresentationFromMatrixFlat)]
pub fn function_rips_presentation_from_matrix_flat(
    matrix: &[f64],
    num_points: i32,
    function: &[f64],
    threshold: f64,
    degree: i32,
) -> Result<JsValue, JsValue> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(47, 5);
    t::function_rips_matrix(matrix, num_points, function, threshold, degree)
        .map_err(throw)
        .and_then(presentation)
}

#[wasm_bindgen(js_name = bifiltrationPresentationFlat)]
pub fn bifiltration_presentation_flat(
    dims: &[u8],
    grades: &[f64],
    offsets: &[u32],
    facets: &[u32],
    degree: i32,
) -> Result<JsValue, JsValue> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(48, 5);
    t::bifiltration(dims, grades, offsets, facets, degree)
        .map_err(throw)
        .and_then(presentation)
}

#[wasm_bindgen(js_name = multicriticalPresentationFlat)]
pub fn multicritical_presentation_flat(
    dims: &[u8],
    grade_offsets: &[u32],
    grades: &[f64],
    offsets: &[u32],
    facets: &[u32],
    degree: i32,
) -> Result<JsValue, JsValue> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(51, 5);
    t::multicritical(dims, grade_offsets, grades, offsets, facets, degree)
        .map_err(throw)
        .and_then(presentation)
}

#[wasm_bindgen(js_name = degreeRipsPresentationFlat)]
pub fn degree_rips_presentation_flat(
    points: &[f64],
    dimension: i32,
    threshold: f64,
    degree: i32,
) -> Result<JsValue, JsValue> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(52, 5);
    t::degree_rips_points(points, dimension, threshold, degree)
        .map_err(throw)
        .and_then(presentation)
}

#[wasm_bindgen(js_name = degreeRipsPresentationFromMatrixFlat)]
pub fn degree_rips_presentation_from_matrix_flat(
    matrix: &[f64],
    num_points: i32,
    threshold: f64,
    degree: i32,
) -> Result<JsValue, JsValue> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(53, 5);
    t::degree_rips_matrix(matrix, num_points, threshold, degree)
        .map_err(throw)
        .and_then(presentation)
}

/// `{ syzygies, hilbert }`.
#[wasm_bindgen(js_name = presentationInvariantsFlat)]
pub fn presentation_invariants_flat(
    xs: &[f64],
    ys: &[f64],
    generators: &[u32],
    relations: &[u32],
    offsets: &[u32],
    rows: &[u32],
) -> Result<JsValue, JsValue> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(49, 5);
    let i = t::invariants(xs, ys, generators, relations, offsets, rows).map_err(throw)?;
    #[cfg(target_arch = "wasm32")]
    memory_phase::set(15);
    Ok(object(&[
        ("syzygies", copy_u32(&i.syzygies)?),
        ("hilbert", copy_u32(&i.hilbert)?),
    ]))
}

/// `{ pairs, offsets }`: the barcodes of the lines end to end.
#[wasm_bindgen(js_name = presentationSliceFlat)]
#[allow(clippy::too_many_arguments)]
pub fn presentation_slice_flat(
    xs: &[f64],
    ys: &[f64],
    generators: &[u32],
    relations: &[u32],
    offsets: &[u32],
    rows: &[u32],
    lines: &[f64],
) -> Result<JsValue, JsValue> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(50, 5);
    let (bars, starts) =
        t::slices(xs, ys, generators, relations, offsets, rows, lines).map_err(throw)?;
    #[cfg(target_arch = "wasm32")]
    memory_phase::set(15);
    Ok(object(&[
        ("pairs", copy_f64(&bars)?),
        ("offsets", copy_u32(&starts)?),
    ]))
}
