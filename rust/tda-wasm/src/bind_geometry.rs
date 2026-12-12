//! Adapters for [`crate::api::geometry`] (the full Čech and witness
//! complexes) and [`crate::api::chromatic_alpha`].

use crate::api::geometry as g;
use crate::{pipeline, simplices, throw};
use wasm_bindgen::prelude::*;

#[wasm_bindgen(js_name = cechComplexFlat)]
pub fn cech_complex_flat(
    points: &[f64],
    dimension: i32,
    max_radius: f64,
    max_simplex_dimension: i32,
) -> Result<JsValue, JsValue> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(42, 5);
    g::cech_complex(points, dimension, max_radius, max_simplex_dimension)
        .map_err(throw)
        .and_then(simplices)
}

/// `{ simplices?, pairs }` or `{ simplices?, empty: true }`, as the glue's
/// `pipelineResult`; for points in dimension 1 to 3 its
/// `bulkPipelineResult` of the Delaunay–Čech complex (the same shape).
#[wasm_bindgen(js_name = cechPipeline)]
pub fn cech_pipeline(
    points: &[f64],
    dimension: i32,
    max_radius: f64,
    max_simplex_dimension: i32,
    coeff_field: i32,
    with_simplices: JsValue,
) -> Result<JsValue, JsValue> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(43, 5);
    let p = g::cech_pipeline(
        points,
        dimension,
        max_radius,
        max_simplex_dimension,
        coeff_field,
        with_simplices.is_truthy(),
    )
    .map_err(throw)?;
    pipeline(Vec::new(), p)
}

#[wasm_bindgen(js_name = euclideanWitnessComplexFlat)]
pub fn euclidean_witness_complex_flat(
    points: &[f64],
    dimension: i32,
    num_landmarks: i32,
    max_alpha_square: f64,
    max_simplex_dimension: i32,
) -> Result<JsValue, JsValue> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(44, 17);
    g::witness_complex(
        points,
        dimension,
        num_landmarks,
        max_alpha_square,
        max_simplex_dimension,
    )
    .map_err(throw)
    .and_then(simplices)
}

#[wasm_bindgen(js_name = chromaticAlphaComplexFlat)]
pub fn chromatic_alpha_complex_flat(
    points: &[f64],
    dimension: u32,
    colors: &[f64],
    max_squared_radius: f64,
    max_simplex_dimension: i32,
    survivors_and_all_points: bool,
) -> Result<JsValue, JsValue> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(45, 5);
    crate::api::chromatic_alpha::chromatic_alpha(
        points,
        dimension,
        colors,
        max_squared_radius,
        max_simplex_dimension,
        survivors_and_all_points,
    )
    .map_err(throw)
    .and_then(simplices)
}
