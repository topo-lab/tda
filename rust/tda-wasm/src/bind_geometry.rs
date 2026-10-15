//! Adapters for [`crate::api::geometry`] (the full Čech and witness
//! complexes) and [`crate::api::coupled_alpha`].

use crate::api::geometry as g;
use crate::{object, simplices, throw};
use js_sys::Float64Array;
use wasm_bindgen::prelude::*;

#[wasm_bindgen(js_name = cechComplexFlat)]
pub fn cech_complex_flat(
    points: &[f64],
    dimension: i32,
    max_radius: f64,
    max_simplex_dimension: i32,
) -> Result<JsValue, JsValue> {
    g::cech_complex(points, dimension, max_radius, max_simplex_dimension)
        .map(simplices)
        .map_err(throw)
}

/// `{ simplices?, pairs }` or `{ simplices?, empty: true }`, as the glue's
/// `pipelineResult`.
#[wasm_bindgen(js_name = cechPipeline)]
pub fn cech_pipeline(
    points: &[f64],
    dimension: i32,
    max_radius: f64,
    max_simplex_dimension: i32,
    coeff_field: i32,
    with_simplices: JsValue,
) -> Result<JsValue, JsValue> {
    let p = g::cech_pipeline(
        points,
        dimension,
        max_radius,
        max_simplex_dimension,
        coeff_field,
        with_simplices.is_truthy(),
    )
    .map_err(throw)?;
    let mut entries = Vec::with_capacity(2);
    if let Some(s) = p.simplices {
        entries.push(("simplices", simplices(s)));
    }
    match p.pairs {
        Some(pairs) => entries.push(("pairs", Float64Array::from(&pairs[..]).into())),
        None => entries.push(("empty", JsValue::TRUE)),
    }
    Ok(object(&entries))
}

#[wasm_bindgen(js_name = euclideanWitnessComplexFlat)]
pub fn euclidean_witness_complex_flat(
    points: &[f64],
    dimension: i32,
    num_landmarks: i32,
    max_alpha_square: f64,
    max_simplex_dimension: i32,
) -> Result<JsValue, JsValue> {
    g::witness_complex(
        points,
        dimension,
        num_landmarks,
        max_alpha_square,
        max_simplex_dimension,
    )
    .map(simplices)
    .map_err(throw)
}

#[wasm_bindgen(js_name = coupledAlphaComplex2DFlat)]
pub fn coupled_alpha_complex_2d_flat(
    points: &[f64],
    colors: &[f64],
    max_squared_radius: f64,
    max_simplex_dimension: i32,
) -> Result<JsValue, JsValue> {
    crate::api::coupled_alpha::coupled_alpha_complex(
        points,
        colors,
        max_squared_radius,
        max_simplex_dimension,
    )
    .map(simplices)
    .map_err(throw)
}
