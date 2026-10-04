//! wasm-bindgen surface for `tda-core`.
//!
//! Inputs are `Float64Array`s (copied into wasm memory by wasm-bindgen);
//! every function returns a `Float64Array` of persistence pairs flattened as
//! `[dim, birth, death, ...]`, with `death = Infinity` for essential classes.
//! Invalid input throws a JS `Error`.

use tda_core::rips::{Collapse, RipsOptions};
use wasm_bindgen::prelude::*;

fn collapse_policy(code: u32) -> Result<Collapse, JsError> {
    match code {
        0 => Ok(Collapse::Auto),
        1 => Ok(Collapse::Never),
        2 => Ok(Collapse::Always),
        _ => Err(JsError::new("collapse must be 0 (auto), 1 (never) or 2 (always)")),
    }
}

fn opts(threshold: f64, max_dim: u32, modulus: u32, collapse: u32) -> Result<RipsOptions, JsError> {
    Ok(RipsOptions {
        threshold,
        max_dim: max_dim as usize,
        modulus,
        collapse: collapse_policy(collapse)?,
    })
}

fn flat(r: Result<Vec<tda_core::Pair>, tda_core::Error>) -> Result<Vec<f64>, JsError> {
    r.map(|p| tda_core::flatten_pairs(&p))
        .map_err(|e| JsError::new(&e.to_string()))
}

/// Vietoris–Rips persistence of a row-major point cloud.
#[wasm_bindgen(js_name = ripsFromPoints)]
pub fn rips_from_points(
    points: &[f64],
    dim: u32,
    max_dim: u32,
    threshold: f64,
    modulus: u32,
    collapse: u32,
) -> Result<Vec<f64>, JsError> {
    let o = opts(threshold, max_dim, modulus, collapse)?;
    flat(tda_core::rips::rips_from_points(points, dim as usize, &o))
}

/// Vietoris–Rips persistence of a dense row-major `n x n` distance matrix
/// (strict lower triangle read; `Infinity` = no edge).
#[wasm_bindgen(js_name = ripsFromDistanceMatrix)]
pub fn rips_from_distance_matrix(
    matrix: &[f64],
    n: u32,
    max_dim: u32,
    threshold: f64,
    modulus: u32,
    collapse: u32,
) -> Result<Vec<f64>, JsError> {
    let o = opts(threshold, max_dim, modulus, collapse)?;
    flat(tda_core::rips::rips_from_distance_matrix(matrix, n as usize, &o))
}

/// Version of the Rust core.
#[wasm_bindgen(js_name = coreVersion)]
pub fn core_version() -> String {
    env!("CARGO_PKG_VERSION").to_string()
}
