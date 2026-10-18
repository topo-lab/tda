//! The WebAssembly module of `@topolab/tda-wasm` (`dist/tda.wasm`, built by
//! `scripts/build_wasm.sh`): wasm-bindgen over [`tda_core`] and
//! [`ot_diagram`] (README.md). Each export keeps the name, the arguments and
//! the result of the Embind binding it replaced on 2026-10-16 (the glue in
//! historical `src/persistent_cohomology.cpp`, deleted then; it is in the git
//! history), so the TypeScript layer calls it as it called that module; the
//! logic is in [`api`] (natively tested), and this file only adapts types:
//! slices in, typed arrays or plain objects of typed arrays out, a
//! [`api::Failure`] thrown as a `RangeError` or an `Error`.
//!
//! No `unsafe`: wasm-bindgen copies every `&[T]` argument into linear memory
//! and every returned `Vec<T>` out of it.

#![forbid(unsafe_code)]
#![allow(clippy::too_many_arguments)]

pub mod api;
mod bind_builders;
mod bind_geometry;

use api::Failure;
use core::cell::RefCell;
use core::sync::atomic::{AtomicUsize, Ordering};
use js_sys::{Float64Array, Int32Array, Object, Reflect, Uint32Array, Uint8Array};
use wasm_bindgen::prelude::*;

// Flags (Embind `bool`) arrive as `JsValue` and are read with `is_truthy()`:
// Embind converts by JavaScript truthiness, while a wasm-bindgen `bool`
// parameter is ToInt32(x) != 0 ('x', 0.5, 2^32, {} and [] differ).

pub(crate) fn throw(f: Failure) -> JsValue {
    if f.range {
        js_sys::RangeError::new(&f.message).into()
    } else {
        js_sys::Error::new(&f.message).into()
    }
}

pub(crate) fn object(entries: &[(&'static str, JsValue)]) -> JsValue {
    let o = Object::new();
    for (key, value) in entries {
        set(&o, key, value);
    }
    o.into()
}

thread_local! {
    /// The result keys already made into JavaScript strings, by the address
    /// of their `'static` text: a key is decoded from UTF-8 once per
    /// instance instead of on every call (Embind cached its key strings the
    /// same way). At most a few dozen entries (the literal keys of this
    /// crate).
    static KEYS: RefCell<Vec<(&'static str, JsValue)>> = const { RefCell::new(Vec::new()) };
}

/// `o[key] = value` on a plain object.
///
/// No borrow of [`KEYS`] is held while JavaScript runs: `Reflect.set` can
/// run a setter inherited from `Object.prototype`, and making a key string
/// runs the glue's decoder, either of which may call this module again.
pub(crate) fn set(o: &Object, key: &'static str, value: &JsValue) {
    // The same address and length is the same immutable text.
    let same = |k: &&'static str| core::ptr::eq(k.as_ptr(), key.as_ptr()) && k.len() == key.len();
    let cached = KEYS.with(|keys| {
        keys.borrow()
            .iter()
            .find(|(k, _)| same(k))
            .map(|(_, v)| v.clone())
    });
    let js_key = match cached {
        Some(v) => v,
        None => {
            let v = JsValue::from_str(key);
            KEYS.with(|keys| {
                let mut keys = keys.borrow_mut();
                if !keys.iter().any(|(k, _)| same(k)) {
                    keys.push((key, v.clone()));
                }
            });
            v
        }
    };
    // Reflect.set on a plain object cannot fail, but may run a setter.
    let _ = Reflect::set(o, &js_key, value);
}

/// The complex copied into three typed arrays straight from its own arrays
/// (one copy each, as the glue's `typed_memory_view(...).slice()`).
pub(crate) fn simplices(s: api::Simplices) -> JsValue {
    object(&[
        ("vertices", Int32Array::from(s.vertices()).into()),
        ("offsets", Uint32Array::from(s.offsets()).into()),
        ("filtrations", Float64Array::from(s.filtrations()).into()),
    ])
}

/// The glue's `pipelineResult`: the builder's extras first (`entries`), then
/// `simplices` when asked for, then `pairs`, or `empty: true` for an empty
/// complex.
pub(crate) fn pipeline(
    mut entries: Vec<(&'static str, JsValue)>,
    p: api::geometry::Pipeline,
) -> JsValue {
    if let Some(s) = p.simplices {
        entries.push(("simplices", simplices(s)));
    }
    match p.pairs {
        Some(pairs) => entries.push(("pairs", Float64Array::from(&pairs[..]).into())),
        None => entries.push(("empty", JsValue::TRUE)),
    }
    object(&entries)
}

fn representatives(r: api::Representatives) -> JsValue {
    object(&[
        ("pairs", Float64Array::from(&r.pairs[..]).into()),
        ("pairIndex", Uint32Array::from(&r.pair_index[..]).into()),
        (
            "simplexOffsets",
            Uint32Array::from(&r.simplex_offsets[..]).into(),
        ),
        (
            "vertexOffsets",
            Uint32Array::from(&r.vertex_offsets[..]).into(),
        ),
        ("vertices", Int32Array::from(&r.vertices[..]).into()),
        ("coefficients", Int32Array::from(&r.coefficients[..]).into()),
    ])
}

/// The package version this module was built as (package.json's).
#[wasm_bindgen]
pub fn version() -> String {
    env!("TDA_WASM_VERSION").to_string()
}

#[wasm_bindgen(js_name = mapperFlat)]
pub fn mapper_flat(
    points: &[f64],
    d: i32,
    values: &[f64],
    intervals: f64,
    overlap: f64,
    epsilon: f64,
) -> Result<Vec<f64>, JsValue> {
    api::mapper(points, d, values, intervals, overlap, epsilon).map_err(throw)
}

#[wasm_bindgen(js_name = longPairsFlat)]
pub fn long_pairs_flat(flat: &[f64], min_persistence: f64) -> Vec<f64> {
    api::long_pairs(flat, min_persistence)
}

#[wasm_bindgen(js_name = ripsComplexFlat)]
pub fn rips_complex_flat(
    points: &[f64],
    dimension: i32,
    max_edge_length: f64,
    max_simplex_dimension: i32,
) -> Result<JsValue, JsValue> {
    api::rips_complex(points, dimension, max_edge_length, max_simplex_dimension)
        .map(simplices)
        .map_err(throw)
}

#[wasm_bindgen(js_name = ripsComplexFromMatrixFlat)]
pub fn rips_complex_from_matrix_flat(
    matrix: &[f64],
    num_points: i32,
    max_edge_length: f64,
    max_simplex_dimension: i32,
) -> Result<JsValue, JsValue> {
    api::rips_complex_from_matrix(matrix, num_points, max_edge_length, max_simplex_dimension)
        .map(simplices)
        .map_err(throw)
}

#[wasm_bindgen(js_name = cubicalComplexFlat)]
pub fn cubical_complex_flat(dimensions: &[u32], values: &[f64]) -> Result<JsValue, JsValue> {
    let c = api::cubical_complex(dimensions, values).map_err(throw)?;
    Ok(object(&[
        ("cells", Uint32Array::from(&c.cells[..]).into()),
        ("dimensions", Uint8Array::from(&c.dimensions[..]).into()),
        ("filtrations", Float64Array::from(&c.filtrations[..]).into()),
    ]))
}

#[wasm_bindgen(js_name = persistenceFlat)]
pub fn persistence_flat(
    vertices: &[i32],
    offsets: &[u32],
    filtrations: &[f64],
    coeff_field: i32,
) -> Result<Vec<f64>, JsValue> {
    api::persistence(vertices, offsets, filtrations, coeff_field).map_err(throw)
}

/// Undeleted [`PreparedComplex`] objects (`liveCount`, for tests).
static LIVE: AtomicUsize = AtomicUsize::new(0);

/// The native snapshot behind `prepareComplex` (src/prepared.ts). `delete()`
/// frees it (the name the Embind class had and src/prepared.ts calls);
/// wasm-bindgen's `free()` does too.
#[wasm_bindgen]
pub struct PreparedComplex(api::Prepared);

#[wasm_bindgen]
impl PreparedComplex {
    #[wasm_bindgen(constructor)]
    pub fn new(
        vertices: &[i32],
        offsets: &[u32],
        filtrations: &[f64],
    ) -> Result<PreparedComplex, JsValue> {
        let p = api::Prepared::new(vertices, offsets, filtrations).map_err(throw)?;
        LIVE.fetch_add(1, Ordering::Relaxed);
        Ok(PreparedComplex(p))
    }

    #[wasm_bindgen(js_name = liveCount)]
    pub fn live_count() -> usize {
        LIVE.load(Ordering::Relaxed)
    }

    pub fn persistence(&mut self, coeff_field: i32) -> Result<Vec<f64>, JsValue> {
        self.0.persistence(coeff_field).map_err(throw)
    }

    /// Frees the object: the Embind class's name for it, which
    /// src/prepared.ts calls.
    pub fn delete(self) {}
}

impl Drop for PreparedComplex {
    fn drop(&mut self) {
        LIVE.fetch_sub(1, Ordering::Relaxed);
    }
}

#[wasm_bindgen(js_name = cubicalPersistenceFlat)]
pub fn cubical_persistence_flat(
    dimensions: &[u32],
    values: &[f64],
    coeff_field: i32,
) -> Result<Vec<f64>, JsValue> {
    api::cubical_persistence(dimensions, values, coeff_field).map_err(throw)
}

#[wasm_bindgen(js_name = cubicalVertexPersistenceFlat)]
pub fn cubical_vertex_persistence_flat(
    values: &[f64],
    width: u32,
    height: u32,
) -> Result<Vec<f64>, JsValue> {
    api::cubical_vertex_persistence(values, width, height).map_err(throw)
}

#[wasm_bindgen(js_name = ripsPersistenceFlat)]
pub fn rips_persistence_flat(
    points: &[f64],
    dimension: i32,
    max_dim: i32,
    threshold: f64,
    modulus: i32,
) -> Result<Vec<f64>, JsValue> {
    api::rips_persistence(points, dimension, max_dim, threshold, modulus).map_err(throw)
}

#[wasm_bindgen(js_name = ripsPersistenceFromDistanceMatrixFlat)]
pub fn rips_persistence_from_distance_matrix_flat(
    matrix: &[f64],
    num_points: i32,
    max_dim: i32,
    threshold: f64,
    modulus: i32,
) -> Result<Vec<f64>, JsValue> {
    api::rips_persistence_from_matrix(matrix, num_points, max_dim, threshold, modulus)
        .map_err(throw)
}

#[wasm_bindgen(js_name = ripsRepresentativesFlat)]
pub fn rips_representatives_flat(
    points: &[f64],
    dimension: i32,
    max_dim: i32,
    threshold: f64,
    modulus: i32,
    kind: i32,
    dims_mask: i32,
    min_persistence: f64,
) -> Result<JsValue, JsValue> {
    api::rips_representatives(
        points,
        dimension,
        max_dim,
        threshold,
        modulus,
        kind,
        dims_mask,
        min_persistence,
    )
    .map(representatives)
    .map_err(throw)
}

#[wasm_bindgen(js_name = ripsRepresentativesFromDistanceMatrixFlat)]
pub fn rips_representatives_from_distance_matrix_flat(
    matrix: &[f64],
    num_points: i32,
    max_dim: i32,
    threshold: f64,
    modulus: i32,
    kind: i32,
    dims_mask: i32,
    min_persistence: f64,
) -> Result<JsValue, JsValue> {
    api::rips_representatives_from_matrix(
        matrix,
        num_points,
        max_dim,
        threshold,
        modulus,
        kind,
        dims_mask,
        min_persistence,
    )
    .map(representatives)
    .map_err(throw)
}

#[wasm_bindgen(js_name = zigzagPersistenceFlat)]
pub fn zigzag_persistence_flat(records: &[f64], with_values: JsValue) -> Result<JsValue, JsValue> {
    let z = api::zigzag(records, with_values.is_truthy()).map_err(throw)?;
    let indices = ("indices", Float64Array::from(&z.indices[..]).into());
    Ok(match z.values {
        Some(v) => object(&[indices, ("values", Float64Array::from(&v[..]).into())]),
        None => object(&[indices]),
    })
}

#[wasm_bindgen(js_name = volumeOptimalCyclesFlat)]
pub fn volume_optimal_cycles_flat(
    vertices: &[i32],
    offsets: &[u32],
    filtrations: &[f64],
    ambient_dim: i32,
    single: JsValue,
    birth: f64,
    death: f64,
    min_persistence: f64,
) -> Result<Vec<f64>, JsValue> {
    api::volume_optimal_cycles(
        vertices,
        offsets,
        filtrations,
        ambient_dim,
        single.is_truthy(),
        birth,
        death,
        min_persistence,
    )
    .map_err(throw)
}

#[wasm_bindgen(js_name = diagramBottleneckFlat)]
pub fn diagram_bottleneck_flat(d: &[f64], e: &[f64]) -> Result<Vec<f64>, JsValue> {
    api::diagram_bottleneck(d, e).map_err(throw)
}

#[wasm_bindgen(js_name = diagramWassersteinFlat)]
pub fn diagram_wasserstein_flat(
    d: &[f64],
    e: &[f64],
    order: f64,
    internal_p: f64,
) -> Result<Vec<f64>, JsValue> {
    api::diagram_wasserstein(d, e, order, internal_p).map_err(throw)
}

#[wasm_bindgen(js_name = persistenceLandscapeFlat)]
pub fn persistence_landscape_flat(
    pairs: &[f64],
    first: i32,
    last: i32,
    grid: &[f64],
) -> Result<Vec<f64>, JsValue> {
    api::persistence_landscape(pairs, first, last, grid).map_err(throw)
}

#[wasm_bindgen(js_name = persistenceImageFlat)]
pub fn persistence_image_flat(
    pairs: &[f64],
    rows: i32,
    cols: i32,
    auto_bounds: JsValue,
    birth_min: f64,
    birth_max: f64,
    pers_min: f64,
    pers_max: f64,
    sigma: f64,
    weight_power: f64,
) -> Result<Vec<f64>, JsValue> {
    api::persistence_image(
        pairs,
        rows,
        cols,
        auto_bounds.is_truthy(),
        birth_min,
        birth_max,
        pers_min,
        pers_max,
        sigma,
        weight_power,
    )
    .map_err(throw)
}

#[wasm_bindgen(js_name = bettiCurveFlat)]
pub fn betti_curve_flat(diagram: &[f64], grid: &[f64]) -> Result<Vec<f64>, JsValue> {
    api::betti_curve(diagram, grid).map_err(throw)
}

#[wasm_bindgen(js_name = bettiNumbersFlat)]
pub fn betti_numbers_flat(diagram: &[f64], t: f64) -> Result<Vec<f64>, JsValue> {
    api::betti_numbers(diagram, t).map_err(throw)
}

/// Allocate an uninitialised numerical input buffer without Rust's OOM abort.
/// The generated shim takes ownership after JS fills it. Its element layout
/// is identical to this allocation; on an earlier copy failure JS frees it.
#[wasm_bindgen]
pub fn oom_reserve(elements: usize, element_bytes: usize) -> usize {
    fn reserve<T>(n: usize) -> usize {
        let mut buffer = Vec::<T>::new();
        if buffer.try_reserve_exact(n).is_err() {
            return 0;
        }
        let ptr = buffer.as_mut_ptr() as usize;
        core::mem::forget(buffer);
        ptr
    }
    match element_bytes {
        1 => reserve::<u8>(elements),
        4 => reserve::<u32>(elements),
        8 => reserve::<f64>(elements),
        _ => 0,
    }
}
