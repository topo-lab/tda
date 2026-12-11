//! The WebAssembly module of `@topolab/tda` (`dist/tda.wasm`, built by
//! `scripts/build_wasm.sh`): wasm-bindgen over [`tda_core`] (README.md). The logic is in [`api`] (natively tested), and this file only adapts types:
//! slices in, typed arrays or plain objects of typed arrays out, a
//! [`api::Failure`] thrown as a `RangeError` or an `Error`.
//!
//! Unsafe code is isolated in the wasm allocator recorder. wasm-bindgen copies
//! every `&[T]` argument into linear memory
//! and every returned `Vec<T>` out of it.

#![deny(unsafe_code)]
#![allow(clippy::too_many_arguments)]

#[cfg(target_arch = "wasm32")]
#[allow(unsafe_code)]
mod oom;

pub mod api;
mod bind_builders;
mod bind_geometry;
mod bind_two_parameter;

use api::Failure;
use core::cell::RefCell;
use core::sync::atomic::{AtomicUsize, Ordering};
use js_sys::{Object, Reflect};
use wasm_bindgen::prelude::*;

// Flags arrive as `JsValue` and are read with `is_truthy()` for JavaScript
// truthiness; a wasm-bindgen `bool` parameter is ToInt32(x) != 0
// ('x', 0.5, 2^32, {} and [] differ).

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
    /// instance instead of on every call. At most a few dozen entries (the literal keys of this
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
pub(crate) fn simplices(s: api::Simplices) -> Result<JsValue, JsValue> {
    #[cfg(target_arch = "wasm32")]
    memory_phase::set(15);
    Ok(object(&[
        ("vertices", copy_i32(s.vertices())?),
        ("offsets", copy_u32(s.offsets())?),
        ("filtrations", copy_f64(s.filtrations())?),
    ]))
}

/// The glue's `pipelineResult`: the builder's extras first (`entries`), then
/// `simplices` when asked for, then `pairs`, or `empty: true` for an empty
/// complex.
pub(crate) fn pipeline(
    mut entries: Vec<(&'static str, JsValue)>,
    p: api::geometry::Pipeline,
) -> Result<JsValue, JsValue> {
    #[cfg(target_arch = "wasm32")]
    memory_phase::set(15);
    entries.reserve(2);
    if let Some(s) = p.simplices {
        entries.push(("simplices", simplices(s)?));
    }
    match p.pairs {
        Some(pairs) => entries.push(("pairs", copy_f64(&pairs[..])?)),
        None => entries.push(("empty", JsValue::TRUE)),
    }
    Ok(object(&entries))
}

fn representatives(r: api::Representatives) -> Result<JsValue, JsValue> {
    #[cfg(target_arch = "wasm32")]
    memory_phase::set(15);
    Ok(object(&[
        ("pairs", copy_f64(&r.pairs[..])?),
        ("pairIndex", copy_u32(&r.pair_index[..])?),
        ("simplexOffsets", copy_u32(&r.simplex_offsets[..])?),
        ("vertexOffsets", copy_u32(&r.vertex_offsets[..])?),
        ("vertices", copy_i32(&r.vertices[..])?),
        ("coefficients", copy_i32(&r.coefficients[..])?),
    ]))
}

/// The package version this module was built as (package.json's).
#[wasm_bindgen]
pub fn version() -> String {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(1, 23);
    env!("TDA_WASM_VERSION").to_string()
}

#[wasm_bindgen(js_name = longPairsFlat)]
pub fn long_pairs_flat(flat: &[f64], min_persistence: f64) -> Vec<f64> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(3, 15);
    api::long_pairs(flat, min_persistence)
}

#[wasm_bindgen(js_name = ripsComplexFlat)]
pub fn rips_complex_flat(
    points: &[f64],
    dimension: i32,
    max_edge_length: f64,
    max_simplex_dimension: i32,
) -> Result<JsValue, JsValue> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(4, 1);
    api::rips_complex(points, dimension, max_edge_length, max_simplex_dimension)
        .map_err(throw)
        .and_then(simplices)
}

#[wasm_bindgen(js_name = ripsComplexFromMatrixFlat)]
pub fn rips_complex_from_matrix_flat(
    matrix: &[f64],
    num_points: i32,
    max_edge_length: f64,
    max_simplex_dimension: i32,
) -> Result<JsValue, JsValue> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(5, 1);
    api::rips_complex_from_matrix(matrix, num_points, max_edge_length, max_simplex_dimension)
        .map_err(throw)
        .and_then(simplices)
}

#[wasm_bindgen(js_name = cubicalComplexFlat)]
pub fn cubical_complex_flat(dimensions: &[u32], values: &[f64]) -> Result<JsValue, JsValue> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(6, 8);
    let c = api::cubical_complex(dimensions, values).map_err(throw)?;
    Ok(object(&[
        ("cells", copy_u32(&c.cells[..])?),
        ("dimensions", copy_u8(&c.dimensions[..])?),
        ("filtrations", copy_f64(&c.filtrations[..])?),
    ]))
}

#[wasm_bindgen(js_name = persistenceFlat)]
pub fn persistence_flat(
    vertices: &[i32],
    offsets: &[u32],
    filtrations: &[f64],
    coeff_field: i32,
) -> Result<Vec<f64>, JsValue> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(7, 7);
    api::persistence(vertices, offsets, filtrations, coeff_field).map_err(throw)
}

#[wasm_bindgen(js_name = vineyardFlat)]
pub fn vineyard_flat(
    vertices: &[i32],
    offsets: &[u32],
    frames: &[f64],
    frame_count: u32,
    min_persistence: f64,
    coeff_field: i32,
    rep_times: &[f64],
    with_reps: JsValue,
    rep_dims: &[u32],
    filter_dims: JsValue,
) -> Result<JsValue, JsValue> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(46, 7);
    let v = api::vineyard(
        vertices,
        offsets,
        frames,
        frame_count,
        min_persistence,
        coeff_field,
        rep_times,
        with_reps.is_truthy(),
        rep_dims,
        filter_dims.is_truthy(),
    )
    .map_err(throw)?;
    #[cfg(target_arch = "wasm32")]
    memory_phase::set(15);
    vines(&v, &[])
}

fn vineyard_reps(r: &api::VineyardReps) -> Result<JsValue, JsValue> {
    Ok(object(&[
        ("times", copy_f64(&r.times[..])?),
        ("vines", copy_u32(&r.vines[..])?),
        ("dims", copy_u8(&r.dims[..])?),
        ("births", copy_f64(&r.births[..])?),
        ("deaths", copy_f64(&r.deaths[..])?),
        ("offsets", copy_u32(&r.offsets[..])?),
        ("cells", copy_u32(&r.cells[..])?),
        ("coefficients", copy_i32(&r.coefficients[..])?),
    ]))
}

/// The vines as the object the wrapper reads, with `extra` fields first.
fn vines(v: &api::Vines, extra: &[(&'static str, JsValue)]) -> Result<JsValue, JsValue> {
    let mut fields: Vec<(&'static str, JsValue)> = extra.to_vec();
    fields.extend([
        ("dims", copy_u8(&v.dims[..])?),
        ("offsets", copy_u32(&v.offsets[..])?),
        ("times", copy_f64(&v.times[..])?),
        ("births", copy_f64(&v.births[..])?),
        ("deaths", copy_f64(&v.deaths[..])?),
        ("birthSimplices", copy_u32(&v.birth_simplices[..])?),
        ("deathSimplices", copy_i32(&v.death_simplices[..])?),
        ("transpositions", JsValue::from_f64(v.transpositions)),
        ("switches", JsValue::from_f64(v.switches)),
    ]);
    if let Some(reps) = &v.representatives {
        fields.push(("representatives", vineyard_reps(reps)?));
    }
    Ok(object(&fields))
}

#[wasm_bindgen(js_name = cubicalVineyardFlat)]
pub fn cubical_vineyard_flat(
    dimensions: &[u32],
    frames: &[f64],
    frame_count: u32,
    min_persistence: f64,
    coeff_field: i32,
    rep_times: &[f64],
    with_reps: JsValue,
    rep_dims: &[u32],
    filter_dims: JsValue,
) -> Result<JsValue, JsValue> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(47, 8);
    let v = api::cubical_vineyard(
        dimensions,
        frames,
        frame_count,
        min_persistence,
        coeff_field,
        rep_times,
        with_reps.is_truthy(),
        rep_dims,
        filter_dims.is_truthy(),
    )
    .map_err(throw)?;
    #[cfg(target_arch = "wasm32")]
    memory_phase::set(15);
    vines(&v, &[])
}

#[wasm_bindgen(js_name = ripsVineyardFlat)]
pub fn rips_vineyard_flat(
    clouds: &[f64],
    dimension: u32,
    frame_count: u32,
    max_edge_length: f64,
    max_dim: u32,
    min_persistence: f64,
    coeff_field: i32,
    rep_times: &[f64],
    with_reps: JsValue,
    rep_dims: &[u32],
    filter_dims: JsValue,
) -> Result<JsValue, JsValue> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(48, 1);
    let r = api::rips_vineyard(
        clouds,
        dimension,
        frame_count,
        max_edge_length,
        max_dim,
        min_persistence,
        coeff_field,
        rep_times,
        with_reps.is_truthy(),
        rep_dims,
        filter_dims.is_truthy(),
    )
    .map_err(throw)?;
    #[cfg(target_arch = "wasm32")]
    memory_phase::set(15);
    vines(
        &r.vines,
        &[
            ("vertices", copy_i32(&r.vertices[..])?),
            ("complexOffsets", copy_u32(&r.offsets[..])?),
            ("filtrations", copy_f64(&r.filtrations[..])?),
        ],
    )
}

/// Undeleted [`PreparedComplex`] objects (`liveCount`, for tests).
static LIVE: AtomicUsize = AtomicUsize::new(0);

/// The native snapshot behind `prepareComplex` (src/prepared.ts). `delete()`
/// frees it;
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
        #[cfg(target_arch = "wasm32")]
        crate::oom::enter(8, 7);
        let p = api::Prepared::new(vertices, offsets, filtrations).map_err(throw)?;
        LIVE.fetch_add(1, Ordering::Relaxed);
        Ok(PreparedComplex(p))
    }

    #[wasm_bindgen(js_name = liveCount)]
    pub fn live_count() -> usize {
        #[cfg(target_arch = "wasm32")]
        crate::oom::enter(9, 15);
        LIVE.load(Ordering::Relaxed)
    }

    pub fn persistence(&mut self, coeff_field: i32) -> Result<Vec<f64>, JsValue> {
        #[cfg(target_arch = "wasm32")]
        crate::oom::enter(10, 7);
        self.0.persistence(coeff_field).map_err(throw)
    }

    /// Frees the object, as src/prepared.ts calls it.
    pub fn delete(self) {
        #[cfg(target_arch = "wasm32")]
        crate::oom::enter(11, 15);
    }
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
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(12, 8);
    api::cubical_persistence(dimensions, values, coeff_field).map_err(throw)
}

#[wasm_bindgen(js_name = cubicalVertexPersistenceFlat)]
pub fn cubical_vertex_persistence_flat(
    values: &[f64],
    width: u32,
    height: u32,
) -> Result<Vec<f64>, JsValue> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(13, 8);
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
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(14, 1);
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
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(15, 1);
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
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(16, 1);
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
    .map_err(throw)
    .and_then(representatives)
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
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(17, 1);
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
    .map_err(throw)
    .and_then(representatives)
}

#[wasm_bindgen(js_name = zigzagPersistenceFlat)]
pub fn zigzag_persistence_flat(records: &[f64], with_values: JsValue) -> Result<JsValue, JsValue> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(18, 18);
    let z = api::zigzag(records, with_values.is_truthy()).map_err(throw)?;
    let indices = ("indices", copy_f64(&z.indices[..])?);
    Ok(match z.values {
        Some(v) => object(&[indices, ("values", copy_f64(&v[..])?)]),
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
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(19, 19);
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
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(20, 11);
    api::diagram_bottleneck(d, e).map_err(throw)
}

#[wasm_bindgen(js_name = diagramWassersteinFlat)]
pub fn diagram_wasserstein_flat(
    d: &[f64],
    e: &[f64],
    order: f64,
    internal_p: f64,
) -> Result<Vec<f64>, JsValue> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(21, 9);
    api::diagram_wasserstein(d, e, order, internal_p).map_err(throw)
}

#[wasm_bindgen(js_name = persistenceLandscapeFlat)]
pub fn persistence_landscape_flat(
    pairs: &[f64],
    first: i32,
    last: i32,
    grid: &[f64],
) -> Result<Vec<f64>, JsValue> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(22, 20);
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
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(23, 20);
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
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(24, 20);
    api::betti_curve(diagram, grid).map_err(throw)
}

#[wasm_bindgen(js_name = bettiNumbersFlat)]
pub fn betti_numbers_flat(diagram: &[f64], t: f64) -> Result<Vec<f64>, JsValue> {
    #[cfg(target_arch = "wasm32")]
    crate::oom::enter(25, 20);
    api::betti_numbers(diagram, t).map_err(throw)
}

fn capacity_failure(phase: &str, requested_bytes: usize) -> JsValue {
    fn attribute(object: &JsValue, key: &str, value: JsValue) {
        let _ = js_sys::Reflect::set(object, &JsValue::from_str(key), &value);
    }
    let error = js_sys::RangeError::new("allocation failed");
    let details = js_sys::Object::new();
    attribute(details.as_ref(), "phase", JsValue::from_str(phase));
    attribute(
        details.as_ref(),
        "requestedBytes",
        JsValue::from_f64(requested_bytes as f64),
    );
    attribute(error.as_ref(), "code", JsValue::from_str("TOO_LARGE"));
    attribute(error.as_ref(), "details", details.into());
    error.into()
}

#[wasm_bindgen]
extern "C" {
    #[wasm_bindgen(js_name = Float64Array)]
    type CaughtF64;
    #[wasm_bindgen(constructor, catch, js_class = Float64Array)]
    fn new(values: &[f64]) -> Result<CaughtF64, JsValue>;
    #[wasm_bindgen(constructor, catch, js_class = Float64Array)]
    fn with_length(n: u32) -> Result<CaughtF64, JsValue>;
    #[wasm_bindgen(js_name = Int32Array)]
    type CaughtI32;
    #[wasm_bindgen(constructor, catch, js_class = Int32Array)]
    fn new(values: &[i32]) -> Result<CaughtI32, JsValue>;
    #[wasm_bindgen(constructor, catch, js_class = Int32Array)]
    fn with_length(n: u32) -> Result<CaughtI32, JsValue>;
    #[wasm_bindgen(js_name = Uint32Array)]
    type CaughtU32;
    #[wasm_bindgen(constructor, catch, js_class = Uint32Array)]
    fn new(values: &[u32]) -> Result<CaughtU32, JsValue>;
    #[wasm_bindgen(constructor, catch, js_class = Uint32Array)]
    fn with_length(n: u32) -> Result<CaughtU32, JsValue>;
    #[wasm_bindgen(js_name = Uint8Array)]
    type CaughtU8;
    #[wasm_bindgen(constructor, catch, js_class = Uint8Array)]
    fn new(values: &[u8]) -> Result<CaughtU8, JsValue>;
}
pub(crate) fn copy_f64(values: &[f64]) -> Result<JsValue, JsValue> {
    CaughtF64::new(values).map(Into::into).map_err(|error| {
        if error.is_instance_of::<js_sys::RangeError>() {
            capacity_failure(
                "output-copy",
                values.len().saturating_mul(core::mem::size_of::<f64>()),
            )
        } else {
            error
        }
    })
}
pub(crate) fn copy_i32(values: &[i32]) -> Result<JsValue, JsValue> {
    CaughtI32::new(values).map(Into::into).map_err(|error| {
        if error.is_instance_of::<js_sys::RangeError>() {
            capacity_failure(
                "output-copy",
                values.len().saturating_mul(core::mem::size_of::<i32>()),
            )
        } else {
            error
        }
    })
}
pub(crate) fn copy_u32(values: &[u32]) -> Result<JsValue, JsValue> {
    CaughtU32::new(values).map(Into::into).map_err(|error| {
        if error.is_instance_of::<js_sys::RangeError>() {
            capacity_failure(
                "output-copy",
                values.len().saturating_mul(core::mem::size_of::<u32>()),
            )
        } else {
            error
        }
    })
}
pub(crate) fn copy_u8(values: &[u8]) -> Result<JsValue, JsValue> {
    CaughtU8::new(values).map(Into::into).map_err(|error| {
        if error.is_instance_of::<js_sys::RangeError>() {
            capacity_failure(
                "output-copy",
                values.len().saturating_mul(core::mem::size_of::<u8>()),
            )
        } else {
            error
        }
    })
}
pub(crate) fn entries_capacity(n: usize) -> Result<Vec<(&'static str, JsValue)>, JsValue> {
    Ok(Vec::with_capacity(n))
}
