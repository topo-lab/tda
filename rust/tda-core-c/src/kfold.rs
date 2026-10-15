//! C ABI over [`tda_core::kfold`]: the k-fold cover complex, from the points
//! to the Rust core's explicit complex. The engine's refusals keep their
//! exact text, without the "invalid input: " prefix (the API's messages are
//! those of the C++ builder it replaced); a refusal of the explicit complex
//! itself (more than 2^25 simplices) keeps its prefixed text, as before.

use crate::{
    failure, ok, Status, TdaComplex, TdaResult, STATUS_INVALID_INPUT, STATUS_OK, STATUS_TOO_LARGE,
};
use tda_core::complex::{Complex, Monotonicity};
use tda_core::kfold::{self, KFoldCover};
use tda_core::Error;

/// # Safety
/// For `len > 0`, `ptr` must point to `len` initialized `T` that stay valid
/// and unmodified for the duration of the call.
unsafe fn slice<'a, T>(ptr: *const T, len: usize) -> &'a [T] {
    if len == 0 {
        &[]
    } else {
        // SAFETY: the caller guarantees `len` readable, initialized T at `ptr`.
        unsafe { core::slice::from_raw_parts(ptr, len) }
    }
}

fn engine_failure(e: Error) -> (Status, String) {
    match e {
        Error::InvalidInput(m) => (STATUS_INVALID_INPUT, m),
        Error::TooLarge(m) => (STATUS_TOO_LARGE, m),
    }
}

/// The k-fold cover complex and what the API reports beside it. On success
/// `complex` is non-null and owned by the caller (free it with
/// [`crate::tda_complex_free`]); `mosaic` holds `mosaic_count` rows of
/// `mosaic_width` input indices (the sorted k-subset of each mosaic vertex),
/// freed with [`tda_kfold_result_free`] together with `error`.
#[repr(C)]
pub struct TdaKFoldResult {
    /// The complex (the documented order once prepared), or null.
    pub complex: *mut TdaComplex,
    /// Mosaic vertex rows, `mosaic_count * mosaic_width` ids.
    pub mosaic: *mut i32,
    /// Number of ids in `mosaic`.
    pub mosaic_len: usize,
    /// Capacity of the allocation behind `mosaic` (for freeing).
    pub mosaic_cap: usize,
    /// Mosaic vertices.
    pub mosaic_count: usize,
    /// Ids per mosaic vertex: k, or 0 without vertices.
    pub mosaic_width: usize,
    /// Diagnostics: mosaic cells before the octahedron split.
    pub num_mosaic_cells: usize,
    /// Diagnostics: octahedra split.
    pub num_octahedra: usize,
    /// Diagnostics: 4-rhomboids found.
    pub num_top_rhomboids: usize,
    /// Diagnostics: cells valued `+inf` by the bound.
    pub clamped_cells: usize,
    /// Diagnostics: side tests decided exactly.
    pub exact_sign_fallbacks: usize,
    /// Diagnostics: interval anomalies (0 in general position).
    pub interval_anomalies: usize,
    /// Diagnostics: 1 when the exact enumeration replaced the level sweep.
    pub used_exact_fallback: u32,
    /// Diagnostics: the squared-radius bound.
    pub squared_radius_bound: f64,
    /// On failure: the message, UTF-8, not NUL-terminated.
    pub error: *mut u8,
    /// Length of `error` in bytes.
    pub error_len: usize,
    /// One of the `STATUS_*` constants.
    pub status: Status,
}

fn kfold_failure(status: Status, message: String) -> TdaKFoldResult {
    let f = failure(status, message);
    TdaKFoldResult {
        complex: core::ptr::null_mut(),
        mosaic: core::ptr::null_mut(),
        mosaic_len: 0,
        mosaic_cap: 0,
        mosaic_count: 0,
        mosaic_width: 0,
        num_mosaic_cells: 0,
        num_octahedra: 0,
        num_top_rhomboids: 0,
        clamped_cells: 0,
        exact_sign_fallbacks: 0,
        interval_anomalies: 0,
        used_exact_fallback: 0,
        squared_radius_bound: 0.0,
        error: f.error,
        error_len: f.error_len,
        status,
    }
}

/// The k-fold cover complex of `len / 3` points (`[x, y, z]`, unweighted):
/// [`kfold::kfold_cover`] (its checks, in its order; a non-positive cutoff
/// keeps everything), then the explicit complex of its simplices
/// ([`Complex::from_flat_with`], [`Monotonicity::Keep`]).
///
/// # Safety
/// `(points, len)` as for [`slice`].
#[no_mangle]
pub unsafe extern "C" fn tda_kfold_cover(
    points: *const f64,
    len: usize,
    k: i32,
    max_squared_radius: f64,
    max_simplex_dim: i32,
) -> TdaKFoldResult {
    // SAFETY: forwarded caller contract.
    let points = unsafe { slice(points, len) };
    let cover = match kfold::kfold_cover(points, k, max_squared_radius, max_simplex_dim) {
        Ok(c) => c,
        Err(e) => {
            let (status, message) = engine_failure(e);
            return kfold_failure(status, message);
        }
    };
    let complex = match Complex::from_flat_with(
        &cover.vertices,
        &cover.offsets,
        &cover.values,
        Monotonicity::Keep,
    ) {
        Ok(c) => c,
        Err(e) => {
            let status = match e {
                Error::InvalidInput(_) => STATUS_INVALID_INPUT,
                Error::TooLarge(_) => STATUS_TOO_LARGE,
            };
            return kfold_failure(status, e.to_string());
        }
    };
    let d = &cover.diagnostics;
    let count = d.num_mosaic_vertices;
    let mut mosaic = core::mem::ManuallyDrop::new(cover.mosaic_vertices);
    TdaKFoldResult {
        complex: Box::into_raw(Box::new(TdaComplex(complex))),
        mosaic: mosaic.as_mut_ptr(),
        mosaic_len: mosaic.len(),
        mosaic_cap: mosaic.capacity(),
        mosaic_count: count,
        mosaic_width: if count == 0 { 0 } else { d.k },
        num_mosaic_cells: d.num_mosaic_cells,
        num_octahedra: d.num_octahedra,
        num_top_rhomboids: d.num_top_rhomboids,
        clamped_cells: d.clamped_cells,
        exact_sign_fallbacks: d.exact_sign_fallbacks,
        interval_anomalies: d.interval_anomalies,
        used_exact_fallback: u32::from(d.used_exact_fallback),
        squared_radius_bound: d.squared_radius_bound,
        error: core::ptr::null_mut(),
        error_len: 0,
        status: STATUS_OK,
    }
}

/// Frees `mosaic` and `error` of a [`TdaKFoldResult`] and nulls them (not
/// `complex`, which the caller owns). Idempotent; null is a no-op.
///
/// # Safety
/// `result` must be null or point to a result returned by
/// [`tda_kfold_cover`], not modified since other than by this function.
#[no_mangle]
pub unsafe extern "C" fn tda_kfold_result_free(result: *mut TdaKFoldResult) {
    // SAFETY: the caller passes null or a valid, exclusively owned result.
    let Some(r) = (unsafe { result.as_mut() }) else {
        return;
    };
    if !r.mosaic.is_null() {
        // SAFETY: mosaic/len/cap came from the Vec<i32> leaked above.
        drop(unsafe { Vec::from_raw_parts(r.mosaic, r.mosaic_len, r.mosaic_cap) });
    }
    if !r.error.is_null() {
        // SAFETY: error/error_len came from a Box<[u8]> leaked by `failure`.
        drop(unsafe { Box::from_raw(core::ptr::slice_from_raw_parts_mut(r.error, r.error_len)) });
    }
    r.mosaic = core::ptr::null_mut();
    r.mosaic_len = 0;
    r.mosaic_cap = 0;
    r.error = core::ptr::null_mut();
    r.error_len = 0;
}

/// Everything a build returns, packed as doubles (ids and counts are exact):
/// `[mosaic_count, k, mosaic ids, simplex count, offsets (count + 1),
/// vertices, values, num_mosaic_vertices, num_mosaic_cells,
/// cells by dimension (4), num_octahedra, num_top_rhomboids, clamped_cells,
/// exact_sign_fallbacks, interval_anomalies, hidden_level_vertices,
/// used_exact_fallback, duplicate_simplices, squared_radius_bound, num_points]`.
fn packed(c: &KFoldCover) -> Vec<f64> {
    let d = &c.diagnostics;
    let mut out = Vec::with_capacity(
        4 + c.mosaic_vertices.len() + 2 * c.values.len() + c.vertices.len() + 20,
    );
    out.push(d.num_mosaic_vertices as f64);
    out.push(d.k as f64);
    out.extend(c.mosaic_vertices.iter().map(|&x| f64::from(x)));
    out.push(c.values.len() as f64);
    out.extend(c.offsets.iter().map(|&x| f64::from(x)));
    out.extend(c.vertices.iter().map(|&x| f64::from(x)));
    out.extend_from_slice(&c.values);
    out.push(d.num_mosaic_vertices as f64);
    out.push(d.num_mosaic_cells as f64);
    out.extend(d.mosaic_cells_by_dim.iter().map(|&x| x as f64));
    for x in [
        d.num_octahedra,
        d.num_top_rhomboids,
        d.clamped_cells,
        d.exact_sign_fallbacks,
        d.interval_anomalies,
        d.hidden_level_vertices,
    ] {
        out.push(x as f64);
    }
    out.push(if d.used_exact_fallback { 1.0 } else { 0.0 });
    out.push(d.duplicate_simplices as f64);
    out.push(d.squared_radius_bound);
    out.push(d.num_points as f64);
    out
}

/// Probe for the native differential (`test/native/test_rust_kfold.cpp`),
/// not used by the module: the builder below the glue's checks
/// ([`kfold::kfold_cover_complex_3d_with_cap`] with `exact_fallback_cap`, or
/// with `brute_force` non-zero [`kfold::kfold_cover_complex_3d_brute_force`]),
/// packed as [`packed`] describes; a refusal carries the engine's text.
///
/// # Safety
/// `(coords, len)` as for [`slice`].
#[no_mangle]
pub unsafe extern "C" fn tda_kfold_probe(
    coords: *const f64,
    len: usize,
    k: i32,
    max_squared_radius: f64,
    max_simplex_dim: i32,
    brute_force: u32,
    exact_fallback_cap: usize,
) -> TdaResult {
    // SAFETY: forwarded caller contract.
    let coords = unsafe { slice(coords, len) };
    let r = if brute_force != 0 {
        kfold::kfold_cover_complex_3d_brute_force(coords, k, max_squared_radius, max_simplex_dim)
    } else {
        kfold::kfold_cover_complex_3d_with_cap(
            coords,
            k,
            max_squared_radius,
            max_simplex_dim,
            exact_fallback_cap,
        )
    };
    match r {
        Ok(c) => ok(packed(&c)),
        Err(e) => {
            let (status, message) = engine_failure(e);
            failure(status, message)
        }
    }
}
