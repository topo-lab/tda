//! C ABI over [`tda_core`], for the Emscripten module.
//!
//! `scripts/build_ph.sh` builds this crate as a static library for
//! `wasm32-unknown-emscripten` (`panic = "abort"`, `+simd128`) and links it
//! into `dist/persistent_cohomology.wasm`, so the Rust engines run in the
//! module's one linear memory with its one allocator (Rust's global
//! allocator on this target is the module's `malloc`). The C++ side
//! (`src/persistent_cohomology.cpp`, namespace `rustcore`) declares the
//! functions below and calls them from its embind entry points.
//!
//! Every function takes its inputs as `(pointer, length)` pairs that are only
//! read during the call, and returns a [`TdaResult`] that owns one Rust
//! allocation: the output on success, the error message on failure. The
//! caller copies what it needs and hands the result back to
//! [`tda_result_free`] exactly once. All of the Rust side's `unsafe` code is
//! in this crate; `tda-core` itself forbids it.
//!
//! Panics abort the module (there is no unwinding across the C ABI); the
//! engines validate their input and do not panic on it.

use ot_diagram::persistence::DiagramMatching;
use ot_diagram::OtError;
use tda_core::persistence::{
    persistence_diagram, persistence_diagram_auto, validate_coefficient_field, CubicalView,
    Diagram, FilteredCells, FlatComplex,
};
use tda_core::zigzag::zigzag_persistence;
use tda_core::{Error, Pair};

pub mod coupled_alpha;
pub mod geometry;
pub mod representations;
mod triangulation;
pub use triangulation::{
    tda_cells_free, tda_circumcentre_side_sign, tda_dot_diff_sign, tda_in_sphere_3d_sos,
    tda_orient3d, tda_regular_triangulation_2d, tda_regular_triangulation_3d, tda_side4_3d,
    TdaCells, TDA_RT_DETERMINISTIC_ORDER, TDA_RT_NON_NEGATIVE_WEIGHTS,
};

/// Status of a call: [`STATUS_OK`], [`STATUS_INVALID_INPUT`],
/// [`STATUS_TOO_LARGE`] or [`STATUS_FAILED`]. The C++ side throws
/// `std::invalid_argument` for the second (a `RangeError` in JavaScript) and
/// `std::length_error` or `std::runtime_error` for the others (an `Error`).
pub type Status = u32;
/// The call succeeded; `data` holds the output.
pub const STATUS_OK: Status = 0;
/// The input violates a documented precondition; `error` says which.
pub const STATUS_INVALID_INPUT: Status = 1;
/// The input is valid but exceeds an implementation limit; `error` says which.
pub const STATUS_TOO_LARGE: Status = 2;
/// The engine failed on valid input (the exact solver's pivot limit).
pub const STATUS_FAILED: Status = 3;

/// The box filtration ([`tda_core::boxes`]).
pub mod boxes;
/// The ellipsoids and their complexes ([`tda_core::ellipsoid`]).
pub mod ellipsoid;
/// The k-fold cover complex ([`tda_core::kfold`]).
pub mod kfold;
/// Mapper ([`tda_core::mapper`]).
pub mod mapper;
/// The minPersistence filter ([`tda_core::min_persistence`]).
pub mod min_persistence;
/// Volume-optimal cycles ([`tda_core::voc`]).
pub mod voc;
pub mod wing;

/// Output of every call. Exactly one of `data` (on success) and `error` (on
/// failure) is non-null, unless the output is empty, in which case both may
/// be null with `status == STATUS_OK`. Free with [`tda_result_free`].
#[repr(C)]
pub struct TdaResult {
    /// On success: persistence pairs flattened as `[dim, birth, death, ...]`
    /// (death `+inf` for essential classes), or one value for a distance.
    pub data: *mut f64,
    /// Number of `f64` in `data`.
    pub len: usize,
    /// Capacity of the allocation behind `data` (for freeing).
    pub cap: usize,
    /// On failure: the error message, UTF-8, not NUL-terminated.
    pub error: *mut u8,
    /// Length of `error` in bytes (also its capacity).
    pub error_len: usize,
    /// One of the `STATUS_*` constants.
    pub status: Status,
}

fn ok(values: Vec<f64>) -> TdaResult {
    let mut values = core::mem::ManuallyDrop::new(values);
    TdaResult {
        data: values.as_mut_ptr(),
        len: values.len(),
        cap: values.capacity(),
        error: core::ptr::null_mut(),
        error_len: 0,
        status: STATUS_OK,
    }
}

fn err(e: Error) -> TdaResult {
    let status = match e {
        Error::InvalidInput(_) => STATUS_INVALID_INPUT,
        Error::TooLarge(_) => STATUS_TOO_LARGE,
    };
    failure(status, e.to_string())
}

fn failure(status: Status, message: String) -> TdaResult {
    let message = message.into_bytes().into_boxed_slice();
    let error_len = message.len();
    TdaResult {
        data: core::ptr::null_mut(),
        len: 0,
        cap: 0,
        error: Box::into_raw(message).cast::<u8>(),
        error_len,
        status,
    }
}

fn pairs(r: Result<Vec<Pair>, Error>) -> TdaResult {
    match r {
        Ok(p) => ok(tda_core::flatten_pairs(&p)),
        Err(e) => err(e),
    }
}

/// The input slice behind `(ptr, len)`; an empty slice for `len == 0`, so a
/// null or dangling pointer is fine there.
///
/// # Safety
/// For `len > 0`, `ptr` must point to `len` initialized `f64` that stay valid
/// and unmodified for the duration of the call.
unsafe fn input<'a>(ptr: *const f64, len: usize) -> &'a [f64] {
    if len == 0 {
        &[]
    } else {
        // SAFETY: the caller guarantees `len` readable, initialized f64 at `ptr`.
        unsafe { core::slice::from_raw_parts(ptr, len) }
    }
}

/// Frees what a call returned and nulls the pointers. Idempotent on the same
/// struct; null `result` is a no-op.
///
/// # Safety
/// `result` must be null or point to a `TdaResult` returned by this library
/// and not modified since (other than by this function).
#[no_mangle]
pub unsafe extern "C" fn tda_result_free(result: *mut TdaResult) {
    // SAFETY: the caller passes null or a valid, exclusively owned TdaResult.
    let Some(r) = (unsafe { result.as_mut() }) else {
        return;
    };
    if !r.data.is_null() {
        // SAFETY: data/len/cap came from a Vec<f64> leaked by `ok`.
        drop(unsafe { Vec::from_raw_parts(r.data, r.len, r.cap) });
    }
    if !r.error.is_null() {
        // SAFETY: error/error_len came from a Box<[u8]> leaked by `err`.
        drop(unsafe { Box::from_raw(core::ptr::slice_from_raw_parts_mut(r.error, r.error_len)) });
    }
    r.data = core::ptr::null_mut();
    r.len = 0;
    r.cap = 0;
    r.error = core::ptr::null_mut();
    r.error_len = 0;
}

fn rips_options(max_dim: u32, threshold: f64, modulus: u32) -> tda_core::rips::RipsOptions {
    tda_core::rips::RipsOptions {
        threshold,
        max_dim: max_dim as usize,
        modulus,
        collapse: tda_core::rips::Collapse::Auto,
    }
}

/// Vietoris–Rips persistence of `len / dim` points (row-major): pairs of
/// `H_0 .. H_max_dim`, simplices of diameter `<= threshold`, coefficients
/// in Z/`modulus`. See [`tda_core::rips::rips_from_points`].
///
/// # Safety
/// `(points, len)` as for [`input`].
#[no_mangle]
pub unsafe extern "C" fn tda_rips_points(
    points: *const f64,
    len: usize,
    dim: u32,
    max_dim: u32,
    threshold: f64,
    modulus: u32,
) -> TdaResult {
    // SAFETY: forwarded caller contract.
    let points = unsafe { input(points, len) };
    pairs(tda_core::rips::rips_from_points(
        points,
        dim as usize,
        &rips_options(max_dim, threshold, modulus),
    ))
}

/// Vietoris–Rips persistence of a dense row-major `n x n` distance matrix
/// (strict lower triangle read, `+inf` = no edge). See
/// [`tda_core::rips::rips_from_distance_matrix`].
///
/// # Safety
/// `(matrix, len)` as for [`input`].
#[no_mangle]
pub unsafe extern "C" fn tda_rips_matrix(
    matrix: *const f64,
    len: usize,
    n: u32,
    max_dim: u32,
    threshold: f64,
    modulus: u32,
) -> TdaResult {
    // SAFETY: forwarded caller contract.
    let matrix = unsafe { input(matrix, len) };
    pairs(tda_core::rips::rips_from_distance_matrix(
        matrix,
        n as usize,
        &rips_options(max_dim, threshold, modulus),
    ))
}

/// Sublevel-set persistence of a `width x height` image (x fastest).
/// `construction`: 0 = T (values on pixels), 1 = V (values on vertices).
///
/// # Safety
/// `(values, len)` as for [`input`].
#[no_mangle]
pub unsafe extern "C" fn tda_cubical_2d(
    values: *const f64,
    len: usize,
    width: u32,
    height: u32,
    construction: u32,
) -> TdaResult {
    let c = match construction {
        0 => tda_core::cubical::Construction::T,
        1 => tda_core::cubical::Construction::V,
        _ => {
            return err(Error::InvalidInput(format!(
                "construction must be 0 (T) or 1 (V), got {construction}"
            )))
        }
    };
    // SAFETY: forwarded caller contract.
    let values = unsafe { input(values, len) };
    pairs(tda_core::cubical::cubical_2d(
        values,
        width as usize,
        height as usize,
        c,
    ))
}

/// Sublevel-set persistence of a `width x height x depth` volume,
/// T-construction (x fastest, then y, then z), coefficients in Z/`modulus`.
///
/// # Safety
/// `(values, len)` as for [`input`].
#[no_mangle]
pub unsafe extern "C" fn tda_cubical_3d(
    values: *const f64,
    len: usize,
    width: u32,
    height: u32,
    depth: u32,
    modulus: u32,
) -> TdaResult {
    // SAFETY: forwarded caller contract.
    let values = unsafe { input(values, len) };
    pairs(tda_core::cubical::cubical_3d(
        values,
        width as usize,
        height as usize,
        depth as usize,
        modulus,
    ))
}

/// Output of the representative calls: the pairs, and the representatives
/// as two more buffers. Exactly as for [`TdaResult`], either the buffers (on
/// success; any may be null when empty) or `error` is set. Free with
/// [`tda_reps_result_free`].
#[repr(C)]
pub struct TdaRepsResult {
    /// Pairs flattened as `[dim, birth, death, ...]`, as [`TdaResult::data`].
    pub pairs: *mut f64,
    /// Number of `f64` in `pairs`.
    pub pairs_len: usize,
    /// Capacity of the allocation behind `pairs`.
    pub pairs_cap: usize,
    /// `[count, pair[count], simplex_start[count + 1],
    /// vertex_start[count + 1], vertices...]`, see
    /// [`tda_core::rips::Representatives`].
    pub index: *mut u32,
    /// Number of `u32` in `index`.
    pub index_len: usize,
    /// Capacity of the allocation behind `index`.
    pub index_cap: usize,
    /// One coefficient per simplex, in `(-p/2, p/2]`.
    pub coefficients: *mut i32,
    /// Number of `i32` in `coefficients`.
    pub coefficients_len: usize,
    /// Capacity of the allocation behind `coefficients`.
    pub coefficients_cap: usize,
    /// On failure: the error message, UTF-8, not NUL-terminated.
    pub error: *mut u8,
    /// Length of `error` in bytes (also its capacity).
    pub error_len: usize,
    /// One of the `STATUS_*` constants.
    pub status: Status,
}

/// A vector as (pointer, length, capacity), leaked until freed.
fn leak<T>(v: Vec<T>) -> (*mut T, usize, usize) {
    let mut v = core::mem::ManuallyDrop::new(v);
    (v.as_mut_ptr(), v.len(), v.capacity())
}

fn reps(
    r: Result<tda_core::rips::RipsRepresentatives, Error>,
    min_persistence: f64,
) -> TdaRepsResult {
    match r {
        Ok(out) => {
            let out = tda_core::min_persistence::long_representatives(out, min_persistence);
            let reps = out.representatives;
            let count = reps.pair.len();
            let mut index = Vec::with_capacity(1 + 3 * count + 2 + reps.vertices.len());
            index.push(count as u32);
            index.extend_from_slice(&reps.pair);
            index.extend_from_slice(&reps.simplex_start);
            index.extend_from_slice(&reps.vertex_start);
            index.extend_from_slice(&reps.vertices);
            let (pairs, pairs_len, pairs_cap) = leak(tda_core::flatten_pairs(&out.pairs));
            let (index, index_len, index_cap) = leak(index);
            let (coefficients, coefficients_len, coefficients_cap) = leak(reps.coefficients);
            TdaRepsResult {
                pairs,
                pairs_len,
                pairs_cap,
                index,
                index_len,
                index_cap,
                coefficients,
                coefficients_len,
                coefficients_cap,
                error: core::ptr::null_mut(),
                error_len: 0,
                status: STATUS_OK,
            }
        }
        Err(e) => {
            let TdaResult {
                error,
                error_len,
                status,
                ..
            } = err(e);
            TdaRepsResult {
                pairs: core::ptr::null_mut(),
                pairs_len: 0,
                pairs_cap: 0,
                index: core::ptr::null_mut(),
                index_len: 0,
                index_cap: 0,
                coefficients: core::ptr::null_mut(),
                coefficients_len: 0,
                coefficients_cap: 0,
                error,
                error_len,
                status,
            }
        }
    }
}

/// Frees what a representative call returned and nulls the pointers.
/// Idempotent on the same struct; null `result` is a no-op.
///
/// # Safety
/// `result` must be null or point to a `TdaRepsResult` returned by this
/// library and not modified since (other than by this function).
#[no_mangle]
pub unsafe extern "C" fn tda_reps_result_free(result: *mut TdaRepsResult) {
    // SAFETY: the caller passes null or a valid, exclusively owned result.
    let Some(r) = (unsafe { result.as_mut() }) else {
        return;
    };
    if !r.pairs.is_null() {
        // SAFETY: pairs/pairs_len/pairs_cap came from a Vec<f64> leaked by `leak`.
        drop(unsafe { Vec::from_raw_parts(r.pairs, r.pairs_len, r.pairs_cap) });
    }
    if !r.index.is_null() {
        // SAFETY: as above, a Vec<u32>.
        drop(unsafe { Vec::from_raw_parts(r.index, r.index_len, r.index_cap) });
    }
    if !r.coefficients.is_null() {
        // SAFETY: as above, a Vec<i32>.
        drop(unsafe {
            Vec::from_raw_parts(r.coefficients, r.coefficients_len, r.coefficients_cap)
        });
    }
    if !r.error.is_null() {
        // SAFETY: error/error_len came from a Box<[u8]> leaked by `err`.
        drop(unsafe { Box::from_raw(core::ptr::slice_from_raw_parts_mut(r.error, r.error_len)) });
    }
    *r = TdaRepsResult {
        pairs: core::ptr::null_mut(),
        pairs_len: 0,
        pairs_cap: 0,
        index: core::ptr::null_mut(),
        index_len: 0,
        index_cap: 0,
        coefficients: core::ptr::null_mut(),
        coefficients_len: 0,
        coefficients_cap: 0,
        error: core::ptr::null_mut(),
        error_len: 0,
        status: r.status,
    };
}

/// `kind`: 0 = cycles, 1 = cocycles; `dims`: bit `d` asks for dimension `d`.
fn reps_request(
    kind: u32,
    dims: u32,
) -> Result<(tda_core::rips::RepresentativeKind, Vec<usize>), Error> {
    let kind = match kind {
        0 => tda_core::rips::RepresentativeKind::Cycles,
        1 => tda_core::rips::RepresentativeKind::Cocycles,
        _ => {
            return Err(Error::InvalidInput(format!(
                "representative kind must be 0 (cycles) or 1 (cocycles), got {kind}"
            )))
        }
    };
    Ok((kind, (0..32).filter(|d| dims >> d & 1 == 1).collect()))
}

/// Rips persistence of `len / dim` points with representatives: cycles
/// (`kind` 0) or cocycles (`kind` 1) of the pairs whose dimension `d` has bit
/// `d` of `dims` set, without the pairs `death - birth <= min_persistence`
/// and their representatives ([`tda_core::min_persistence`]). See
/// [`tda_core::rips::rips_representatives_from_points`].
///
/// # Safety
/// `(points, len)` as for [`input`].
#[no_mangle]
pub unsafe extern "C" fn tda_rips_reps_points(
    points: *const f64,
    len: usize,
    dim: u32,
    max_dim: u32,
    threshold: f64,
    modulus: u32,
    kind: u32,
    dims: u32,
    min_persistence: f64,
) -> TdaRepsResult {
    // SAFETY: forwarded caller contract.
    let points = unsafe { input(points, len) };
    reps(
        reps_request(kind, dims).and_then(|(kind, dims)| {
            tda_core::rips::rips_representatives_from_points(
                points,
                dim as usize,
                &rips_options(max_dim, threshold, modulus),
                kind,
                &dims,
            )
        }),
        min_persistence,
    )
}

/// [`tda_rips_reps_points`] for a dense row-major `n x n` distance matrix
/// (strict lower triangle read, `+inf` = no edge).
///
/// # Safety
/// `(matrix, len)` as for [`input`].
#[no_mangle]
pub unsafe extern "C" fn tda_rips_reps_matrix(
    matrix: *const f64,
    len: usize,
    n: u32,
    max_dim: u32,
    threshold: f64,
    modulus: u32,
    kind: u32,
    dims: u32,
    min_persistence: f64,
) -> TdaRepsResult {
    // SAFETY: forwarded caller contract.
    let matrix = unsafe { input(matrix, len) };
    reps(
        reps_request(kind, dims).and_then(|(kind, dims)| {
            tda_core::rips::rips_representatives_from_distance_matrix(
                matrix,
                n as usize,
                &rips_options(max_dim, threshold, modulus),
                kind,
                &dims,
            )
        }),
        min_persistence,
    )
}

/// A number as JavaScript's `String(x)` spells it (`Infinity`, `NaN`,
/// `1e-7`, `0.5`, `1e+21`): the shortest digits that round-trip, as Rust's
/// `{:e}` gives them, laid out by the rules of ECMAScript's
/// `Number::toString`. ot-wasm spells the numbers of its messages with
/// `String(x)`, so the diagram distances' messages here are its, character
/// for character.
pub fn js_number(v: f64) -> String {
    if v.is_nan() {
        return "NaN".into();
    }
    if v.is_infinite() {
        return if v > 0.0 { "Infinity" } else { "-Infinity" }.into();
    }
    if v == 0.0 {
        return "0".into();
    }
    let sci = format!("{:e}", v.abs());
    let (mantissa, exp) = sci.split_once('e').expect("{:e} has an exponent");
    let digits: String = mantissa.chars().filter(|c| *c != '.').collect();
    let k = digits.len() as i64;
    // v = 0.d1 d2 ... dk x 10^n
    let n = exp.parse::<i64>().expect("{:e} exponent is an integer") + 1;
    let body = if k <= n && n <= 21 {
        format!("{digits}{}", "0".repeat((n - k) as usize))
    } else if 0 < n && n <= 21 {
        format!("{}.{}", &digits[..n as usize], &digits[n as usize..])
    } else if -6 < n && n <= 0 {
        format!("0.{}{digits}", "0".repeat((-n) as usize))
    } else {
        let e = n - 1;
        let sign = if e < 0 { '-' } else { '+' };
        if k == 1 {
            format!("{digits}e{sign}{}", e.abs())
        } else {
            format!("{}.{}e{sign}{}", &digits[..1], &digits[1..], e.abs())
        }
    };
    if v < 0.0 {
        format!("-{body}")
    } else {
        body
    }
}

/// ot-core's parameter names in the diagram distances, as the TypeScript API
/// (and ot-wasm's `api::DIAGRAMS`) calls them.
fn diagram_name(name: &'static str) -> &'static str {
    match name {
        "dgm1" => "D",
        "dgm2" => "E",
        "internal_p" => "internalP",
        other => other,
    }
}

/// An ot-core error of `diagramWasserstein` or `diagramBottleneck` as
/// ot-wasm reports it (`api::Failure`): the message with the API's names and
/// JavaScript's spelling of numbers, a `RangeError` (status
/// [`STATUS_INVALID_INPUT`]) unless the exact solver itself failed.
fn diagram_failure(e: OtError) -> TdaResult {
    let status = if matches!(e, OtError::IterationLimit | OtError::Infeasible) {
        STATUS_FAILED
    } else {
        STATUS_INVALID_INPUT
    };
    let renamed = match e {
        OtError::Shape {
            expected,
            got,
            what,
        } => OtError::Shape {
            expected,
            got,
            what: diagram_name(what),
        },
        OtError::Empty(w) => OtError::Empty(diagram_name(w)),
        OtError::InvalidWeights(w) => OtError::InvalidWeights(diagram_name(w)),
        OtError::InvalidParameter(w, v) => OtError::InvalidParameter(diagram_name(w), v),
        OtError::InvalidDiagram(w) => OtError::InvalidDiagram(diagram_name(w)),
        other => other,
    };
    failure(status, renamed.message_with(js_number))
}

/// `[distance, i0, j0, i1, j1, ...]`, `-1` for the diagonal (no pairs when
/// the distance is `+inf`): ot-wasm's `pack_matching`.
fn matching(r: Result<DiagramMatching, OtError>) -> TdaResult {
    match r {
        Ok(m) => {
            let idx = |k: Option<usize>| k.map_or(-1.0, |k| k as f64);
            let mut out = Vec::with_capacity(1 + 2 * m.matching.len());
            out.push(m.distance);
            for (i, j) in m.matching {
                out.push(idx(i));
                out.push(idx(j));
            }
            ok(out)
        }
        Err(e) => diagram_failure(e),
    }
}

/// Exact bottleneck distance between two diagrams given as flat
/// `[birth, death, ...]` slices (`L_inf` ground metric; essential points
/// matched among their own kind), with an optimal matching. Output:
/// `[distance, i0, j0, ...]`. See [`ot_diagram::persistence::bottleneck`].
///
/// # Safety
/// `(a, a_len)` and `(b, b_len)` as for [`input`].
#[no_mangle]
pub unsafe extern "C" fn tda_bottleneck(
    a: *const f64,
    a_len: usize,
    b: *const f64,
    b_len: usize,
) -> TdaResult {
    // SAFETY: forwarded caller contract.
    let (a, b) = unsafe { (input(a, a_len), input(b, b_len)) };
    matching(ot_diagram::persistence::bottleneck(a, b))
}

/// Exact Wasserstein distance `W_order` between two diagrams given as flat
/// `[birth, death, ...]` slices, ground metric `L_internal_p`, with an
/// optimal matching. Output: `[distance, i0, j0, ...]`. See
/// [`ot_diagram::persistence::wasserstein`].
///
/// # Safety
/// `(a, a_len)` and `(b, b_len)` as for [`input`].
#[no_mangle]
pub unsafe extern "C" fn tda_wasserstein(
    a: *const f64,
    a_len: usize,
    b: *const f64,
    b_len: usize,
    order: f64,
    internal_p: f64,
) -> TdaResult {
    // SAFETY: forwarded caller contract.
    let (a, b) = unsafe { (input(a, a_len), input(b, b_len)) };
    matching(ot_diagram::persistence::wasserstein(
        a, b, order, internal_p,
    ))
}

// ---------------------------------------------------------------------------
// Complexes (tda_core::complex): flag complexes, explicit complexes and
// cubical cells, as opaque objects the C++ side reads through views.
// ---------------------------------------------------------------------------

/// An opaque filtered simplicial complex ([`tda_core::complex::Complex`]),
/// owned by the caller once returned; free it with [`tda_complex_free`].
pub struct TdaComplex(tda_core::complex::Complex);

/// Result of a complex constructor: exactly one of `complex` (on success)
/// and `error` (on failure) is non-null. Free the error with
/// [`tda_complex_result_free_error`].
#[repr(C)]
pub struct TdaComplexResult {
    /// The complex, or null on failure.
    pub complex: *mut TdaComplex,
    /// On failure: the error message, UTF-8, not NUL-terminated.
    pub error: *mut u8,
    /// Length of `error` in bytes.
    pub error_len: usize,
    /// One of the `STATUS_*` constants.
    pub status: Status,
}

/// The arrays of a prepared complex, in the documented order (value,
/// dimension, lexicographic on the increasing vertex lists). Valid until the complex is prepared again or
/// freed. `vertices` and `facets` are null unless prepared.
#[repr(C)]
pub struct TdaComplexView {
    /// Number of simplices.
    pub len: usize,
    /// Dimension per simplex (`len`).
    pub dims: *const u8,
    /// Value per simplex (`len`, non-decreasing).
    pub values: *const f64,
    /// CSR offsets (`len + 1`) into `vertices` and `facets`.
    pub offsets: *const u32,
    /// Vertex ids per simplex, increasing (`offsets[len]`), or null.
    pub vertices: *const i32,
    /// Facet positions per simplex: facet `j` omits the `j`-th vertex of the
    /// increasing list (`offsets[len]`; `u32::MAX` in a vertex's slot), or
    /// null.
    pub facets: *const u32,
}

fn message(e: &Error) -> (*mut u8, usize, Status) {
    let status = match e {
        Error::InvalidInput(_) => STATUS_INVALID_INPUT,
        Error::TooLarge(_) => STATUS_TOO_LARGE,
    };
    let bytes = e.to_string().into_bytes().into_boxed_slice();
    let len = bytes.len();
    (Box::into_raw(bytes).cast::<u8>(), len, status)
}

fn complex_result(r: Result<tda_core::complex::Complex, Error>) -> TdaComplexResult {
    match r {
        Ok(c) => TdaComplexResult {
            complex: Box::into_raw(Box::new(TdaComplex(c))),
            error: core::ptr::null_mut(),
            error_len: 0,
            status: STATUS_OK,
        },
        Err(e) => {
            let (error, error_len, status) = message(&e);
            TdaComplexResult {
                complex: core::ptr::null_mut(),
                error,
                error_len,
                status,
            }
        }
    }
}

/// The slice behind `(ptr, len)`; empty for `len == 0` whatever `ptr` is.
///
/// # Safety
/// For `len > 0`, `ptr` must point to `len` initialized `T` that stay valid
/// and unmodified for the duration of the call.
unsafe fn slice_of<'a, T>(ptr: *const T, len: usize) -> &'a [T] {
    if len == 0 {
        &[]
    } else {
        // SAFETY: the caller guarantees `len` readable, initialized T at `ptr`.
        unsafe { core::slice::from_raw_parts(ptr, len) }
    }
}

/// Frees the error message of a failed [`TdaComplexResult`] (or of a failed
/// [`TdaCubicalResult`]) and nulls it. Null `result` is a no-op.
///
/// # Safety
/// `error`/`error_len` must come from this library and not be freed yet.
#[no_mangle]
pub unsafe extern "C" fn tda_error_free(error: *mut u8, error_len: usize) {
    if !error.is_null() {
        // SAFETY: error/error_len came from a Box<[u8]> leaked by `message`.
        drop(unsafe { Box::from_raw(core::ptr::slice_from_raw_parts_mut(error, error_len)) });
    }
}

/// The Vietoris–Rips complex of `len / dim` points (row-major), edges of
/// length `<= threshold`, simplices up to `max_dim`. See
/// [`tda_core::complex::Complex::flag_from_points`].
///
/// # Safety
/// `(points, len)` as for [`slice_of`].
#[no_mangle]
pub unsafe extern "C" fn tda_complex_flag_points(
    points: *const f64,
    len: usize,
    dim: u32,
    threshold: f64,
    max_dim: u32,
) -> TdaComplexResult {
    // SAFETY: forwarded caller contract.
    let points = unsafe { slice_of(points, len) };
    complex_result(tda_core::complex::Complex::flag_from_points(
        points,
        dim as usize,
        threshold,
        max_dim as usize,
    ))
}

/// The Vietoris–Rips complex of a dense row-major `n x n` distance matrix
/// (strict lower triangle read). See
/// [`tda_core::complex::Complex::flag_from_matrix`].
///
/// # Safety
/// `(matrix, len)` as for [`slice_of`].
#[no_mangle]
pub unsafe extern "C" fn tda_complex_flag_matrix(
    matrix: *const f64,
    len: usize,
    n: u32,
    threshold: f64,
    max_dim: u32,
) -> TdaComplexResult {
    // SAFETY: forwarded caller contract.
    let matrix = unsafe { slice_of(matrix, len) };
    complex_result(tda_core::complex::Complex::flag_from_matrix(
        matrix,
        n as usize,
        threshold,
        max_dim as usize,
    ))
}

/// The flag complex of `n` vertices and the `m` edges `(u[k], v[k])` valued
/// `w[k]`, up to `max_dim`. See
/// [`tda_core::complex::Complex::flag_from_edges`].
///
/// # Safety
/// `(u, m)`, `(v, m)` and `(w, m)` as for [`slice_of`].
#[no_mangle]
pub unsafe extern "C" fn tda_complex_flag_edges(
    n: u32,
    u: *const u32,
    v: *const u32,
    w: *const f64,
    m: usize,
    max_dim: u32,
) -> TdaComplexResult {
    // SAFETY: forwarded caller contract.
    let (u, v, w) = unsafe { (slice_of(u, m), slice_of(v, m), slice_of(w, m)) };
    let edges: Vec<(u32, u32, f64)> = (0..m).map(|k| (u[k], v[k], w[k])).collect();
    complex_result(tda_core::complex::Complex::flag_from_edges(
        n as usize,
        &edges,
        max_dim as usize,
    ))
}

/// An explicit complex from CSR arrays, validated (closed, no repeated
/// simplex or vertex, and monotone unless `keep_inversions` is non-zero) and
/// ordered, facets computed. See
/// [`tda_core::complex::Complex::from_flat_with`]: `keep_inversions = 0` is
/// [`tda_core::complex::Monotonicity::Require`] (a caller's complex), any
/// other value [`tda_core::complex::Monotonicity::Keep`] (a builder's own).
///
/// # Safety
/// Each `(pointer, length)` pair as for [`slice_of`].
#[no_mangle]
pub unsafe extern "C" fn tda_complex_from_flat(
    vertices: *const i32,
    vertices_len: usize,
    offsets: *const u32,
    offsets_len: usize,
    values: *const f64,
    values_len: usize,
    keep_inversions: u32,
) -> TdaComplexResult {
    // SAFETY: forwarded caller contract.
    let (vertices, offsets, values) = unsafe {
        (
            slice_of(vertices, vertices_len),
            slice_of(offsets, offsets_len),
            slice_of(values, values_len),
        )
    };
    let monotonicity = if keep_inversions == 0 {
        tda_core::complex::Monotonicity::Require
    } else {
        tda_core::complex::Monotonicity::Keep
    };
    complex_result(tda_core::complex::Complex::from_flat_with(
        vertices,
        offsets,
        values,
        monotonicity,
    ))
}

/// The copy of a complex with every face lowered to its smallest coface
/// (see [`tda_core::complex::Complex::lowered`]), for persistence. When no
/// face is valued above a coface the result has a null `complex` and status
/// [`STATUS_OK`]: read the complex itself. The original is left as it was
/// (its facets are computed if they were not).
///
/// # Safety
/// `complex` must be a live complex returned by this library.
#[no_mangle]
pub unsafe extern "C" fn tda_complex_lowered(complex: *mut TdaComplex) -> TdaComplexResult {
    // SAFETY: the caller passes a live, exclusively used complex.
    let c = unsafe { &mut (*complex).0 };
    match c.lowered() {
        Ok(Some(low)) => complex_result(Ok(low)),
        Ok(None) => TdaComplexResult {
            complex: core::ptr::null_mut(),
            error: core::ptr::null_mut(),
            error_len: 0,
            status: STATUS_OK,
        },
        Err(e) => complex_result(Err(e)),
    }
}

/// Computes the documented order and, when the flags are non-zero, the
/// vertex lists and the facets. On failure (only for want of memory) the
/// result carries the message; on success it is empty. Free it with
/// [`tda_result_free`].
///
/// # Safety
/// `complex` must be a live complex returned by this library.
#[no_mangle]
pub unsafe extern "C" fn tda_complex_prepare(
    complex: *mut TdaComplex,
    vertices: u32,
    facets: u32,
) -> TdaResult {
    // SAFETY: the caller passes a live, exclusively used complex.
    let c = unsafe { &mut (*complex).0 };
    match c.prepare(vertices != 0, facets != 0) {
        Ok(()) => ok(Vec::new()),
        Err(e) => err(e),
    }
}

/// The arrays of a prepared complex (see [`TdaComplexView`]).
///
/// # Safety
/// `complex` must be a live complex returned by this library on which
/// [`tda_complex_prepare`] has succeeded.
#[no_mangle]
pub unsafe extern "C" fn tda_complex_view(complex: *const TdaComplex) -> TdaComplexView {
    // SAFETY: the caller passes a live, prepared complex.
    let c = unsafe { &(*complex).0 };
    let (vertices, facets) = (c.vertices(), c.facets());
    TdaComplexView {
        len: c.len(),
        dims: c.dims().as_ptr(),
        values: c.values().as_ptr(),
        offsets: c.offsets().as_ptr(),
        vertices: if vertices.is_empty() {
            core::ptr::null()
        } else {
            vertices.as_ptr()
        },
        facets: if facets.is_empty() {
            core::ptr::null()
        } else {
            facets.as_ptr()
        },
    }
}

/// Number of simplices of a complex (prepared or not).
///
/// # Safety
/// `complex` must be a live complex returned by this library.
#[no_mangle]
pub unsafe extern "C" fn tda_complex_len(complex: *const TdaComplex) -> usize {
    // SAFETY: the caller passes a live complex.
    unsafe { (*complex).0.len() }
}

/// Frees a complex. Null is a no-op.
///
/// # Safety
/// `complex` must be null or a complex returned by this library, not freed yet.
#[no_mangle]
pub unsafe extern "C" fn tda_complex_free(complex: *mut TdaComplex) {
    if !complex.is_null() {
        // SAFETY: the pointer came from Box::into_raw in `complex_result`.
        drop(unsafe { Box::from_raw(complex) });
    }
}

/// An opaque set of cubical cells ([`tda_core::complex::CubicalCells`]);
/// free it with [`tda_cubical_free`].
pub struct TdaCubical(tda_core::complex::CubicalCells);

/// Result of [`tda_cubical_cells`], like [`TdaComplexResult`].
#[repr(C)]
pub struct TdaCubicalResult {
    /// The cells, or null on failure.
    pub cells: *mut TdaCubical,
    /// On failure: the error message (free with [`tda_error_free`]).
    pub error: *mut u8,
    /// Length of `error` in bytes.
    pub error_len: usize,
    /// One of the `STATUS_*` constants.
    pub status: Status,
}

/// The arrays of a [`TdaCubical`]: `len` cells in GUDHI's bitmap order.
#[repr(C)]
pub struct TdaCubicalView {
    /// Number of cells.
    pub len: usize,
    /// Bitmap position per cell.
    pub cells: *const u32,
    /// Dimension per cell.
    pub dims: *const u8,
    /// Value per cell (non-decreasing).
    pub values: *const f64,
}

/// Every cell of the T-construction cubical complex of `values` on a grid of
/// extents `shape[0..ndim]` (axis 0 fastest). See
/// [`tda_core::complex::cubical_cells`].
///
/// # Safety
/// `(shape, ndim)` and `(values, len)` as for [`slice_of`].
#[no_mangle]
pub unsafe extern "C" fn tda_cubical_cells(
    shape: *const u32,
    ndim: usize,
    values: *const f64,
    len: usize,
) -> TdaCubicalResult {
    // SAFETY: forwarded caller contract.
    let (shape, values) = unsafe { (slice_of(shape, ndim), slice_of(values, len)) };
    let shape: Vec<usize> = shape.iter().map(|&s| s as usize).collect();
    match tda_core::complex::cubical_cells(&shape, values) {
        Ok(c) => TdaCubicalResult {
            cells: Box::into_raw(Box::new(TdaCubical(c))),
            error: core::ptr::null_mut(),
            error_len: 0,
            status: STATUS_OK,
        },
        Err(e) => {
            let (error, error_len, status) = message(&e);
            TdaCubicalResult {
                cells: core::ptr::null_mut(),
                error,
                error_len,
                status,
            }
        }
    }
}

/// The arrays of cubical cells.
///
/// # Safety
/// `cells` must be live cells returned by this library.
#[no_mangle]
pub unsafe extern "C" fn tda_cubical_view(cells: *const TdaCubical) -> TdaCubicalView {
    // SAFETY: the caller passes live cells.
    let c = unsafe { &(*cells).0 };
    TdaCubicalView {
        len: c.cells.len(),
        cells: c.cells.as_ptr(),
        dims: c.dims.as_ptr(),
        values: c.values.as_ptr(),
    }
}

/// Frees cubical cells. Null is a no-op.
///
/// # Safety
/// `cells` must be null or cells returned by this library, not freed yet.
#[no_mangle]
pub unsafe extern "C" fn tda_cubical_free(cells: *mut TdaCubical) {
    if !cells.is_null() {
        // SAFETY: the pointer came from Box::into_raw in `tda_cubical_cells`.
        drop(unsafe { Box::from_raw(cells) });
    }
}

// ---------------------------------------------------------------------------
// Persistence (tda_core::persistence): the reducer, on a complex or on
// cubical cells of this library, and its check of a coefficient field.
// ---------------------------------------------------------------------------

/// Like [`err`], but an invalid input's message is the payload alone, without
/// the "invalid input: " its `Display` adds: the texts of the reducer and of
/// the zigzag engine are those of the C++ they replaced (now
/// test/native/twist_persistence.hpp and test/native/zigzag_fast.hpp, the
/// native tests' oracles), which JavaScript has always shown as they are. A
/// size limit keeps the prefix, as every other engine's does.
fn err_payload(e: Error) -> TdaResult {
    match e {
        Error::InvalidInput(m) => failure(STATUS_INVALID_INPUT, m),
        e @ Error::TooLarge(_) => err(e),
    }
}

/// A diagram's pairs in its order, flattened as `[dim, birth, death, ...]`,
/// or with `cells` as `[dim, birth, death, birth cell, death cell, ...]`
/// (positions in the input order, below 2^32 and so exact; -1 for the death
/// cell of an essential class).
fn diagram_values(dg: &Diagram, cells: bool) -> Vec<f64> {
    let stride = if cells { 5 } else { 3 };
    let mut out = Vec::with_capacity(dg.len() * stride);
    for p in dg.pairs() {
        out.extend_from_slice(&[f64::from(p.dimension), p.birth, p.death]);
        if cells {
            out.push(f64::from(p.birth_cell));
            out.push(p.death_cell.map_or(-1.0, f64::from));
        }
    }
    out
}

/// Checks a coefficient field as the reducer does: a prime from 2 to
/// 2^31 - 1, else "coefficient field must be a prime, got {field}" (status
/// [`STATUS_INVALID_INPUT`], no prefix). Empty on success. For the C++ entry
/// points that check the field before they build anything.
#[no_mangle]
pub extern "C" fn tda_validate_coefficient_field(field: i32) -> TdaResult {
    match validate_coefficient_field(field) {
        Ok(()) => ok(Vec::new()),
        Err(e) => err_payload(e),
    }
}

/// The persistence diagram of a complex over Z/`field`: the reducer's pick
/// ([`persistence_diagram_auto`]) on the complex's own view
/// ([`FlatComplex::from_complex`], trusted), flattened as
/// `[dim, birth, death, ...]` per pair or, when `with_cells` is non-zero,
/// `[dim, birth, death, birth simplex, death simplex, ...]` (positions in the
/// documented order, -1 for no death simplex). Pairs by dimension; within
/// one the finite pairs by death simplex, then the essential classes by
/// birth simplex. Computes the order and the facets if the complex has not
/// (a failure there reads as [`tda_complex_prepare`]'s); the reducer's
/// errors carry its texts without a prefix ([`tda_validate_coefficient_field`]).
///
/// # Safety
/// `complex` must be a live complex returned by this library.
#[no_mangle]
pub unsafe extern "C" fn tda_complex_persistence(
    complex: *mut TdaComplex,
    field: i32,
    with_cells: u32,
) -> TdaResult {
    // SAFETY: the caller passes a live, exclusively used complex.
    let c = unsafe { &mut (*complex).0 };
    let view = match FlatComplex::from_complex(c) {
        Ok(v) => v,
        Err(e) => return err(e),
    };
    match persistence_diagram_auto(&view, field) {
        Ok(dg) => ok(diagram_values(&dg, with_cells != 0)),
        Err(e) => err_payload(e),
    }
}

/// The persistence diagram over Z/`field` of cubical cells built by
/// [`tda_cubical_cells`] on a grid of extents `shape[0..ndim]` (axis 0
/// fastest, the shape they were built with): [`persistence_diagram_auto`] on
/// their view ([`CubicalView`], trusted), flattened as `[dim, birth, death,
/// ...]`, errors as for [`tda_complex_persistence`].
///
/// # Safety
/// `cells` must be live cells returned by this library; `(shape, ndim)` as
/// for [`slice_of`].
#[no_mangle]
pub unsafe extern "C" fn tda_cubical_persistence(
    cells: *const TdaCubical,
    shape: *const u32,
    ndim: usize,
    field: i32,
) -> TdaResult {
    // SAFETY: forwarded caller contract.
    let (c, shape) = unsafe { (&(*cells).0, slice_of(shape, ndim)) };
    let extents: Vec<usize> = shape.iter().map(|&s| s as usize).collect();
    let view = match CubicalView::new(&extents, c) {
        Ok(v) => v,
        Err(e) => return err(e),
    };
    match persistence_diagram_auto(&view, field) {
        Ok(dg) => ok(diagram_values(&dg, false)),
        Err(e) => err_payload(e),
    }
}

/// A complex that a C++ builder put in filtration order itself, read in
/// place: the weighted alpha and Delaunay–Čech complexes
/// (src/geom/alpha_complex.hpp, `AlphaFiltration` and
/// `AlphaFiltrationOrder`, read as its `AlphaOrderedView` reads them). The
/// simplices of dimension `d` have the ids `base[d] .. base[d + 1]`; the
/// complex is the simplices `order[..]`, in filtration order. Every array
/// comes with its length, which [`tda_ranked_persistence`] checks.
#[repr(C)]
pub struct TdaRankedComplex {
    /// The id of each simplex of the complex, in filtration order.
    pub order: *const u32,
    /// Number of simplices in the complex (entries of `order`).
    pub order_len: usize,
    /// The position in `order` of each id, `u32::MAX` for a simplex left out.
    pub rank: *const u32,
    /// Entries of `rank`: the number of ids, `base[4]`.
    pub rank_len: usize,
    /// The first id of each dimension `0 ..= 3`, then the number of ids.
    pub base: [u32; 5],
    /// Per dimension `d`: the value of each of its simplices.
    pub values: [*const f64; 4],
    /// Entries of `values[d]`: `base[d + 1] - base[d]`.
    pub values_len: [usize; 4],
    /// Per dimension `d >= 1`: `d + 1` facets per simplex, as indices among
    /// the simplices of dimension `d - 1`, the one at position `t` omitting
    /// the `t`-th smallest vertex. `facets[0]` is not read.
    pub facets: [*const u32; 4],
    /// Entries of `facets[d]`: `(d + 1) (base[d + 1] - base[d])` for `d >= 1`.
    pub facets_len: [usize; 4],
}

/// The [`FilteredCells`] of a [`TdaRankedComplex`]: simplex `r` is the id
/// `order[r]`, and facet `j` omits its `j`-th largest vertex (the C++
/// view's order). Untrusted: the reducer makes all its checks, which read
/// the dimension of every facet of every reduced column. `dims` holds the
/// dimension of each simplex of the order, filled once; with it, and the
/// facets written through a slice, the reducer took 183 ms a call in the
/// module on the bulk alpha complex of 50,000 points over Z/2, against
/// 234 ms locating each id (profiled; the C++ reducer took 228 ms).
struct RankedView<'a> {
    order: &'a [u32],
    rank: &'a [u32],
    base: [u32; 5],
    values: [&'a [f64]; 4],
    facets: [&'a [u32]; 4],
    dims: Vec<u8>,
}

/// The dimension of id `id` (ids `base[d] .. base[d + 1]`) and its index
/// among that dimension's ids.
#[inline]
fn locate(base: &[u32; 5], id: u32) -> (usize, usize) {
    let d = if id < base[1] {
        0
    } else if id < base[2] {
        1
    } else if id < base[3] {
        2
    } else {
        3
    };
    (d, (id - base[d]) as usize)
}

impl FilteredCells for RankedView<'_> {
    fn num_cells(&self) -> u32 {
        self.order.len() as u32
    }

    #[inline]
    fn dimension(&self, k: u32) -> u32 {
        u32::from(self.dims[k as usize])
    }

    #[inline]
    fn value(&self, k: u32) -> f64 {
        let (d, i) = locate(&self.base, self.order[k as usize]);
        self.values[d][i]
    }

    #[inline]
    fn facets<'b>(&'b self, k: u32, buf: &'b mut Vec<u32>) -> &'b [u32] {
        let (d, i) = locate(&self.base, self.order[k as usize]);
        let m = if d > 0 { d + 1 } else { 0 };
        // Written through a resized slice (no push).
        buf.resize(m, 0);
        if d > 0 {
            let row = &self.facets[d][i * m..(i + 1) * m];
            let below = self.base[d - 1] as usize;
            for (out, &f) in buf.iter_mut().zip(row.iter().rev()) {
                *out = self.rank[below + f as usize];
            }
        }
        buf
    }
}

/// The slices of a [`TdaRankedComplex`], after checking their lengths and
/// that every index the view reads is in range (a `u32::MAX` rank, a
/// simplex left out, is refused by the reducer as a facet that does not
/// precede its coface).
///
/// # Safety
/// Each pointer with its length as for [`slice_of`].
unsafe fn ranked_view(c: &TdaRankedComplex) -> Result<RankedView<'_>, String> {
    let b = c.base;
    if b[0] != 0 || b.windows(2).any(|w| w[0] > w[1]) {
        return Err(format!("ranked complex: bases {b:?} not increasing from 0"));
    }
    let count = |d: usize| (b[d + 1] - b[d]) as usize;
    let lengths_ok = c.order_len <= b[4] as usize
        && c.rank_len == b[4] as usize
        && (0..4).all(|d| c.values_len[d] == count(d))
        && (1..4).all(|d| c.facets_len[d] == (d + 1) * count(d));
    if !lengths_ok {
        return Err(format!(
            "ranked complex: array lengths do not match the bases {b:?}"
        ));
    }
    // SAFETY: the caller's contract, the lengths checked above.
    let mut view = unsafe {
        RankedView {
            order: slice_of(c.order, c.order_len),
            rank: slice_of(c.rank, c.rank_len),
            base: b,
            values: [0, 1, 2, 3].map(|d| slice_of(c.values[d], c.values_len[d])),
            facets: [0, 1, 2, 3].map(|d| {
                if d == 0 {
                    &[][..]
                } else {
                    slice_of(c.facets[d], c.facets_len[d])
                }
            }),
            dims: Vec::new(),
        }
    };
    if let Some(&id) = view.order.iter().find(|&&id| id >= b[4]) {
        return Err(format!("ranked complex: id {id} of {} ids", b[4]));
    }
    for d in 1..4 {
        if let Some(&f) = view.facets[d].iter().find(|&&f| f as usize >= count(d - 1)) {
            return Err(format!(
                "ranked complex: facet {f} of a {d}-simplex, of {} simplices of dimension {}",
                count(d - 1),
                d - 1
            ));
        }
    }
    view.dims = view
        .order
        .iter()
        .map(|&id| locate(&b, id).0 as u8)
        .collect();
    Ok(view)
}

/// The persistence diagram over Z/`field` of a complex a C++ builder
/// ordered ([`TdaRankedComplex`]): homology with the twist
/// ([`persistence_diagram`]) on the complex in place, the reducer making all
/// its checks, flattened as `[dim, birth, death, ...]`, errors as for
/// [`tda_complex_persistence`].
///
/// # Safety
/// `complex` must point to a [`TdaRankedComplex`] whose every pointer
/// points to as many initialized elements as its length says, valid and
/// unmodified for the duration of the call.
#[no_mangle]
pub unsafe extern "C" fn tda_ranked_persistence(
    complex: *const TdaRankedComplex,
    field: i32,
) -> TdaResult {
    // SAFETY: forwarded caller contract.
    let view = match unsafe { ranked_view(&*complex) } {
        Ok(v) => v,
        Err(m) => return failure(STATUS_INVALID_INPUT, m),
    };
    match persistence_diagram(&view, field) {
        Ok(dg) => ok(diagram_values(&dg, false)),
        Err(e) => err_payload(e),
    }
}

// ---------------------------------------------------------------------------
// Zigzag persistence (tda_core::zigzag).
// ---------------------------------------------------------------------------

/// Zigzag persistence of flat records `[op_type, cell_id, dimension,
/// filtration, boundary_size, boundary...]` as the module's
/// `zigzagPersistenceFlat` returns it ([`zigzag_persistence`]): `data` holds
/// the length `l` of the bars on operation indices, then those bars
/// (`[dimension, birth, death (-1: alive at the end)]`, `l` numbers), then,
/// when `with_values` is non-zero, the bars on the operations' values
/// (`[dimension, birth, death]`, the rest of `data`). Refusals carry the
/// engine's texts without a prefix (they are those of the C++ engine it
/// replaced), status [`STATUS_INVALID_INPUT`].
///
/// # Safety
/// `(records, len)` as for [`slice_of`].
#[no_mangle]
pub unsafe extern "C" fn tda_zigzag_persistence(
    records: *const f64,
    len: usize,
    with_values: u32,
) -> TdaResult {
    // SAFETY: forwarded caller contract.
    let records = unsafe { slice_of(records, len) };
    match zigzag_persistence(records, with_values != 0) {
        Ok(out) => {
            let values = out.values.unwrap_or_default();
            let mut data = Vec::with_capacity(1 + out.indices.len() + values.len());
            data.push(out.indices.len() as f64);
            data.extend_from_slice(&out.indices);
            data.extend_from_slice(&values);
            ok(data)
        }
        Err(e) => err_payload(e),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn take(mut r: TdaResult) -> Result<Vec<f64>, (Status, String)> {
        let out = if r.status == STATUS_OK {
            Ok(if r.len == 0 {
                Vec::new()
            } else {
                // SAFETY: a successful result holds `len` f64 at `data`.
                unsafe { core::slice::from_raw_parts(r.data, r.len) }.to_vec()
            })
        } else {
            // SAFETY: a failed result holds `error_len` bytes at `error`.
            let bytes = unsafe { core::slice::from_raw_parts(r.error, r.error_len) };
            Err((r.status, String::from_utf8(bytes.to_vec()).unwrap()))
        };
        // SAFETY: `r` came from this library and is freed once.
        unsafe {
            tda_result_free(&mut r);
            tda_result_free(&mut r); // idempotent
            tda_result_free(core::ptr::null_mut());
        }
        out
    }

    #[test]
    fn rips_square_has_one_loop() {
        let pts = [0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        // SAFETY: pts outlives the call.
        let flat =
            take(unsafe { tda_rips_points(pts.as_ptr(), pts.len(), 2, 1, f64::INFINITY, 2) })
                .unwrap();
        let h1: Vec<_> = flat.chunks(3).filter(|p| p[0] == 1.0).collect();
        assert_eq!(h1, vec![&[1.0, 1.0, 2f64.sqrt()][..]]);
    }

    #[test]
    fn errors_carry_status_and_message() {
        let pts = [0.0, 0.0, 1.0];
        // SAFETY: pts outlives the call.
        let e = take(unsafe { tda_rips_points(pts.as_ptr(), pts.len(), 2, 1, f64::INFINITY, 2) })
            .unwrap_err();
        assert_eq!(e.0, STATUS_INVALID_INPUT);
        assert!(e.1.starts_with("invalid input: points length 3"), "{}", e.1);
        // SAFETY: empty input with a null pointer is allowed.
        let e = take(unsafe { tda_cubical_2d(core::ptr::null(), 0, 1, 1, 7) }).unwrap_err();
        assert_eq!(e.0, STATUS_INVALID_INPUT);
    }

    #[test]
    fn distances_and_their_errors() {
        let a = [0.0, 1.0, 0.5, 0.75];
        let b = [0.1, 0.9];
        // SAFETY: a and b outlive the calls.
        let bn = take(unsafe { tda_bottleneck(a.as_ptr(), a.len(), b.as_ptr(), b.len()) }).unwrap();
        assert_eq!((bn[0], bn.len()), (0.125, 5), "{bn:?}");
        // SAFETY: as above.
        let w = take(unsafe {
            tda_wasserstein(a.as_ptr(), a.len(), b.as_ptr(), b.len(), 1.0, f64::INFINITY)
        })
        .unwrap();
        assert_eq!(w.len(), 5);
        assert!((w[0] - 0.225).abs() < 1e-15, "{w:?}");
        let bad = [1.0, 0.0];
        // SAFETY: as above.
        let e = take(unsafe { tda_bottleneck(bad.as_ptr(), bad.len(), b.as_ptr(), b.len()) })
            .unwrap_err();
        assert_eq!(e.0, STATUS_INVALID_INPUT);
        assert_eq!(
            e.1,
            "D: diagram points need birth <= death, no NaN, birth < +inf and death > -inf"
        );
        // SAFETY: as above.
        let e = take(unsafe { tda_wasserstein(b.as_ptr(), b.len(), b.as_ptr(), 1, 1.0, 1.0) })
            .unwrap_err();
        assert_eq!(
            (e.0, e.1.as_str()),
            (STATUS_INVALID_INPUT, "E: expected length 0, got 1")
        );
        for (order, internal_p, message) in [
            (0.5, 1.0, "invalid parameter order=0.5"),
            (f64::INFINITY, 1.0, "invalid parameter order=Infinity"),
            (1e-7, 1.0, "invalid parameter order=1e-7"),
            (1.0, f64::NAN, "invalid parameter internalP=NaN"),
            (1.0, -0.0, "invalid parameter internalP=0"),
        ] {
            // SAFETY: as above.
            let e = take(unsafe {
                tda_wasserstein(a.as_ptr(), a.len(), b.as_ptr(), b.len(), order, internal_p)
            })
            .unwrap_err();
            assert_eq!((e.0, e.1.as_str()), (STATUS_INVALID_INPUT, message));
        }
        // SAFETY: empty diagrams with null pointers are allowed.
        let z = take(unsafe {
            tda_wasserstein(
                core::ptr::null(),
                0,
                core::ptr::null(),
                0,
                2.0,
                f64::INFINITY,
            )
        })
        .unwrap();
        assert_eq!(z, vec![0.0]);
    }

    #[test]
    fn numbers_are_spelled_as_javascript_spells_them() {
        for (v, js) in [
            (0.5, "0.5"),
            (1.0, "1"),
            (-2.0, "-2"),
            (1e-7, "1e-7"),
            (1.5e-7, "1.5e-7"),
            (0.000001, "0.000001"),
            (123.456, "123.456"),
            (1e21, "1e+21"),
            (1.25e22, "1.25e+22"),
            (1e20, "100000000000000000000"),
            (0.1 + 0.2, "0.30000000000000004"),
            (f64::MAX, "1.7976931348623157e+308"),
            (5e-324, "5e-324"),
            (-0.0, "0"),
            (f64::NAN, "NaN"),
            (f64::NEG_INFINITY, "-Infinity"),
        ] {
            assert_eq!(js_number(v), js, "{v:e}");
        }
    }

    #[derive(Debug)]
    struct Reps {
        pairs: Vec<f64>,
        index: Vec<u32>,
        coefficients: Vec<i32>,
    }

    fn take_reps(mut r: TdaRepsResult) -> Result<Reps, (Status, String)> {
        // SAFETY (all reads): a result holds the advertised lengths.
        fn read<T: Clone>(p: *mut T, n: usize) -> Vec<T> {
            if n == 0 {
                Vec::new()
            } else {
                unsafe { core::slice::from_raw_parts(p, n) }.to_vec()
            }
        }
        let out = if r.status == STATUS_OK {
            Ok(Reps {
                pairs: read(r.pairs, r.pairs_len),
                index: read(r.index, r.index_len),
                coefficients: read(r.coefficients, r.coefficients_len),
            })
        } else {
            Err((
                r.status,
                String::from_utf8(read(r.error, r.error_len)).unwrap(),
            ))
        };
        // SAFETY: `r` came from this library and is freed once.
        unsafe {
            tda_reps_result_free(&mut r);
            tda_reps_result_free(&mut r); // idempotent
            tda_reps_result_free(core::ptr::null_mut());
        }
        out
    }

    #[test]
    fn rips_square_loop_and_its_cocycle() {
        let pts = [0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        // SAFETY: pts outlives the calls.
        let cyc = take_reps(unsafe {
            tda_rips_reps_points(
                pts.as_ptr(),
                pts.len(),
                2,
                1,
                f64::INFINITY,
                3,
                0,
                0b10,
                0.0,
            )
        })
        .unwrap();
        let h1: Vec<_> = cyc.pairs.chunks(3).filter(|p| p[0] == 1.0).collect();
        assert_eq!(h1, vec![&[1.0, 1.0, 2f64.sqrt()][..]]);
        // One representative: the square's four edges, a cycle over Z/3.
        let count = cyc.index[0] as usize;
        assert_eq!(count, 1);
        let (pair, rest) = cyc.index[1..].split_at(count);
        let (simplex_start, rest) = rest.split_at(count + 1);
        let (vertex_start, vertices) = rest.split_at(count + 1);
        assert_eq!(cyc.pairs[3 * pair[0] as usize], 1.0);
        assert_eq!(simplex_start, &[0, 4]);
        assert_eq!(vertex_start, &[0, 8]);
        assert_eq!(vertices.len(), 8);
        assert_eq!(cyc.coefficients.len(), 4);
        let mut boundary = [0i32; 4];
        for (e, c) in vertices.chunks(2).zip(&cyc.coefficients) {
            assert!(e[0] < e[1]);
            boundary[e[1] as usize] += c;
            boundary[e[0] as usize] -= c;
        }
        assert!(
            boundary.iter().all(|b| b.rem_euclid(3) == 0),
            "{boundary:?}"
        );
        // Cocycles of every dimension: one per pair, the essential one too.
        // SAFETY: as above.
        let coc = take_reps(unsafe {
            tda_rips_reps_points(
                pts.as_ptr(),
                pts.len(),
                2,
                1,
                f64::INFINITY,
                2,
                1,
                0b11,
                0.0,
            )
        })
        .unwrap();
        assert_eq!(coc.pairs, cyc.pairs);
        assert_eq!(coc.index[0] as usize, coc.pairs.len() / 3);
    }

    #[test]
    fn reps_errors_and_empty_output() {
        let pts = [0.0, 0.0, 1.0];
        // SAFETY: pts outlives the calls.
        let e = take_reps(unsafe {
            tda_rips_reps_points(pts.as_ptr(), pts.len(), 2, 1, f64::INFINITY, 2, 0, 1, 0.0)
        })
        .unwrap_err();
        assert_eq!(e.0, STATUS_INVALID_INPUT);
        assert!(e.1.starts_with("invalid input: points length 3"), "{}", e.1);
        // SAFETY: as above.
        let e = take_reps(unsafe {
            tda_rips_reps_points(pts.as_ptr(), 2, 2, 1, f64::INFINITY, 2, 7, 1, 0.0)
        })
        .unwrap_err();
        assert!(e.1.contains("kind must be 0"), "{}", e.1);
        let m = [0.0, 1.0, 1.0, 0.0];
        // SAFETY: m outlives the call; no dimension requested.
        let r = take_reps(unsafe {
            tda_rips_reps_matrix(m.as_ptr(), 4, 2, 1, f64::INFINITY, 2, 1, 0, 0.0)
        })
        .unwrap();
        assert_eq!(r.index, vec![0, 0, 0]);
        assert!(r.coefficients.is_empty());
        assert_eq!(r.pairs.len(), 6);
    }

    #[test]
    fn cubical_ring() {
        #[rustfmt::skip]
        let img = [
            100.0, 100.0, 100.0, 100.0, 100.0,
            100.0, 0.0, 0.0, 0.0, 100.0,
            100.0, 0.0, 100.0, 0.0, 100.0,
            100.0, 0.0, 0.0, 0.0, 100.0,
            100.0, 100.0, 100.0, 100.0, 100.0,
        ];
        // SAFETY: img outlives the calls.
        let t = take(unsafe { tda_cubical_2d(img.as_ptr(), img.len(), 5, 5, 0) }).unwrap();
        assert_eq!(t, vec![0.0, 0.0, f64::INFINITY, 1.0, 0.0, 100.0]);
        // SAFETY: as above.
        let v = take(unsafe { tda_cubical_3d(img.as_ptr(), img.len(), 5, 5, 1, 3) }).unwrap();
        assert_eq!(v.len() % 3, 0);
    }
    #[test]
    fn complexes_through_the_c_abi() {
        let pts = [0.0, 0.0, 1.0, 0.0, 0.0, 1.0];
        // SAFETY: pts outlives the call; the complex is freed below.
        let r = unsafe { tda_complex_flag_points(pts.as_ptr(), pts.len(), 2, 2.0, 2) };
        assert_eq!(r.status, STATUS_OK);
        let c = r.complex;
        // SAFETY: c is live; the prepare result is freed.
        unsafe {
            let mut p = tda_complex_prepare(c, 1, 1);
            assert_eq!(p.status, STATUS_OK);
            tda_result_free(&mut p);
            let v = tda_complex_view(c);
            assert_eq!(v.len, 7);
            let offsets = core::slice::from_raw_parts(v.offsets, v.len + 1);
            let total = offsets[v.len] as usize;
            let verts = core::slice::from_raw_parts(v.vertices, total);
            assert_eq!(&verts[..3], &[0, 1, 2]);
            let facets = core::slice::from_raw_parts(v.facets, total);
            assert_eq!(facets[0], u32::MAX);
            assert_eq!(tda_complex_len(c), 7);
            tda_complex_free(c);
            tda_complex_free(core::ptr::null_mut());
        }
        // An explicit complex that is not closed: the error names the face.
        let (vv, oo, ff) = (
            [0i32, 1, 2, 0, 1, 2],
            [0u32, 1, 2, 3, 6],
            [0.0, 0.0, 0.0, 1.0],
        );
        // SAFETY: the arrays outlive the call; the error is freed.
        let r = unsafe {
            tda_complex_from_flat(
                vv.as_ptr(),
                vv.len(),
                oo.as_ptr(),
                oo.len(),
                ff.as_ptr(),
                ff.len(),
                0,
            )
        };
        assert_eq!(r.status, STATUS_INVALID_INPUT);
        assert!(r.complex.is_null());
        // SAFETY: as above.
        let text = unsafe { core::slice::from_raw_parts(r.error, r.error_len) };
        assert!(String::from_utf8_lossy(text).contains("not closed"));
        // SAFETY: the error came from this library.
        unsafe { tda_error_free(r.error, r.error_len) };
    }

    #[test]
    fn inversions_kept_and_lowered_through_the_c_abi() {
        // A vertex at 2 under an edge at 1: refused by default, kept on request.
        let (vv, oo, ff) = ([0i32, 1, 0, 1], [0u32, 1, 2, 4], [2.0, 0.0, 1.0]);
        // SAFETY: the arrays outlive the calls; every complex and error is freed.
        unsafe {
            let r = tda_complex_from_flat(vv.as_ptr(), 4, oo.as_ptr(), 4, ff.as_ptr(), 3, 0);
            assert_eq!(r.status, STATUS_INVALID_INPUT);
            let text = core::slice::from_raw_parts(r.error, r.error_len);
            assert!(String::from_utf8_lossy(text).contains("not monotone"));
            tda_error_free(r.error, r.error_len);
            let r = tda_complex_from_flat(vv.as_ptr(), 4, oo.as_ptr(), 4, ff.as_ptr(), 3, 1);
            assert_eq!(r.status, STATUS_OK);
            let low = tda_complex_lowered(r.complex);
            assert_eq!(low.status, STATUS_OK);
            assert!(!low.complex.is_null());
            let mut p = tda_complex_prepare(low.complex, 1, 1);
            tda_result_free(&mut p);
            let v = tda_complex_view(low.complex);
            let values = core::slice::from_raw_parts(v.values, v.len);
            assert_eq!(values, &[0.0, 1.0, 1.0]);
            tda_complex_free(low.complex);
            // monotone: nothing to lower
            let again = tda_complex_lowered(r.complex);
            assert_eq!(again.status, STATUS_OK);
            assert!(!again.complex.is_null());
            tda_complex_free(again.complex);
            tda_complex_free(r.complex);
            let pts = [0.0, 0.0, 1.0, 0.0];
            let flag = tda_complex_flag_points(pts.as_ptr(), 4, 2, 2.0, 1);
            let none = tda_complex_lowered(flag.complex);
            assert_eq!(none.status, STATUS_OK);
            assert!(none.complex.is_null());
            tda_complex_free(flag.complex);
        }
    }

    #[test]
    fn cubical_cells_through_the_c_abi() {
        let shape = [2u32, 1];
        let values = [1.0, 0.0];
        // SAFETY: the arrays outlive the call; the cells are freed.
        unsafe {
            let r = tda_cubical_cells(shape.as_ptr(), 2, values.as_ptr(), 2);
            assert_eq!(r.status, STATUS_OK);
            let v = tda_cubical_view(r.cells);
            assert_eq!(v.len, 15);
            assert_eq!(*v.values, 0.0);
            tda_cubical_free(r.cells);
            let r = tda_cubical_cells(shape.as_ptr(), 2, values.as_ptr(), 1);
            assert_eq!(r.status, STATUS_INVALID_INPUT);
            tda_error_free(r.error, r.error_len);
        }
    }

    /// A hollow triangle at 0, 1, 2 and its filled face at 3, as CSR arrays.
    fn triangle(filled: bool) -> (Vec<i32>, Vec<u32>, Vec<f64>) {
        let mut v = vec![0, 1, 2, 0, 1, 0, 2, 1, 2];
        let mut o = vec![0u32, 1, 2, 3, 5, 7, 9];
        let mut f = vec![0.0, 0.0, 0.0, 1.0, 2.0, 2.5];
        if filled {
            v.extend_from_slice(&[0, 1, 2]);
            o.push(12);
            f.push(3.0);
        }
        (v, o, f)
    }

    fn complex_of(v: &[i32], o: &[u32], f: &[f64]) -> *mut TdaComplex {
        // SAFETY: the arrays outlive the call.
        let r = unsafe {
            tda_complex_from_flat(
                v.as_ptr(),
                v.len(),
                o.as_ptr(),
                o.len(),
                f.as_ptr(),
                f.len(),
                0,
            )
        };
        assert_eq!(r.status, STATUS_OK);
        r.complex
    }

    #[test]
    fn persistence_through_the_c_abi() {
        let inf = f64::INFINITY;
        let (v, o, f) = triangle(true);
        let c = complex_of(&v, &o, &f);
        for field in [2, 3, i32::MAX] {
            // SAFETY: c is live until freed below.
            let flat = take(unsafe { tda_complex_persistence(c, field, 0) }).unwrap();
            #[rustfmt::skip]
            assert_eq!(flat, vec![
                0.0, 0.0, 1.0,
                0.0, 0.0, 2.0,
                0.0, 0.0, inf,
                1.0, 2.5, 3.0,
            ]);
            // SAFETY: as above.
            let cells = take(unsafe { tda_complex_persistence(c, field, 1) }).unwrap();
            #[rustfmt::skip]
            assert_eq!(cells, vec![
                0.0, 0.0, 1.0, 1.0, 3.0,
                0.0, 0.0, 2.0, 2.0, 4.0,
                0.0, 0.0, inf, 0.0, -1.0,
                1.0, 2.5, 3.0, 5.0, 6.0,
            ]);
        }
        // The reducer's text, without the Display prefix, after the complex
        // was prepared by the call.
        for field in [0, 1, 4, -3, i32::MAX - 1] {
            // SAFETY: as above.
            let e = take(unsafe { tda_complex_persistence(c, field, 0) }).unwrap_err();
            assert_eq!(
                (e.0, e.1),
                (
                    STATUS_INVALID_INPUT,
                    format!("coefficient field must be a prime, got {field}")
                )
            );
            let e = take(tda_validate_coefficient_field(field)).unwrap_err();
            assert_eq!(
                (e.0, e.1),
                (
                    STATUS_INVALID_INPUT,
                    format!("coefficient field must be a prime, got {field}")
                )
            );
        }
        assert_eq!(take(tda_validate_coefficient_field(46337)), Ok(Vec::new()));
        // SAFETY: c is live and freed once.
        unsafe { tda_complex_free(c) };

        // The same diagram as the reducer on the complex's view, essential
        // H1 included; an empty complex has an empty one.
        let (v, o, f) = triangle(false);
        let c = complex_of(&v, &o, &f);
        // SAFETY: c is live until freed below.
        let flat = take(unsafe { tda_complex_persistence(c, 3, 0) }).unwrap();
        let mut core = tda_core::complex::Complex::from_flat(&v, &o, &f).unwrap();
        let want =
            persistence_diagram_auto(&FlatComplex::from_complex(&mut core).unwrap(), 3).unwrap();
        assert_eq!(flat, diagram_values(&want, false));
        assert_eq!(&flat[flat.len() - 3..], &[1.0, 2.5, inf]);
        // SAFETY: c is live and freed once.
        unsafe { tda_complex_free(c) };
        let c = complex_of(&[], &[0], &[]);
        // SAFETY: as above.
        assert_eq!(
            take(unsafe { tda_complex_persistence(c, 2, 1) }),
            Ok(Vec::new())
        );
        // SAFETY: as above.
        unsafe { tda_complex_free(c) };
    }

    #[test]
    fn cubical_persistence_through_the_c_abi() {
        // A 1D grid (one axis): two basins, the deeper one essential; and a
        // 4D grid against the reducer on the same cells' view.
        let shape = [5u32];
        let values = [0.0, 3.0, 1.0, 4.0, 2.0];
        // SAFETY: the arrays outlive the calls; the cells are freed.
        unsafe {
            let r = tda_cubical_cells(shape.as_ptr(), 1, values.as_ptr(), 5);
            assert_eq!(r.status, STATUS_OK);
            let flat = take(tda_cubical_persistence(r.cells, shape.as_ptr(), 1, 2)).unwrap();
            #[rustfmt::skip]
            assert_eq!(flat, vec![
                0.0, 1.0, 3.0,
                0.0, 2.0, 4.0,
                0.0, 0.0, f64::INFINITY,
            ]);
            let e = take(tda_cubical_persistence(r.cells, shape.as_ptr(), 1, 9)).unwrap_err();
            assert_eq!(
                (e.0, e.1.as_str()),
                (
                    STATUS_INVALID_INPUT,
                    "coefficient field must be a prime, got 9"
                )
            );
            tda_cubical_free(r.cells);
        }
        let shape = [2u32, 3, 2, 2];
        let values: Vec<f64> = (0..24).map(|i| ((i * 7) % 11) as f64).collect();
        // SAFETY: as above.
        unsafe {
            let r = tda_cubical_cells(shape.as_ptr(), 4, values.as_ptr(), values.len());
            assert_eq!(r.status, STATUS_OK);
            for field in [2, 3] {
                let flat =
                    take(tda_cubical_persistence(r.cells, shape.as_ptr(), 4, field)).unwrap();
                let view = CubicalView::new(&[2, 3, 2, 2], &(*r.cells).0).unwrap();
                let want = persistence_diagram_auto(&view, field).unwrap();
                assert_eq!(flat, diagram_values(&want, false));
                assert!(!flat.is_empty());
            }
            tda_cubical_free(r.cells);
        }
    }

    #[test]
    fn ranked_complexes_through_the_c_abi() {
        // A filled triangle at 0, 1, 2 / 3, 4, 4.5 / 5, stored per dimension
        // as a C++ builder stores it (vertex tuples sorted, facets as
        // indices one dimension down, the one omitting the t-th smallest
        // vertex at position t), the filtration order given by `order`.
        // Ids: vertices 0..3, edges 3..6 ({0,1}, {0,2}, {1,2}), the
        // triangle 6.
        let values0 = [0.0, 1.0, 2.0];
        let values1 = [3.0, 4.0, 4.5];
        let values2 = [5.0];
        let facets1 = [1u32, 0, 2, 0, 2, 1];
        let facets2 = [2u32, 1, 0];
        let order = [0u32, 1, 2, 3, 4, 5, 6];
        let rank = [0u32, 1, 2, 3, 4, 5, 6];
        let mut c = TdaRankedComplex {
            order: order.as_ptr(),
            order_len: 7,
            rank: rank.as_ptr(),
            rank_len: 7,
            base: [0, 3, 6, 7, 7],
            values: [
                values0.as_ptr(),
                values1.as_ptr(),
                values2.as_ptr(),
                core::ptr::null(),
            ],
            values_len: [3, 3, 1, 0],
            facets: [
                core::ptr::null(),
                facets1.as_ptr(),
                facets2.as_ptr(),
                core::ptr::null(),
            ],
            facets_len: [0, 6, 3, 0],
        };
        let inf = f64::INFINITY;
        for field in [2, 3] {
            // SAFETY: the arrays outlive the call.
            let flat = take(unsafe { tda_ranked_persistence(&c, field) }).unwrap();
            #[rustfmt::skip]
            assert_eq!(flat, vec![
                0.0, 1.0, 3.0,
                0.0, 2.0, 4.0,
                0.0, 0.0, inf,
                1.0, 4.5, 5.0,
            ]);
        }
        // The same complex as the core builds it: the same diagram.
        let v = [0, 1, 2, 0, 1, 0, 2, 1, 2, 0, 1, 2];
        let o = [0u32, 1, 2, 3, 5, 7, 9, 12];
        let f = [0.0, 1.0, 2.0, 3.0, 4.0, 4.5, 5.0];
        let mut core = tda_core::complex::Complex::from_flat(&v, &o, &f).unwrap();
        let want =
            persistence_diagram_auto(&FlatComplex::from_complex(&mut core).unwrap(), 3).unwrap();
        // SAFETY: as above.
        assert_eq!(
            take(unsafe { tda_ranked_persistence(&c, 3) }).unwrap(),
            diagram_values(&want, false)
        );
        // The reducer's texts, without a prefix; an index out of range is
        // refused before anything is read through it.
        // SAFETY: as above.
        let e = take(unsafe { tda_ranked_persistence(&c, 4) }).unwrap_err();
        assert_eq!(
            (e.0, e.1.as_str()),
            (
                STATUS_INVALID_INPUT,
                "coefficient field must be a prime, got 4"
            )
        );
        let bad = [1u32, 0, 2, 0, 2, 3];
        c.facets[1] = bad.as_ptr();
        // SAFETY: as above.
        let e = take(unsafe { tda_ranked_persistence(&c, 2) }).unwrap_err();
        assert_eq!(
            (e.0, e.1.as_str()),
            (
                STATUS_INVALID_INPUT,
                "ranked complex: facet 3 of a 1-simplex, of 3 simplices of dimension 0"
            )
        );
        c.facets[1] = facets1.as_ptr();
        c.values_len[2] = 2;
        // SAFETY: as above (the lengths are checked before any read).
        let e = take(unsafe { tda_ranked_persistence(&c, 2) }).unwrap_err();
        assert_eq!(
            (e.0, e.1.as_str()),
            (
                STATUS_INVALID_INPUT,
                "ranked complex: array lengths do not match the bases [0, 3, 6, 7, 7]"
            )
        );
        c.values_len[2] = 1;
        // A triangle left out of the order: its edges stay, and the cycle
        // they close is essential.
        c.order_len = 6;
        // SAFETY: as above.
        let flat = take(unsafe { tda_ranked_persistence(&c, 2) }).unwrap();
        assert_eq!(&flat[flat.len() - 3..], &[1.0, 4.5, inf]);
        // A facet left out of the order (rank u32::MAX): the reducer's check.
        let order = [0u32, 1, 3, 4, 5, 6];
        let rank = [0u32, 1, u32::MAX, 2, 3, 4, 5];
        c.order = order.as_ptr();
        c.rank = rank.as_ptr();
        // SAFETY: as above.
        let e = take(unsafe { tda_ranked_persistence(&c, 2) }).unwrap_err();
        assert_eq!(
            (e.0, e.1.as_str()),
            (
                STATUS_INVALID_INPUT,
                "filtered complex: a facet of cell 3 does not precede it in the filtration order"
            )
        );
    }

    #[test]
    fn zigzag_through_the_c_abi() {
        // Two vertices and the edge between them, then the edge goes; the
        // values non-decreasing.
        let records = [
            0.0, 0.0, 0.0, 0.5, 0.0, //
            0.0, 1.0, 0.0, 0.5, 0.0, //
            0.0, 2.0, 1.0, 1.0, 2.0, 0.0, 1.0, //
            1.0, 2.0, 0.0, 2.0, 0.0,
        ];
        let want = zigzag_persistence(&records, true).unwrap();
        // SAFETY: the records outlive the calls.
        let data =
            take(unsafe { tda_zigzag_persistence(records.as_ptr(), records.len(), 1) }).unwrap();
        let l = data[0] as usize;
        assert_eq!(&data[1..1 + l], &want.indices[..]);
        assert_eq!(&data[1 + l..], &want.values.unwrap()[..]);
        // SAFETY: as above.
        let data =
            take(unsafe { tda_zigzag_persistence(records.as_ptr(), records.len(), 0) }).unwrap();
        assert_eq!(data.len(), 1 + data[0] as usize);
        // The engine's text, without a prefix.
        let bad = [1.0, 7.0, 0.0, 0.0, 0.0];
        // SAFETY: as above.
        let e = take(unsafe { tda_zigzag_persistence(bad.as_ptr(), bad.len(), 0) }).unwrap_err();
        assert_eq!(
            (e.0, e.1.as_str()),
            (
                STATUS_INVALID_INPUT,
                "zigzag: operation 0 removes cell 7, which is not in the complex"
            )
        );
        // No records: no bars, and no values without values asked for.
        // SAFETY: an empty input with a null pointer is allowed.
        let data = take(unsafe { tda_zigzag_persistence(core::ptr::null(), 0, 1) }).unwrap();
        assert_eq!(data, vec![0.0]);
    }
}
