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
//! in this file; `tda-core` itself forbids it.
//!
//! Panics abort the module (there is no unwinding across the C ABI); the
//! engines validate their input and do not panic on it.

use tda_core::{Error, Pair};

/// Status of a call: [`STATUS_OK`], [`STATUS_INVALID_INPUT`] or [`STATUS_TOO_LARGE`].
pub type Status = u32;
/// The call succeeded; `data` holds the output.
pub const STATUS_OK: Status = 0;
/// The input violates a documented precondition; `error` says which.
pub const STATUS_INVALID_INPUT: Status = 1;
/// The input is valid but exceeds an implementation limit; `error` says which.
pub const STATUS_TOO_LARGE: Status = 2;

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
    let message = e.to_string().into_bytes().into_boxed_slice();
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

fn reps(r: Result<tda_core::rips::RipsRepresentatives, Error>) -> TdaRepsResult {
    match r {
        Ok(out) => {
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
/// `d` of `dims` set. See [`tda_core::rips::rips_representatives_from_points`].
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
) -> TdaRepsResult {
    // SAFETY: forwarded caller contract.
    let points = unsafe { input(points, len) };
    reps(reps_request(kind, dims).and_then(|(kind, dims)| {
        tda_core::rips::rips_representatives_from_points(
            points,
            dim as usize,
            &rips_options(max_dim, threshold, modulus),
            kind,
            &dims,
        )
    }))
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
) -> TdaRepsResult {
    // SAFETY: forwarded caller contract.
    let matrix = unsafe { input(matrix, len) };
    reps(reps_request(kind, dims).and_then(|(kind, dims)| {
        tda_core::rips::rips_representatives_from_distance_matrix(
            matrix,
            n as usize,
            &rips_options(max_dim, threshold, modulus),
            kind,
            &dims,
        )
    }))
}

fn distance(r: Result<tda_core::diagram::DiagramMatching, Error>) -> TdaResult {
    match r {
        Ok(m) => ok(vec![m.distance]),
        Err(e) => err(e),
    }
}

/// Exact bottleneck distance between two diagrams given as flat
/// `[birth, death, ...]` slices (`L_inf` ground metric; essential points
/// matched among their own kind). Output: one value. See
/// [`tda_core::diagram::bottleneck`].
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
    distance(tda_core::diagram::bottleneck(a, b))
}

/// Exact Wasserstein distance `W_order` between two diagrams given as flat
/// `[birth, death, ...]` slices, ground metric `L_internal_p`. Output: one
/// value. See [`tda_core::diagram::wasserstein`].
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
    distance(tda_core::diagram::wasserstein(a, b, order, internal_p))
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
        assert_eq!(bn, vec![0.125]);
        // SAFETY: as above.
        let w = take(unsafe {
            tda_wasserstein(a.as_ptr(), a.len(), b.as_ptr(), b.len(), 1.0, f64::INFINITY)
        })
        .unwrap();
        assert_eq!(w.len(), 1);
        assert!((w[0] - 0.225).abs() < 1e-15, "{w:?}");
        let bad = [1.0, 0.0];
        // SAFETY: as above.
        let e = take(unsafe { tda_bottleneck(bad.as_ptr(), bad.len(), b.as_ptr(), b.len()) })
            .unwrap_err();
        assert_eq!(e.0, STATUS_INVALID_INPUT);
        assert!(e.1.contains("diagram 1, point 0"), "{}", e.1);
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
            tda_rips_reps_points(pts.as_ptr(), pts.len(), 2, 1, f64::INFINITY, 3, 0, 0b10)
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
            tda_rips_reps_points(pts.as_ptr(), pts.len(), 2, 1, f64::INFINITY, 2, 1, 0b11)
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
            tda_rips_reps_points(pts.as_ptr(), pts.len(), 2, 1, f64::INFINITY, 2, 0, 1)
        })
        .unwrap_err();
        assert_eq!(e.0, STATUS_INVALID_INPUT);
        assert!(e.1.starts_with("invalid input: points length 3"), "{}", e.1);
        // SAFETY: as above.
        let e = take_reps(unsafe {
            tda_rips_reps_points(pts.as_ptr(), 2, 2, 1, f64::INFINITY, 2, 7, 1)
        })
        .unwrap_err();
        assert!(e.1.contains("kind must be 0"), "{}", e.1);
        let m = [0.0, 1.0, 1.0, 0.0];
        // SAFETY: m outlives the call; no dimension requested.
        let r =
            take_reps(unsafe { tda_rips_reps_matrix(m.as_ptr(), 4, 2, 1, f64::INFINITY, 2, 1, 0) })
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
}
