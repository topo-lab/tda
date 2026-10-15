//! C ABI over [`tda_core::alpha`]: the weighted alpha and Delaunay–Čech
//! complexes as opaque objects (checks, triangulation, values, order), their
//! simplices as flat arrays and their persistence; and probes that the
//! native differential (`test/native/test_rust_alpha_dcech.cpp`) compares
//! with the C++ these replaced (`test/native/alpha_complex.hpp`,
//! `test/native/delaunay_cech.hpp`).
//!
//! Refusals keep the C++ texts: an invalid input arrives as its message
//! alone (no `invalid input: ` prefix, which the C++ never had), with
//! [`STATUS_INVALID_INPUT`]; a size limit or an engine failure as its
//! message alone with [`STATUS_TOO_LARGE`] (the C++ threw
//! `std::length_error` or `std::runtime_error` there, both an `Error` in
//! JavaScript). The reducer's refusals are worded as for every complex
//! (`tda_complex_persistence`): an invalid input as its text alone, a size
//! limit with its `input too large: ` prefix.

use tda_core::alpha::{self, Bulk, FlatSimplices};
use tda_core::Error;

use super::{
    failure, ok, slice_of, Status, TdaResult, STATUS_INVALID_INPUT, STATUS_OK, STATUS_TOO_LARGE,
};

/// An opaque alpha or Delaunay–Čech complex ([`Bulk`]), owned by the caller
/// once returned; free it with [`tda_bulk_free`].
pub struct TdaBulk {
    bulk: Bulk,
    flat: Option<FlatSimplices>,
}

/// Result of a bulk constructor: exactly one of `bulk` (on success) and
/// `error` (on failure) is non-null. Free the error with `tda_error_free`.
#[repr(C)]
pub struct TdaBulkResult {
    /// The complex, or null on failure.
    pub bulk: *mut TdaBulk,
    /// On failure: the error message, UTF-8, not NUL-terminated.
    pub error: *mut u8,
    /// Length of `error` in bytes.
    pub error_len: usize,
    /// One of the `STATUS_*` constants.
    pub status: Status,
}

/// The simplices of a bulk complex in the documented order (value,
/// dimension, lexicographic on the increasing vertex lists): `len`
/// simplices, CSR `offsets` (`len + 1`) into `vertices` (increasing per
/// simplex), one value each. Valid until the complex is freed.
#[repr(C)]
pub struct TdaBulkView {
    /// Number of simplices.
    pub len: usize,
    /// CSR offsets, `len + 1`.
    pub offsets: *const u32,
    /// Vertex ids, `offsets[len]`.
    pub vertices: *const i32,
    /// Values, `len`.
    pub values: *const f64,
}

/// The message and status of a refusal, as the C++ worded it.
fn verbatim(e: Error) -> (String, Status) {
    match e {
        Error::InvalidInput(m) => (m, STATUS_INVALID_INPUT),
        Error::TooLarge(m) => (m, STATUS_TOO_LARGE),
    }
}

fn bulk_result(r: Result<Bulk, Error>) -> TdaBulkResult {
    match r {
        Ok(bulk) => TdaBulkResult {
            bulk: Box::into_raw(Box::new(TdaBulk { bulk, flat: None })),
            error: core::ptr::null_mut(),
            error_len: 0,
            status: STATUS_OK,
        },
        Err(e) => {
            let (m, status) = verbatim(e);
            let bytes = m.into_bytes().into_boxed_slice();
            let error_len = bytes.len();
            TdaBulkResult {
                bulk: core::ptr::null_mut(),
                error: Box::into_raw(bytes).cast::<u8>(),
                error_len,
                status,
            }
        }
    }
}

/// The weighted alpha complex of `len / 4` points `[x, y, z, weight]`
/// (`alphaComplex`, `alphaPersistence`): [`alpha::alpha_bulk`], simplices
/// valued above `max_squared_radius` left out (non-positive: none).
///
/// # Safety
/// `(coords, len)` as for [`slice_of`].
#[no_mangle]
pub unsafe extern "C" fn tda_alpha_bulk(
    coords: *const f64,
    len: usize,
    max_squared_radius: f64,
) -> TdaBulkResult {
    // SAFETY: forwarded caller contract.
    let coords = unsafe { slice_of(coords, len) };
    bulk_result(alpha::alpha_bulk(coords, max_squared_radius))
}

/// The Delaunay–Čech complex of `len / dimension` points
/// (`delaunayCechComplex`; `cechPersistence` in dimension 1 to 3 with
/// `cech_checks` non-zero): [`alpha::delaunay_cech_bulk`].
///
/// # Safety
/// `(points, len)` as for [`slice_of`].
#[no_mangle]
pub unsafe extern "C" fn tda_delaunay_cech_bulk(
    points: *const f64,
    len: usize,
    dimension: i32,
    max_radius: f64,
    max_simplex_dimension: i32,
    cech_checks: u32,
) -> TdaBulkResult {
    // SAFETY: forwarded caller contract.
    let points = unsafe { slice_of(points, len) };
    bulk_result(alpha::delaunay_cech_bulk(
        points,
        dimension,
        max_radius,
        max_simplex_dimension,
        cech_checks != 0,
    ))
}

/// Number of simplices of a bulk complex.
///
/// # Safety
/// `bulk` must be a live complex returned by this library.
#[no_mangle]
pub unsafe extern "C" fn tda_bulk_len(bulk: *const TdaBulk) -> usize {
    // SAFETY: the caller passes a live complex.
    unsafe { (*bulk).bulk.len() }
}

/// The simplices of a bulk complex as flat arrays (see [`TdaBulkView`]),
/// computed on the first call.
///
/// # Safety
/// `bulk` must be a live complex returned by this library, not used by
/// another call meanwhile.
#[no_mangle]
pub unsafe extern "C" fn tda_bulk_view(bulk: *mut TdaBulk) -> TdaBulkView {
    // SAFETY: the caller passes a live, exclusively used complex.
    let b = unsafe { &mut *bulk };
    let flat = b.flat.get_or_insert_with(|| b.bulk.flat());
    TdaBulkView {
        len: flat.values.len(),
        offsets: flat.offsets.as_ptr(),
        vertices: flat.vertices.as_ptr(),
        values: flat.values.as_ptr(),
    }
}

/// The persistence diagram over Z/`field` of a bulk complex
/// ([`Bulk::persistence`]: homology with the twist, every check made),
/// flattened as `[dim, birth, death, ...]`; the reducer's refusals as for
/// every complex (`persistence_payload`). Free with `tda_result_free`.
///
/// # Safety
/// `bulk` must be a live complex returned by this library.
#[no_mangle]
pub unsafe extern "C" fn tda_bulk_persistence(bulk: *const TdaBulk, field: i32) -> TdaResult {
    // SAFETY: the caller passes a live complex.
    let b = unsafe { &(*bulk).bulk };
    persistence_payload(b.persistence(field))
}

/// A diagram flattened as `[dim, birth, death, ...]`, or the reducer's
/// refusal as every complex's persistence words it
/// (`tda_complex_persistence`): an invalid input as its text alone, a size
/// limit with its `input too large: ` prefix (what the C++ glue showed
/// through `tda_ranked_persistence` before 2026-10-15).
fn persistence_payload(r: Result<tda_core::persistence::Diagram, Error>) -> TdaResult {
    match r {
        Ok(dg) => {
            let mut out = Vec::with_capacity(3 * dg.len());
            for p in dg.pairs() {
                out.extend_from_slice(&[f64::from(p.dimension), p.birth, p.death]);
            }
            ok(out)
        }
        Err(e) => super::err_payload(e),
    }
}

/// Frees a bulk complex. Null is a no-op.
///
/// # Safety
/// `bulk` must be null or a complex returned by this library, not freed yet.
#[no_mangle]
pub unsafe extern "C" fn tda_bulk_free(bulk: *mut TdaBulk) {
    if !bulk.is_null() {
        // SAFETY: the pointer came from Box::into_raw in `bulk_result`.
        drop(unsafe { Box::from_raw(bulk) });
    }
}

// ---------------------------------------------------------------------------
// Probes for the native differential (test/native/test_rust_alpha_dcech.cpp):
// the whole filtration (every simplex, facet and value, before the cutoff),
// the order and the counters, for comparison with the C++ oracle. Not called
// by the module; dropped at link time.
// ---------------------------------------------------------------------------

/// The parts of a [`tda_core::alpha::Filtration`] and its order, read by the
/// differential; owned by the result, freed with [`tda_probe_bulk_free`].
#[repr(C)]
pub struct TdaProbeBulk {
    /// Top dimension, -1 for none.
    pub dimension: i32,
    /// Per dimension: vertex ids, values, facets and their lengths.
    pub simplices: [*const u32; 4],
    /// Entries of `simplices[d]`.
    pub simplices_len: [usize; 4],
    /// Values per dimension.
    pub values: [*const f64; 4],
    /// Entries of `values[d]`.
    pub values_len: [usize; 4],
    /// Facet indices per dimension.
    pub facets: [*const u32; 4],
    /// Entries of `facets[d]`.
    pub facets_len: [usize; 4],
    /// The order's bases, order and ranks.
    pub base: [u32; 5],
    /// Ids in the documented order.
    pub order: *const u32,
    /// Entries of `order`.
    pub order_len: usize,
    /// Rank per id.
    pub rank: *const u32,
    /// Entries of `rank`.
    pub rank_len: usize,
    /// Delaunay–Čech only: values raised by the monotonicity sweep.
    pub repairs: usize,
    /// Delaunay–Čech only: input points that are not vertices.
    pub merged_points: usize,
    /// On failure: the message (UTF-8, not NUL-terminated) and its length.
    pub error: *mut u8,
    /// Length of `error`.
    pub error_len: usize,
    /// One of the `STATUS_*` constants.
    pub status: Status,
    /// The owner of the arrays.
    owner: *mut ProbeOwner,
}

struct ProbeOwner {
    bulk: Bulk,
}

fn probe(r: Result<(Bulk, usize, usize), Error>) -> TdaProbeBulk {
    let mut out = TdaProbeBulk {
        dimension: -1,
        simplices: [core::ptr::null(); 4],
        simplices_len: [0; 4],
        values: [core::ptr::null(); 4],
        values_len: [0; 4],
        facets: [core::ptr::null(); 4],
        facets_len: [0; 4],
        base: [0; 5],
        order: core::ptr::null(),
        order_len: 0,
        rank: core::ptr::null(),
        rank_len: 0,
        repairs: 0,
        merged_points: 0,
        error: core::ptr::null_mut(),
        error_len: 0,
        status: STATUS_OK,
        owner: core::ptr::null_mut(),
    };
    match r {
        Ok((bulk, repairs, merged)) => {
            let owner = Box::into_raw(Box::new(ProbeOwner { bulk }));
            // SAFETY: just allocated; lives until tda_probe_bulk_free.
            let b = unsafe { &(*owner).bulk };
            let f = &b.filtration;
            out.dimension = f.dimension;
            for d in 0..4 {
                out.simplices[d] = f.simplices[d].as_ptr();
                out.simplices_len[d] = f.simplices[d].len();
                out.values[d] = f.values[d].as_ptr();
                out.values_len[d] = f.values[d].len();
                out.facets[d] = f.facets[d].as_ptr();
                out.facets_len[d] = f.facets[d].len();
            }
            out.base = b.order.base;
            out.order = b.order.order.as_ptr();
            out.order_len = b.order.order.len();
            out.rank = b.order.rank.as_ptr();
            out.rank_len = b.order.rank.len();
            out.repairs = repairs;
            out.merged_points = merged;
            out.owner = owner;
        }
        Err(e) => {
            let (m, status) = verbatim(e);
            let bytes = m.into_bytes().into_boxed_slice();
            out.error_len = bytes.len();
            out.error = Box::into_raw(bytes).cast::<u8>();
            out.status = status;
        }
    }
    out
}

/// Probe: [`tda_core::alpha::weighted::weighted_alpha_filtration`] and
/// [`tda_core::alpha::order::filtration_order`] (`max_value`, dimension cap
/// 3), the C++ `weighted_alpha_filtration_3d` and `filtration_order`.
///
/// # Safety
/// `(coords, len)` as for [`slice_of`].
#[no_mangle]
pub unsafe extern "C" fn tda_probe_alpha(
    coords: *const f64,
    len: usize,
    max_value: f64,
) -> TdaProbeBulk {
    // SAFETY: forwarded caller contract.
    let coords = unsafe { slice_of(coords, len) };
    probe((|| {
        let filtration = alpha::weighted::weighted_alpha_filtration(coords)?;
        let order = alpha::order::filtration_order(&filtration, max_value, 3)?;
        Ok((Bulk { filtration, order }, 0, 0))
    })())
}

/// Probe: [`tda_core::alpha::delaunay_cech::delaunay_cech_filtration`],
/// [`tda_core::alpha::delaunay_cech::validate_cutoff`] and the order, the
/// C++ `delaunay_cech_filtration` and `delaunay_cech_order`.
///
/// # Safety
/// `(points, len)` as for [`slice_of`].
#[no_mangle]
pub unsafe extern "C" fn tda_probe_delaunay_cech(
    points: *const f64,
    len: usize,
    dim: u32,
    max_radius: f64,
    max_simplex_dimension: i32,
) -> TdaProbeBulk {
    // SAFETY: forwarded caller contract.
    let points = unsafe { slice_of(points, len) };
    probe((|| {
        let dc = alpha::delaunay_cech::delaunay_cech_filtration(points, dim as usize)?;
        alpha::delaunay_cech::validate_cutoff(max_radius, max_simplex_dimension)?;
        let order = alpha::order::filtration_order(
            &dc.filtration,
            max_radius,
            max_simplex_dimension as usize,
        )?;
        Ok((
            Bulk {
                filtration: dc.filtration,
                order,
            },
            dc.repairs,
            dc.merged_points,
        ))
    })())
}

/// Frees a probe's arrays and message. Null is a no-op.
///
/// # Safety
/// `probe` must be null or a probe returned by this library, not freed yet.
#[no_mangle]
pub unsafe extern "C" fn tda_probe_bulk_free(probe: *mut TdaProbeBulk) {
    // SAFETY: the caller passes null or a live probe.
    let Some(p) = (unsafe { probe.as_mut() }) else {
        return;
    };
    if !p.owner.is_null() {
        // SAFETY: from Box::into_raw in `probe`.
        drop(unsafe { Box::from_raw(p.owner) });
        p.owner = core::ptr::null_mut();
    }
    if !p.error.is_null() {
        // SAFETY: from a leaked Box<[u8]> in `probe`.
        drop(unsafe { Box::from_raw(core::ptr::slice_from_raw_parts_mut(p.error, p.error_len)) });
        p.error = core::ptr::null_mut();
    }
}

/// Probe: the persistence of a bulk complex given as the C++ oracle's
/// arrays would be, recomputed in Rust from the points (alpha when `dim` is
/// 0: `[x, y, z, w]` coordinates and `max_value` as the squared cutoff;
/// Delaunay–Čech otherwise), for the end-to-end comparison: the same flat
/// pairs as `tda_bulk_persistence`.
///
/// # Safety
/// `(points, len)` as for [`slice_of`].
#[no_mangle]
pub unsafe extern "C" fn tda_probe_bulk_pairs(
    points: *const f64,
    len: usize,
    dim: u32,
    max_value: f64,
    max_simplex_dimension: i32,
    field: i32,
) -> TdaResult {
    // SAFETY: forwarded caller contract.
    let points = unsafe { slice_of(points, len) };
    let built = if dim == 0 {
        alpha::alpha_bulk(points, max_value)
    } else {
        alpha::delaunay_cech_bulk(points, dim as i32, max_value, max_simplex_dimension, false)
    };
    match built {
        Ok(b) => persistence_payload(b.persistence(field)),
        Err(e) => {
            let (m, status) = verbatim(e);
            failure(status, m)
        }
    }
}

/// Probe: the exact affine rank of `len / 4` rows `[x, y, z, w]`
/// ([`tda_core::alpha::frame::exact_affine_rank`]), for the differential's
/// check of the rank detection.
///
/// # Safety
/// `(coords, len)` as for [`slice_of`].
#[no_mangle]
pub unsafe extern "C" fn tda_probe_exact_rank(coords: *const f64, len: usize) -> u32 {
    // SAFETY: forwarded caller contract.
    let coords = unsafe { slice_of(coords, len) };
    alpha::frame::exact_affine_rank(coords)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn take(mut r: TdaResult) -> (Status, String) {
        let msg = if r.error.is_null() {
            String::new()
        } else {
            // SAFETY: error/error_len come from this library.
            String::from_utf8(unsafe { core::slice::from_raw_parts(r.error, r.error_len) }.to_vec())
                .unwrap()
        };
        let status = r.status;
        // SAFETY: r was returned by this library and is freed once.
        unsafe { super::super::tda_result_free(&mut r) };
        (status, msg)
    }

    #[test]
    fn reducer_refusals_are_worded_as_for_every_complex() {
        // A size limit keeps its prefix, as tda_complex_persistence words it
        // and as tda_ranked_persistence did for these complexes; an invalid
        // input is its text alone.
        let too_large = Error::TooLarge("the reduction needs more memory".into());
        assert_eq!(
            take(persistence_payload(Err(too_large.clone()))),
            take(super::super::err_payload(too_large)),
        );
        assert_eq!(
            take(persistence_payload(Err(Error::TooLarge("x".into())))),
            (STATUS_TOO_LARGE, "input too large: x".to_string())
        );
        assert_eq!(
            take(persistence_payload(Err(Error::InvalidInput(
                "coefficient field must be a prime, got 4".into()
            )))),
            (
                STATUS_INVALID_INPUT,
                "coefficient field must be a prime, got 4".to_string()
            )
        );
    }

    #[test]
    fn builder_refusals_keep_the_cpp_texts_without_a_prefix() {
        // The C++ builders threw std::length_error with their own text
        // (no prefix), and the triangulation's size limit had none either.
        let r = bulk_result(Err(Error::TooLarge(
            "weighted alpha complex: too many simplices to index in 32 bits".into(),
        )));
        assert_eq!(r.status, STATUS_TOO_LARGE);
        // SAFETY: from bulk_result.
        let m = unsafe { core::slice::from_raw_parts(r.error, r.error_len) };
        assert_eq!(
            m,
            b"weighted alpha complex: too many simplices to index in 32 bits"
        );
        // SAFETY: freed once.
        unsafe { super::super::tda_error_free(r.error, r.error_len) };
    }
}
