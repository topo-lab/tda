//! C ABI over [`tda_core::boxes`]: the box filtration, called by the embind
//! entry points of `src/persistent_cohomology.cpp`.
//!
//! An error carries the C++ builder's message without a prefix (the flag
//! builder's own limit keeps the core's `input too large: `, as it did when
//! the C++ called it); its status says which exception the C++ side throws:
//! [`STATUS_INVALID_INPUT`] (`std::invalid_argument`, a `RangeError` in
//! JavaScript) or [`STATUS_TOO_LARGE`] (`std::length_error`, an `Error`).

use tda_core::boxes::{self, Error};

use super::{failure, ok, slice_of, TdaComplex, TdaResult, STATUS_INVALID_INPUT, STATUS_TOO_LARGE};

/// A builder's complex with its extra numbers: `complex` is null exactly
/// when `extra` carries an error. Free the complex with
/// [`super::tda_complex_free`] and `extra` with [`super::tda_result_free`].
#[repr(C)]
pub struct TdaBuilt {
    /// The complex, or null on failure.
    pub complex: *mut TdaComplex,
    /// The extra numbers on success, the error on failure.
    pub extra: TdaResult,
}

/// The box filtration of `len / dimension` points
/// ([`boxes::box_filtration`]). `extra`: `dimension`, `num_boxes`,
/// `num_steps`, `step_size`, `alpha`, `max_birth_step`, `num_edges`,
/// `num_expansions`, `num_descent_steps`, `num_iteration_cap_hits`, then,
/// with `keep_extents` non-zero, the box extents.
///
/// # Safety
/// `(points, len)` as for [`slice_of`].
#[no_mangle]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn tda_box_filtration(
    points: *const f64,
    len: usize,
    dimension: i32,
    step_size: f64,
    alpha: f64,
    max_steps: i32,
    max_simplex_dim: i32,
    keep_extents: u32,
) -> TdaBuilt {
    // SAFETY: forwarded caller contract.
    let points = unsafe { slice_of(points, len) };
    match boxes::box_filtration(
        points,
        dimension,
        step_size,
        alpha,
        max_steps,
        max_simplex_dim,
        keep_extents != 0,
    ) {
        Ok(b) => {
            let mut extra = Vec::with_capacity(10 + b.box_extents.len());
            extra.extend_from_slice(&[
                f64::from(b.dimension),
                f64::from(b.num_boxes),
                f64::from(b.num_steps),
                b.step_size,
                b.alpha,
                f64::from(b.max_birth_step),
                b.num_edges as f64,
                b.num_expansions as f64,
                b.num_descent_steps as f64,
                b.num_iteration_cap_hits as f64,
            ]);
            extra.extend_from_slice(&b.box_extents);
            TdaBuilt {
                complex: Box::into_raw(Box::new(TdaComplex(b.complex))),
                extra: ok(extra),
            }
        }
        Err(e) => {
            let status = match e {
                Error::Invalid(_) => STATUS_INVALID_INPUT,
                Error::TooLarge(_) => STATUS_TOO_LARGE,
            };
            TdaBuilt {
                complex: core::ptr::null_mut(),
                extra: failure(status, e.message().to_owned()),
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{tda_complex_free, tda_result_free};

    fn message(r: &TdaResult) -> String {
        // SAFETY: a failed result holds `error_len` bytes of UTF-8 at `error`.
        let bytes = unsafe { core::slice::from_raw_parts(r.error, r.error_len) };
        String::from_utf8(bytes.to_vec()).unwrap()
    }

    #[test]
    fn refusals_keep_the_cpp_text_and_kind() {
        let pts = [0.0, 0.0, 1.0, 0.0];
        // SAFETY: `pts` is a live array of 4 doubles.
        let mut r = unsafe { tda_box_filtration(pts.as_ptr(), 4, 2, 1e-10, 0.5, 0, 1, 0) };
        assert!(r.complex.is_null());
        assert_eq!(r.extra.status, STATUS_INVALID_INPUT);
        assert_eq!(
            message(&r.extra),
            "box_filtration: step size too small for this point cloud"
        );
        // SAFETY: freed once.
        unsafe { tda_result_free(&mut r.extra) };
        // SAFETY: as above.
        let mut r = unsafe { tda_box_filtration(pts.as_ptr(), 4, 2, 2.5e-8, 0.5, 0, 1, 0) };
        assert_eq!(r.extra.status, STATUS_TOO_LARGE);
        assert_eq!(
            message(&r.extra),
            "box_filtration: the boxes of 2 points at 40000002 steps exceed 2^28 - 1 doubles; \
             raise the step size or cap the steps"
        );
        // SAFETY: freed once.
        unsafe { tda_result_free(&mut r.extra) };
    }

    #[test]
    fn a_build_returns_the_complex_and_the_numbers() {
        let pts = [0.0, 0.0, 1.0, 0.0, 0.0, 1.0];
        // SAFETY: `pts` is a live array of 6 doubles.
        let mut r = unsafe { tda_box_filtration(pts.as_ptr(), 6, 2, 0.5, 1.0, 0, 2, 1) };
        assert!(!r.complex.is_null());
        assert_eq!(r.extra.status, 0);
        // SAFETY: a successful result holds `len` doubles at `data`.
        let extra = unsafe { core::slice::from_raw_parts(r.extra.data, r.extra.len) };
        // dimension 2, 3 boxes, m = floor(1 / 0.5) + 1 = 3 steps.
        assert_eq!(&extra[..3], &[2.0, 3.0, 3.0]);
        assert_eq!(extra.len(), 10 + 4 * 3 * 4);
        // SAFETY: each freed once.
        unsafe {
            tda_complex_free(r.complex);
            tda_result_free(&mut r.extra);
        }
    }
}
