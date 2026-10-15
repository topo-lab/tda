//! C ABI of the planar coupled alpha complex ([`tda_core::coupled_alpha`]),
//! called by `coupledAlphaComplex2DFlat` in `src/persistent_cohomology.cpp`.

use tda_core::complex::{Complex, Monotonicity};
use tda_core::coupled_alpha::{coupled_alpha_complex_2d, CoupledAlphaError};

use crate::{complex_result, slice_of, TdaComplexResult, STATUS_FAILED, STATUS_INVALID_INPUT};

/// A failed [`TdaComplexResult`] carrying `text` verbatim (the C++ builder's
/// messages had no prefix, and `test/coupled_alpha.test.mjs` pins them).
fn refusal(status: crate::Status, text: String) -> TdaComplexResult {
    let bytes = text.into_bytes().into_boxed_slice();
    let error_len = bytes.len();
    TdaComplexResult {
        complex: core::ptr::null_mut(),
        error: Box::into_raw(bytes).cast::<u8>(),
        error_len,
        status,
    }
}

/// The coupled alpha complex of `coords_len / 2` planar points (`[x, y]`
/// each) with one colour per point (`colors`, each exactly 0 or 1), up to
/// squared radius `max_squared_radius` (inclusive) and dimension
/// `max_simplex_dimension` (0 to 3), in the documented order. See
/// [`tda_core::coupled_alpha::coupled_alpha_complex_2d`]. A malformed
/// argument has status [`STATUS_INVALID_INPUT`]; a birth beyond the double
/// range has [`STATUS_FAILED`].
///
/// # Safety
/// `(coords, coords_len)` and `(colors, colors_len)` as for [`slice_of`].
#[no_mangle]
pub unsafe extern "C" fn tda_complex_coupled_alpha_2d(
    coords: *const f64,
    coords_len: usize,
    colors: *const f64,
    colors_len: usize,
    max_squared_radius: f64,
    max_simplex_dimension: i32,
) -> TdaComplexResult {
    // SAFETY: forwarded caller contract.
    let (coords, colors) = unsafe { (slice_of(coords, coords_len), slice_of(colors, colors_len)) };
    match coupled_alpha_complex_2d(coords, colors, max_squared_radius, max_simplex_dimension) {
        // Values are raised to their facets', so `Keep` never keeps an
        // inversion; it only skips the check, as for the C++ builders.
        Ok(s) => complex_result(Complex::from_flat_with(
            &s.vertices,
            &s.offsets,
            &s.values,
            Monotonicity::Keep,
        )),
        Err(e @ CoupledAlphaError::InvalidArgument(_)) => {
            refusal(STATUS_INVALID_INPUT, e.to_string())
        }
        Err(e @ CoupledAlphaError::Overflow(_)) => refusal(STATUS_FAILED, e.to_string()),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{tda_complex_free, tda_complex_len, tda_error_free};

    fn call(
        coords: &[f64],
        colors: &[f64],
        cutoff: f64,
        dim: i32,
    ) -> Result<usize, (crate::Status, String)> {
        // SAFETY: slices are valid for the call; results are freed once.
        unsafe {
            let r = tda_complex_coupled_alpha_2d(
                coords.as_ptr(),
                coords.len(),
                colors.as_ptr(),
                colors.len(),
                cutoff,
                dim,
            );
            if r.complex.is_null() {
                let text =
                    String::from_utf8(core::slice::from_raw_parts(r.error, r.error_len).to_vec())
                        .unwrap();
                tda_error_free(r.error, r.error_len);
                Err((r.status, text))
            } else {
                let len = tda_complex_len(r.complex);
                tda_complex_free(r.complex);
                Ok(len)
            }
        }
    }

    #[test]
    fn builds_and_refuses_with_the_builder_messages() {
        let ring = [1.0, 0.0, 0.0, 1.0, -1.0, 0.0, 0.0, -1.0, 0.0, 0.0];
        assert_eq!(
            call(&ring, &[0.0, 0.0, 0.0, 0.0, 1.0], f64::INFINITY, 2),
            Ok(25)
        );
        assert_eq!(call(&[], &[], f64::INFINITY, 3), Ok(0));
        assert_eq!(
            call(&[0.0, 0.0, 1.0, 0.0], &[0.0, 0.5], f64::INFINITY, 3),
            Err((
                STATUS_INVALID_INPUT,
                "coupled_alpha_complex_2d: colors must be 0 or 1, got 0.500000 at point 1".into()
            ))
        );
        assert_eq!(
            call(&[0.0, 0.0, 1.0, 0.0], &[0.0, 1.0], f64::INFINITY, 4),
            Err((
                STATUS_INVALID_INPUT,
                "coupled_alpha_complex_2d: skeleton dimension must be 0..3".into()
            ))
        );
        assert_eq!(
            call(&[-1e300, 0.0, 1e300, 0.0], &[0.0, 0.0], f64::INFINITY, 1),
            Err((
                STATUS_FAILED,
                "coupled_alpha_complex_2d: squared birth exceeds double range".into()
            ))
        );
        // Below the cutoff the overflowing edge is never reached.
        assert_eq!(call(&[-1e300, 0.0, 1e300, 0.0], &[0.0, 0.0], 1.0, 1), Ok(2));
    }
}
