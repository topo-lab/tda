//! C ABI over [`tda_core::wing`]: the wing complex and the wings for
//! drawing, called by `buildWing` and `computeWingGeometry` of
//! `src/persistent_cohomology.cpp`. The engine's refusals keep their exact
//! text, without the "invalid input: " prefix (the API's `RangeError`
//! messages are those of the C++ engine it replaced); a complex past the
//! core's limits keeps the core's message, as when the C++ handed it the
//! edges.

use crate::{
    complex_result, failure, ok, slice_of, TdaComplexResult, TdaResult, STATUS_INVALID_INPUT,
};
use tda_core::wing;
use tda_core::Error;

/// The wing complex of `len / 2` planar points ([`wing::complex`]):
/// `normals_or_k` is `[k]` or the `len` supplied normals.
///
/// # Safety
/// `(points, len)` and `(normals_or_k, normals_len)` as for [`slice_of`].
#[no_mangle]
pub unsafe extern "C" fn tda_wing_complex(
    points: *const f64,
    len: usize,
    q: f64,
    theta: f64,
    normals_or_k: *const f64,
    normals_len: usize,
    max_simplex_dim: i32,
    max_eps: f64,
) -> TdaComplexResult {
    // SAFETY: forwarded caller contract.
    let (points, normals) = unsafe { (slice_of(points, len), slice_of(normals_or_k, normals_len)) };
    match wing::complex(points, q, theta, normals, max_simplex_dim, max_eps) {
        Err(Error::InvalidInput(m)) => {
            let bytes = m.into_bytes().into_boxed_slice();
            let error_len = bytes.len();
            TdaComplexResult {
                complex: core::ptr::null_mut(),
                error: Box::into_raw(bytes).cast::<u8>(),
                error_len,
                status: STATUS_INVALID_INPUT,
            }
        }
        r => complex_result(r),
    }
}

/// The wings for drawing ([`wing::geometry`]): 19 doubles a point.
///
/// # Safety
/// As [`tda_wing_complex`].
#[no_mangle]
pub unsafe extern "C" fn tda_wing_geometry(
    points: *const f64,
    len: usize,
    q: f64,
    theta: f64,
    normals_or_k: *const f64,
    normals_len: usize,
) -> TdaResult {
    // SAFETY: forwarded caller contract.
    let (points, normals) = unsafe { (slice_of(points, len), slice_of(normals_or_k, normals_len)) };
    match wing::geometry(points, q, theta, normals) {
        Ok(v) => ok(v),
        Err(Error::InvalidInput(m)) => failure(STATUS_INVALID_INPUT, m),
        Err(e) => crate::err(e),
    }
}

// ---------------------------------------------------------------------------
// Probes for the native differential (benchmarks/rust_wing). Not called by
// the module.
// ---------------------------------------------------------------------------

/// `libm::sin`, the sine the wing builder takes.
#[no_mangle]
pub extern "C" fn tda_probe_libm_sin(x: f64) -> f64 {
    libm_sin(x)
}

/// `libm::cos`, the cosine the wing builder takes.
#[no_mangle]
pub extern "C" fn tda_probe_libm_cos(x: f64) -> f64 {
    libm_cos(x)
}

fn libm_sin(x: f64) -> f64 {
    tda_core::wing::libm_sin(x)
}

fn libm_cos(x: f64) -> f64 {
    tda_core::wing::libm_cos(x)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{tda_complex_free, tda_result_free};

    fn error_of(r: &TdaResult) -> String {
        // SAFETY: a failed result carries `error_len` bytes at `error`.
        let bytes = unsafe { core::slice::from_raw_parts(r.error, r.error_len) };
        String::from_utf8(bytes.to_vec()).unwrap()
    }

    #[test]
    fn refusals_carry_the_engine_text_without_a_prefix() {
        let pts = [0.0, 0.0, 1.0, 0.0];
        let zero = [0.0, 0.0, 1.0, 0.0];
        // SAFETY: valid slices.
        let mut r = unsafe { tda_wing_geometry(pts.as_ptr(), 4, 0.5, 1.0, zero.as_ptr(), 4) };
        assert_eq!(r.status, STATUS_INVALID_INPUT);
        assert_eq!(
            error_of(&r),
            "resolve_wing_normals: normal must be a finite nonzero vector"
        );
        // SAFETY: owned result.
        unsafe { tda_result_free(&mut r) };
        // SAFETY: valid slices.
        let c = unsafe {
            tda_wing_complex(
                pts.as_ptr(),
                4,
                0.5,
                1.0,
                zero.as_ptr(),
                4,
                2,
                f64::INFINITY,
            )
        };
        assert!(c.complex.is_null());
        assert_eq!(c.status, STATUS_INVALID_INPUT);
        // SAFETY: a failed complex result carries its message.
        let text = unsafe { core::slice::from_raw_parts(c.error, c.error_len) };
        assert_eq!(
            text,
            b"resolve_wing_normals: normal must be a finite nonzero vector"
        );
        // SAFETY: the error bytes came from Box::into_raw of a boxed slice.
        drop(unsafe { Box::from_raw(core::ptr::slice_from_raw_parts_mut(c.error, c.error_len)) });
        let k = [2.0];
        // SAFETY: valid slices.
        let ok =
            unsafe { tda_wing_complex(pts.as_ptr(), 4, 0.5, 1.0, k.as_ptr(), 1, 2, f64::INFINITY) };
        assert_eq!(ok.status, 0);
        // SAFETY: owned complex.
        unsafe { tda_complex_free(ok.complex) };
    }
}
