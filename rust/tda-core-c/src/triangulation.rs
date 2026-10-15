//! C ABI of [`tda_core::triangulation`], called by
//! `src/geom/regular_triangulation.hpp` (the weighted alpha, Delaunay–Čech
//! and k-fold cover builders, still C++).
//!
//! A call returns a [`TdaCells`] owning one Rust allocation: the cells on
//! success, the error message on failure. The caller copies what it needs
//! and hands it back to [`tda_cells_free`] exactly once. Error messages are
//! the engine's text without a prefix (the C++ wrapper's own messages, which
//! the builders' callers see).

use crate::{Status, STATUS_INVALID_INPUT, STATUS_OK, STATUS_TOO_LARGE};
use tda_core::triangulation::{
    regular_triangulation_2d, regular_triangulation_3d, Options2, Options3,
};
use tda_core::Error;

/// Flag: refuse negative weights.
pub const TDA_RT_NON_NEGATIVE_WEIGHTS: u32 = 1;
/// Flag: Morton order, the Morton rank as perturbation priority.
pub const TDA_RT_DETERMINISTIC_ORDER: u32 = 2;

/// Output of a triangulation call. On success `cells` holds `len` vertex ids
/// (4 per tetrahedron), possibly null when there are none; on failure
/// `error` holds the message (UTF-8, not NUL-terminated). Free with
/// [`tda_cells_free`].
#[repr(C)]
pub struct TdaCells {
    /// Vertex ids, cell after cell.
    pub cells: *mut u32,
    /// Number of `u32` in `cells`.
    pub len: usize,
    /// Capacity of the allocation behind `cells` (for freeing).
    pub cap: usize,
    /// On failure: the message.
    pub error: *mut u8,
    /// Length of `error` in bytes (also its capacity).
    pub error_len: usize,
    /// `STATUS_OK`, `STATUS_INVALID_INPUT` or `STATUS_TOO_LARGE`.
    pub status: Status,
}

fn cells_ok(cells: Vec<u32>) -> TdaCells {
    let mut cells = core::mem::ManuallyDrop::new(cells);
    TdaCells {
        cells: cells.as_mut_ptr(),
        len: cells.len(),
        cap: cells.capacity(),
        error: core::ptr::null_mut(),
        error_len: 0,
        status: STATUS_OK,
    }
}

fn cells_err(e: Error) -> TdaCells {
    let (status, text) = match e {
        Error::InvalidInput(m) => (STATUS_INVALID_INPUT, m),
        Error::TooLarge(m) => (STATUS_TOO_LARGE, m),
    };
    let text = text.into_bytes().into_boxed_slice();
    let error_len = text.len();
    TdaCells {
        cells: core::ptr::null_mut(),
        len: 0,
        cap: 0,
        error: Box::into_raw(text).cast::<u8>(),
        error_len,
        status,
    }
}

/// The 3D regular triangulation of `len / 4` sites `[x, y, z, w]` (see
/// [`regular_triangulation_3d`]); `flags` is a combination of the
/// `TDA_RT_*` constants. On success writes 1 per hidden site to
/// `hidden_out` (`len / 4` bytes).
///
/// # Safety
/// `(coords, len)` as for [`crate::slice_of`]; `hidden_out` must point to
/// `len / 4` writable bytes (it may be null when `len < 4`).
#[no_mangle]
pub unsafe extern "C" fn tda_regular_triangulation_3d(
    coords: *const f64,
    len: usize,
    flags: u32,
    hidden_out: *mut u8,
) -> TdaCells {
    // SAFETY: the caller guarantees `len` readable f64 at `coords`.
    let coords = unsafe { crate::slice_of(coords, len) };
    let opts = Options3 {
        require_non_negative_weights: flags & TDA_RT_NON_NEGATIVE_WEIGHTS != 0,
        deterministic_order: flags & TDA_RT_DETERMINISTIC_ORDER != 0,
    };
    match regular_triangulation_3d(coords, opts) {
        Ok(t) => {
            if !t.hidden.is_empty() {
                // SAFETY: the caller guarantees len / 4 writable bytes, and
                // the triangulation has one flag per site.
                let out = unsafe { core::slice::from_raw_parts_mut(hidden_out, t.hidden.len()) };
                for (o, &h) in out.iter_mut().zip(&t.hidden) {
                    *o = u8::from(h);
                }
            }
            cells_ok(t.tets.into_iter().flatten().collect())
        }
        Err(e) => cells_err(e),
    }
}

/// The 2D regular triangulation of `len / 3` sites `[u, v, w]` (see
/// [`regular_triangulation_2d`]); `flags` may hold
/// [`TDA_RT_DETERMINISTIC_ORDER`] (weights must be non-negative whatever the
/// flags). On success writes 1 per hidden site to `hidden_out` (`len / 3`
/// bytes); `cells` holds 3 ids per triangle.
///
/// # Safety
/// `(coords, len)` as for [`crate::slice_of`]; `hidden_out` must point to
/// `len / 3` writable bytes (it may be null when `len < 3`).
#[no_mangle]
pub unsafe extern "C" fn tda_regular_triangulation_2d(
    coords: *const f64,
    len: usize,
    flags: u32,
    hidden_out: *mut u8,
) -> TdaCells {
    // SAFETY: the caller guarantees `len` readable f64 at `coords`.
    let coords = unsafe { crate::slice_of(coords, len) };
    let opts = Options2 {
        deterministic_order: flags & TDA_RT_DETERMINISTIC_ORDER != 0,
    };
    match regular_triangulation_2d(coords, opts) {
        Ok(t) => {
            if !t.hidden.is_empty() {
                // SAFETY: the caller guarantees len / 3 writable bytes, and
                // the triangulation has one flag per site.
                let out = unsafe { core::slice::from_raw_parts_mut(hidden_out, t.hidden.len()) };
                for (o, &h) in out.iter_mut().zip(&t.hidden) {
                    *o = u8::from(h);
                }
            }
            cells_ok(t.tris.into_iter().flatten().collect())
        }
        Err(e) => cells_err(e),
    }
}

/// Frees what a triangulation call returned and nulls the pointers.
/// Idempotent on the same struct; null `result` is a no-op.
///
/// # Safety
/// `result` must be null or point to a `TdaCells` returned by this library
/// and not modified since (other than by this function).
#[no_mangle]
pub unsafe extern "C" fn tda_cells_free(result: *mut TdaCells) {
    // SAFETY: the caller passes null or a valid, exclusively owned TdaCells.
    let Some(r) = (unsafe { result.as_mut() }) else {
        return;
    };
    if !r.cells.is_null() {
        // SAFETY: cells/len/cap came from a Vec<u32> leaked by `cells_ok`.
        drop(unsafe { Vec::from_raw_parts(r.cells, r.len, r.cap) });
    }
    if !r.error.is_null() {
        // SAFETY: error/error_len came from a Box<[u8]> leaked by `cells_err`.
        drop(unsafe { Box::from_raw(core::ptr::slice_from_raw_parts_mut(r.error, r.error_len)) });
    }
    r.cells = core::ptr::null_mut();
    r.len = 0;
    r.cap = 0;
    r.error = core::ptr::null_mut();
    r.error_len = 0;
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn triangulates_and_reports_errors() {
        let coords = [
            0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.25,
            0.25, 0.25, 1.0,
        ];
        let mut hidden = [9u8; 5];
        let mut r = unsafe {
            tda_regular_triangulation_3d(
                coords.as_ptr(),
                coords.len(),
                TDA_RT_NON_NEGATIVE_WEIGHTS,
                hidden.as_mut_ptr(),
            )
        };
        assert_eq!(r.status, STATUS_OK);
        assert_eq!(r.len % 4, 0);
        assert!(r.len >= 4);
        assert_eq!(hidden, [0, 0, 0, 0, 0]);
        unsafe { tda_cells_free(&mut r) };
        unsafe { tda_cells_free(&mut r) };
        assert!(r.cells.is_null());

        let mut neg = coords;
        neg[3] = -1.0;
        let mut r = unsafe {
            tda_regular_triangulation_3d(
                neg.as_ptr(),
                neg.len(),
                TDA_RT_NON_NEGATIVE_WEIGHTS,
                hidden.as_mut_ptr(),
            )
        };
        assert_eq!(r.status, STATUS_INVALID_INPUT);
        let text = unsafe { core::slice::from_raw_parts(r.error, r.error_len) };
        assert_eq!(
            text,
            b"regular_triangulation_3d: weights must be non-negative"
        );
        unsafe { tda_cells_free(&mut r) };
        let mut r =
            unsafe { tda_regular_triangulation_3d(core::ptr::null(), 0, 0, core::ptr::null_mut()) };
        assert_eq!((r.status, r.len), (STATUS_OK, 0));
        unsafe { tda_cells_free(&mut r) };
        let square = [
            0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 0.0, 0.5, 0.5, 1.0,
        ];
        let mut r = unsafe {
            tda_regular_triangulation_2d(
                square.as_ptr(),
                square.len(),
                TDA_RT_DETERMINISTIC_ORDER,
                hidden.as_mut_ptr(),
            )
        };
        assert_eq!(r.status, STATUS_OK);
        assert_eq!(r.len, 12, "four triangles around the heavy centre");
        assert_eq!(hidden, [0, 0, 0, 0, 0]);
        unsafe { tda_cells_free(&mut r) };
    }
}
