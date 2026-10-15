//! C ABI over [`tda_core::ellipsoid`]: the fitted ellipsoids, the
//! Rips-type ellipsoid complex and the ellipsoidal Čech complex, called by
//! the embind entry points of `src/persistent_cohomology.cpp`.
//!
//! An error carries the C++ engine's message without a prefix (a limit of
//! the core's flag builder keeps the core's `input too large: `, as it did
//! when the C++ called it); its status says which exception the C++ side
//! throws: [`STATUS_INVALID_INPUT`] (`std::invalid_argument`, a `RangeError`
//! in JavaScript), [`STATUS_FAILED`] (`std::runtime_error`) or
//! [`STATUS_TOO_LARGE`] (`std::length_error`), both an `Error`.

use tda_core::complex::Complex;
use tda_core::ellipsoid::{self, Error};

use super::{
    failure, ok, slice_of, Status, TdaComplex, TdaComplexResult, TdaResult, STATUS_FAILED,
    STATUS_INVALID_INPUT, STATUS_OK, STATUS_TOO_LARGE,
};

fn status(e: &Error) -> Status {
    match e {
        Error::Invalid(_) => STATUS_INVALID_INPUT,
        Error::Failed(_) => STATUS_FAILED,
        Error::TooLarge(_) => STATUS_TOO_LARGE,
    }
}

/// A complex or the error, as [`TdaComplexResult`]; the message verbatim.
pub(crate) fn complex_or_error(r: Result<Complex, Error>) -> TdaComplexResult {
    match r {
        Ok(c) => TdaComplexResult {
            complex: Box::into_raw(Box::new(TdaComplex(c))),
            error: core::ptr::null_mut(),
            error_len: 0,
            status: STATUS_OK,
        },
        Err(e) => {
            let status = status(&e);
            let bytes = e.message().as_bytes().to_vec().into_boxed_slice();
            let error_len = bytes.len();
            TdaComplexResult {
                complex: core::ptr::null_mut(),
                error: Box::into_raw(bytes).cast::<u8>(),
                error_len,
                status,
            }
        }
    }
}

/// The Rips-type ellipsoid complex of `len / dimension` points
/// ([`ellipsoid::rips_complex`]): `axes_ratio <= 0` is `'pca'`,
/// `max_filtration <= 0` no cutoff.
///
/// # Safety
/// `(points, len)` as for [`slice_of`].
#[no_mangle]
pub unsafe extern "C" fn tda_ellipsoid_rips_complex(
    points: *const f64,
    len: usize,
    dimension: i32,
    neighborhood_size: i32,
    axes_ratio: f64,
    max_simplex_dim: i32,
    max_filtration: f64,
) -> TdaComplexResult {
    // SAFETY: forwarded caller contract.
    let points = unsafe { slice_of(points, len) };
    complex_or_error(ellipsoid::rips_complex(
        points,
        dimension,
        neighborhood_size,
        axes_ratio,
        max_simplex_dim,
        max_filtration,
    ))
}

/// The ellipsoidal Čech complex of `len / dimension` points
/// ([`ellipsoid::cech::complex`]): values are the radius, `axes_ratio <= 0`
/// is `'pca'`, `max_radius <= 0` no cutoff.
///
/// # Safety
/// `(points, len)` as for [`slice_of`].
#[no_mangle]
pub unsafe extern "C" fn tda_ellipsoid_cech_complex(
    points: *const f64,
    len: usize,
    dimension: i32,
    neighborhood_size: i32,
    axes_ratio: f64,
    max_simplex_dim: i32,
    max_radius: f64,
) -> TdaComplexResult {
    // SAFETY: forwarded caller contract.
    let points = unsafe { slice_of(points, len) };
    complex_or_error(ellipsoid::cech::complex(
        points,
        dimension,
        neighborhood_size,
        axes_ratio,
        max_simplex_dim,
        max_radius,
    ))
}

/// The fitted ellipsoids ([`ellipsoid::geometry`]): per point the centre,
/// the frame row-major and the semi-axis profile.
///
/// # Safety
/// `(points, len)` as for [`slice_of`].
#[no_mangle]
pub unsafe extern "C" fn tda_ellipsoid_geometry(
    points: *const f64,
    len: usize,
    dimension: i32,
    neighborhood_size: i32,
    axes_ratio: f64,
) -> TdaResult {
    // SAFETY: forwarded caller contract.
    let points = unsafe { slice_of(points, len) };
    match ellipsoid::geometry(points, dimension, neighborhood_size, axes_ratio) {
        Ok(v) => ok(v),
        Err(e) => failure(status(&e), e.message().to_owned()),
    }
}

/// `hypot` as the ported builders take it (the `libm` crate's): a probe
/// for the native differential (`benchmarks/rust_ellipsoid`), which runs the
/// C++ oracle with it so that both sides use musl's arithmetic. Not called
/// by the module.
#[no_mangle]
pub extern "C" fn tda_probe_libm_hypot(x: f64, y: f64) -> f64 {
    ellipsoid::libm_hypot(x, y)
}

/// One fitted ellipsoid completed from its centre, frame and profile
/// ([`ellipsoid::finalize_ellipsoid`]) and the pair birth of two of them
/// ([`ellipsoid::pair_birth`]): a probe for the native differential, which
/// compares every field with the C++'s. `out` receives, for each of the two,
/// `shape`, `inverse_shape` and `shape_cholesky` (`3 dim^2` doubles each),
/// then `radius`, `radius_lower`, `radius_upper`, `mu`, `iterations`,
/// `converged`. Returns [`STATUS_OK`], or [`STATUS_FAILED`] when a shape is
/// not positive definite (`out` then holds nothing). Not called by the
/// module.
///
/// # Safety
/// `ca`, `cb`, `la`, `lb` hold `dim` doubles, `fa`, `fb` `dim^2`, `out`
/// room for `6 dim^2 + 6`. A `dim` other than 2 or 3 is refused
/// ([`STATUS_INVALID_INPUT`]) before anything is read.
#[no_mangle]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn tda_probe_ellipsoid_pair(
    dim: u32,
    ca: *const f64,
    fa: *const f64,
    la: *const f64,
    cb: *const f64,
    fb: *const f64,
    lb: *const f64,
    tolerance: f64,
    max_iterations: i32,
    out: *mut f64,
) -> Status {
    if dim != 2 && dim != 3 {
        return STATUS_INVALID_INPUT;
    }
    let d = dim as usize;
    let make = |c: *const f64, f: *const f64, l: *const f64| {
        // SAFETY: caller contract (dim, dim^2 and dim doubles).
        let (c, f, l) = unsafe { (slice_of(c, d), slice_of(f, d * d), slice_of(l, d)) };
        let mut e = ellipsoid::Ellipsoid {
            dim: d,
            center: c.to_vec(),
            frame: f.to_vec(),
            semi_axes: l.to_vec(),
            ..ellipsoid::Ellipsoid::default()
        };
        ellipsoid::finalize_ellipsoid(&mut e).map(|()| e)
    };
    let (Ok(a), Ok(b)) = (make(ca, fa, la), make(cb, fb, lb)) else {
        return STATUS_FAILED;
    };
    let p = ellipsoid::pair_birth(&a, &b, tolerance, max_iterations);
    // SAFETY: caller contract (room for 6 dim^2 + 6 doubles).
    let out = unsafe { core::slice::from_raw_parts_mut(out, 6 * d * d + 6) };
    let mut at = 0;
    for e in [&a, &b] {
        for m in [&e.shape, &e.inverse_shape, &e.shape_cholesky] {
            out[at..at + d * d].copy_from_slice(m);
            at += d * d;
        }
    }
    out[at..].copy_from_slice(&[
        p.radius,
        p.radius_lower,
        p.radius_upper,
        p.mu,
        f64::from(p.iterations),
        if p.converged { 1.0 } else { 0.0 },
    ]);
    STATUS_OK
}

/// The minimal intersection radius of a family of `count` ellipsoids given
/// by centres, frames and semi-axis profiles (completed by
/// [`ellipsoid::finalize_ellipsoid`]), with its certificate
/// ([`ellipsoid::cech::mir`]): a probe for the native differential
/// (`benchmarks/rust_ellipsoid_cech`), which compares every field with the
/// C++'s. `out` receives `radius`, `radius_lower`, `radius_upper`, the
/// witness (3), the weights (16), `family_size`, `iterations`, `converged`.
/// Returns [`STATUS_OK`], [`STATUS_FAILED`] when a shape is not positive
/// definite, or [`STATUS_INVALID_INPUT`] when the solver refuses the family.
/// Not called by the module.
///
/// # Safety
/// `centers` and `profiles` hold `count * dim` doubles, `frames`
/// `count * dim^2`, `out` room for 25; `dim` is 2 or 3.
#[no_mangle]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn tda_probe_ellipsoid_mir(
    dim: u32,
    count: u32,
    centers: *const f64,
    frames: *const f64,
    profiles: *const f64,
    tolerance: f64,
    max_iterations: i32,
    out: *mut f64,
) -> Status {
    let (d, n) = (dim as usize, count as usize);
    // SAFETY: caller contract.
    let (c, f, l) = unsafe {
        (
            slice_of(centers, n * d),
            slice_of(frames, n * d * d),
            slice_of(profiles, n * d),
        )
    };
    let mut family = Vec::with_capacity(n);
    for i in 0..n {
        let mut e = ellipsoid::Ellipsoid {
            dim: d,
            center: c[i * d..(i + 1) * d].to_vec(),
            frame: f[i * d * d..(i + 1) * d * d].to_vec(),
            semi_axes: l[i * d..(i + 1) * d].to_vec(),
            ..ellipsoid::Ellipsoid::default()
        };
        if ellipsoid::finalize_ellipsoid(&mut e).is_err() {
            return STATUS_FAILED;
        }
        family.push(e);
    }
    let members: Vec<&ellipsoid::Ellipsoid> = family.iter().collect();
    let Ok(m) = ellipsoid::cech::mir(&members, tolerance, max_iterations) else {
        return STATUS_INVALID_INPUT;
    };
    // SAFETY: caller contract (room for 25 doubles).
    let out = unsafe { core::slice::from_raw_parts_mut(out, 25) };
    out[..3].copy_from_slice(&[m.radius, m.radius_lower, m.radius_upper]);
    out[3..6].copy_from_slice(&m.witness);
    out[6..22].copy_from_slice(&m.weights);
    out[22..].copy_from_slice(&[
        m.family_size as f64,
        f64::from(m.iterations),
        if m.converged { 1.0 } else { 0.0 },
    ]);
    STATUS_OK
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{tda_complex_free, tda_error_free, tda_result_free};

    #[test]
    fn the_cholesky_refusal_is_a_runtime_error_with_the_cpp_text() {
        // Ratio 1e8 on a 3D cloud of 15 points: the fitted shape fails
        // Cholesky (recorded as axes_1e8_9 in the API oracle).
        let mut pts = Vec::new();
        let mut a: u32 = 509;
        for _ in 0..45 {
            // mulberry32, as the oracle's generator.
            a = a.wrapping_add(0x6d2b_79f5);
            let mut t = a;
            t = (t ^ (t >> 15)).wrapping_mul(t | 1);
            t ^= t.wrapping_add((t ^ (t >> 7)).wrapping_mul(t | 61));
            pts.push(2.0 * f64::from(t ^ (t >> 14)) / 4_294_967_296.0 - 1.0);
        }
        // SAFETY: `pts` is a live array of 45 doubles.
        let r = unsafe { tda_ellipsoid_rips_complex(pts.as_ptr(), 45, 3, 12, 1e8, 1, 0.0) };
        assert!(r.complex.is_null());
        assert_eq!(r.status, STATUS_FAILED);
        // SAFETY: a failed result holds `error_len` bytes of UTF-8.
        let message = unsafe { core::slice::from_raw_parts(r.error, r.error_len) };
        assert_eq!(
            core::str::from_utf8(message).unwrap(),
            "ellipsoid_complex: fitted shape matrix is not positive definite; raise min_semi_axis"
        );
        // The geometry entry point refuses the same way.
        // SAFETY: as above.
        let mut g = unsafe { tda_ellipsoid_geometry(pts.as_ptr(), 45, 3, 12, 1e8) };
        assert_eq!(g.status, STATUS_FAILED);
        // SAFETY: freed once.
        unsafe { tda_result_free(&mut g) };
        // SAFETY: freed once.
        unsafe { tda_error_free(r.error, r.error_len) };
    }

    #[test]
    fn the_pair_probe_refuses_a_dimension_it_cannot_hold() {
        // Review 17, E3: dim 4 indexed past the 3 x 3 buffers (a panic
        // across extern "C"); the probe refuses it.
        let v = [0.0; 16];
        let mut out = [0.0; 6 * 16 + 6];
        for dim in [0, 1, 4] {
            // SAFETY: every buffer is larger than any length the probe reads.
            let s = unsafe {
                tda_probe_ellipsoid_pair(
                    dim,
                    v.as_ptr(),
                    v.as_ptr(),
                    v.as_ptr(),
                    v.as_ptr(),
                    v.as_ptr(),
                    v.as_ptr(),
                    1e-6,
                    64,
                    out.as_mut_ptr(),
                )
            };
            assert_eq!(s, STATUS_INVALID_INPUT, "dim {dim}");
        }
    }

    #[test]
    fn a_build_returns_the_complex() {
        let pts = [0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        // SAFETY: `pts` is a live array of 8 doubles.
        let r = unsafe { tda_ellipsoid_rips_complex(pts.as_ptr(), 8, 2, 3, 1.0, 2, 0.0) };
        assert_eq!(r.status, STATUS_OK);
        // SAFETY: freed once.
        unsafe { tda_complex_free(r.complex) };
        assert_eq!(tda_probe_libm_hypot(3.0, 4.0), 5.0);
    }
}
