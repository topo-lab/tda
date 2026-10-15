//! C ABI over [`tda_core::geometry`]: the full Čech and witness complexes
//! (whole entry points: checks, builder, explicit complex), the Čech checks
//! and value rule for the C++ Delaunay–Čech builder, the power sphere for
//! the C++ weighted alpha and k-fold builders, and probes that the native
//! differential (`test/native/test_rust_geometry.cpp`) compares with the
//! C++ these replaced.
//!
//! Refusals keep the C++ texts: an invalid input arrives as its message
//! alone (no `invalid input: ` prefix, which the C++ never had), a size
//! limit with its `input too large: ` prefix, as every engine's.

use tda_core::geometry::power_sphere::{power_sphere, WeightedPoint};
use tda_core::geometry::{ball, cech, kdtree, sampling, witness};
use tda_core::Error;

use super::{
    failure, ok, slice_of, TdaComplex, TdaComplexResult, TdaResult, STATUS_INVALID_INPUT,
    STATUS_OK, STATUS_TOO_LARGE,
};

/// The refusal as the C++ worded it: an invalid input's message alone, a
/// size limit with its prefix.
fn verbatim(e: Error) -> (String, u32) {
    match e {
        Error::InvalidInput(m) => (m, STATUS_INVALID_INPUT),
        e @ Error::TooLarge(_) => (e.to_string(), STATUS_TOO_LARGE),
    }
}

/// A builder's own refusal text, whatever its kind (the probes compare it
/// with the C++ builder's exception text, which had no prefix).
fn result_raw(r: Result<Vec<f64>, Error>) -> TdaResult {
    match r {
        Ok(v) => ok(v),
        Err(Error::InvalidInput(m)) => failure(STATUS_INVALID_INPUT, m),
        Err(Error::TooLarge(m)) => failure(STATUS_TOO_LARGE, m),
    }
}

fn complex_verbatim(r: Result<tda_core::complex::Complex, Error>) -> TdaComplexResult {
    match r {
        Ok(c) => TdaComplexResult {
            complex: Box::into_raw(Box::new(TdaComplex(c))),
            error: core::ptr::null_mut(),
            error_len: 0,
            status: STATUS_OK,
        },
        Err(e) => {
            let (m, status) = verbatim(e);
            let bytes = m.into_bytes().into_boxed_slice();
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

fn result_verbatim(r: Result<Vec<f64>, Error>) -> TdaResult {
    match r {
        Ok(v) => ok(v),
        Err(e) => {
            let (m, status) = verbatim(e);
            failure(status, m)
        }
    }
}

/// The full Čech complex of `len / dimension` points (`cechComplex`):
/// [`cech::cech_complex_checked`]. Free with `tda_complex_free`, or the
/// error with `tda_error_free`.
///
/// # Safety
/// `(points, len)` as for [`slice_of`].
#[no_mangle]
pub unsafe extern "C" fn tda_cech_complex(
    points: *const f64,
    len: usize,
    dimension: i32,
    max_radius: f64,
    max_simplex_dimension: i32,
) -> TdaComplexResult {
    // SAFETY: forwarded caller contract.
    let points = unsafe { slice_of(points, len) };
    complex_verbatim(cech::cech_complex_checked(
        points,
        dimension,
        max_radius,
        max_simplex_dimension,
    ))
}

/// The checks of the Čech entry points ([`cech::check`]), for the C++
/// Delaunay–Čech path of `cechPersistence`: an empty result, or the refusal.
#[no_mangle]
pub extern "C" fn tda_cech_check(
    len: usize,
    dimension: i32,
    max_radius: f64,
    max_simplex_dimension: i32,
) -> TdaResult {
    result_verbatim(
        cech::check(len, dimension, max_radius, max_simplex_dimension).map(|_| Vec::new()),
    )
}

/// The witness complex of `len / dimension` points (`witnessComplex`):
/// [`witness::witness_complex_checked`]. Free as [`tda_cech_complex`].
///
/// # Safety
/// `(points, len)` as for [`slice_of`].
#[no_mangle]
pub unsafe extern "C" fn tda_witness_complex(
    points: *const f64,
    len: usize,
    dimension: i32,
    num_landmarks: i32,
    max_alpha_square: f64,
    max_simplex_dimension: i32,
) -> TdaComplexResult {
    // SAFETY: forwarded caller contract.
    let points = unsafe { slice_of(points, len) };
    complex_verbatim(witness::witness_complex_checked(
        points,
        dimension,
        num_landmarks,
        max_alpha_square,
        max_simplex_dimension,
    ))
}

/// One dimension `d >= 1` of a complex for [`tda_cech_ball_values`]:
/// `count` simplices of `d + 1` vertex ids, their facet indices into the
/// dimension below (`d + 1` each, facet `j` omitting vertex `j`; null for
/// `d = 1`), and `count` values written.
#[repr(C)]
pub struct TdaBallLevel {
    /// `count * (d + 1)` vertex ids.
    pub simplices: *const i32,
    /// `count * (d + 1)` facet indices, or null for edges.
    pub facets: *const u32,
    /// `count` values, written.
    pub values: *mut f64,
    /// Number of simplices.
    pub count: usize,
}

/// The Čech value rule over a given complex ([`cech::ball_values`]):
/// `levels[k]` is dimension `k + 1`, `num_levels` of them. Returns
/// [`STATUS_OK`], or [`STATUS_INVALID_INPUT`] for arrays that do not fit
/// (nothing written then).
///
/// # Safety
/// `(points, len)` as for [`slice_of`]; `levels` points to `num_levels`
/// levels whose arrays have the lengths above and do not overlap.
#[no_mangle]
pub unsafe extern "C" fn tda_cech_ball_values(
    points: *const f64,
    len: usize,
    dim: u32,
    levels: *const TdaBallLevel,
    num_levels: usize,
) -> u32 {
    // SAFETY: forwarded caller contract.
    let points = unsafe { slice_of(points, len) };
    // SAFETY: the caller passes `num_levels` levels.
    let raw = unsafe { slice_of(levels, num_levels) };
    let mut views = Vec::with_capacity(num_levels);
    for (k, l) in raw.iter().enumerate() {
        let m = k + 2;
        // SAFETY: the caller guarantees the lengths and that the value
        // arrays do not overlap anything else.
        unsafe {
            views.push(cech::BallLevel {
                simplices: slice_of(l.simplices, l.count * m),
                facets: if k == 0 {
                    &[]
                } else {
                    slice_of(l.facets, l.count * m)
                },
                values: if l.count == 0 {
                    &mut []
                } else {
                    core::slice::from_raw_parts_mut(l.values, l.count)
                },
            });
        }
    }
    match cech::ball_values(points, dim as usize, &mut views) {
        Ok(()) => STATUS_OK,
        Err(_) => STATUS_INVALID_INPUT,
    }
}

/// The power sphere of `count` (1 to 4) weighted points `[x, y, z, w]`:
/// writes `[cx, cy, cz, r2]` to `out` and returns [`STATUS_OK`], or returns
/// [`STATUS_INVALID_INPUT`] for another count (the C++ caller then throws
/// "power_sphere: need 1 to 4 points").
///
/// # Safety
/// `points` holds `4 * count` doubles; `out` has room for 4.
#[no_mangle]
pub unsafe extern "C" fn tda_power_sphere(points: *const f64, count: usize, out: *mut f64) -> u32 {
    if count == 0 || count > 4 {
        return STATUS_INVALID_INPUT;
    }
    // SAFETY: the caller passes 4 * count doubles.
    let flat = unsafe { slice_of(points, 4 * count) };
    let mut wps = [WeightedPoint::default(); 4];
    for (wp, c) in wps.iter_mut().zip(flat.chunks_exact(4)) {
        *wp = WeightedPoint {
            p: [c[0], c[1], c[2]],
            w: c[3],
        };
    }
    match power_sphere(&wps[..count]) {
        Ok(s) => {
            // SAFETY: the caller gives room for 4 doubles.
            let out = unsafe { core::slice::from_raw_parts_mut(out, 4) };
            out[..3].copy_from_slice(&s.center);
            out[3] = s.r2;
            STATUS_OK
        }
        Err(_) => STATUS_INVALID_INPUT,
    }
}

// ---------------------------------------------------------------------------
// Probes for the native differential (test/native/test_rust_geometry.cpp).
// Not called by the module.
// ---------------------------------------------------------------------------

/// The smallest enclosing ball ([`ball::min_enclosing_ball`], or the vector
/// form with `generic != 0`): writes the center, returns `r2`.
///
/// # Safety
/// `points` holds `len` doubles (a positive multiple of `dim`); `center` has
/// room for `dim`.
#[no_mangle]
pub unsafe extern "C" fn tda_probe_enclosing_ball(
    points: *const f64,
    len: usize,
    dim: u32,
    generic: u32,
    center: *mut f64,
) -> f64 {
    // SAFETY: caller contract.
    let (points, center) = unsafe {
        (
            slice_of(points, len),
            core::slice::from_raw_parts_mut(center, dim as usize),
        )
    };
    if generic != 0 {
        ball::min_enclosing_ball_generic(points, dim as usize, center)
    } else {
        ball::min_enclosing_ball(points, dim as usize, center)
    }
}

/// [`ball::ball_of_support`] (the vector form with `generic != 0`): writes
/// the center, returns `r2`.
///
/// # Safety
/// As [`tda_probe_enclosing_ball`] (`len` may be 0).
#[no_mangle]
pub unsafe extern "C" fn tda_probe_ball_of_support(
    points: *const f64,
    len: usize,
    dim: u32,
    generic: u32,
    center: *mut f64,
) -> f64 {
    // SAFETY: caller contract.
    let (points, center) = unsafe {
        (
            slice_of(points, len),
            core::slice::from_raw_parts_mut(center, dim as usize),
        )
    };
    ball::ball_of_support(points, dim as usize, generic != 0, center)
}

/// [`cech::simplex_ball`] on the simplex `s` (`m` ascending ids) with the
/// facet balls given: facet `j` has center `facet_centers[j * dim ..]` and
/// squared radius `facet_r2[j]`, or none when `facet_present[j] == 0`.
/// Writes the center and `r2_out`; returns the radius.
///
/// # Safety
/// Every array has the length its description gives.
#[no_mangle]
pub unsafe extern "C" fn tda_probe_simplex_ball(
    points: *const f64,
    len: usize,
    dim: u32,
    s: *const u32,
    m: usize,
    facet_centers: *const f64,
    facet_r2: *const f64,
    facet_present: *const u8,
    center: *mut f64,
    r2_out: *mut f64,
) -> f64 {
    let dim = dim as usize;
    // SAFETY: caller contract.
    let (points, s, fc, fr, fp, center) = unsafe {
        (
            slice_of(points, len),
            slice_of(s, m),
            slice_of(facet_centers, m * dim),
            slice_of(facet_r2, m),
            slice_of(facet_present, m),
            core::slice::from_raw_parts_mut(center, dim),
        )
    };
    let mut scratch = cech::BallScratch::default();
    let (radius, r2) = cech::simplex_ball(
        points,
        dim,
        s,
        |j| (fp[j] != 0).then(|| (&fc[j * dim..(j + 1) * dim], fr[j])),
        center,
        &mut scratch,
    );
    // SAFETY: caller contract.
    unsafe { *r2_out = r2 };
    radius
}

/// A builder's simplices as `[count, (width, ids..., value) * count]`.
fn flat_simplices<'a>(levels: impl Iterator<Item = (usize, &'a [u32], &'a [f64])>) -> Vec<f64> {
    let mut out = vec![0.0];
    let mut count = 0usize;
    for (width, rows, values) in levels {
        for (row, &v) in rows.chunks_exact(width).zip(values) {
            out.push(width as f64);
            out.extend(row.iter().map(|&x| f64::from(x)));
            out.push(v);
            count += 1;
        }
    }
    out[0] = count as f64;
    out
}

/// [`cech::cech_complex`] (the builder, without the entry point's checks)
/// in its emission order, as [`flat_simplices`] lays it out.
///
/// # Safety
/// `(points, len)` as for [`slice_of`].
#[no_mangle]
pub unsafe extern "C" fn tda_probe_cech(
    points: *const f64,
    len: usize,
    dim: u32,
    max_radius: f64,
    max_simplex_dimension: i32,
    max_simplices: usize,
) -> TdaResult {
    // SAFETY: forwarded caller contract.
    let points = unsafe { slice_of(points, len) };
    result_raw(
        cech::cech_complex(
            points,
            dim as usize,
            max_radius,
            max_simplex_dimension,
            max_simplices,
        )
        .map(|n| {
            flat_simplices(
                n.levels
                    .iter()
                    .map(|l| (l.width, l.vertices.as_slice(), l.values.as_slice())),
            )
        }),
    )
}

/// [`witness::witness_complex`] (the builder, without the entry point's
/// checks) by dimension in the order first witnessed, as [`flat_simplices`]
/// lays it out.
///
/// # Safety
/// `(points, len)` as for [`slice_of`].
#[no_mangle]
pub unsafe extern "C" fn tda_probe_witness(
    points: *const f64,
    len: usize,
    dim: u32,
    num_landmarks: i32,
    max_alpha_square: f64,
    max_simplex_dimension: i32,
) -> TdaResult {
    // SAFETY: forwarded caller contract.
    let points = unsafe { slice_of(points, len) };
    result_raw(
        witness::witness_complex(
            points,
            dim as usize,
            num_landmarks,
            max_alpha_square,
            max_simplex_dimension,
            usize::MAX,
        )
        .map(|c| {
            flat_simplices(
                c.vertices
                    .iter()
                    .zip(&c.values)
                    .enumerate()
                    .map(|(k, (r, v))| (k + 1, r.as_slice(), v.as_slice())),
            )
        }),
    )
}

/// [`sampling::choose_n_farthest_points`]: the landmark indices.
///
/// # Safety
/// `(points, len)` as for [`slice_of`].
#[no_mangle]
pub unsafe extern "C" fn tda_probe_farthest_points(
    points: *const f64,
    len: usize,
    dim: u32,
    n_landmarks: usize,
    starting_point: usize,
) -> TdaResult {
    // SAFETY: forwarded caller contract.
    let points = unsafe { slice_of(points, len) };
    result_verbatim(
        sampling::choose_n_farthest_points(points, dim as usize, n_landmarks, starting_point)
            .map(|l| l.into_iter().map(f64::from).collect()),
    )
}

/// One query on a kd-tree over `n` points: the `k` nearest when `radius` is
/// NaN, else the range query; `[index, dist2] * hits`.
///
/// # Safety
/// `coords` holds `n * dim` doubles, `query` `dim`.
#[no_mangle]
pub unsafe extern "C" fn tda_probe_kdtree(
    coords: *const f64,
    n: usize,
    dim: u32,
    query: *const f64,
    k: usize,
    radius: f64,
) -> TdaResult {
    let dim = dim as usize;
    // SAFETY: caller contract.
    let (coords, query) = unsafe { (slice_of(coords, n * dim), slice_of(query, dim)) };
    let run = || -> Result<Vec<f64>, Error> {
        let tree = kdtree::KdTree::new(coords, n, dim)?;
        let hits = if radius.is_nan() {
            tree.knn(query, k)?
        } else {
            tree.range(query, radius)?
        };
        Ok(hits
            .iter()
            .flat_map(|h| [h.index as f64, h.dist2])
            .collect())
    };
    result_verbatim(run())
}
