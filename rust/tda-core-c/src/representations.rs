//! C ABI over [`tda_core::representations`]: landscapes, images, Betti
//! curves. The calling convention is the crate's (inputs as `(pointer,
//! length)` read during the call, one [`TdaResult`] out, freed with
//! [`crate::tda_result_free`]); the errors keep the "invalid input: " and
//! "input too large: " prefixes (the TypeScript wrapper refuses every bad
//! argument before, with the API's messages).

use crate::{err, input, ok, TdaResult};
use tda_core::representations::{betti, image, landscape};
use tda_core::Error;

/// Levels `first..=last` of the persistence landscape of `(pairs, len)`
/// (`[birth, death, ...]`) at the `g` points of `grid`, level-major: `(last -
/// first + 1) * g` values. See [`landscape::landscape`].
///
/// # Safety
/// `(pairs, len)` and `(grid, g)` as for [`input`].
#[no_mangle]
pub unsafe extern "C" fn tda_landscape(
    pairs: *const f64,
    len: usize,
    first: u32,
    last: u32,
    grid: *const f64,
    g: usize,
) -> TdaResult {
    // SAFETY: forwarded caller contract.
    let (pairs, grid) = unsafe { (input(pairs, len), input(grid, g)) };
    match landscape::landscape(pairs, first as usize, last as usize, grid) {
        Ok(v) => ok(v),
        Err(e) => err(e),
    }
}

/// The persistence image of `(pairs, len)` on `rows x cols` pixels, with the
/// bounds given, or [`image::auto_bounds`] when `auto_bounds` is nonzero
/// (the four bounds are then ignored). Output: the four bounds used
/// (`birth_min, birth_max, pers_min, pers_max`), then the `rows * cols`
/// pixels row-major. See [`image::image`].
///
/// # Safety
/// `(pairs, len)` as for [`input`].
#[no_mangle]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn tda_image(
    pairs: *const f64,
    len: usize,
    rows: u32,
    cols: u32,
    auto_bounds: u32,
    birth_min: f64,
    birth_max: f64,
    pers_min: f64,
    pers_max: f64,
    sigma: f64,
    weight_power: f64,
) -> TdaResult {
    // SAFETY: forwarded caller contract.
    let pairs = unsafe { input(pairs, len) };
    let bounds = if auto_bounds != 0 {
        match image::auto_bounds(pairs) {
            Ok(b) => b,
            Err(e) => return err(e),
        }
    } else {
        image::Bounds {
            birth_min,
            birth_max,
            pers_min,
            pers_max,
        }
    };
    match image::image(
        pairs,
        rows as usize,
        cols as usize,
        bounds,
        sigma,
        weight_power,
    ) {
        Ok(pixels) => {
            let mut out = Vec::with_capacity(4 + pixels.len());
            out.extend([
                bounds.birth_min,
                bounds.birth_max,
                bounds.pers_min,
                bounds.pers_max,
            ]);
            out.extend_from_slice(&pixels);
            ok(out)
        }
        Err(e) => err(e),
    }
}

/// The Betti curves of a diagram on the `g` points of `grid`. The diagram is
/// one buffer `(diagram, len)`: the number of dimensions `m`, then the length
/// of each dimension's `[birth, death, ...]` values, then those values,
/// dimension after dimension (`[m, n_0, ..., n_{m-1}, pairs of dimension 0,
/// ...]`: one array to copy into the module, however many dimensions). Output:
/// `m * g` counts (as `f64`, exact), dimension-major. See
/// [`betti::betti_curves`].
///
/// # Safety
/// `(diagram, len)` and `(grid, g)` as for [`input`].
#[no_mangle]
pub unsafe extern "C" fn tda_betti_curves(
    diagram: *const f64,
    len: usize,
    grid: *const f64,
    g: usize,
) -> TdaResult {
    // SAFETY: forwarded caller contract.
    let (diagram, grid) = unsafe { (input(diagram, len), input(grid, g)) };
    let count =
        |x: f64| (x >= 0.0 && x.fract() == 0.0 && x <= u32::MAX as f64).then_some(x as usize);
    let Some(m) = diagram
        .first()
        .copied()
        .and_then(count)
        .filter(|&m| m < len)
    else {
        return err(Error::InvalidInput(format!(
            "a packed diagram starts with its number of dimensions and their lengths, got {} values",
            len
        )));
    };
    let Some(sizes) = diagram[1..=m]
        .iter()
        .map(|&x| count(x))
        .collect::<Option<Vec<usize>>>()
    else {
        return err(Error::InvalidInput(
            "a dimension's length must be a whole number".into(),
        ));
    };
    match betti::betti_curves(&diagram[1 + m..], &sizes, grid) {
        Ok(counts) => ok(counts.into_iter().map(f64::from).collect()),
        Err(e) => err(e),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{tda_result_free, STATUS_INVALID_INPUT};

    /// The values of a result, or its status and message; freed either way.
    fn take(mut r: TdaResult) -> Result<Vec<f64>, (u32, String)> {
        let out = if r.status == 0 {
            // SAFETY: a successful result holds `len` values at `data` (or none).
            Ok(if r.len == 0 {
                Vec::new()
            } else {
                unsafe { core::slice::from_raw_parts(r.data, r.len) }.to_vec()
            })
        } else {
            // SAFETY: a failed result holds `error_len` bytes of UTF-8 at `error`.
            let bytes = unsafe { core::slice::from_raw_parts(r.error, r.error_len) };
            Err((r.status, String::from_utf8(bytes.to_vec()).unwrap()))
        };
        // SAFETY: `r` came from this library and is freed once.
        unsafe { tda_result_free(&mut r) };
        out
    }

    #[test]
    fn calls_reach_the_engines() {
        let pairs = [0.0, 4.0, 1.0, 3.0, 2.0, f64::INFINITY];
        let grid = [0.0, 1.0, 2.0, 3.0, 4.0];
        // SAFETY: the inputs outlive the calls.
        let out =
            take(unsafe { tda_landscape(pairs.as_ptr(), 6, 1, 2, grid.as_ptr(), 5) }).unwrap();
        assert_eq!(out, landscape::landscape(&pairs, 1, 2, &grid).unwrap());
        assert_eq!(&out[..5], &[0.0, 1.0, 2.0, 1.0, 0.0]);
        // SAFETY: as above.
        let out =
            take(unsafe { tda_image(pairs.as_ptr(), 6, 2, 3, 1, 0.0, 0.0, 0.0, 0.0, 0.5, 1.0) })
                .unwrap();
        let b = image::auto_bounds(&pairs).unwrap();
        assert_eq!(
            &out[..4],
            &[b.birth_min, b.birth_max, b.pers_min, b.pers_max]
        );
        assert_eq!(
            &out[4..],
            &image::image(&pairs, 2, 3, b, 0.5, 1.0).unwrap()[..]
        );
        let packed = [2.0, 4.0, 2.0, 0.0, 4.0, 1.0, 3.0, 2.0, f64::INFINITY];
        // SAFETY: as above.
        let out = take(unsafe { tda_betti_curves(packed.as_ptr(), 9, grid.as_ptr(), 5) }).unwrap();
        assert_eq!(out, vec![1.0, 2.0, 2.0, 1.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0]);
        // No dimension: no counts; a header that does not fit: refused.
        let none = [0.0];
        // SAFETY: as above.
        let out = take(unsafe { tda_betti_curves(none.as_ptr(), 1, grid.as_ptr(), 5) }).unwrap();
        assert!(out.is_empty());
        for bad in [
            &[][..],
            &[1.0][..],
            &[1.5, 0.0][..],
            &[1.0, 2.5, 0.0, 1.0][..],
            &[1.0, 4.0, 0.0, 1.0][..],
        ] {
            // SAFETY: as above (an empty slice's pointer is not read).
            let e = take(unsafe { tda_betti_curves(bad.as_ptr(), bad.len(), grid.as_ptr(), 5) });
            assert_eq!(e.unwrap_err().0, STATUS_INVALID_INPUT, "{bad:?}");
        }
        // SAFETY: as above.
        let e =
            take(unsafe { tda_landscape(pairs.as_ptr(), 5, 1, 1, grid.as_ptr(), 5) }).unwrap_err();
        assert_eq!(e, (STATUS_INVALID_INPUT, "invalid input: pairs must hold [birth, death] pairs (an even length), got length 5".to_string()));
    }
}
