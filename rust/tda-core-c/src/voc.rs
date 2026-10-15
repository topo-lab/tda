//! C ABI over [`tda_core::voc`]: volume-optimal cycles. The calling
//! convention is the crate's (inputs as `(pointer, length)` read during the
//! call, one [`TdaResult`] out, freed with [`crate::tda_result_free`]). The
//! engine's refusals keep their exact text, without the "invalid input: "
//! prefix (the API's `RangeError` messages are the C++ engine's it replaced).

use crate::{failure, ok, TdaResult, STATUS_INVALID_INPUT};
use tda_core::voc::{self, Cycles, Simplices};
use tda_core::Error;

/// # Safety
/// For `len > 0`, `ptr` must point to `len` initialized `T` that stay valid
/// and unmodified for the duration of the call.
unsafe fn slice<'a, T>(ptr: *const T, len: usize) -> &'a [T] {
    if len == 0 {
        &[]
    } else {
        // SAFETY: the caller guarantees `len` readable, initialized T at `ptr`.
        unsafe { core::slice::from_raw_parts(ptr, len) }
    }
}

/// The results as one array of doubles (vertex ids and offsets are integers
/// below 2^32, exact): `[count, volume rows, boundary rows, cycle vertices]`,
/// then `births`, `deaths`, `found` (count each), `volumeOffsets` (count +
/// 1), `volumeVertices` (ambient_dim + 1 a row), `boundaryOffsets` (count +
/// 1), `boundaryVertices` (ambient_dim a row), `cycleVertexOffsets` (count +
/// 1), `cycleVertices`.
fn packed(c: &Cycles) -> Vec<f64> {
    let count = c.len();
    let mut out = Vec::with_capacity(
        4 + 6 * count
            + 3
            + c.volume_vertices.len()
            + c.boundary_vertices.len()
            + c.cycle_vertices.len(),
    );
    let rows = |offsets: &[u32]| f64::from(offsets[offsets.len() - 1]);
    out.extend_from_slice(&[
        count as f64,
        rows(&c.volume_offsets),
        rows(&c.boundary_offsets),
        c.cycle_vertices.len() as f64,
    ]);
    out.extend_from_slice(&c.birth);
    out.extend_from_slice(&c.death);
    out.extend(c.found.iter().map(|&x| f64::from(x)));
    for (offsets, vertices) in [
        (&c.volume_offsets, &c.volume_vertices),
        (&c.boundary_offsets, &c.boundary_vertices),
        (&c.cycle_vertex_offsets, &c.cycle_vertices),
    ] {
        out.extend(offsets.iter().map(|&x| f64::from(x)));
        out.extend(vertices.iter().map(|&x| f64::from(x)));
    }
    out
}

/// Volume-optimal cycles of H_(ambient_dim - 1) of the flat complex
/// `(vertices, offsets, filtrations)` ([`Simplices::new`] checks its shape
/// first). With `single == 0`, every pair with `death - birth >
/// min_persistence` ([`voc::volume_optimal_cycles`]); otherwise the cycle of
/// the pair `(birth, death)` within 1e-9 ([`voc::volume_optimal_cycle`];
/// `min_persistence` is not read). Output: [`packed`].
///
/// # Safety
/// `(vertices, n_vertices)`, `(offsets, n_offsets)` and `(filtrations, n)`
/// as for [`slice`].
#[no_mangle]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn tda_volume_optimal_cycles(
    vertices: *const i32,
    n_vertices: usize,
    offsets: *const u32,
    n_offsets: usize,
    filtrations: *const f64,
    n: usize,
    ambient_dim: i32,
    single: u32,
    birth: f64,
    death: f64,
    min_persistence: f64,
) -> TdaResult {
    // SAFETY: forwarded caller contract.
    let (vertices, offsets, filtrations) = unsafe {
        (
            slice(vertices, n_vertices),
            slice(offsets, n_offsets),
            slice(filtrations, n),
        )
    };
    let result = Simplices::new(vertices, offsets, filtrations).and_then(|complex| {
        if single != 0 {
            voc::volume_optimal_cycle(complex, ambient_dim, birth, death, voc::DEFAULT_TIME_TOL)
        } else {
            voc::volume_optimal_cycles(complex, ambient_dim, min_persistence)
        }
    });
    match result {
        Ok(c) => ok(packed(&c)),
        Err(Error::InvalidInput(m)) => failure(STATUS_INVALID_INPUT, m),
        Err(e) => crate::err(e),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tda_result_free;

    #[allow(clippy::too_many_arguments)]
    fn run(
        v: &[i32],
        o: &[u32],
        f: &[f64],
        ambient: i32,
        single: u32,
        b: f64,
        d: f64,
        m: f64,
    ) -> Result<Vec<f64>, (u32, String)> {
        // SAFETY: slices are valid for the call.
        let mut r = unsafe {
            tda_volume_optimal_cycles(
                v.as_ptr(),
                v.len(),
                o.as_ptr(),
                o.len(),
                f.as_ptr(),
                f.len(),
                ambient,
                single,
                b,
                d,
                m,
            )
        };
        let out = if r.status == 0 {
            // SAFETY: data/len describe the output on success.
            Ok(unsafe { slice(r.data, r.len) }.to_vec())
        } else {
            // SAFETY: error/error_len describe the message on failure.
            let bytes = unsafe { slice(r.error, r.error_len) };
            Err((r.status, String::from_utf8(bytes.to_vec()).unwrap()))
        };
        // SAFETY: r came from the call above.
        unsafe { tda_result_free(&mut r) };
        out
    }

    #[test]
    fn packs_the_triangle_cavity() {
        let v = [0, 1, 2, 0, 1, 1, 2, 0, 2, 0, 1, 2];
        let o = [0, 1, 2, 3, 5, 7, 9, 12];
        let f = [0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 3.0];
        let want = vec![
            1.0, 1.0, 3.0, 3.0, // count, rows
            2.0, 3.0, 1.0, // birth, death, found
            0.0, 1.0, 0.0, 1.0, 2.0, // volume
            0.0, 3.0, 0.0, 1.0, 0.0, 2.0, 1.0, 2.0, // boundary
            0.0, 3.0, 0.0, 1.0, 2.0, // cycle vertices
        ];
        assert_eq!(run(&v, &o, &f, 2, 0, 0.0, 0.0, 0.0).unwrap(), want);
        assert_eq!(run(&v, &o, &f, 2, 1, 2.0, 3.0, 0.0).unwrap(), want);
        // above its persistence: nothing
        assert_eq!(
            run(&v, &o, &f, 2, 0, 0.0, 0.0, 1.0).unwrap(),
            vec![0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
        );
        // not found: the target echoed
        assert_eq!(
            run(&v, &o, &f, 2, 1, 5.0, 6.0, 0.0).unwrap(),
            vec![1.0, 0.0, 0.0, 0.0, 5.0, 6.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
        );
    }

    #[test]
    fn refusals_have_no_prefix() {
        let e = run(&[0, 1], &[0, 1], &[0.0, 0.0], 2, 0, 0.0, 0.0, 0.0).unwrap_err();
        assert_eq!(
            e,
            (
                STATUS_INVALID_INPUT,
                "flat simplices: offsets must have length n + 1, start at 0 and end at vertices.length".to_owned()
            )
        );
        let e = run(&[0, 1, 2], &[0, 3], &[1.0], 2, 0, 0.0, 0.0, 0.0).unwrap_err();
        assert_eq!(
            e.1,
            "volume_optimal_cycle: input must be face-closed with nondecreasing filtration"
        );
        let e = run(&[], &[0], &[], 2, 1, 3.0, 2.0, 0.0).unwrap_err();
        assert_eq!(e.1, "volume_optimal_cycle: death must be >= birth");
    }
}
