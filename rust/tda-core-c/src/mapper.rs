//! C ABI over [`tda_core::mapper`]. The calling convention is the crate's
//! (inputs as `(pointer, length)` read during the call, one [`TdaResult`]
//! out, freed with [`crate::tda_result_free`]). The TypeScript wrapper
//! (`src/mapper/compute.ts`) checks every argument first, with the API's
//! messages, and assembles the `topolab.mapper.v1` record from the output.

use crate::{err, input, ok, TdaResult};
use tda_core::mapper::mapper;

/// The Mapper graph of `(points, n_coords)` (`d` coordinates a point) under
/// the lens `(values, n_values)`. Output, as doubles (ids and counts are
/// integers below 2^32, exact): `[min, max]`, the lens range, and only when
/// `max > min`: `N`, the `N` lower and the `N` upper endpoints of the cover,
/// `M`, the cover set of each of the `M` nodes, `M + 1` member offsets, the
/// members, `E`, then the `E` sources, targets and weights of the edges.
///
/// # Safety
/// `(points, n_coords)` and `(values, n_values)` as for [`input`].
#[no_mangle]
pub unsafe extern "C" fn tda_mapper(
    points: *const f64,
    n_coords: usize,
    d: u32,
    values: *const f64,
    n_values: usize,
    intervals: u32,
    overlap: f64,
    epsilon: f64,
) -> TdaResult {
    // SAFETY: forwarded caller contract.
    let (points, values) = unsafe { (input(points, n_coords), input(values, n_values)) };
    let m = match mapper(
        points,
        d as usize,
        values,
        intervals as usize,
        overlap,
        epsilon,
    ) {
        Ok(m) => m,
        Err(e) => return err(e),
    };
    let mut out = vec![m.min, m.max];
    if let Some((cover, graph)) = m.result {
        let f = |x: &u32| f64::from(*x);
        out.push(cover.lows.len() as f64);
        out.extend_from_slice(&cover.lows);
        out.extend_from_slice(&cover.highs);
        out.push(graph.nodes() as f64);
        out.extend(graph.cover_set.iter().map(f));
        out.extend(graph.member_offsets.iter().map(f));
        out.extend(graph.members.iter().map(f));
        out.push(graph.source.len() as f64);
        out.extend(graph.source.iter().map(f));
        out.extend(graph.target.iter().map(f));
        out.extend(graph.weight.iter().map(f));
    }
    ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tda_result_free;

    fn run(
        points: &[f64],
        d: u32,
        values: &[f64],
        intervals: u32,
        overlap: f64,
        epsilon: f64,
    ) -> Vec<f64> {
        // SAFETY: slices valid for the call.
        let mut r = unsafe {
            tda_mapper(
                points.as_ptr(),
                points.len(),
                d,
                values.as_ptr(),
                values.len(),
                intervals,
                overlap,
                epsilon,
            )
        };
        assert_eq!(r.status, 0);
        // SAFETY: data/len describe the output on success.
        let out = unsafe { input(r.data, r.len) }.to_vec();
        // SAFETY: r came from the call above.
        unsafe { tda_result_free(&mut r) };
        out
    }

    #[test]
    fn packs_a_path() {
        // points 0, 1, 2 on a line, lens x, two intervals meeting at 1
        let out = run(&[0.0, 1.0, 2.0], 1, &[0.0, 1.0, 2.0], 2, 0.0, 1.5);
        assert_eq!(
            out,
            vec![
                0.0, 2.0, // range
                2.0, 0.0, 1.0, 1.0, 2.0, // cover: N, lows, highs
                2.0, 0.0, 1.0, 0.0, 2.0, 4.0, 0.0, 1.0, 1.0,
                2.0, // nodes: M, sets, offsets, members
                1.0, 0.0, 1.0, 1.0, // edges: E, source, target, weight
            ]
        );
    }

    #[test]
    fn a_constant_lens_returns_the_range_only() {
        assert_eq!(
            run(&[0.0, 1.0], 1, &[2.0, 2.0], 3, 0.3, 1.0),
            vec![2.0, 2.0]
        );
    }

    #[test]
    fn shapes_are_checked() {
        // SAFETY: slices valid for the call.
        let mut r =
            unsafe { tda_mapper([0.0; 3].as_ptr(), 3, 2, [0.0; 2].as_ptr(), 2, 1, 0.0, 1.0) };
        assert_eq!(r.status, crate::STATUS_INVALID_INPUT);
        // SAFETY: r came from the call above.
        unsafe { tda_result_free(&mut r) };
    }
}
