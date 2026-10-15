//! Morton (Z-order) insertion orders: 21 bits per axis in 3D, on the
//! bounding box of the sites, ties broken by index. The arithmetic is that
//! of the C++ wrapper this module replaced (`detail_rt::morton_order` in
//! `src/geom/regular_triangulation.hpp` before 2026-10-15) operation for
//! operation, because on the deterministic paths the Morton rank is also the
//! site's priority in the symbolic perturbation, so it decides ties.

/// `std::min(a, b)` of C++: `b < a ? b : a` (keeps `a` on ties and NaN).
#[inline]
pub(crate) fn cpp_min(a: f64, b: f64) -> f64 {
    if b < a {
        b
    } else {
        a
    }
}

/// `std::max(a, b)` of C++: `a < b ? b : a` (keeps `a` on ties and NaN).
#[inline]
pub(crate) fn cpp_max(a: f64, b: f64) -> f64 {
    if a < b {
        b
    } else {
        a
    }
}

fn spread3(v: u64) -> u64 {
    let mut v = v & 0x1f_ffff;
    v = (v | (v << 32)) & 0x1f_0000_0000_ffff;
    v = (v | (v << 16)) & 0x1f_0000_ff00_00ff;
    v = (v | (v << 8)) & 0x100f_00f0_0f00_f00f;
    v = (v | (v << 4)) & 0x10c3_0c30_c30c_30c3;
    v = (v | (v << 2)) & 0x1249_2492_4924_9249;
    v
}

/// Indices `0..n` in Morton order of the first three coordinates of the rows
/// of `rows` (`stride` doubles per site, `n` sites).
pub(crate) fn morton_order_3d(rows: &[f64], stride: usize, n: usize) -> Vec<u32> {
    if n == 0 {
        return Vec::new();
    }
    let mut lo = [rows[0], rows[1], rows[2]];
    let mut hi = lo;
    for i in 0..n {
        for d in 0..3 {
            lo[d] = cpp_min(lo[d], rows[stride * i + d]);
            hi[d] = cpp_max(hi[d], rows[stride * i + d]);
        }
    }
    let mut keys: Vec<(u64, u32)> = (0..n)
        .map(|i| {
            let mut code = 0u64;
            for d in 0..3 {
                let span = hi[d] - lo[d];
                let t = if span > 0.0 {
                    (rows[stride * i + d] - lo[d]) / span
                } else {
                    0.0
                };
                code |= spread3((t * 2_097_151.0) as u64) << d;
            }
            (code, i as u32)
        })
        .collect();
    keys.sort_unstable();
    keys.into_iter().map(|k| k.1).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn spread_interleaves_bits() {
        assert_eq!(spread3(0b1), 0b1);
        assert_eq!(spread3(0b11), 0b1001);
        assert_eq!(spread3(0x1f_ffff), 0x1249_2492_4924_9249);
    }

    #[test]
    fn morton_order_is_z_order_with_index_ties() {
        // The 2^3 cube corners in z-order, and a repeated point after its
        // first copy.
        let mut rows = Vec::new();
        for i in [7u32, 3, 5, 1, 6, 2, 4, 0, 0] {
            rows.extend_from_slice(&[(i & 1) as f64, ((i >> 1) & 1) as f64, (i >> 2) as f64, 0.0]);
        }
        let ord = morton_order_3d(&rows, 4, 9);
        assert_eq!(ord, vec![7, 8, 3, 5, 1, 6, 2, 4, 0]);
        assert!(morton_order_3d(&[], 4, 0).is_empty());
        assert_eq!(cpp_min(0.0, -0.0).to_bits(), 0.0f64.to_bits());
        assert_eq!(cpp_max(-0.0, 0.0).to_bits(), (-0.0f64).to_bits());
    }
}
