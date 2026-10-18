//! Spatial orders and deterministic BRIO rounds. Morton (Z-order): 21 bits
//! per axis in 3D and 31 in 2D, on the bounding box of the sites, ties broken
//! by index. The arithmetic is that of the C++ wrapper this module replaced
//! (`detail_rt::morton_order` and `morton_order_2d` in
//! `archive/cpp:test/native/regular_triangulation.hpp` before 2026-10-15)
//! operation for operation, because on the deterministic paths the Morton
//! rank is also the site's priority in the symbolic perturbation, so it
//! decides ties.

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
#[cfg(test)]
pub(crate) fn morton_order_3d(rows: &[f64], stride: usize, n: usize) -> Vec<u32> {
    morton_order_3d_by(n, |i, d| rows[stride * i + d])
}

/// Indices `0..n` in Morton order of the points `x(i, d)` (`d` = 0, 1, 2).
pub(crate) fn try_morton_order_3d_by(
    n: usize,
    x: impl Fn(usize, usize) -> f64,
) -> Result<Vec<u32>, crate::Error> {
    if n == 0 {
        return Ok(Vec::new());
    }
    let mut lo = [x(0, 0), x(0, 1), x(0, 2)];
    let mut hi = lo;
    for i in 0..n {
        for d in 0..3 {
            lo[d] = cpp_min(lo[d], x(i, d));
            hi[d] = cpp_max(hi[d], x(i, d));
        }
    }
    let mut keys = crate::memory::collect(
        (0..n).map(|i| {
            let mut code = 0u64;
            for d in 0..3 {
                let span = hi[d] - lo[d];
                let t = if span > 0.0 {
                    (x(i, d) - lo[d]) / span
                } else {
                    0.0
                };
                code |= spread3((t * 2_097_151.0) as u64) << d;
            }
            (code, i as u32)
        }),
        n,
    )?;
    keys.sort_unstable();
    crate::memory::collect(keys.into_iter().map(|k| k.1), n)
}
#[cfg(test)]
pub(crate) fn morton_order_3d_by(n: usize, x: impl Fn(usize, usize) -> f64) -> Vec<u32> {
    try_morton_order_3d_by(n, x).unwrap()
}

fn spread2(v: u64) -> u64 {
    let mut v = v & 0x7fff_ffff;
    v = (v | (v << 16)) & 0x0000_ffff_0000_ffff;
    v = (v | (v << 8)) & 0x00ff_00ff_00ff_00ff;
    v = (v | (v << 4)) & 0x0f0f_0f0f_0f0f_0f0f;
    v = (v | (v << 2)) & 0x3333_3333_3333_3333;
    v = (v | (v << 1)) & 0x5555_5555_5555_5555;
    v
}

/// Indices `0..n` in Morton order of the first two coordinates of the rows
/// of `rows` (`stride` doubles per site, `n` sites).
#[cfg(test)]
pub(crate) fn morton_order_2d(rows: &[f64], stride: usize, n: usize) -> Vec<u32> {
    morton_order_2d_by(n, |i, d| rows[stride * i + d])
}

/// Indices `0..n` in Morton order of the points `x(i, d)` (`d` = 0, 1).
pub(crate) fn try_morton_order_2d_by(
    n: usize,
    x: impl Fn(usize, usize) -> f64,
) -> Result<Vec<u32>, crate::Error> {
    if n == 0 {
        return Ok(Vec::new());
    }
    let mut lo = [x(0, 0), x(0, 1)];
    let mut hi = lo;
    for i in 0..n {
        for d in 0..2 {
            lo[d] = cpp_min(lo[d], x(i, d));
            hi[d] = cpp_max(hi[d], x(i, d));
        }
    }
    let mut keys = crate::memory::collect(
        (0..n).map(|i| {
            let mut code = 0u64;
            for d in 0..2 {
                let span = hi[d] - lo[d];
                let t = if span > 0.0 {
                    (x(i, d) - lo[d]) / span
                } else {
                    0.0
                };
                code |= spread2((t * 2_147_483_647.0) as u64) << d;
            }
            (code, i as u32)
        }),
        n,
    )?;
    keys.sort_unstable();
    crate::memory::collect(keys.into_iter().map(|k| k.1), n)
}
#[cfg(test)]
pub(crate) fn morton_order_2d_by(n: usize, x: impl Fn(usize, usize) -> f64) -> Vec<u32> {
    try_morton_order_2d_by(n, x).unwrap()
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
        let mut rows2 = Vec::new();
        for i in [3u32, 1, 2, 0, 0] {
            rows2.extend_from_slice(&[(i & 1) as f64, (i >> 1) as f64, 0.0]);
        }
        assert_eq!(morton_order_2d(&rows2, 3, 5), vec![3, 4, 1, 2, 0]);
        assert_eq!(spread2(0x7fff_ffff), 0x1555_5555_5555_5555);
        assert_eq!(cpp_max(-0.0, 0.0).to_bits(), (-0.0f64).to_bits());
    }
}

/// Biased randomized insertion order: a geometric sequence of random
/// samples, each traversed in spatial order. The input must be a spatial
/// permutation; it is never used as the symbolic perturbation priority.
///
/// A site survives each sampling round with probability 1/2. The smallest
/// sample has about 32..64 sites. Counting into rounds preserves spatial
/// order within each sample; alternating directions avoids returning from
/// the far end of the curve to its start at every round boundary.
///
/// SplitMix64 is specified here in wrapping integer operations. Its seed
/// depends only on the number of kept sites, with no platform RNG or time.
/// Small calls keep their spatial order and allocate no additional buffer.
pub(crate) fn try_brio_order(spatial: Vec<u32>) -> Result<Vec<u32>, crate::Error> {
    let n = spatial.len();
    if n <= 64 {
        return Ok(spatial);
    }
    let rounds = (usize::BITS - (n / 64).leading_zeros()) as usize;
    let mut state = n as u64;
    let mut counts = [0usize; 33];
    let mut levels = crate::memory::capacity(n)?;
    for _ in 0..n {
        state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^= z >> 31;
        let level = (z.trailing_zeros() as usize).min(rounds);
        levels.push(level as u8);
        counts[level] += 1;
    }
    let mut starts = [0usize; 33];
    let mut end = 0;
    for level in (0..=rounds).rev() {
        starts[level] = end;
        end += counts[level];
    }
    let mut cursor = starts;
    let mut out = crate::memory::filled(n, 0)?;
    for (&site, &level) in spatial.iter().zip(&levels) {
        let level = level as usize;
        out[cursor[level]] = site;
        cursor[level] += 1;
    }
    for level in 0..=rounds {
        if (rounds - level) % 2 == 1 {
            out[starts[level]..cursor[level]].reverse();
        }
    }
    Ok(out)
}
#[cfg(test)]
pub(crate) fn brio_order(spatial: Vec<u32>) -> Vec<u32> {
    try_brio_order(spatial).unwrap()
}

#[cfg(test)]
mod brio_tests {
    use super::*;

    #[test]
    fn deterministic_rounds_are_permutations_and_keep_small_calls_unchanged() {
        for n in 0..2048 {
            let spatial: Vec<u32> = (0..n).rev().collect();
            let a = brio_order(spatial.clone());
            assert_eq!(a, brio_order(spatial.clone()));
            if n <= 64 {
                assert_eq!(a, spatial);
            }
            let mut sorted = a;
            sorted.sort_unstable();
            assert_eq!(sorted, (0..n).collect::<Vec<_>>());
        }
        assert_ne!(brio_order((0..300).collect()), (0..300).collect::<Vec<_>>());
    }
}

#[cfg(test)]
#[test]
fn brio_rounds_have_a_platform_independent_golden_order() {
    let order = brio_order((0..96).collect());
    let digest = order
        .iter()
        .flat_map(|i| i.to_le_bytes())
        .fold(0xcbf2_9ce4_8422_2325u64, |h, b| {
            (h ^ u64::from(b)).wrapping_mul(0x100_0000_01b3)
        });
    assert_eq!(digest, 0x60ca976ec090ee05);
}
