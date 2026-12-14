// Bubenik, "Statistical topological data analysis using persistence landscapes", JMLR 16, 2015.
//! Persistence landscapes sampled on a grid:
//!
//! ```text
//! lambda_k(t) = the k-th largest of max(0, min(t - b, d - t))
//! ```
//!
//! over the finite pairs `(b, d)` with `b < d` of one dimension's diagram,
//! counted with multiplicity, and 0 when fewer than `k` pairs hold `t`
//! strictly inside `(b, d)`. Essential pairs (`d = +inf`) and pairs of
//! length zero carry no tent.
//!
//! Every value is one tent evaluated as `min(t - b, d - t)` in double
//! precision (`u < w ? u : w`), so the result is bit for bit that of
//! evaluating the definition point by point, whatever order the work takes. A tent is never zero (`t > b` gives `t - b > 0` in IEEE arithmetic with
//! gradual underflow) and never NaN (finite operands), so an empty slot
//! (`+0`) never ties with one.
//!
//! One call returns every level from `first` to `last`.
//!
//! - The grid is sorted once (a permutation, only when it is not already in
//!   ascending order), so each pair's tent covers one contiguous run of grid
//!   points, found by two binary searches.
//! - Up to [`TOP_K`] levels: skip tents dominated by enough earlier ones.
//!   For the remaining pairs each run is walked and every grid point
//!   keeps its `last` largest tents in a small descending buffer (levels 1
//!   and 2 in plain arrays): `O(n log g + s k)` time for `n` pairs, `g` grid
//!   points, `s` (pair, grid point) incidences and `k = last`, `O(g k)`
//!   memory.
//! - Above: one sweep over the grid, keeping the pairs whose run holds the
//!   current point (entered by bucket, left lazily), and selecting ranks
//!   `first..=last` of their tents (`select_nth_unstable_by`, then a sort of
//!   the ranks after `first`): `O(n log g + s + g k log k)` expected time.
//!
//! Levels above the number of tents are zero, and are not computed.

use super::{check_pairs, MAX_VALUES};
use crate::Error;
use core::cmp::Ordering;

/// Highest `last` level served by the per-point buffers; above it, the sweep.
pub const TOP_K: usize = 16;

/// Descending order on tents (positive, never NaN).
fn descending(a: &f64, b: &f64) -> Ordering {
    b.total_cmp(a)
}

/// The tent of `(b, d)` at `x`.
#[inline(always)]
fn tent(x: f64, b: f64, d: f64) -> f64 {
    let u = x - b;
    let w = d - x;
    if u < w {
        u
    } else {
        w
    }
}

/// Levels `first..=last` of the landscape of `pairs` (`[birth, death, ...]`,
/// one dimension's pairs: births finite, deaths at least the births or
/// `+inf`) at the points of `grid` (finite, any order, repeats allowed), in
/// the grid's order: `out[(k - first) * grid.len() + i] = lambda_k(grid[i])`.
///
/// # Errors
/// [`Error::InvalidInput`] for pairs or a grid outside that contract, or
/// levels that are not `1 <= first <= last`; [`Error::TooLarge`] when the
/// result would hold more than [`MAX_VALUES`] values.
pub fn landscape(
    pairs: &[f64],
    first: usize,
    last: usize,
    grid: &[f64],
) -> Result<Vec<f64>, Error> {
    #[cfg(target_arch = "wasm32")]
    memory_phase::set(20);
    check_pairs(pairs)?;
    if let Some(i) = grid.iter().position(|x| !x.is_finite()) {
        return Err(Error::InvalidInput(format!(
            "grid[{i}] = {} is not finite",
            grid[i]
        )));
    }
    if first == 0 || last < first {
        return Err(Error::InvalidInput(format!(
            "levels must satisfy 1 <= first <= last, got {first} and {last}"
        )));
    }
    let g = grid.len();
    let layers = last - first + 1;
    let total = layers
        .checked_mul(g)
        .filter(|&t| t <= MAX_VALUES)
        .ok_or_else(|| {
            Error::TooLarge(format!(
                "{layers} levels at {g} points exceed {MAX_VALUES} values"
            ))
        })?;
    let mut out = memory_phase::capacity_repeat!(0.0, total, (total) as u64);
    // Small levels stream over the input. The sweep indexes the live
    // pairs, so compact them first when we need higher levels.
    let finite: Vec<f64>;
    let tents = if last <= TOP_K {
        pairs
    } else {
        finite = memory_phase::capacity_collect!(pairs
            .chunks_exact(2)
            .filter(|p| p[0] < p[1] && p[1] != f64::INFINITY)
            .flatten()
            .copied());
        &finite[..]
    };
    let n = tents.len() / 2;
    if g == 0 || first > n {
        return Ok(out);
    }
    // Levels above n are zero; rows 0..rows of `out` are levels first..=top.
    let top = last.min(n);
    let rows = top - first + 1;
    if grid.windows(2).all(|w| !(w[1] < w[0])) {
        levels(tents, first, top, grid, &mut out[..rows * g]);
    } else {
        let mut keyed: Vec<(f64, u32)> =
            memory_phase::capacity_collect!(grid.iter().enumerate().map(|(i, &x)| (x, i as u32)));
        keyed.sort_unstable_by(|p, q| p.0.total_cmp(&q.0));
        let xs: Vec<f64> = memory_phase::capacity_collect!(keyed.iter().map(|p| p.0));
        let mut sorted = memory_phase::capacity_repeat!(0.0, rows * g, (rows) as u64 * (g) as u64);
        levels(tents, first, top, &xs, &mut sorted);
        for r in 0..rows {
            let (src, dst) = (&sorted[r * g..(r + 1) * g], &mut out[r * g..(r + 1) * g]);
            for (v, &(_, i)) in src.iter().zip(&keyed) {
                dst[i as usize] = *v;
            }
        }
    }
    Ok(out)
}

/// Levels `first..=top` on ascending points `xs`, into `out` (`(top - first + 1) *
/// xs.len()`, zeros on entry), level-major.
fn levels(tents: &[f64], first: usize, top: usize, xs: &[f64], out: &mut [f64]) {
    if top <= TOP_K {
        buffered(tents, first, top, xs, out);
    } else {
        sweep(tents, first, top, xs, out);
    }
}

/// Grid points strictly inside each finite pair. A tent cannot enter the
/// top k if k previously seen intervals contain its interval. Group births
/// by the first grid point above them. Every birth in an earlier group is
/// smaller, so the k-th largest death there certifies containment. Missing
/// a containment only costs work.
fn runs<'a>(
    tents: &'a [f64],
    xs: &'a [f64],
    k: usize,
) -> impl Iterator<Item = (f64, f64, usize, usize)> + 'a {
    const GROUPS: usize = 16;
    let mut deaths = [[f64::NEG_INFINITY; TOP_K]; GROUPS];
    let width = xs.len().div_ceil(GROUPS);
    tents.chunks_exact(2).filter_map(move |p| {
        let (b, d) = (p[0], p[1]);
        if b == d || d == f64::INFINITY {
            return None;
        }
        let lo = xs.partition_point(|&x| x <= b);
        if lo == xs.len() || xs[lo] >= d {
            return None;
        }
        let group = lo / width;
        let covered = group > 0 && deaths[group - 1][k - 1] >= d;
        let row = &mut deaths[group];
        if d > row[k - 1] {
            let mut j = k - 1;
            while j > 0 && row[j - 1] < d {
                row[j] = row[j - 1];
                j -= 1;
            }
            row[j] = d;
        }
        if covered {
            return None;
        }
        let hi = lo + xs[lo..].partition_point(|&x| x < d);
        Some((b, d, lo, hi))
    })
}

/// Per-point buffers of the `top` largest tents (`top <= TOP_K`).
fn buffered(tents: &[f64], first: usize, top: usize, xs: &[f64], out: &mut [f64]) {
    let g = xs.len();
    match top {
        1 => {
            let best = &mut out[..g];
            for (b, d, lo, hi) in runs(tents, xs, top) {
                for (x, o) in xs[lo..hi].iter().zip(&mut best[lo..hi]) {
                    let v = tent(*x, b, d);
                    if v > *o {
                        *o = v;
                    }
                }
            }
        }
        2 => {
            let mut first_buf = memory_phase::capacity_repeat!(0.0, g, (g) as u64);
            let mut second = memory_phase::capacity_repeat!(0.0, g, (g) as u64);
            for (b, d, lo, hi) in runs(tents, xs, top) {
                for i in lo..hi {
                    let v = tent(xs[i], b, d);
                    if v > second[i] {
                        if v > first_buf[i] {
                            second[i] = first_buf[i];
                            first_buf[i] = v;
                        } else {
                            second[i] = v;
                        }
                    }
                }
            }
            if first == 1 {
                out[..g].copy_from_slice(&first_buf);
                out[g..2 * g].copy_from_slice(&second);
            } else {
                out[..g].copy_from_slice(&second);
            }
        }
        k => {
            // buf[i * k ..]: the k largest tents at point i, descending; zeros
            // until filled (a tent is positive, so it beats an empty slot).
            let mut buf = memory_phase::capacity_repeat!(0.0, g * k, (g) as u64 * (k) as u64);
            for (b, d, lo, hi) in runs(tents, xs, top) {
                for i in lo..hi {
                    let v = tent(xs[i], b, d);
                    let slot = &mut buf[i * k..(i + 1) * k];
                    let mut p = k - 1;
                    if !(v > slot[p]) {
                        continue;
                    }
                    while p > 0 && slot[p - 1] < v {
                        slot[p] = slot[p - 1];
                        p -= 1;
                    }
                    slot[p] = v;
                }
            }
            for (r, level) in (first..=k).enumerate() {
                let row = &mut out[r * g..(r + 1) * g];
                for (i, o) in row.iter_mut().enumerate() {
                    *o = buf[i * k + level - 1];
                }
            }
        }
    }
}

/// One sweep over the grid: a pair enters at the first point above its
/// birth (bucketed by that index) and leaves, lazily, at the first point at
/// or above its death; at each point, ranks `first..=top` of the live tents.
fn sweep(tents: &[f64], first: usize, top: usize, xs: &[f64], out: &mut [f64]) {
    let g = xs.len();
    let n = tents.len() / 2;
    let mut enter = memory_phase::capacity_repeat!(0u32, g + 1, (g) as u64 + 1u64);
    let mut start = memory_phase::capacity_repeat!(u32::MAX, n, (n) as u64);
    let mut live = 0usize;
    for j in 0..n {
        let (b, d) = (tents[2 * j], tents[2 * j + 1]);
        let s = xs.partition_point(|&x| x <= b);
        if s >= g || !(xs[s] < d) {
            continue;
        }
        start[j] = s as u32;
        enter[s + 1] += 1;
        live += 1;
    }
    if live < first {
        return;
    }
    for i in 0..g {
        enter[i + 1] += enter[i];
    }
    let mut order = memory_phase::capacity_repeat!(0u32, live, (live) as u64);
    {
        let mut fill: Vec<u32> = enter[..g].to_vec();
        for (j, &s) in start.iter().enumerate() {
            if s != u32::MAX {
                let f = &mut fill[s as usize];
                order[*f as usize] = j as u32;
                *f += 1;
            }
        }
    }
    let mut ab = memory_phase::capacity_repeat!(0.0, live, (live) as u64);
    let mut ad = memory_phase::capacity_repeat!(0.0, live, (live) as u64);
    let mut vals = memory_phase::capacity_repeat!(0.0, live, (live) as u64);
    let mut m = 0usize;
    let mut next = 0usize;
    for i in 0..g {
        let x = xs[i];
        let end = enter[i + 1] as usize;
        while next < end {
            let j = order[next] as usize;
            ab[m] = tents[2 * j];
            ad[m] = tents[2 * j + 1];
            m += 1;
            next += 1;
        }
        let mut c = 0usize;
        let mut a = 0usize;
        while a < m {
            let d = ad[a];
            if d <= x {
                // Left for good: the grid only goes up. Look at the pair
                // moved into the hole next.
                m -= 1;
                ab[a] = ab[m];
                ad[a] = ad[m];
                continue;
            }
            vals[c] = tent(x, ab[a], d);
            c += 1;
            a += 1;
        }
        if c < first {
            continue;
        }
        let v = &mut vals[..c];
        v.select_nth_unstable_by(first - 1, descending);
        out[i] = v[first - 1];
        // Ranks first + 1 ..= min(top, c): the largest of what follows, sorted.
        let more = top.min(c) - first;
        if more > 0 {
            let rest = &mut v[first..];
            if more < rest.len() {
                rest.select_nth_unstable_by(more - 1, descending);
            }
            rest[..more].sort_unstable_by(descending);
            for (r, &t) in rest[..more].iter().enumerate() {
                out[(r + 1) * g + i] = t;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn contained_and_repeated_tents_match_pointwise_ranks() {
        let mut pairs = vec![1., f64::INFINITY, 2., 2.];
        for i in 0..256 {
            let b = f64::from(i % 35);
            pairs.extend([b, 99. - b]);
        }
        let grid: Vec<_> = (0..192).rev().map(|i| f64::from(i / 2)).collect();
        for top in [1, 2, 3, 16, 17] {
            let got = landscape(&pairs, 1, top, &grid).unwrap();
            for (i, &x) in grid.iter().enumerate() {
                let mut values: Vec<_> = pairs
                    .chunks_exact(2)
                    .filter(|p| p[1].is_finite())
                    .map(|p| tent(x, p[0], p[1]).max(0.))
                    .collect();
                values.sort_unstable_by(descending);
                for j in 0..top {
                    assert_eq!(got[j * grid.len() + i].to_bits(), values[j].to_bits());
                }
            }
        }
    }

    /// The definition, point by point.
    fn definition(pairs: &[f64], level: usize, grid: &[f64]) -> Vec<f64> {
        grid.iter()
            .map(|&x| {
                let mut v: Vec<f64> = pairs
                    .chunks_exact(2)
                    .filter(|p| p[1] != f64::INFINITY && x > p[0] && x < p[1])
                    .map(|p| tent(x, p[0], p[1]))
                    .collect();
                v.sort_by(descending);
                v.get(level - 1).copied().unwrap_or(0.0)
            })
            .collect()
    }

    #[test]
    fn one_pair_and_its_ends() {
        let out = landscape(&[0.0, 1.0], 1, 2, &[-1.0, 0.0, 0.25, 0.5, 0.75, 1.0, 2.0]).unwrap();
        assert_eq!(
            out,
            vec![0.0, 0.0, 0.25, 0.5, 0.25, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
        );
    }

    #[test]
    fn every_path_matches_the_definition() {
        let mut s = 0x9e37_79b9_7f4a_7c15u64;
        let mut rand = move || {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            (s >> 11) as f64 / (1u64 << 53) as f64
        };
        for case in 0..300 {
            let n = 1 + case % 40;
            let mut pairs = Vec::new();
            for j in 0..n {
                let b = (rand() * 16.0).floor() / 16.0;
                let d = if j % 11 == 3 {
                    f64::INFINITY
                } else {
                    b + (rand() * 8.0).floor() / 16.0
                };
                pairs.extend([b, d]);
            }
            let g = 1 + case % 23;
            let grid: Vec<f64> = (0..g)
                .map(|_| (rand() * 40.0).floor() / 32.0 - 0.1)
                .collect();
            for (first, last) in [
                (1, 1),
                (1, 2),
                (2, 2),
                (1, 5),
                (3, 16),
                (1, 17),
                (4, 30),
                (17, 45),
            ] {
                let out = landscape(&pairs, first, last, &grid).unwrap();
                for k in first..=last {
                    let want = definition(&pairs, k, &grid);
                    let got = &out[(k - first) * g..(k - first + 1) * g];
                    let same = want
                        .iter()
                        .zip(got)
                        .all(|(a, b)| a.to_bits() == b.to_bits());
                    assert!(
                        same,
                        "case {case}, level {k} of {first}..={last}: {got:?} != {want:?}"
                    );
                }
            }
        }
    }

    #[test]
    fn refusals() {
        assert_eq!(
            landscape(&[0.0], 1, 1, &[0.0]).unwrap_err(),
            Error::InvalidInput(
                "pairs must hold [birth, death] pairs (an even length), got length 1".into()
            )
        );
        assert_eq!(
            landscape(&[1.0, 0.0], 1, 1, &[0.0]).unwrap_err(),
            Error::InvalidInput(
                "pair 0 = (1, 0) needs a finite birth and death >= birth or +inf".into()
            )
        );
        assert_eq!(
            landscape(&[f64::NAN, 1.0], 1, 1, &[0.0]).unwrap_err(),
            Error::InvalidInput(
                "pair 0 = (NaN, 1) needs a finite birth and death >= birth or +inf".into()
            )
        );
        assert_eq!(
            landscape(&[0.0, 1.0], 1, 1, &[f64::NAN]).unwrap_err(),
            Error::InvalidInput("grid[0] = NaN is not finite".into())
        );
        assert_eq!(
            landscape(&[0.0, 1.0], 0, 1, &[0.0]).unwrap_err(),
            Error::InvalidInput("levels must satisfy 1 <= first <= last, got 0 and 1".into())
        );
        assert_eq!(
            landscape(&[0.0, 1.0], 2, 1, &[0.0]).unwrap_err(),
            Error::InvalidInput("levels must satisfy 1 <= first <= last, got 2 and 1".into())
        );
        assert_eq!(
            landscape(&[0.0, 1.0], 1, MAX_VALUES, &[0.0, 1.0]).unwrap_err(),
            Error::TooLarge("134217728 levels at 2 points exceed 134217728 values".into())
        );
        // A level far above the pairs: zeros, nothing allocated per level.
        assert_eq!(
            landscape(&[0.0, 1.0], 2_147_483_647, 2_147_483_647, &[0.5]).unwrap(),
            vec![0.0]
        );
    }
}
