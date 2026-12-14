//! Betti numbers and curves read off a persistence diagram.
//!
//! The Betti number of dimension `k` at `t` is the number of pairs of `H_k`
//! with `birth <= t < death`, an essential class (`death = +inf`) counted at
//! every `t >= birth`, `t = +inf` included: the rank of `H_k` of the complex
//! of the cells valued `<= t`. On an ordered grid, each interval adds one
//! to a contiguous range. Mark both ends and sum the changes once.
//! The oracle is
//! `test/representations_oracle.test.mjs`.

use crate::Error;

/// The Betti curves of a diagram on `grid` (no NaN, any order): the
/// diagram's dimension `k` holds the `sizes[k]` values of `pairs` after the
/// dimensions before it, `[birth, death, ...]` with `birth <= death` and no
/// NaN (a class created at `+inf` is a pair). Returns `sizes.len() * grid.len()`
/// counts, dimension-major: `out[k * grid.len() + i]` is the Betti number of
/// dimension `k` at `grid[i]`.
///
/// # Errors
/// [`Error::InvalidInput`] when the sizes do not add up to the pairs or one
/// is odd, a pair is not `birth <= death` without NaN, or the grid holds a
/// NaN; [`Error::TooLarge`] when the result would hold more than 2^32
/// counts.
pub fn betti_curves(pairs: &[f64], sizes: &[usize], grid: &[f64]) -> Result<Vec<u32>, Error> {
    let mut total = 0usize;
    for (k, &s) in sizes.iter().enumerate() {
        if s % 2 != 0 {
            return Err(Error::InvalidInput(format!(
                "dimension {k} must hold [birth, death] pairs (an even length), got length {s}"
            )));
        }
        total = total
            .checked_add(s)
            .ok_or_else(|| Error::InvalidInput("the sizes overflow".into()))?;
    }
    if total != pairs.len() {
        return Err(Error::InvalidInput(format!(
            "the dimensions' sizes add up to {total}, but there are {} values",
            pairs.len()
        )));
    }
    if let Some(i) = grid.iter().position(|t| t.is_nan()) {
        return Err(Error::InvalidInput(format!("grid[{i}] is NaN")));
    }
    let g = grid.len();
    let len = sizes
        .len()
        .checked_mul(g)
        .filter(|&l| u32::try_from(l).is_ok())
        .ok_or_else(|| Error::TooLarge(format!("{} dimensions at {g} points", sizes.len())))?;
    let mut out = memory_phase::capacity_repeat!(0u32, len, (len) as u64);
    if sizes.is_empty() {
        return Ok(out);
    }
    if g <= 1 {
        let t = grid.first().copied().unwrap_or(0.0);
        let mut at = 0;
        for (k, &s) in sizes.iter().enumerate() {
            let mut count = 0u32;
            for (j, p) in pairs[at..at + s].chunks_exact(2).enumerate() {
                let (b, d) = (p[0], p[1]);
                check_pair(k, j, b, d)?;
                count = count.wrapping_add(u32::from((b <= t) & ((t < d) | (d == f64::INFINITY))));
            }
            if g == 1 {
                out[k] = count;
            }
            at += s;
        }
        return Ok(out);
    }
    let reverse = grid[0] > grid[g - 1];
    if grid
        .windows(2)
        .all(|w| if reverse { w[0] >= w[1] } else { w[0] <= w[1] })
    {
        let ascending: Vec<_>;
        let ordered = if reverse {
            ascending = memory_phase::capacity_collect!(grid.iter().rev().copied());
            &ascending[..]
        } else {
            grid
        };
        // At least one row, so the checked output length bounds all grid offsets.
        let bounds = Grid::new(ordered);
        let mut at = 0;
        for (k, (&s, row)) in sizes.iter().zip(out.chunks_exact_mut(g)).enumerate() {
            for (j, p) in pairs[at..at + s].chunks_exact(2).enumerate() {
                let (b, d) = (p[0], p[1]);
                check_pair(k, j, b, d)?;
                let start = bounds.lower(b);
                if start < g {
                    row[start] = row[start].wrapping_add(1);
                    if d != f64::INFINITY {
                        let end = bounds.lower(d);
                        if end < g {
                            row[end] = row[end].wrapping_sub(1);
                        }
                    }
                }
            }
            // Prefix sums modulo 2^32 give the same u32 counts as casting
            // the number of live intervals, even for coincident endpoints.
            let mut alive = 0u32;
            for change in row.iter_mut() {
                alive = alive.wrapping_add(*change);
                *change = alive;
            }
            if reverse {
                row.reverse();
            }
            at += s;
        }
        return Ok(out);
    }
    // On an unordered grid the indices of an interval need not be consecutive.
    let mut at = 0usize;
    let mut births = Vec::new();
    let mut deaths = Vec::new();
    for (k, &s) in sizes.iter().enumerate() {
        let dim = &pairs[at..at + s];
        births.clear();
        deaths.clear();
        for (j, p) in dim.chunks_exact(2).enumerate() {
            let (b, d) = (p[0], p[1]);
            check_pair(k, j, b, d)?;
            births.push(b);
            if d != f64::INFINITY {
                deaths.push(d);
            }
        }
        at += s;
        // Neither holds NaN, so the order is the numeric one (-0 and +0
        // adjacent and equal under <=, which is all the counts read).
        births.sort_unstable_by(f64::total_cmp);
        deaths.sort_unstable_by(f64::total_cmp);
        for (o, &t) in out[k * g..(k + 1) * g].iter_mut().zip(grid) {
            let alive = births.partition_point(|&b| b <= t) - deaths.partition_point(|&d| d <= t);
            *o = alive as u32;
        }
    }
    Ok(out)
}

#[inline]
fn check_pair(k: usize, j: usize, b: f64, d: f64) -> Result<(), Error> {
    if !(b <= d) {
        return Err(Error::InvalidInput(format!(
                    "dimension {k}, pair {j} = ({b}, {d}) is not a persistence pair (need birth <= death, no NaN)"
                )));
    }
    Ok(())
}

/// A monotone map to bins narrows the exact lower-bound search. Rounding
/// can put extra values in one bin but cannot reverse their order.
const BINS: usize = 1024;
struct Grid<'a> {
    values: &'a [f64],
    scale: f64,
    offsets: [u32; BINS + 1],
}
impl<'a> Grid<'a> {
    fn new(values: &'a [f64]) -> Self {
        let span = values[values.len() - 1] - values[0];
        let scale = BINS as f64 / span;
        let mut grid = Self {
            values,
            scale,
            offsets: [0; BINS + 1],
        };
        if scale.is_finite() && scale > 0. && values.len() >= 16 {
            for &t in values {
                let bin = grid.bin(t);
                grid.offsets[bin + 1] += 1;
            }
            for i in 0..BINS {
                grid.offsets[i + 1] += grid.offsets[i];
            }
        } else {
            grid.scale = 0.;
        }
        grid
    }
    #[inline]
    fn bin(&self, t: f64) -> usize {
        (((t - self.values[0]) * self.scale) as usize).min(BINS - 1)
    }
    #[inline]
    fn lower(&self, t: f64) -> usize {
        if self.scale == 0. {
            return self.values.partition_point(|&v| v < t);
        }
        let bin = self.bin(t);
        let i = self.offsets[bin] as usize;
        let j = self.offsets[bin + 1] as usize;
        // Most bins have at most two queries. Any extra query read
        // here belongs to a later bin, so it is strictly above t.
        if j - i <= 2 && i + 1 < self.values.len() {
            return i + usize::from(self.values[i] < t) + usize::from(self.values[i + 1] < t);
        }
        i + self.values[i..j].partition_point(|&v| v < t)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const INF: f64 = f64::INFINITY;

    #[test]
    fn bins_match_binary_search_including_extremes_and_empty_bins() {
        let mut grid = vec![-1., -0., 0., 0., f64::from_bits(1)];
        grid.extend((1..=2000).map(|i| f64::from(i * i) / 4_000_000.));
        for _ in 0..3 {
            let bounds = Grid::new(&grid);
            for &t in &grid {
                for x in [t, -t, t + f64::EPSILON, t - f64::EPSILON, -INF, INF] {
                    assert_eq!(bounds.lower(x), grid.partition_point(|&v| v < x));
                }
            }
            grid.push(f64::MAX);
        }
    }

    #[test]
    fn counts_match_directly_on_large_and_unordered_diagrams() {
        let mut pairs = vec![];
        for i in 0..4096 {
            let b = f64::from(i % 43) / 43.0;
            let d = if i % 5 == 0 {
                INF
            } else {
                b + f64::from(i % 11) / 11.0
            };
            pairs.extend([b, d]);
        }
        pairs.extend([-INF, -INF, -INF, 0., -0., 0., -0., INF, INF, INF]);
        let sizes = [0, 4096, pairs.len() - 4096];
        let mut grid: Vec<_> = (0..257).map(|i| f64::from(i % 97) / 97.).collect();
        grid.extend([-INF, -0., 0., INF, INF]);
        for pass in 0..5 {
            match pass {
                1 => grid.sort_by(f64::total_cmp),
                2 => grid.reverse(),
                3 => grid.truncate(1),
                4 => grid.clear(),
                _ => {}
            }
            let result = betti_curves(&pairs, &sizes, &grid).unwrap();
            let mut want = vec![];
            let mut at = 0;
            for length in sizes {
                let slice = &pairs[at..at + length];
                at += length;
                for &t in &grid {
                    want.push(
                        slice
                            .chunks_exact(2)
                            .filter(|p| p[0] <= t && (t < p[1] || p[1] == INF))
                            .count() as u32,
                    );
                }
            }
            assert_eq!(result, want);
        }
        pairs[8190] = f64::NAN;
        for grid in [&[][..], &[0.], &[0., 1.]] {
            assert!(
                matches!(betti_curves(&pairs,&sizes,grid),Err(Error::InvalidInput(message)) if message.contains("dimension 2, pair 2047"))
            );
        }
    }

    #[test]
    fn counts_at_the_ends() {
        let pairs = [0.0, 1.0, 0.0, INF, 0.5, 2.0];
        let grid = [-1.0, 0.0, 0.5, 1.0, 2.0, INF, -INF];
        let out = betti_curves(&pairs, &[4, 2], &grid).unwrap();
        assert_eq!(out, vec![0, 2, 2, 1, 1, 1, 0, 0, 0, 1, 1, 0, 0, 0]);
    }

    #[test]
    fn infinite_births_and_signed_zeros() {
        // (+inf, +inf) is alive at +inf only; (-inf, -inf) never.
        let pairs = [0.0, INF, INF, INF, -INF, -INF, -0.0, 0.0];
        let out = betti_curves(&pairs, &[8], &[-INF, -0.0, 0.0, 1e308, INF]).unwrap();
        assert_eq!(out, vec![0, 1, 1, 1, 2]);
    }

    #[test]
    fn against_counting_every_pair() {
        let mut s = 0x1234_5678_9abc_def1u64;
        let mut rand = move || {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            s
        };
        for case in 0..200 {
            let dims = case % 4;
            let mut pairs = Vec::new();
            let mut sizes = Vec::new();
            for _ in 0..dims {
                let m = (rand() % 12) as usize;
                for _ in 0..m {
                    let b = (rand() % 9) as f64 / 4.0;
                    let d = if rand() % 5 == 0 {
                        INF
                    } else {
                        b + (rand() % 5) as f64 / 4.0
                    };
                    pairs.extend([b, d]);
                }
                sizes.push(2 * m);
            }
            let grid: Vec<f64> = (0..(case % 17))
                .map(|_| (rand() % 14) as f64 / 4.0 - 0.5)
                .collect();
            let out = betti_curves(&pairs, &sizes, &grid).unwrap();
            let mut at = 0;
            for (k, &s) in sizes.iter().enumerate() {
                for (i, &t) in grid.iter().enumerate() {
                    let want = pairs[at..at + s]
                        .chunks_exact(2)
                        .filter(|p| p[0] <= t && t < p[1] || p[0] <= t && p[1] == INF)
                        .count();
                    assert_eq!(out[k * grid.len() + i] as usize, want, "case {case}");
                }
                at += s;
            }
        }
    }

    #[test]
    fn refusals() {
        assert_eq!(
            betti_curves(&[0.0, 1.0], &[3], &[0.0]).unwrap_err(),
            Error::InvalidInput(
                "dimension 0 must hold [birth, death] pairs (an even length), got length 3".into()
            )
        );
        assert_eq!(
            betti_curves(&[0.0, 1.0], &[4], &[0.0]).unwrap_err(),
            Error::InvalidInput("the dimensions' sizes add up to 4, but there are 2 values".into())
        );
        assert_eq!(betti_curves(&[1.0, 0.0], &[2], &[0.0]).unwrap_err(), Error::InvalidInput("dimension 0, pair 0 = (1, 0) is not a persistence pair (need birth <= death, no NaN)".into()));
        assert_eq!(betti_curves(&[f64::NAN, 0.0], &[2], &[0.0]).unwrap_err(), Error::InvalidInput("dimension 0, pair 0 = (NaN, 0) is not a persistence pair (need birth <= death, no NaN)".into()));
        assert_eq!(
            betti_curves(&[0.0, 1.0], &[2], &[f64::NAN]).unwrap_err(),
            Error::InvalidInput("grid[0] is NaN".into())
        );
        assert_eq!(betti_curves(&[], &[], &[0.0]).unwrap(), Vec::<u32>::new());
        assert_eq!(
            betti_curves(&[], &[0, 0], &[0.0, 1.0]).unwrap(),
            vec![0, 0, 0, 0]
        );
    }
}
