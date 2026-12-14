//! Betti numbers and curves read off a persistence diagram.
//!
//! The Betti number of dimension `k` at `t` is the number of pairs of `H_k`
//! with `birth <= t < death`, an essential class (`death = +inf`) counted at
//! every `t >= birth`, `t = +inf` included: the rank of `H_k` of the complex
//! of the cells valued `<= t`. It is computed as (the number of births
//! `<= t`) minus (the number of finite deaths `<= t`), each by binary search
//! in the sorted births and finite deaths of the dimension. A count does not
//! depend on how the work is ordered. The oracle is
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
    let mut at = 0usize;
    let mut births = Vec::new();
    let mut deaths = Vec::new();
    for (k, &s) in sizes.iter().enumerate() {
        let dim = &pairs[at..at + s];
        births.clear();
        deaths.clear();
        for (j, p) in dim.chunks_exact(2).enumerate() {
            let (b, d) = (p[0], p[1]);
            if !(b <= d) {
                return Err(Error::InvalidInput(format!(
                    "dimension {k}, pair {j} = ({b}, {d}) is not a persistence pair (need birth <= death, no NaN)"
                )));
            }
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

#[cfg(test)]
mod tests {
    use super::*;

    const INF: f64 = f64::INFINITY;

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
