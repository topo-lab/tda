//! Farthest-point sampling, ported from
//! `archive/cpp:test/native/sampling.hpp` (the oracle, archived since
//! 2026-10-16, its recorded
//! outputs in `tests/fixtures/geometry_witness/`), itself an edited port of
//! GUDHI 3.11.0's `choose_n_farthest_points`
//! (include/gudhi/choose_n_farthest_points.h; Siargey Kachanovich and Marc
//! Glisse, Copyright (C) 2016 Inria; MIT). GUDHI's licence, which applies to
//! this port:
//!
//! ```text
//! MIT License
//!
//! Copyright (c) 2014-2019 The GUDHI developers.
//!
//! Permission is hereby granted, free of charge, to any person obtaining a
//! copy of this software and associated documentation files (the
//! "Software"), to deal in the Software without restriction, including
//! without limitation the rights to use, copy, modify, merge, publish,
//! distribute, sublicense, and/or sell copies of the Software, and to permit
//! persons to whom the Software is furnished to do so, subject to the
//! following conditions:
//!
//! The above copyright notice and this permission notice shall be included
//! in all copies or substantial portions of the Software.
//!
//! THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS
//! OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
//! MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN
//! NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM,
//! DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR
//! OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE
//! USE OR OTHER DEALINGS IN THE SOFTWARE.
//! ```
//!
//! The greedy permutation (T. F. Gonzalez, Theoret. Comput. Sci. 38, 1985):
//! the first landmark is the starting point, and each next one is a point
//! not chosen yet whose distance to the chosen set is largest; among equal
//! ones, the smallest index (since 2026-10-05; GUDHI takes the first slot of
//! its table). Distances are squared, `(point - landmark)` per coordinate,
//! summed in coordinate order, and a point's distance to the chosen set is
//! lowered with every new landmark. The table of the points not chosen yet
//! is GUDHI's swap-remove table, with the coordinates stored by axis.

use super::dist2;
use crate::Error;

/// One round over the slots `0..size`: lower each slot's distance by its
/// distance to `latest`, return the slot of the largest (smallest index on a
/// tie). `D` is the dimension, or 0 for `dim`.
#[inline(always)]
fn round<const D: usize>(
    coords: &[f64],
    stride: usize,
    size: usize,
    dim: usize,
    latest: &[f64],
    dist_to_l: &mut [f64],
    index: &[u32],
) -> usize {
    let dims = if D > 0 { D } else { dim };
    let mut best = 0usize;
    let mut best_dist = 0.0f64;
    for r in 0..size {
        let mut d2 = 0.0f64;
        for d in 0..dims {
            let diff = coords[d * stride + r] - latest[d];
            d2 += diff * diff;
        }
        let mut di = dist_to_l[r];
        if d2 < di {
            di = d2;
            dist_to_l[r] = d2;
        }
        if r == 0 || di > best_dist || (di == best_dist && index[r] < index[best]) {
            best_dist = di;
            best = r;
        }
    }
    best
}

/// Indices of `n_landmarks` points (clamped to the number of points) chosen
/// by farthest-point sampling from `starting_point`.
pub fn choose_n_farthest_points(
    pts: &[f64],
    dim: usize,
    n_landmarks: usize,
    starting_point: usize,
) -> Result<Vec<u32>, Error> {
    if dim == 0 || pts.len() % dim != 0 {
        return Err(Error::InvalidInput(
            "choose_n_farthest_points: pts must be a multiple of dim".into(),
        ));
    }
    let n = pts.len() / dim;
    if starting_point >= n {
        return Err(Error::InvalidInput(
            "choose_n_farthest_points: starting_point out of range".into(),
        ));
    }
    let final_size = n_landmarks.min(n);
    let point = |i: usize| &pts[i * dim..(i + 1) * dim];
    let mut landmarks: Vec<u32> = memory_phase::capacity_vec!(final_size, (final_size) as u64);
    if final_size == 0 {
        return Ok(landmarks);
    }
    landmarks.push(starting_point as u32);
    if final_size == 1 {
        return Ok(landmarks);
    }
    // One slot per point not chosen yet: its index, its coordinates (by
    // axis) and its distance to the chosen set. The slot order decides
    // nothing: a tie goes to the smallest point index.
    let mut coords = memory_phase::capacity_repeat!(0.0f64, n * dim, (n) as u64 * (dim) as u64);
    let mut dist_to_l = memory_phase::capacity_repeat!(0.0f64, n, (n) as u64);
    let mut index = memory_phase::capacity_repeat!(0u32, n, (n) as u64);
    let mut size = 0usize;
    for i in 0..n {
        if i == starting_point {
            continue;
        }
        for d in 0..dim {
            coords[d * n + size] = point(i)[d];
        }
        dist_to_l[size] = dist2(point(i), point(starting_point));
        index[size] = i as u32;
        size += 1;
    }
    let mut latest = starting_point;
    for _ in 1..final_size {
        let at = point(latest);
        let r = match dim {
            1 => round::<1>(&coords, n, size, dim, at, &mut dist_to_l, &index),
            2 => round::<2>(&coords, n, size, dim, at, &mut dist_to_l, &index),
            3 => round::<3>(&coords, n, size, dim, at, &mut dist_to_l, &index),
            _ => round::<0>(&coords, n, size, dim, at, &mut dist_to_l, &index),
        };
        latest = index[r] as usize;
        landmarks.push(latest as u32);
        size -= 1;
        if r != size {
            index[r] = index[size];
            dist_to_l[r] = dist_to_l[size];
            for d in 0..dim {
                coords[d * n + r] = coords[d * n + size];
            }
        }
    }
    Ok(landmarks)
}

/// For each point (witness), every landmark as (landmark id, squared
/// distance), ascending by distance, ties by landmark id; landmark ids are
/// positions in `landmarks`. The reference of the witness builder's lazy rows.
pub fn nearest_landmark_table(
    pts: &[f64],
    dim: usize,
    landmarks: &[u32],
) -> Result<Vec<Vec<(u32, f64)>>, Error> {
    if dim == 0 || pts.len() % dim != 0 {
        return Err(Error::InvalidInput(
            "nearest_landmark_table: pts must be a multiple of dim".into(),
        ));
    }
    let n = pts.len() / dim;
    if let Some(&lm) = landmarks.iter().find(|&&lm| lm as usize >= n) {
        return Err(Error::InvalidInput(format!(
            "nearest_landmark_table: landmark index {lm} out of range for {n} point(s)"
        )));
    }
    let mut table = memory_phase::capacity_vec!(n, (n) as u64);
    for w in 0..n {
        let q = &pts[w * dim..(w + 1) * dim];
        let mut row: Vec<(u32, f64)> =
            memory_phase::capacity_collect!(landmarks.iter().enumerate().map(|(k, &lm)| {
                (
                    k as u32,
                    dist2(q, &pts[lm as usize * dim..(lm as usize + 1) * dim]),
                )
            }));
        // Stable by distance: ties keep the landmark order.
        row.sort_by(|a, b| a.1.partial_cmp(&b.1).unwrap_or(core::cmp::Ordering::Equal));
        table.push(row);
    }
    Ok(table)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The definition, by brute force: each next landmark has the largest
    /// distance to the chosen set, the smallest index among equal ones.
    fn reference(pts: &[f64], dim: usize, k: usize) -> Vec<u32> {
        let n = pts.len() / dim;
        let mut chosen = vec![0u32];
        while chosen.len() < k.min(n) {
            let mut best: Option<(f64, usize)> = None;
            for i in 0..n {
                if chosen.contains(&(i as u32)) {
                    continue;
                }
                let d = chosen
                    .iter()
                    .map(|&c| {
                        dist2(
                            &pts[i * dim..(i + 1) * dim],
                            &pts[c as usize * dim..(c as usize + 1) * dim],
                        )
                    })
                    .fold(f64::INFINITY, f64::min);
                if best.is_none_or(|(bd, _)| d > bd) {
                    best = Some((d, i));
                }
            }
            chosen.push(best.unwrap().1 as u32);
        }
        chosen
    }

    #[test]
    fn greedy_permutation_with_ties_to_the_smallest_index() {
        // A 6 x 6 grid (ties everywhere), repeated points, and a line.
        let mut grid = Vec::new();
        for i in 0..36 {
            grid.extend_from_slice(&[(i % 6) as f64, (i / 6) as f64]);
        }
        let mut doubled = Vec::new();
        for i in 0..10 {
            let p = [(i * 7 % 5) as f64, (i * 3 % 4) as f64, 0.5];
            doubled.extend_from_slice(&p);
            doubled.extend_from_slice(&p);
        }
        let line: Vec<f64> = (0..20).map(|i| ((i * 13) % 20) as f64).collect();
        for (pts, dim) in [(&grid, 2usize), (&doubled, 3), (&line, 1)] {
            let n = pts.len() / dim;
            for k in 1..=n + 2 {
                assert_eq!(
                    choose_n_farthest_points(pts, dim, k, 0).unwrap(),
                    reference(pts, dim, k)
                );
            }
        }
    }

    #[test]
    fn refusals() {
        assert!(choose_n_farthest_points(&[0.0; 3], 2, 1, 0).is_err());
        assert!(choose_n_farthest_points(&[0.0; 4], 2, 1, 2).is_err());
        assert!(choose_n_farthest_points(&[0.0; 4], 2, 0, 0)
            .unwrap()
            .is_empty());
        assert!(nearest_landmark_table(&[0.0; 4], 2, &[2]).is_err());
    }
}
