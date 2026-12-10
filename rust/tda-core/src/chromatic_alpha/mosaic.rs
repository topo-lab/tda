//! Gift wrapping on the lower hull of the colour lift. Subtracting one
//! vertex per colour eliminates the colour coordinates from each determinant.
//! A facet pivot is a ray along a dual Voronoi edge in the original space.
use super::arithmetic::{det, diff, dot, Number, Vector};
use super::{Cloud, Key, END};
use crate::geometry::exact_int::Int;
use crate::Error;
use std::collections::HashSet;

pub(super) type Pair = (u32, u32);
type Pairs = Vec<Pair>;

pub(super) fn constraints(key: &[u32], colors: &[usize]) -> (Vec<u32>, Pairs) {
    let mut reps = Vec::with_capacity(4);
    let mut rows = Vec::with_capacity(3);
    for &i in key {
        if let Some(&a) = reps
            .iter()
            .find(|&&a| colors[a as usize] == colors[i as usize])
        {
            rows.push((a, i));
        } else {
            reps.push(i);
        }
    }
    (reps, rows)
}

// det([R; (q-p)]) and det([R | squared height differences]). In the
// latter case the last row's height has coefficient det(R without it).
fn polynomial<N: Number>(
    point: impl Fn(u32) -> Vector<N>,
    pairs: &[Pair],
    axes: &[usize],
    heights: bool,
    infinitesimal: Option<u32>,
) -> N {
    let mut rows: [Vector<N>; 4] = Default::default();
    for (i, &(a, b)) in pairs.iter().enumerate() {
        rows[i] = diff(&point(b), &point(a));
    }
    if !heights {
        return det(&rows, axes);
    }
    let mut sum = N::default();
    let mut origin = point(pairs[0].0);
    for (j, coordinate) in origin.iter_mut().enumerate() {
        if !axes.contains(&j) {
            *coordinate = N::default();
        }
    }
    for (i, &(a, b)) in pairs.iter().enumerate() {
        let h = if let Some(id) = infinitesimal {
            if id == b {
                N::one()
            } else if id == a {
                N::default().minus(&N::one())
            } else {
                continue;
            }
        } else {
            let pa = diff(&point(a), &origin);
            let pb = diff(&point(b), &origin);
            let s = std::array::from_fn(|j| pa[j].plus(&pb[j]));
            dot(&rows[i], &s)
        };
        let mut minor: [Vector<N>; 3] = Default::default();
        for (dst, src) in minor.iter_mut().zip(
            rows[..pairs.len()]
                .iter()
                .enumerate()
                .filter(|(j, _)| *j != i)
                .map(|(_, r)| r),
        ) {
            *dst = src.clone();
        }
        let term = det(&minor, axes).times(&h);
        sum = if (pairs.len() - 1 - i) % 2 == 0 {
            sum.plus(&term)
        } else {
            sum.minus(&term)
        };
    }
    sum
}

impl Cloud {
    fn sign(&self, pairs: &[Pair], axes: &[usize], height: bool) -> i32 {
        let approx = polynomial(|i| self.approx(i), pairs, axes, height, None);
        if let Some(sign) = approx.sign() {
            return sign;
        }
        let exact = |tie| polynomial::<Int>(|i| self.exact(i), pairs, axes, height, tie).signum();
        let sign = exact(None);
        if sign != 0 || !height {
            return sign;
        }
        // Raise heights by infinitesimals in decreasing lexicographic order,
        // as in the ordinary alpha triangulation. A colour is a final key.
        let mut sites: Vec<_> = pairs.iter().flat_map(|&(a, b)| [a, b]).collect();
        sites.sort_unstable_by(|&a, &b| self.priority(a, b));
        sites.dedup();
        sites
            .into_iter()
            .map(|i| exact(Some(i)))
            .find(|&s| s != 0)
            .unwrap_or(0)
    }

    /// Add the first bisector hit in the specified direction. For the same
    /// side of a ridge, a site inside the current stack ends the ray sooner.
    fn pivot(&self, base: &[u32], axes: &[usize], side: i32, all: bool) -> Option<u32> {
        let (reps, mut pairs) = constraints(base, &self.colors);
        let mut best = None;
        for a in reps {
            let candidates = if all {
                &self.groups[self.colors[a as usize]]
            } else {
                &self.neighbors[a as usize]
            };
            for &b in candidates {
                if base.contains(&b) {
                    continue;
                }
                pairs.push((a, b));
                let orientation = self.sign(&pairs, axes, false);
                pairs.pop();
                if orientation != side {
                    continue;
                }
                if let Some((best_a, best_b)) = best {
                    pairs.push((best_a, best_b));
                    pairs.push((a, b));
                    let inside = self.sign(&pairs, axes, true) * side < 0;
                    pairs.truncate(pairs.len() - 2);
                    if !inside {
                        continue;
                    }
                }
                best = Some((a, b));
            }
        }
        best.map(|(_, b)| b)
    }

    pub(super) fn mosaic(&self) -> Result<Vec<Key>, Error> {
        if self.dim == 2 && self.groups.len() == 2 {
            // The two colour coordinates are exactly 0 and 1. The paper's
            // lift therefore uses the existing exact 3D predicate unchanged.
            let lifted: Vec<_> = self
                .points
                .iter()
                .zip(&self.colors)
                .flat_map(|(p, &c)| [p[0], p[1], c as f64, 0.])
                .collect();
            let tri = crate::triangulation::regular_triangulation_3d(&lifted, Default::default())?;
            if !tri.tets.is_empty() {
                return Ok(tri
                    .tets
                    .into_iter()
                    .map(|mut t| {
                        t.sort_unstable();
                        [t[0], t[1], t[2], t[3], END, END]
                    })
                    .collect());
            }
        }
        // Restrict centres to successively larger coordinate subspaces. An
        // independent column survives exactly when a ray gains a bisector.
        let mut seed: Vec<u32> = self
            .groups
            .iter()
            .map(|g| {
                *g.iter()
                    .min_by(|&&a, &&b| {
                        let p = [(a, b)];
                        self.sign(&p, &[], true).cmp(&0).reverse()
                    })
                    .unwrap()
            })
            .collect();
        let mut axes = Vec::new();
        for j in 0..self.dim {
            axes.push(j);
            if let Some(b) = self
                .pivot(&seed, &axes, 1, true)
                .or_else(|| self.pivot(&seed, &axes, -1, true))
            {
                seed.push(b);
            } else {
                axes.pop();
            }
        }
        let size = seed.len();
        let pack = |ids: &[u32]| {
            let mut k = [END; 6];
            k[..size].copy_from_slice(ids);
            k[..size].sort_unstable();
            k
        };
        let first = pack(&seed);
        let mut cells = vec![first];
        let mut seen = HashSet::from([first]);
        let mut visited_ridges = HashSet::new();
        let mut index = 0;
        while index < cells.len() {
            let cell = cells[index];
            index += 1;
            for drop in 0..size {
                let old = cell[drop];
                let mut ridge = cell;
                ridge.copy_within(drop + 1..size, drop);
                ridge[size - 1] = END;
                let base = &ridge[..size - 1];
                let Some(&a) = base
                    .iter()
                    .find(|&&i| self.colors[i as usize] == self.colors[old as usize])
                else {
                    continue;
                };
                if visited_ridges.remove(&ridge) {
                    continue;
                }
                let (_, mut pairs) = constraints(base, &self.colors);
                pairs.push((a, old));
                let side = -self.sign(&pairs, &axes, false);
                if let Some(b) = self.pivot(base, &axes, side, false) {
                    visited_ridges.insert(ridge);
                    ridge[size - 1] = b;
                    ridge[..size].sort_unstable();
                    if seen.insert(ridge) {
                        cells.push(ridge);
                    }
                }
            }
        }
        Ok(cells)
    }
}
