//! Gift wrapping on the lower hull of the colour lift. Subtracting one
//! vertex per colour eliminates the colour coordinates from each determinant.
//! A facet pivot is a ray along a dual Voronoi edge in the original space.
use super::arithmetic::{cross, det, diff, dot, Ball, Number, Vector};
use super::{Cloud, Key, END};
use crate::geometry::exact_int::Int;
use crate::Error;
use std::collections::HashSet;

pub(super) type Pair = (u32, u32);

// At most four colours and three spatial constraints; the power test
// appends one extra row. Keep the small predicate inputs on the stack.
pub(super) fn constraints<'a>(
    key: &[u32],
    colors: &[usize],
    reps: &'a mut [u32; 4],
    rows: &mut [Pair; 4],
) -> (&'a [u32], usize) {
    let (mut count, mut n) = (0, 0);
    for &i in key {
        if let Some(&a) = reps[..count]
            .iter()
            .find(|&&a| colors[a as usize] == colors[i as usize])
        {
            rows[n] = (a, i);
            n += 1;
        } else {
            reps[count] = i;
            count += 1;
        }
    }
    (&reps[..count], n)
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
        let mut sites = [0; 4];
        let mut pairs = [(0, 0); 4];
        let (reps, n) = constraints(base, &self.colors, &mut sites, &mut pairs);
        // The first rows are fixed along this ray. Their cofactors give a
        // common normal for every candidate orientation. An uncertain dot
        // product falls back to the original certified predicate.
        let row = |i: usize| diff(&self.approx(pairs[i].1), &self.approx(pairs[i].0));
        let mut normal = [Ball::default(); 3];
        match *axes {
            [x] => normal[x] = Ball::one(),
            [x, y] => {
                let a = row(0);
                normal[x] = Ball::default().minus(&a[y]);
                normal[y] = a[x];
            }
            [0, 1, 2] => normal = cross(&row(0), &row(1)),
            _ => unreachable!("a pivot ray has one through three independent axes"),
        }
        let mut best = None;
        for &a in reps {
            let origin = self.approx(a);
            let mut blocks = self.candidates(a, all);
            while let Some(candidates) = blocks.next(|bounds| {
                if dot(&normal, &diff(&bounds, &origin)).sign() == Some(-side) {
                    return true;
                }
                let Some((best_a, best_b)) = best else {
                    return false;
                };
                pairs[n] = (best_a, best_b);
                pairs[n + 1] = (a, END);
                let point = |i| if i == END { bounds } else { self.approx(i) };
                polynomial(point, &pairs[..n + 2], axes, true, None).sign() == Some(side)
            }) {
                for &b in candidates {
                    if base.contains(&b) {
                        continue;
                    }
                    let orientation = dot(&normal, &diff(&self.approx(b), &origin))
                        .sign()
                        .unwrap_or_else(|| {
                            pairs[n] = (a, b);
                            self.sign(&pairs[..=n], axes, false)
                        });
                    if orientation != side {
                        continue;
                    }
                    if let Some((best_a, best_b)) = best {
                        pairs[n] = (best_a, best_b);
                        pairs[n + 1] = (a, b);
                        let inside = self.sign(&pairs[..n + 2], axes, true) * side < 0;
                        if !inside {
                            continue;
                        }
                    }
                    best = Some((a, b));
                }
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
            match crate::triangulation::regular_triangulation_3d(&lifted, Default::default()) {
                Ok(tri) if !tri.tets.is_empty() => {
                    return Ok(tri
                        .tets
                        .into_iter()
                        .map(|mut t| {
                            t.sort_unstable();
                            [t[0], t[1], t[2], t[3], END, END]
                        })
                        .collect());
                }
                Ok(_) | Err(Error::InvalidInput(_)) => {} // Flat or beyond the lift accelerator's exponent range.
                Err(e) => return Err(e),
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
                let mut pairs = [(0, 0); 4];
                let (_, n) = constraints(base, &self.colors, &mut [0; 4], &mut pairs);
                pairs[n] = (a, old);
                let side = -self.sign(&pairs[..=n], &axes, false);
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn spatial_blocks_preserve_pivots_and_empty_stack_checks() {
        let mut state = 105u64;
        let points: Vec<_> = (0..3 * 80)
            .map(|_| {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                (state >> 11) as f64 / (1u64 << 53) as f64
            })
            .collect();
        let labels: Vec<_> = (0..80).map(|i| i % 2).collect();
        let graph = Cloud::new(&points, 3, &labels).unwrap();
        let mut indexed = Cloud::new(&points, 3, &labels).unwrap();
        for row in &mut indexed.neighbors {
            row.clear();
        }
        for (color, ids) in indexed.groups.iter().enumerate() {
            super::super::SiteBlock::index(
                &indexed.points,
                &mut ids.clone(),
                &mut indexed.fallback[color],
            );
        }
        let mut visits = 0;
        assert!(indexed
            .candidates(0, false)
            .next(|_| {
                visits += 1;
                true
            })
            .is_none());
        assert_eq!(visits, 1, "rejecting the root skips both subtrees");
        let expected: HashSet<_> = graph.mosaic().unwrap().into_iter().collect();
        assert_eq!(expected, indexed.mosaic().unwrap().into_iter().collect());
        let mut faces = HashSet::new();
        for cell in expected {
            let size = cell.iter().take_while(|&&v| v != END).count();
            for mask in 1..1 << size {
                let face: Vec<_> = (0..size)
                    .filter(|&j| mask & (1 << j) != 0)
                    .map(|j| cell[j])
                    .collect();
                if faces.insert(face.clone()) {
                    assert_eq!(
                        graph.birth(&face, f64::INFINITY, false),
                        indexed.birth(&face, f64::INFINITY, false)
                    );
                }
            }
        }
    }

    // Direct integer determinant on unreduced lifted coordinates. Sizes are
    // at most seven here; small coordinates keep all minors inside i128.
    fn determinant(rows: &[Vec<i128>]) -> i128 {
        if rows.len() == 1 {
            return rows[0][0];
        }
        rows[0]
            .iter()
            .enumerate()
            .filter(|(_, x)| **x != 0)
            .map(|(j, x)| {
                let minor: Vec<Vec<_>> = rows[1..]
                    .iter()
                    .map(|r| {
                        r.iter()
                            .enumerate()
                            .filter_map(|(k, &y)| (j != k).then_some(y))
                            .collect()
                    })
                    .collect();
                let sign = if j % 2 == 0 { 1 } else { -1 };
                sign * x * determinant(&minor)
            })
            .sum()
    }

    #[test]
    fn orientation_parity_and_power_against_unreduced_determinants() {
        let mut seed = 240u64;
        let mut draw = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            (seed >> 32) as usize
        };
        for d in 2..=3 {
            for c in 1..=6 - d {
                for _ in 0..48 {
                    let n = d + c;
                    let points: Vec<[i32; 3]> = (0..=n)
                        .map(|_| {
                            std::array::from_fn(
                                |j| if j < d { (draw() % 17) as i32 - 8 } else { 0 },
                            )
                        })
                        .collect();
                    let mut colors: Vec<usize> = (0..=n).map(|i| i % c).collect();
                    for j in (1..n).rev() {
                        colors.swap(j, draw() % (j + 1));
                    }
                    colors[n] = draw() % c;
                    let key: Vec<u32> = (0..n as u32).collect();
                    let mut sites = [0; 4];
                    let mut buf = [(0, 0); 4];
                    let (reps, nrows) = constraints(&key, &colors, &mut sites, &mut buf);
                    let mut pairs = buf[..nrows].to_vec();
                    let mut permutation: Vec<_> = pairs.iter().map(|&(_, v)| v).collect();
                    for label in (1..c).chain([0]) {
                        permutation
                            .push(*reps.iter().find(|&&v| colors[v as usize] == label).unwrap());
                    }
                    let inversions: usize = permutation
                        .iter()
                        .enumerate()
                        .map(|(i, v)| permutation[..i].iter().filter(|w| *w > v).count())
                        .sum();
                    let parity = if inversions % 2 == 0 { 1 } else { -1 };
                    let axes: Vec<_> = (0..d).collect();
                    let point =
                        |i: u32| points[i as usize].map(|v| Int::from_f64_at(f64::from(v), 0));
                    let orientation = polynomial(point, &pairs, &axes, false, None).signum();
                    let lifted = |i: usize, height: bool| {
                        let mut row: Vec<i128> =
                            points[i][..d].iter().map(|&x| i128::from(x)).collect();
                        row.extend((1..c).map(|j| i128::from(colors[i] == j)));
                        if height {
                            row.push(row.iter().map(|x| x * x).sum());
                        }
                        row.push(1);
                        row
                    };
                    let direct = determinant(&(0..n).map(|i| lifted(i, false)).collect::<Vec<_>>());
                    assert_eq!(parity * orientation, direct.signum() as i32);
                    let a = *reps
                        .iter()
                        .find(|&&v| colors[v as usize] == colors[n])
                        .unwrap();
                    pairs.push((a, n as u32));
                    let power = polynomial(point, &pairs, &axes, true, None).signum();
                    let sphere = determinant(&(0..=n).map(|i| lifted(i, true)).collect::<Vec<_>>());
                    assert_eq!(-parity * power, sphere.signum() as i32);
                }
            }
        }
    }
}
