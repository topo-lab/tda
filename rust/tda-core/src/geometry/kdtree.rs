//! A kd-tree over flat coordinates: exact k-nearest-neighbour and range
//! queries by squared Euclidean distance, ties broken by point index.
// Follows Bentley (CACM 18(9), 1975) with bucket leaves as in
// Friedman, Bentley and Finkel (ACM TOMS 3(3), 1977).
//!
//! * Build: median split on an axis cycling with depth, the median by rank in
//!   the order (coordinate, index), so the tree's shape is a function of the
//!   (coordinate, index) pairs; leaves of up to 16 points; the points copied
//!   in leaf order.
//! * k nearest: the `k` smallest (squared distance, index) pairs in that
//!   order. That answer is unique, so the tree decides only the cost; the far
//!   side of a split is explored when its plane is at distance `<=` the
//!   current worst (on equality too: a far point at exactly the worst
//!   distance may still win the tie on its index).
//! * Range: every point with `dist2 <= r * r`, sorted by (squared distance,
//!   index).
//!
//! A distance is `(point - query)` per coordinate, squared, summed in
//! coordinate order: the bits of `(query - point)` too. Any dimension `>= 1`;
//! 2 and 3 run on code specialised to them.
//! Coordinates, queries and radii must be finite (refused otherwise);
//! magnitudes beyond about 1e150 overflow the squared distances to `+inf`,
//! which is not refused.

use crate::Error;

const LEAF: usize = 16;

#[derive(Clone, Copy, Debug)]
struct Node {
    split: f64,
    /// Leaf: first point (leaf order); internal: left child.
    first: usize,
    /// Leaf: one past its last point; internal: right child.
    second: usize,
    /// Splitting axis, or `usize::MAX` for a leaf.
    axis: usize,
}

const LEAF_AXIS: usize = usize::MAX;

/// A query hit: the point's index in the input and its squared distance.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Neighbor {
    /// Index of the point in the input.
    pub index: usize,
    /// Squared distance to the query.
    pub dist2: f64,
}

/// Coordinates are finite. Squared distances may also be +infinity.
/// Signed zero is a tie before comparing the original point indices.
#[inline]
pub(super) fn compare_key(x: f64, i: usize, y: f64, j: usize) -> core::cmp::Ordering {
    x.partial_cmp(&y)
        .expect("validated k-d tree key")
        .then(i.cmp(&j))
}

/// Whether `a` is a strictly better neighbour than `b`: (dist2, index).
#[inline(always)]
fn better(a: &Neighbor, b: &Neighbor) -> bool {
    a.dist2 < b.dist2 || (a.dist2 == b.dist2 && a.index < b.index)
}

/// The tree. Building copies the points; the input is read only then.
#[derive(Clone, Debug, Default)]
pub struct KdTree {
    n: usize,
    dim: usize,
    perm: Vec<usize>,
    points: Vec<f64>,
    nodes: Vec<Node>,
}

impl KdTree {
    /// A tree over the `n` points of `coords` (`n * dim` values, flat).
    pub fn new(coords: &[f64], n: usize, dim: usize) -> Result<Self, Error> {
        if dim == 0 {
            return Err(Error::InvalidInput("KDTree: dim must be positive".into()));
        }
        let coords = &coords[..n * dim];
        if let Some(i) = coords.iter().position(|x| !x.is_finite()) {
            return Err(Error::InvalidInput(format!(
                "KDTree: coordinates must be finite (NaN or infinity at flat offset {i})"
            )));
        }
        let mut t = KdTree {
            n,
            dim,
            perm: memory_phase::capacity_collect!(0..n),
            points: Vec::new(),
            nodes: memory_phase::capacity_vec!(
                2 * (n / LEAF) + 2,
                2u64 * ((n) as u64 / (LEAF) as u64) + 2u64
            ),
        };
        if n > 0 {
            t.build(coords, 0, n, 0);
        }
        t.points = memory_phase::capacity_vec!(n * dim, (n) as u64 * (dim) as u64);
        for &p in &t.perm {
            t.points.extend_from_slice(&coords[p * dim..(p + 1) * dim]);
        }
        Ok(t)
    }

    /// Number of points.
    pub fn len(&self) -> usize {
        self.n
    }

    /// Whether the tree has no point.
    pub fn is_empty(&self) -> bool {
        self.n == 0
    }

    /// Dimension.
    pub fn dim(&self) -> usize {
        self.dim
    }

    fn build(&mut self, coords: &[f64], lo: usize, hi: usize, depth: usize) -> usize {
        let idx = self.nodes.len();
        self.nodes.push(Node {
            split: 0.0,
            first: lo,
            second: hi,
            axis: LEAF_AXIS,
        });
        if hi - lo <= LEAF {
            return idx;
        }
        let axis = depth % self.dim;
        let mid = lo + (hi - lo) / 2;
        let dim = self.dim;
        let coord = |p: usize| coords[p * dim + axis];
        // (coordinate, index) is a strict total order on finite coordinates.
        self.perm[lo..hi]
            .select_nth_unstable_by(mid - lo, |&a, &b| compare_key(coord(a), a, coord(b), b));
        let split = coord(self.perm[mid]);
        let left = self.build(coords, lo, mid, depth + 1);
        let right = self.build(coords, mid, hi, depth + 1);
        self.nodes[idx] = Node {
            split,
            first: left,
            second: right,
            axis,
        };
        idx
    }

    fn check_query(&self, query: &[f64]) -> Result<(), Error> {
        if let Some(c) = query[..self.dim].iter().position(|x| !x.is_finite()) {
            return Err(Error::InvalidInput(format!(
                "KDTree: query coordinates must be finite (NaN or infinity at component {c})"
            )));
        }
        Ok(())
    }

    /// The `k` nearest points to `query` (`dim` values) into `best`,
    /// ascending (dist2, index); `k > n` gives all `n`. The buffer is reused.
    pub fn knn_into(&self, query: &[f64], k: usize, best: &mut Vec<Neighbor>) -> Result<(), Error> {
        self.check_query(query)?;
        best.clear();
        let k = k.min(self.n);
        if k == 0 {
            return Ok(());
        }
        memory_phase::capacity_reserve!(best, k, (k) as u64, reserve);
        match self.dim {
            2 => self.knn_rec::<2>(0, query, k, best),
            3 => self.knn_rec::<3>(0, query, k, best),
            _ => self.knn_rec::<0>(0, query, k, best),
        }
        Ok(())
    }

    /// [`KdTree::knn_into`] into a new vector.
    pub fn knn(&self, query: &[f64], k: usize) -> Result<Vec<Neighbor>, Error> {
        let mut best = Vec::new();
        self.knn_into(query, k, &mut best)?;
        Ok(best)
    }

    /// Every point within distance `r` of `query` (`dist2 <= r * r`) into
    /// `hits`, ascending (dist2, index); none for `r < 0`.
    pub fn range_into(&self, query: &[f64], r: f64, hits: &mut Vec<Neighbor>) -> Result<(), Error> {
        self.check_query(query)?;
        if !r.is_finite() {
            return Err(Error::InvalidInput("KDTree: radius must be finite".into()));
        }
        hits.clear();
        if self.n > 0 && r >= 0.0 {
            match self.dim {
                2 => self.range_rec::<2>(0, query, r * r, hits),
                3 => self.range_rec::<3>(0, query, r * r, hits),
                _ => self.range_rec::<0>(0, query, r * r, hits),
            }
        }
        // (dist2, index) is a strict total order on the hits (finite or +inf
        // distances, distinct indices).
        hits.sort_unstable_by(|a, b| compare_key(a.dist2, a.index, b.dist2, b.index));
        Ok(())
    }

    /// [`KdTree::range_into`] into a new vector.
    pub fn range(&self, query: &[f64], r: f64) -> Result<Vec<Neighbor>, Error> {
        let mut hits = Vec::new();
        self.range_into(query, r, &mut hits)?;
        Ok(hits)
    }

    /// Squared distance of leaf slot `i` to `q`; `D` is the dimension, or 0
    /// for `self.dim`.
    #[inline(always)]
    fn dist2<const D: usize>(&self, i: usize, q: &[f64]) -> f64 {
        let dim = if D > 0 { D } else { self.dim };
        let p = &self.points[i * dim..(i + 1) * dim];
        let mut s = 0.0f64;
        for c in 0..dim {
            let d = p[c] - q[c];
            s += d * d;
        }
        s
    }

    fn knn_rec<const D: usize>(
        &self,
        node_idx: usize,
        q: &[f64],
        k: usize,
        best: &mut Vec<Neighbor>,
    ) {
        let node = self.nodes[node_idx];
        if node.axis == LEAF_AXIS {
            for i in node.first..node.second {
                let cand = Neighbor {
                    index: self.perm[i],
                    dist2: self.dist2::<D>(i, q),
                };
                let mut at;
                if best.len() < k {
                    at = best.len();
                    best.push(cand);
                } else if better(&cand, &best[k - 1]) {
                    at = k - 1;
                } else {
                    continue;
                }
                while at > 0 && better(&cand, &best[at - 1]) {
                    best[at] = best[at - 1];
                    at -= 1;
                }
                best[at] = cand;
            }
            return;
        }
        let diff = q[node.axis] - node.split;
        let (near, far) = if diff < 0.0 {
            (node.first, node.second)
        } else {
            (node.second, node.first)
        };
        self.knn_rec::<D>(near, q, k, best);
        // Explore on equality: see the module documentation.
        if best.len() < k || diff * diff <= best[best.len() - 1].dist2 {
            self.knn_rec::<D>(far, q, k, best);
        }
    }

    fn range_rec<const D: usize>(
        &self,
        node_idx: usize,
        q: &[f64],
        r2: f64,
        hits: &mut Vec<Neighbor>,
    ) {
        let node = self.nodes[node_idx];
        if node.axis == LEAF_AXIS {
            for i in node.first..node.second {
                let d2 = self.dist2::<D>(i, q);
                if d2 <= r2 {
                    hits.push(Neighbor {
                        index: self.perm[i],
                        dist2: d2,
                    });
                }
            }
            return;
        }
        let diff = q[node.axis] - node.split;
        let (near, far) = if diff < 0.0 {
            (node.first, node.second)
        } else {
            (node.second, node.first)
        };
        self.range_rec::<D>(near, q, r2, hits);
        if diff * diff <= r2 {
            self.range_rec::<D>(far, q, r2, hits);
        }
    }
}

/// The `k` nearest of `n` points (flat, `dim` each) to `query` by a full
/// scan: ascending (dist2, index), the kd-tree's answer. For small clouds
/// and as the tests' reference.
pub fn knn_scan(coords: &[f64], n: usize, dim: usize, query: &[f64], k: usize) -> Vec<Neighbor> {
    let mut all: Vec<Neighbor> = memory_phase::capacity_collect!((0..n).map(|i| {
        let p = &coords[i * dim..(i + 1) * dim];
        let mut s = 0.0f64;
        for c in 0..dim {
            let d = p[c] - query[c];
            s += d * d;
        }
        Neighbor { index: i, dist2: s }
    }));
    // Insertion into a sorted prefix: no comparator can make it fail.
    for i in 1..all.len() {
        let x = all[i];
        let mut j = i;
        while j > 0 && better(&x, &all[j - 1]) {
            all[j] = all[j - 1];
            j -= 1;
        }
        all[j] = x;
    }
    all.truncate(k.min(n));
    all
}

#[cfg(test)]
mod tests {
    use super::*;

    fn xorshift(seed: u64) -> impl FnMut() -> f64 {
        let mut s = seed;
        move || {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            (s >> 11) as f64 / 9007199254740992.0
        }
    }

    fn same(a: &[Neighbor], b: &[Neighbor]) -> bool {
        a.len() == b.len()
            && a.iter()
                .zip(b)
                .all(|(x, y)| x.index == y.index && x.dist2.to_bits() == y.dist2.to_bits())
    }

    /// kNN against a brute-force (dist2, index) sort, on shuffled grids
    /// (massive ties: the far side must be explored on equality) and uniform
    /// clouds, every k from 1 to n.
    #[test]
    fn knn_is_the_brute_force_answer_including_ties() {
        let mut u = xorshift(5);
        for dim in 1..=4usize {
            for kind in 0..3 {
                let side: usize = match dim {
                    1 => 40,
                    2 => 7,
                    3 => 4,
                    _ => 3,
                };
                let mut pts: Vec<Vec<f64>> = Vec::new();
                match kind {
                    0 => {
                        for i in 0..side.pow(dim as u32) {
                            let mut r = i;
                            pts.push(
                                (0..dim)
                                    .map(|_| {
                                        let c = (r % side) as f64;
                                        r /= side;
                                        c
                                    })
                                    .collect(),
                            );
                        }
                    }
                    1 => {
                        for _ in 0..60 {
                            pts.push((0..dim).map(|_| u()).collect());
                        }
                    }
                    _ => {
                        for _ in 0..30 {
                            let p: Vec<f64> = (0..dim).map(|_| (u() * 3.0).floor()).collect();
                            pts.push(p.clone());
                            pts.push(p);
                        }
                    }
                }
                // Shuffle (Fisher-Yates on the PRNG) so index order is not grid order.
                for i in (1..pts.len()).rev() {
                    let j = (u() * (i + 1) as f64) as usize;
                    pts.swap(i, j);
                }
                let n = pts.len();
                let flat: Vec<f64> = pts.concat();
                let tree = KdTree::new(&flat, n, dim).unwrap();
                for qi in 0..n.min(25) {
                    let q: Vec<f64> = if qi % 2 == 0 {
                        pts[qi].clone()
                    } else {
                        (0..dim).map(|_| u() * side as f64).collect()
                    };
                    for k in 1..=n {
                        let got = tree.knn(&q, k).unwrap();
                        let want = knn_scan(&flat, n, dim, &q, k);
                        assert!(same(&got, &want), "dim {dim} kind {kind} q {qi} k {k}");
                    }
                    for r in [0.0, 0.5, 1.0, 1.5, 2.0] {
                        let got = tree.range(&q, r).unwrap();
                        let want: Vec<Neighbor> = knn_scan(&flat, n, dim, &q, n)
                            .into_iter()
                            .filter(|h| h.dist2 <= r * r)
                            .collect();
                        assert!(same(&got, &want), "range dim {dim} kind {kind} r {r}");
                    }
                }
            }
        }
    }

    #[test]
    fn refusals_and_degenerate_trees() {
        assert!(KdTree::new(&[0.0, f64::NAN], 1, 2).is_err());
        assert!(KdTree::new(&[], 0, 0).is_err());
        let empty = KdTree::new(&[], 0, 2).unwrap();
        assert!(empty.knn(&[0.0, 0.0], 3).unwrap().is_empty());
        let one = KdTree::new(&[1.0, 2.0], 1, 2).unwrap();
        assert_eq!(one.knn(&[0.0, 0.0], 3).unwrap().len(), 1);
        assert!(one.knn(&[f64::INFINITY, 0.0], 1).is_err());
        assert!(one.range(&[0.0, 0.0], f64::INFINITY).is_err());
        assert!(one.range(&[0.0, 0.0], -1.0).unwrap().is_empty());
    }
}

#[cfg(test)]
mod order_contracts {
    use super::*;
    #[test]
    fn indices_break_all_distance_ties() {
        use core::cmp::Ordering::*;
        for (x, y) in [(-0., 0.), (f64::INFINITY, f64::INFINITY)] {
            assert_eq!(compare_key(x, 4, y, 4), Equal);
            assert_eq!(compare_key(x, 4, y, 5), Less);
            assert_eq!(compare_key(y, 5, x, 4), Greater);
        }
        let n = 2 * LEAF + 1;
        let tree = KdTree::new(&[-0., 0.].repeat(n), n, 2).unwrap();
        assert_eq!((tree.len(), tree.dim()), (n, 2));
        let expected: Vec<_> = (0..n).map(|index| Neighbor { index, dist2: 0. }).collect();
        assert_eq!(tree.range(&[0., 0.], 0.).unwrap(), expected);
        assert_eq!(tree.knn(&[0., 0.], 4).unwrap(), expected[..4]);
    }
}
