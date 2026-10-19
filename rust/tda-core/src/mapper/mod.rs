//! Mapper (Singh, Mémoli and Carlsson 2007) for a scalar lens and a
//! one-dimensional interval cover: the cover's endpoints, its pull-back
//! along the lens, the clustering of each pull-back by the components of the
//! epsilon-neighbourhood graph, and the nerve (1-skeleton) of the clusters.
//!
//! A port of the TypeScript of `src/mapper` (cover.ts, cluster.ts,
//! distance.ts, nerve.ts) as of 2026-10-15, written from the definitions
//! (no third-party Mapper code). Every output is uniquely defined and the
//! floating-point steps are the TypeScript's in the same order (`+ - * /`
//! and comparisons; no fused multiply-add), so the records are bit-identical:
//!
//! * the lens range is the smallest and largest value (first found on ties);
//! * the cover of `[min, max]` by `N` closed intervals of common length `l =
//!   L / (1 + (N - 1)(1 - g))`, `L = max - min`, step `s = l (1 - g)`:
//!   `lo_0 = min`, `lo_i = min + i s`, `hi_i = lo_(i+1) + g l`, `hi_(N-1) =
//!   max` (docs/MAPPER_INSTRUMENT.md);
//! * a point is in set `i` when `lo_i <= value <= hi_i`;
//! * two members of a pull-back are joined when the sum over the axes, in
//!   axis order, of their squared coordinate differences is `<= epsilon^2`;
//!   the clusters are the components, ordered by their smallest member, each
//!   ascending;
//! * one node per cluster in (cover set, cluster) order; an edge for each
//!   pair of nodes that share points, weighted by their number, sorted by
//!   (source, target).
//!
//! The clustering tests every pair of a pull-back: O(m^2) for m members.

use crate::Error;

#[cfg(test)]
mod tests;

/// The interval cover of a lens range: set `i` is `[lows[i], highs[i]]`.
#[derive(Clone, Debug, PartialEq)]
pub struct Cover {
    /// Lower endpoint of each interval.
    pub lows: Vec<f64>,
    /// Upper endpoint of each interval.
    pub highs: Vec<f64>,
}

/// The Mapper graph: nodes (clusters) and the edges between them.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Graph {
    /// The cover set of each node.
    pub cover_set: Vec<u32>,
    /// `nodes + 1` offsets into `members`.
    pub member_offsets: Vec<u32>,
    /// The points of each node, ascending.
    pub members: Vec<u32>,
    /// Edge sources (`source < target`), edges sorted by (source, target).
    pub source: Vec<u32>,
    /// Edge targets.
    pub target: Vec<u32>,
    /// The number of points the two nodes share.
    pub weight: Vec<u32>,
}

impl Graph {
    /// The number of nodes.
    pub fn nodes(&self) -> usize {
        self.cover_set.len()
    }
}

/// What [`mapper`] returns: the lens range, and when it has positive length
/// the cover and the graph.
#[derive(Clone, Debug, PartialEq)]
pub struct Mapper {
    /// The smallest lens value.
    pub min: f64,
    /// The largest lens value.
    pub max: f64,
    /// `None` when `max > min` fails: a lens without a range has no cover.
    pub result: Option<(Cover, Graph)>,
}

/// The smallest and largest of `values` (`(inf, -inf)` for none).
pub fn lens_range(values: &[f64]) -> (f64, f64) {
    let mut min = f64::INFINITY;
    let mut max = f64::NEG_INFINITY;
    for &v in values {
        if v < min {
            min = v;
        }
        if v > max {
            max = v;
        }
    }
    (min, max)
}

/// The cover of `[min, max]` by `intervals` closed intervals with overlap
/// fraction `overlap`. The endpoint rule is the contract (pinned by
/// test/mapper_cover.test.mjs and docs/MAPPER_RECORD.md):
///
/// ```text
/// L = max - min
/// l = L / (1 + (N - 1)(1 - g))     common interval length
/// s = l (1 - g)                    start-to-start step
/// lo_i = min + i s                 i = 0 .. N-1 (lo_0 = min exactly)
/// hi_i = lo_(i+1) + g l            i = 0 .. N-2
/// hi_(N-1) = max                   exactly
/// ```
///
/// N intervals of length l stepping by s span (N - 1)s + l, which must be L;
/// with s = l(1 - g) that gives l. In exact arithmetic hi_i = lo_i + l and
/// consecutive intervals overlap on g l. Why hi_i is lo_(i+1) + g l and not
/// lo_i + l: the two differ by an ulp in doubles, and this form makes the
/// union gap-free by construction (hi_i >= lo_(i+1) since g l >= 0) and, at
/// g = 0, makes consecutive intervals share their endpoint exactly, so a
/// value on it is in both closed intervals. Pinning hi_(N-1) to `max` keeps
/// the last interval from falling an ulp short. With N = 1 the interval is
/// `[min, max]` whatever g.
pub fn interval_cover(min: f64, max: f64, intervals: usize, overlap: f64) -> Cover {
    let n = intervals as f64;
    let g = overlap;
    let range = max - min;
    let length = range / (1.0 + (n - 1.0) * (1.0 - g));
    let step = length * (1.0 - g);
    let overlap_length = g * length;
    let lows: Vec<f64> = memory_phase::capacity_collect!((0..intervals).map(|i| if i == 0 {
        min
    } else {
        min + i as f64 * step
    }));
    let highs = memory_phase::capacity_collect!((0..intervals).map(|i| {
        if i == intervals - 1 {
            max
        } else {
            lows[i + 1] + overlap_length
        }
    }));
    Cover { lows, highs }
}

/// The pull-back of the cover along the lens: set `i`'s points (ascending)
/// are `members[offsets[i]..offsets[i + 1]]`. A closed-interval test per
/// point and interval, O(n N): deliberately not the shortcut
/// `floor((v - min) / s)`, which can disagree with the closed test by an ulp
/// at a boundary; the closed test is the definition.
pub fn pull_back(values: &[f64], cover: &Cover) -> (Vec<u32>, Vec<u32>) {
    let sets = cover.lows.len();
    let mut lists: Vec<Vec<u32>> = memory_phase::capacity_repeat!(Vec::new(), sets, (sets) as u64);
    for (p, &v) in values.iter().enumerate() {
        for (i, list) in lists.iter_mut().enumerate() {
            if v >= cover.lows[i] && v <= cover.highs[i] {
                list.push(p as u32);
            }
        }
    }
    let mut offsets = memory_phase::capacity_vec!(sets + 1, (sets) as u64 + 1u64);
    offsets.push(0u32);
    let mut members = Vec::new();
    for list in lists {
        members.extend_from_slice(&list);
        offsets.push(members.len() as u32);
    }
    (offsets, members)
}

/// The squared Euclidean distance of points `i` and `j` of `points` (`d`
/// coordinates each), summed in axis order.
#[inline]
fn squared_distance(points: &[f64], d: usize, i: usize, j: usize) -> f64 {
    let (a, b) = (&points[i * d..(i + 1) * d], &points[j * d..(j + 1) * d]);
    let mut acc = 0.0;
    for k in 0..d {
        let t = a[k] - b[k];
        acc += t * t;
    }
    acc
}

fn find(parent: &mut [u32], mut x: u32) -> u32 {
    while parent[x as usize] != x {
        parent[x as usize] = parent[parent[x as usize] as usize];
        x = parent[x as usize];
    }
    x
}

/// The components of the graph on `members` (ascending point ids) joining
/// two members at squared distance `<= epsilon * epsilon`, as clusters in
/// order of their smallest member, each ascending. Calls `emit` once per
/// cluster.
pub fn threshold_components(
    points: &[f64],
    d: usize,
    members: &[u32],
    epsilon: f64,
    mut emit: impl FnMut(&[u32]),
) {
    let m = members.len();
    if m == 0 {
        return;
    }
    let eps2 = epsilon * epsilon;
    let mut parent: Vec<u32> = memory_phase::capacity_collect!(0..m as u32);
    for (a, &pa) in members.iter().enumerate() {
        for (b, &pb) in members.iter().enumerate().skip(a + 1) {
            if squared_distance(points, d, pa as usize, pb as usize) <= eps2 {
                let (ra, rb) = (find(&mut parent, a as u32), find(&mut parent, b as u32));
                if ra < rb {
                    parent[rb as usize] = ra;
                } else if rb < ra {
                    parent[ra as usize] = rb;
                }
            }
        }
    }
    // Positions ascending: each cluster starts at its smallest member.
    let mut cluster_of_root = memory_phase::capacity_repeat!(u32::MAX, m, (m) as u64);
    let mut clusters: Vec<Vec<u32>> = Vec::new();
    for (a, &pa) in members.iter().enumerate() {
        let r = find(&mut parent, a as u32) as usize;
        if cluster_of_root[r] == u32::MAX {
            cluster_of_root[r] = clusters.len() as u32;
            clusters.push(Vec::new());
        }
        clusters[cluster_of_root[r] as usize].push(pa);
    }
    for c in &clusters {
        emit(c);
    }
}

/// The nerve of the clusters: `graph` holds the nodes; this adds the edges.
fn add_edges(graph: &mut Graph, num_points: usize) {
    // Nodes containing each point, ascending (nodes are made in id order).
    let mut count =
        memory_phase::capacity_repeat!(0u32, num_points + 1, (num_points) as u64 + 1u64);
    for &p in &graph.members {
        count[p as usize + 1] += 1;
    }
    for i in 1..count.len() {
        count[i] += count[i - 1];
    }
    let mut at = count.clone();
    let mut nodes_of_point =
        memory_phase::capacity_repeat!(0u32, graph.members.len(), (graph.members.len()) as u64);
    for node in 0..graph.nodes() {
        for &p in &graph.members
            [graph.member_offsets[node] as usize..graph.member_offsets[node + 1] as usize]
        {
            nodes_of_point[at[p as usize] as usize] = node as u32;
            at[p as usize] += 1;
        }
    }
    let mut pairs: Vec<(u32, u32)> = Vec::new();
    for p in 0..num_points {
        let list = &nodes_of_point[count[p] as usize..count[p + 1] as usize];
        for x in 0..list.len() {
            for y in x + 1..list.len() {
                pairs.push((list[x], list[y]));
            }
        }
    }
    pairs.sort_unstable();
    let mut i = 0;
    while i < pairs.len() {
        let mut j = i;
        while j < pairs.len() && pairs[j] == pairs[i] {
            j += 1;
        }
        graph.source.push(pairs[i].0);
        graph.target.push(pairs[i].1);
        graph.weight.push((j - i) as u32);
        i = j;
    }
}

/// The Mapper graph of `points` (`d` coordinates each, finite) under the
/// lens `values` (one finite value per point), with `intervals` intervals
/// (at least one) of overlap fraction `overlap` (from 0 up to, not
/// including, 1) and clustering threshold `epsilon` (positive, finite). The
/// arguments are checked by the caller; only the shapes are checked here.
pub fn mapper(
    points: &[f64],
    d: usize,
    values: &[f64],
    intervals: usize,
    overlap: f64,
    epsilon: f64,
) -> Result<Mapper, Error> {
    if d == 0 || points.len() % d != 0 || points.len() / d != values.len() || intervals == 0 {
        return Err(Error::InvalidInput(format!(
            "mapper: {} coordinates in dimension {d} for {} lens values and {intervals} intervals",
            points.len(),
            values.len()
        )));
    }
    // The cover and the pull-back hold about 48 bytes per interval: refuse a
    // cover that cannot be allocated instead of aborting the module.
    #[cfg(target_arch = "wasm32")]
    memory_phase::checked_count::<f64>((intervals as u64) * 6);
    if Vec::<f64>::new()
        .try_reserve_exact(intervals.saturating_mul(6))
        .is_err()
    {
        return Err(Error::TooLarge(format!(
            "mapper: a cover of {intervals} intervals does not fit in memory"
        )));
    }
    let (min, max) = lens_range(values);
    // lens_range never returns NaN, so this is !(max > min)
    if max <= min {
        return Ok(Mapper {
            min,
            max,
            result: None,
        });
    }
    let cover = interval_cover(min, max, intervals, overlap);
    let (offsets, members) = pull_back(values, &cover);
    let mut graph = Graph {
        member_offsets: vec![0],
        ..Default::default()
    };
    for set in 0..intervals {
        let pulled = &members[offsets[set] as usize..offsets[set + 1] as usize];
        threshold_components(points, d, pulled, epsilon, |cluster| {
            graph.cover_set.push(set as u32);
            graph.members.extend_from_slice(cluster);
            graph.member_offsets.push(graph.members.len() as u32);
        });
    }
    add_edges(&mut graph, values.len());
    Ok(Mapper {
        min,
        max,
        result: Some((cover, graph)),
    })
}
