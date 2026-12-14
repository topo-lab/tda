//! Volume-optimal cycles of (n-1)-homology on filtrations that triangulate a
//! convex body in R^n, by the merge tree of the dual filtration ([35](https://topolab.ai/tda/docs/references/#obayashi-2018), Section 5:
//! Algorithm 3 and Theorem 9). Written from the paper.
//!
//! The (n-1)-pairs are read off the merge tree of the dual graph, whose
//! nodes are the n-simplices and one exterior node and whose edges are the
//! (n-1)-faces, walked from the end of the filtration. For each pair of
//! positive persistence the optimal volume is the set of descendants of the
//! cell that is destroyed, and the cycle is the Z/2 boundary of that volume. There is
//! no linear algebra: union-find, a child list and a depth-first walk.
//!
//! Output orders:
//!
//! * the filtration is ordered by (value with -0 equal to +0, dimension,
//!   sorted vertex list, input index); a vertex set listed twice keeps its
//!   first occurrence in that order, so on +0 against -0 the one listed
//!   first, whose sign the output then carries;
//! * results are sorted by (birth, death), stably: results with equal
//!   (birth, death) come in the order the merge tree created them, that is in
//!   reverse filtration order of their birth faces;
//! * a result's volume simplices come depth-first from the dead cell (last
//!   child first), its boundary simplices in lexicographic order, its cycle
//!   vertices ascending and distinct.
//!
//! The only arithmetic on values is `death > birth` (zero-persistence merges
//! give no result), `death - birth > min_persistence`, and the single-pair
//! match `|birth' - birth| <= tol` and `|death' - death| <= tol` with
//! `death - birth` ranking the matches.
//!
//! Preconditions checked: the CSR shape, a finite value and distinct
//! vertices per simplex, no simplex above the ambient dimension, face
//! closure with values non-decreasing from face to coface, at most two
//! n-simplices on an (n-1)-face. Not checked (vertex ids cannot certify
//! them): that the complex triangulates a convex domain of R^n. On other
//! complexes the algorithm still runs, and the results mean what Theorem 9
//! says only under its hypotheses.

use crate::Error;

#[cfg(test)]
mod tests;

/// A filtered complex as flat arrays: simplex `i` is
/// `vertices[offsets[i]..offsets[i + 1]]` (any vertex order), valued
/// `filtrations[i]`, in any simplex order.
#[derive(Clone, Copy, Debug)]
pub struct Simplices<'a> {
    vertices: &'a [i32],
    offsets: &'a [u32],
    filtrations: &'a [f64],
}

impl<'a> Simplices<'a> {
    /// Checks the CSR shape: `offsets` has `filtrations.len() + 1` entries,
    /// starts at 0, ends at `vertices.len()` and does not decrease.
    pub fn new(
        vertices: &'a [i32],
        offsets: &'a [u32],
        filtrations: &'a [f64],
    ) -> Result<Self, Error> {
        if offsets.len() != filtrations.len() + 1
            || offsets[0] != 0
            || offsets[offsets.len() - 1] as usize != vertices.len()
        {
            return Err(invalid(
                "flat simplices: offsets must have length n + 1, start at 0 and end at vertices.length",
            ));
        }
        if offsets.windows(2).any(|w| w[1] < w[0]) {
            return Err(invalid("flat simplices: offsets must be non-decreasing"));
        }
        Ok(Simplices {
            vertices,
            offsets,
            filtrations,
        })
    }

    /// The number of simplices.
    pub fn len(&self) -> usize {
        self.filtrations.len()
    }

    /// Whether there is no simplex.
    pub fn is_empty(&self) -> bool {
        self.filtrations.is_empty()
    }
}

/// Results as flat arrays, in result order. Result `r` is the pair
/// `(birth[r], death[r])` of H_(ambient_dim - 1); its volume is the
/// n-simplices in rows `volume_offsets[r]..volume_offsets[r + 1]` of
/// `volume_vertices` (`ambient_dim + 1` ids a row, increasing), its cycle the
/// (n-1)-simplices in rows `boundary_offsets[r]..boundary_offsets[r + 1]` of
/// `boundary_vertices` (`ambient_dim` ids a row, increasing), and the cycle's
/// distinct vertices `cycle_vertices[cycle_vertex_offsets[r]..
/// cycle_vertex_offsets[r + 1]]`, ascending. `found[r]` is 0 for a target
/// pair that was not found (its lists are then empty).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Cycles {
    /// The homology dimension, `ambient_dim - 1`.
    pub dimension: i32,
    /// The ambient dimension n.
    pub ambient_dim: i32,
    /// Birth of each result.
    pub birth: Vec<f64>,
    /// Death of each result.
    pub death: Vec<f64>,
    /// 1 when the result is a cycle, 0 for a target pair not found.
    pub found: Vec<u8>,
    /// `len + 1` offsets into the volume rows.
    pub volume_offsets: Vec<u32>,
    /// `ambient_dim + 1` vertex ids per volume row.
    pub volume_vertices: Vec<i32>,
    /// `len + 1` offsets into the boundary rows.
    pub boundary_offsets: Vec<u32>,
    /// `ambient_dim` vertex ids per boundary row.
    pub boundary_vertices: Vec<i32>,
    /// `len + 1` offsets into `cycle_vertices`.
    pub cycle_vertex_offsets: Vec<u32>,
    /// The cycles' distinct vertices, ascending per result.
    pub cycle_vertices: Vec<i32>,
}

impl Cycles {
    fn new(ambient_dim: i32) -> Self {
        Cycles {
            dimension: ambient_dim - 1,
            ambient_dim,
            volume_offsets: vec![0],
            boundary_offsets: vec![0],
            cycle_vertex_offsets: vec![0],
            ..Default::default()
        }
    }

    /// The number of results.
    pub fn len(&self) -> usize {
        self.birth.len()
    }

    /// Whether there is no result.
    pub fn is_empty(&self) -> bool {
        self.birth.is_empty()
    }

    fn push_not_found(&mut self, birth: f64, death: f64) {
        self.birth.push(birth);
        self.death.push(death);
        self.found.push(0);
        self.volume_offsets.push(last(&self.volume_offsets));
        self.boundary_offsets.push(last(&self.boundary_offsets));
        self.cycle_vertex_offsets
            .push(last(&self.cycle_vertex_offsets));
    }
}

fn last(offsets: &[u32]) -> u32 {
    offsets[offsets.len() - 1]
}

fn invalid(message: &str) -> Error {
    Error::InvalidInput(message.to_owned())
}

const PREFIX: &str = "volume_optimal_cycle: ";

fn refused(message: &str) -> Error {
    Error::InvalidInput(format!("{PREFIX}{message}"))
}

/// Every finite (n-1) pair with `death - birth > min_persistence` (at 0:
/// every pair of positive persistence), with its optimal volume and
/// volume-optimal cycle, sorted by (birth, death), ties in merge-tree order.
///
/// `ambient_dim` is n (at least 1); `min_persistence` is not checked (the
/// caller passes a finite number >= 0). Errors are [`Error::InvalidInput`].
pub fn volume_optimal_cycles(
    complex: Simplices<'_>,
    ambient_dim: i32,
    min_persistence: f64,
) -> Result<Cycles, Error> {
    let mut tree = MergeTree::new(complex, ambient_dim)?;
    let mut out = Cycles::new(ambient_dim);
    for pair in tree.sorted_pairs() {
        if pair.death - pair.birth > min_persistence {
            tree.append(pair.edge, &mut out);
        }
    }
    Ok(out)
}

/// The cycle of the pair whose birth and death are both within `time_tol`
/// of the target's: among such pairs the longest, the first in result order
/// on ties. Not found: one result echoing the target with `found = 0`. Only
/// the chosen pair's volume is built.
pub fn volume_optimal_cycle(
    complex: Simplices<'_>,
    ambient_dim: i32,
    birth: f64,
    death: f64,
    time_tol: f64,
) -> Result<Cycles, Error> {
    #[cfg(target_arch = "wasm32")]
    memory_phase::set(19);
    if !birth.is_finite() || !death.is_finite() {
        return Err(refused(
            "target birth/death must be finite (infinite-death pairs have no volume-optimal cycle)",
        ));
    }
    if death < birth {
        return Err(refused("death must be >= birth"));
    }
    let mut tree = MergeTree::new(complex, ambient_dim)?;
    let mut out = Cycles::new(ambient_dim);
    let mut best: Option<u32> = None;
    let mut best_persistence = -1.0f64;
    for r in tree.sorted_pairs() {
        if (r.birth - birth).abs() <= time_tol && (r.death - death).abs() <= time_tol {
            let p = r.death - r.birth;
            if p > best_persistence {
                best_persistence = p;
                best = Some(r.edge);
            }
        }
    }
    match best {
        Some(edge) => tree.append(edge, &mut out),
        None => out.push_not_found(birth, death),
    }
    Ok(out)
}

/// The default `time_tol` of [`volume_optimal_cycle`].
pub const DEFAULT_TIME_TOL: f64 = 1e-9;

// ---------------------------------------------------------------------------

/// Simplices of one dimension: sorted vertex tuples of a fixed width in an
/// open-addressing table (linear probing, load at most 1/2).
struct TupleIndex {
    width: usize,
    keys: Vec<i32>,
    payload: Vec<u32>,
    slots: Vec<u32>, // record + 1, 0 = empty
    mask: usize,
}

impl TupleIndex {
    fn new(width: usize) -> Self {
        TupleIndex {
            width,
            keys: Vec::new(),
            payload: Vec::new(),
            slots: Vec::new(),
            mask: 0,
        }
    }

    fn reserve(&mut self, n: usize) {
        let mut capacity = 16usize;
        while capacity < 2 * n {
            capacity *= 2;
        }
        self.slots = memory_phase::capacity_repeat!(0, capacity, (capacity) as u64);
        self.mask = capacity - 1;
    }

    #[inline]
    fn hash(&self, v: &[i32]) -> usize {
        let mut h: u64 = 0x9e37_79b9_7f4a_7c15 ^ self.width as u64;
        for &x in v {
            h ^= u64::from(x as u32);
            h = h.wrapping_mul(0xbf58_476d_1ce4_e5b9);
            h ^= h >> 31;
        }
        (h ^ (h >> 29)) as usize
    }

    #[inline]
    fn key(&self, r: usize) -> &[i32] {
        &self.keys[r * self.width..(r + 1) * self.width]
    }

    fn find(&self, v: &[i32]) -> Option<u32> {
        if self.slots.is_empty() {
            return None;
        }
        let mut s = self.hash(v) & self.mask;
        loop {
            let r = self.slots[s];
            if r == 0 {
                return None;
            }
            if same_tuple(self.key(r as usize - 1), v) {
                return Some(self.payload[r as usize - 1]);
            }
            s = (s + 1) & self.mask;
        }
    }

    fn insert_if_absent(&mut self, v: &[i32], payload: u32) -> bool {
        if 2 * (self.payload.len() + 1) > self.slots.len() {
            self.grow();
        }
        let mut s = self.hash(v) & self.mask;
        while self.slots[s] != 0 {
            if same_tuple(self.key(self.slots[s] as usize - 1), v) {
                return false;
            }
            s = (s + 1) & self.mask;
        }
        self.keys.extend_from_slice(v);
        self.payload.push(payload);
        self.slots[s] = self.payload.len() as u32;
        true
    }

    fn grow(&mut self) {
        let capacity = (2 * self.slots.len()).max(16);
        self.slots = memory_phase::capacity_repeat!(0, capacity, (capacity) as u64);
        self.mask = capacity - 1;
        for r in 0..self.payload.len() {
            let mut s = self.hash(self.key(r)) & self.mask;
            while self.slots[s] != 0 {
                s = (s + 1) & self.mask;
            }
            self.slots[s] = r as u32 + 1;
        }
    }
}

/// A plain loop: slice `==` on integers becomes a `bcmp` call, which costs
/// more than the comparison itself for tuples this short.
#[inline(always)]
fn same_tuple(a: &[i32], b: &[i32]) -> bool {
    let mut i = 0;
    while i < b.len() {
        if a[i] != b[i] {
            return false;
        }
        i += 1;
    }
    true
}

#[derive(Clone, Copy)]
struct Edge {
    child: u32,  // the n-cell that dies (finite)
    parent: u32, // the n-cell it merges into, or infinity
    birth: f64,
    death: f64,
}

#[derive(Clone, Copy, Debug)]
struct PairRef {
    birth: f64,
    death: f64,
    edge: u32,
}

/// The merge tree of the dual filtration (Algorithm 3) and what is needed to
/// read optimal volumes off it.
struct MergeTree {
    n: usize,
    // Input simplices, vertices sorted, by input index.
    vertices: Vec<i32>,
    offsets: Vec<u32>,
    value: Vec<f64>,
    dimension: Vec<i32>,
    // Kept simplices (first occurrence of each vertex set) in filtration order.
    kept: Vec<u32>,
    by_dimension: Vec<TupleIndex>,
    // n-cells (node ids) in filtration order, as input indices; their facets.
    cells: Vec<u32>,
    position_of_cell: Vec<u32>,
    cell_facets: Vec<u32>,
    cofaces: Vec<u32>,
    coface_count: Vec<u8>,
    position: Vec<u32>,
    edges: Vec<Edge>,
    child_offsets: Vec<u32>,
    child_edges: Vec<u32>,
    // Scratch for append().
    volume: Vec<u32>,
    stack: Vec<u32>,
    touched: Vec<u32>,
    odd: Vec<u32>,
    parity: Vec<u8>,
    cycle: Vec<i32>,
}

impl MergeTree {
    fn new(input: Simplices<'_>, ambient_dim: i32) -> Result<Self, Error> {
        if ambient_dim < 1 {
            return Err(refused("ambient_dim must be >= 1"));
        }
        let mut t = MergeTree {
            n: ambient_dim as usize,
            vertices: Vec::new(),
            offsets: Vec::new(),
            value: Vec::new(),
            dimension: Vec::new(),
            kept: Vec::new(),
            by_dimension: Vec::new(),
            cells: Vec::new(),
            position_of_cell: Vec::new(),
            cell_facets: Vec::new(),
            cofaces: Vec::new(),
            coface_count: Vec::new(),
            position: Vec::new(),
            edges: Vec::new(),
            child_offsets: Vec::new(),
            child_edges: Vec::new(),
            volume: Vec::new(),
            stack: Vec::new(),
            touched: Vec::new(),
            odd: Vec::new(),
            parity: Vec::new(),
            cycle: Vec::new(),
        };
        t.order_filtration(input)?;
        if t.kept.is_empty() {
            return Ok(t);
        }
        t.check_closure()?;
        t.build_incidence()?;
        if t.cells.is_empty() {
            return Ok(t);
        }
        t.merge();
        Ok(t)
    }

    #[inline]
    fn vertices_of(&self, s: u32) -> &[i32] {
        &self.vertices[self.offsets[s as usize] as usize..self.offsets[s as usize + 1] as usize]
    }

    fn order_filtration(&mut self, input: Simplices<'_>) -> Result<(), Error> {
        let count = input.len();
        self.vertices =
            memory_phase::capacity_repeat!(0, input.vertices.len(), (input.vertices.len()) as u64);
        self.offsets = memory_phase::capacity_repeat!(0, count + 1, (count) as u64 + 1u64);
        self.value = memory_phase::capacity_repeat!(0.0, count, (count) as u64);
        self.dimension = memory_phase::capacity_repeat!(0, count, (count) as u64);
        for i in 0..count {
            let a = input.offsets[i] as usize;
            let b = input.offsets[i + 1] as usize;
            if a == b {
                return Err(refused("empty simplex is not allowed"));
            }
            if !input.filtrations[i].is_finite() {
                return Err(refused("filtration values must be finite"));
            }
            let v = &mut self.vertices[a..b];
            v.copy_from_slice(&input.vertices[a..b]);
            if v.len() <= 8 {
                // insertion sort for short simplices
                for k in 1..v.len() {
                    let x = v[k];
                    let mut j = k;
                    while j > 0 && v[j - 1] > x {
                        v[j] = v[j - 1];
                        j -= 1;
                    }
                    v[j] = x;
                }
            } else {
                v.sort_unstable();
            }
            if v.windows(2).any(|w| w[0] == w[1]) {
                return Err(refused("simplex has duplicate vertices"));
            }
            self.offsets[i + 1] = b as u32;
            self.value[i] = input.filtrations[i];
            self.dimension[i] = (b - a) as i32 - 1;
        }
        // Every simplex was checked above, so this refusal comes after those.
        let top = self.dimension.iter().copied().max().unwrap_or(0).max(0) as usize;
        if top > self.n {
            return Err(refused(
                "simplex dimension exceeds dim + 1, the ambient dimension",
            ));
        }
        // The filtration order: value (-0 equal to +0), dimension, sorted
        // vertex list, input index. A total order, so any sort gives it.
        let mut order: Vec<u32> = memory_phase::capacity_collect!(0..count as u32);
        {
            let (value, dimension, vertices, offsets) =
                (&self.value, &self.dimension, &self.vertices, &self.offsets);
            order.sort_unstable_by(|&a, &b| {
                let (va, vb) = (value[a as usize], value[b as usize]);
                if va < vb {
                    return core::cmp::Ordering::Less;
                }
                if va > vb {
                    return core::cmp::Ordering::Greater;
                }
                let (da, db) = (dimension[a as usize], dimension[b as usize]);
                if da != db {
                    return da.cmp(&db);
                }
                let xa = &vertices[offsets[a as usize] as usize..offsets[a as usize + 1] as usize];
                let xb = &vertices[offsets[b as usize] as usize..offsets[b as usize + 1] as usize];
                xa.cmp(xb).then(a.cmp(&b))
            });
        }
        // Keep the earliest occurrence of each vertex set, including
        // duplicates at different values separated by other simplices.
        self.by_dimension =
            memory_phase::capacity_collect!((0..=top).map(|d| TupleIndex::new(d + 1)));
        let mut per_dimension =
            memory_phase::capacity_repeat!(0usize, top + 1, (top) as u64 + 1u64);
        for &d in &self.dimension {
            per_dimension[d as usize] += 1;
        }
        for (index, &n) in self.by_dimension.iter_mut().zip(&per_dimension) {
            index.reserve(n);
        }
        self.kept = memory_phase::capacity_vec!(count, (count) as u64);
        self.position = memory_phase::capacity_repeat!(0, count, (count) as u64);
        for &s in &order {
            let d = self.dimension[s as usize] as usize;
            let (a, b) = (
                self.offsets[s as usize] as usize,
                self.offsets[s as usize + 1] as usize,
            );
            if !self.by_dimension[d].insert_if_absent(&self.vertices[a..b], s) {
                continue;
            }
            self.kept.push(s);
            self.position[s as usize] = self.kept.len() as u32;
        }
        Ok(())
    }

    /// Checks face closure and monotonicity in filtration order; also
    /// collects the n-cells (in filtration order) and the facets of each.
    fn check_closure(&mut self) -> Result<(), Error> {
        let mut facet: Vec<i32> = memory_phase::capacity_vec!(self.n + 1, (self.n) as u64 + 1u64);
        for k in 0..self.kept.len() {
            let s = self.kept[k];
            let dim = self.dimension[s as usize];
            if dim == 0 {
                continue;
            }
            let m = dim as usize + 1;
            let cell = dim as usize == self.n;
            if cell {
                self.cells.push(s);
            }
            for omit in 0..m {
                facet.clear();
                for (i, &x) in self.vertices_of(s).iter().enumerate() {
                    if i != omit {
                        facet.push(x);
                    }
                }
                match self.by_dimension[dim as usize - 1].find(&facet) {
                    Some(f) if self.value[f as usize] <= self.value[s as usize] => {
                        if cell {
                            self.cell_facets.push(f);
                        }
                    }
                    _ => {
                        return Err(refused(
                            "input must be face-closed with nondecreasing filtration",
                        ))
                    }
                }
            }
        }
        Ok(())
    }

    fn build_incidence(&mut self) -> Result<(), Error> {
        let vw = self.n + 1;
        if self.cells.is_empty() {
            return Ok(());
        }
        self.position_of_cell =
            memory_phase::capacity_repeat!(0, self.cells.len(), (self.cells.len()) as u64);
        self.cofaces = memory_phase::capacity_repeat!(
            0,
            2 * self.value.len(),
            2u64 * (self.value.len()) as u64
        );
        self.coface_count =
            memory_phase::capacity_repeat!(0, self.value.len(), (self.value.len()) as u64);
        for c in 0..self.cells.len() {
            self.position_of_cell[c] = self.position[self.cells[c] as usize];
            for omit in 0..vw {
                let f = self.cell_facets[c * vw + omit] as usize;
                let k = self.coface_count[f];
                if k >= 2 {
                    return Err(refused(
                        "(n-1)-face incident to more than two n-simplices; complex is not a manifold \
                         triangulation of a domain in R^n",
                    ));
                }
                self.cofaces[2 * f + k as usize] = c as u32;
                self.coface_count[f] = k + 1;
            }
        }
        Ok(())
    }

    /// Algorithm 3: walk the filtration from the end, merging the dual
    /// graph's components; the older root goes under the younger.
    fn merge(&mut self) {
        let num_cells = self.cells.len();
        let infinity = num_cells as u32;
        let mut parent: Vec<u32> = memory_phase::capacity_collect!(0..=infinity);
        let find = |parent: &mut Vec<u32>, mut x: u32| -> u32 {
            let mut r = x;
            while parent[r as usize] != r {
                r = parent[r as usize];
            }
            while parent[x as usize] != x {
                let next = parent[x as usize];
                parent[x as usize] = r;
                x = next;
            }
            r
        };
        // Infinity sorts above every finite cell.
        let inf_order = self.kept.len() + 1;
        let position_of_cell = &self.position_of_cell;
        let order_of_node = |node: u32| -> usize {
            if node == infinity {
                inf_order
            } else {
                position_of_cell[node as usize] as usize
            }
        };
        let target = self.n as i32 - 1;
        for k in (0..self.kept.len()).rev() {
            let sigma = self.kept[k] as usize;
            if self.dimension[sigma] != target {
                continue;
            }
            let incident = self.coface_count[sigma];
            // A face of no n-simplex is not part of the dual graph.
            if incident == 0 {
                continue;
            }
            // A face of one n-simplex is on the boundary: its other side is
            // the exterior node.
            let a = self.cofaces[2 * sigma];
            let b = if incident == 2 {
                self.cofaces[2 * sigma + 1]
            } else {
                infinity
            };
            let ra = find(&mut parent, a);
            let rb = find(&mut parent, b);
            if ra == rb {
                continue;
            }
            let (child, par) = if order_of_node(ra) > order_of_node(rb) {
                (rb, ra)
            } else {
                (ra, rb)
            };
            parent[child as usize] = par;
            // Only the older root survives. Infinity has strictly
            // greater order than any finite cell, so the child is finite.
            self.edges.push(Edge {
                child,
                parent: par,
                birth: self.value[sigma],
                death: self.value[self.cells[child as usize] as usize],
            });
        }
        // Children in the merge tree, by parent node, in edge order.
        self.child_offsets =
            memory_phase::capacity_repeat!(0, num_cells + 2, (num_cells) as u64 + 2u64);
        for e in &self.edges {
            self.child_offsets[e.parent as usize + 1] += 1;
        }
        for i in 1..self.child_offsets.len() {
            self.child_offsets[i] += self.child_offsets[i - 1];
        }
        self.child_edges =
            memory_phase::capacity_repeat!(0, self.edges.len(), (self.edges.len()) as u64);
        let mut at: Vec<u32> = self.child_offsets[..self.child_offsets.len() - 1].to_vec();
        for (e, edge) in self.edges.iter().enumerate() {
            let p = edge.parent as usize;
            self.child_edges[at[p] as usize] = e as u32;
            at[p] += 1;
        }
        self.parity =
            memory_phase::capacity_repeat!(0, self.value.len(), (self.value.len()) as u64);
    }

    /// The merges of positive persistence (a merge whose face and absorbed
    /// cell have the same value is created and destroyed at one instant: it stays
    /// in the tree but gives no result), sorted by (birth, death), stably.
    fn sorted_pairs(&self) -> Vec<PairRef> {
        let mut pairs: Vec<PairRef> = memory_phase::capacity_collect!(self
            .edges
            .iter()
            .enumerate()
            .filter(|(_, e)| e.death > e.birth)
            .map(|(i, e)| PairRef {
                birth: e.birth,
                death: e.death,
                edge: i as u32,
            }));
        // The values are finite, so partial_cmp never fails; -0 and +0 are equal.
        pairs.sort_by(|a, b| {
            a.birth
                .partial_cmp(&b.birth)
                .unwrap_or(core::cmp::Ordering::Equal)
                .then(
                    a.death
                        .partial_cmp(&b.death)
                        .unwrap_or(core::cmp::Ordering::Equal),
                )
        });
        pairs
    }

    /// Appends the optimal volume of tree edge `edge` (the descendants of its
    /// child, child included) and its Z/2 boundary to `out`.
    fn append(&mut self, edge: u32, out: &mut Cycles) {
        let e = self.edges[edge as usize];
        let vw = self.n + 1;
        let bw = self.n;

        // Volume: depth-first from the child, last pushed first. Every node
        // has one parent edge, so nothing is reached twice.
        self.volume.clear();
        self.stack.clear();
        self.stack.push(e.child);
        while let Some(u) = self.stack.pop() {
            self.volume.push(u);
            for k in self.child_offsets[u as usize]..self.child_offsets[u as usize + 1] {
                self.stack
                    .push(self.edges[self.child_edges[k as usize] as usize].child);
            }
        }

        // Boundary: the (n-1)-faces of odd incidence.
        self.touched.clear();
        for &u in &self.volume {
            for &x in &self.cell_facets[u as usize * vw..(u as usize + 1) * vw] {
                if self.parity[x as usize] == 0 {
                    self.touched.push(x);
                }
                self.parity[x as usize] ^= 1;
            }
        }
        self.odd.clear();
        for &s in &self.touched {
            if self.parity[s as usize] & 1 != 0 {
                self.odd.push(s);
            }
            self.parity[s as usize] = 0;
        }
        {
            let (vertices, offsets) = (&self.vertices, &self.offsets);
            self.odd.sort_unstable_by(|&a, &b| {
                vertices[offsets[a as usize] as usize..][..bw]
                    .cmp(&vertices[offsets[b as usize] as usize..][..bw])
            });
        }

        out.birth.push(e.birth);
        out.death.push(e.death);
        for &u in &self.volume {
            let a = self.offsets[self.cells[u as usize] as usize] as usize;
            out.volume_vertices
                .extend_from_slice(&self.vertices[a..a + vw]);
        }
        out.volume_offsets
            .push(last(&out.volume_offsets) + self.volume.len() as u32);
        self.cycle.clear();
        for &s in &self.odd {
            let a = self.offsets[s as usize] as usize;
            out.boundary_vertices
                .extend_from_slice(&self.vertices[a..a + bw]);
            self.cycle.extend_from_slice(&self.vertices[a..a + bw]);
        }
        out.boundary_offsets
            .push(last(&out.boundary_offsets) + self.odd.len() as u32);
        self.cycle.sort_unstable();
        self.cycle.dedup();
        out.cycle_vertices.extend_from_slice(&self.cycle);
        out.cycle_vertex_offsets
            .push(out.cycle_vertices.len() as u32);
        out.found.push(u8::from(!self.cycle.is_empty()));
    }
}

#[cfg(test)]
mod dual_contracts {
    use super::*;

    #[test]
    fn the_index_retains_the_first_payload_across_rehashes() {
        let mut tuples = TupleIndex::new(2);
        assert_eq!(tuples.find(&[0, 0]), None);
        for i in 0..1024 {
            assert!(tuples.insert_if_absent(&[i, -i], i as u32));
            assert!(!tuples.insert_if_absent(&[i, -i], u32::MAX));
        }
        for i in 0..1024 {
            assert_eq!(tuples.find(&[i, -i]), Some(i as u32));
        }
    }

    #[test]
    fn dangling_faces_and_duplicate_vertices() {
        assert!(Simplices::new(&[], &[0], &[]).unwrap().is_empty());
        // An isolated vertex and an edge. Only one finite zero-dimensional pair.
        let input = Simplices::new(&[0, 1, 2, 0, 1], &[0, 1, 2, 3, 5], &[0., 0., 0., 1.]).unwrap();
        let cycles = volume_optimal_cycles(input, 1, 0.).unwrap();
        assert_eq!(cycles.birth, [0.]);
        assert_eq!(cycles.death, [1.]);
        let repeated = Simplices::new(&[7, 6, 5, 4, 3, 2, 1, 0, 7], &[0, 9], &[0.]).unwrap();
        assert!(
            matches!(volume_optimal_cycles(repeated,8,0.),Err(Error::InvalidInput(m)) if m.contains("duplicate vertices"))
        );
    }
}
