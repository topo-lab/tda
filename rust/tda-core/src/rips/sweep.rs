//! Column assembly by sweeping the edges in filtration order.
//!
//! During the sweep, `B[v]` holds the neighbours of `v` through edges of
//! rank `< r`. For the edge `e = {a, b}` of rank `r`, its *lens*
//! `L = B[a] ∩ B[b]` is the set of vertices `x` such that the triangle
//! `e ∪ {x}` has max edge `e`. A `d`-simplex with max edge `e` is `e ∪ S`
//! with `S ⊆ L` a clique in the graph of edges of rank `< r`.
//!
//! With keys ordered by `x` inside a max edge (see `simplex.rs`), for
//! `σ = e ∪ S`, `s1 = min S`:
//!
//! * the earliest cofacet of `σ` with the same max edge is `σ ∪ {x}` for the
//!   smallest `x` in `cand(σ) = L ∩ ⋂_{s ∈ S} B[s]`, and `σ` is the latest
//!   facet of that cofacet iff `x < s1`. So `σ` is in an apparent pair with a
//!   cofacet iff `cand(σ)` has an element below `s1` (for an edge, iff `L` is
//!   nonempty);
//! * `σ` is the apparent cofacet of its latest facet `σ \ {s1}` iff
//!   `cand(σ \ {s1})` has no element below `s1`.
//!
//! Apparent pairs have zero persistence (both simplices share the max
//! edge), so they are skipped: neither simplex becomes a column.

use super::adj::{Adj, NONE};
use super::graph::Edges;
use super::simplex::{key, Binom};
use crate::pivots::PivotMap;

/// Adjacency bitsets grown edge by edge.
pub(crate) struct Bits {
    w: usize,
    b: Vec<u64>,
}

impl Bits {
    pub fn new(n: usize) -> Self {
        let w = n.div_ceil(64);
        Bits {
            w,
            b: memory_phase::capacity_repeat!(0, w * n, (w) as u64 * (n) as u64),
        }
    }

    #[inline(always)]
    pub fn row(&self, v: u32) -> &[u64] {
        let s = v as usize * self.w;
        &self.b[s..s + self.w]
    }

    #[inline(always)]
    pub fn add_edge(&mut self, a: u32, b: u32) {
        self.b[a as usize * self.w + (b as usize >> 6)] |= 1u64 << (b & 63);
        self.b[b as usize * self.w + (a as usize >> 6)] |= 1u64 << (a & 63);
    }

    #[inline(always)]
    pub fn remove_edge(&mut self, a: u32, b: u32) {
        self.b[a as usize * self.w + (b as usize >> 6)] &= !(1u64 << (b & 63));
        self.b[b as usize * self.w + (a as usize >> 6)] &= !(1u64 << (a & 63));
    }
}

/// Dimension 1: for every edge, the smallest vertex of its lens (`NONE` if
/// the lens is empty), and the columns to reduce: edges with an empty lens
/// that are not H0 death edges, in decreasing rank.
pub(crate) fn sweep_edges(e: &Edges, is_mst: &[bool]) -> (Vec<u32>, Vec<u64>) {
    #[cfg(target_arch = "wasm32")]
    memory_phase::set(4);
    let m = e.len();
    let mut bits = Bits::new(e.n);
    let mut lens_min = memory_phase::capacity_repeat!(NONE, m, (m) as u64);
    let mut cols = Vec::new();
    for r in 0..m {
        let (a, b) = (e.u[r], e.v[r]);
        let (ra, rb) = (bits.row(a), bits.row(b));
        let mut lm = NONE;
        for (i, (x, y)) in ra.iter().zip(rb).enumerate() {
            let z = x & y;
            if z != 0 {
                lm = (i * 64) as u32 + z.trailing_zeros();
                break;
            }
        }
        lens_min[r] = lm;
        if lm == NONE && !is_mst[r] {
            cols.push(key(r as u32, 0));
        }
        bits.add_edge(a, b);
    }
    cols.reverse();
    (lens_min, cols)
}

struct Assembler<'a> {
    bits: &'a Bits,
    binom: &'a Binom,
    prev: &'a PivotMap,
    r: u32,
    /// Candidate sets per recursion level.
    levels: Vec<Vec<u64>>,
    /// Chosen elements of `S`, largest first.
    chosen: Vec<u32>,
    cols: Vec<u64>,
    sorted: Vec<u32>,
}

impl Assembler<'_> {
    /// Chooses `need` more elements of `S` below everything chosen so far
    /// from `levels[level]` (which holds `words` meaningful words).
    fn rec(&mut self, level: usize, need: usize, words: usize) {
        if need == 1 {
            self.leaf(level, words);
            return;
        }
        for i in 0..words {
            let mut z = self.levels[level][i];
            while z != 0 {
                let s = (i * 64) as u32 + z.trailing_zeros();
                z &= z - 1;
                // Next level: X ∩ B[s] ∩ [0, s).
                let q = (s >> 6) as usize;
                let row = self.bits.row(s);
                let (lo, hi) = self.levels.split_at_mut(level + 1);
                let (x, y) = (&lo[level], &mut hi[0]);
                let mut any = 0u64;
                for j in 0..q {
                    y[j] = x[j] & row[j];
                    any |= y[j];
                }
                y[q] = x[q] & row[q] & ((1u64 << (s & 63)) - 1);
                any |= y[q];
                if any != 0 {
                    self.chosen.push(s);
                    self.rec(level + 1, need - 1, q + 1);
                    self.chosen.pop();
                }
            }
        }
    }

    fn leaf(&mut self, level: usize, words: usize) {
        let mut first = true;
        for i in 0..words {
            let mut z = self.levels[level][i];
            while z != 0 {
                let s1 = (i * 64) as u32 + z.trailing_zeros();
                z &= z - 1;
                if first {
                    // σ is the apparent cofacet of σ \ {s1}: cleared.
                    first = false;
                    continue;
                }
                // Apparent with a cofacet iff X ∩ B[s1] has an element < s1.
                let x = &self.levels[level];
                let row = self.bits.row(s1);
                let q = (s1 >> 6) as usize;
                let mut hit = x[q] & row[q] & ((1u64 << (s1 & 63)) - 1);
                for j in 0..q {
                    hit |= x[j] & row[j];
                }
                if hit != 0 {
                    continue;
                }
                self.sorted.clear();
                self.sorted.push(s1);
                self.sorted.extend(self.chosen.iter().rev());
                let k = key(self.r, self.binom.colex(&self.sorted));
                if !self.prev.contains(k) {
                    self.cols.push(k);
                }
            }
        }
    }
}

/// Dimension `d >= 2`: the `d`-simplices that are neither in an apparent
/// pair nor a pivot of the dimension `d - 1` reduction (`prev`), in
/// decreasing key order.
pub(crate) fn sweep_simplices(e: &Edges, d: usize, binom: &Binom, prev: &PivotMap) -> Vec<u64> {
    #[cfg(target_arch = "wasm32")]
    memory_phase::set(4);
    debug_assert!(d >= 2);
    let m = e.len();
    let mut bits = Bits::new(e.n);
    let w = bits.w;
    let mut cols = Vec::new();
    let mut levels: Vec<Vec<u64>> = memory_phase::capacity_collect!(
        (0..d - 1).map(|_| memory_phase::capacity_repeat!(0u64, w, (w) as u64))
    );
    let mut chosen = memory_phase::capacity_vec!(d, (d) as u64);
    let mut sorted = memory_phase::capacity_vec!(d, (d) as u64);
    for r in 0..m {
        let (a, b) = (e.u[r], e.v[r]);
        let mut any = 0u64;
        {
            let (ra, rb) = (bits.row(a), bits.row(b));
            let l = &mut levels[0];
            for i in 0..w {
                l[i] = ra[i] & rb[i];
                any |= l[i];
            }
        }
        if any != 0 {
            let mut asm = Assembler {
                bits: &bits,
                binom,
                prev,
                r: r as u32,
                levels: core::mem::take(&mut levels),
                chosen: core::mem::take(&mut chosen),
                cols: core::mem::take(&mut cols),
                sorted: core::mem::take(&mut sorted),
            };
            asm.rec(0, d - 1, w);
            levels = asm.levels;
            chosen = asm.chosen;
            cols = asm.cols;
            sorted = asm.sorted;
        }
        bits.add_edge(a, b);
    }
    cols.sort_unstable_by(|x, y| y.cmp(x));
    cols
}

/// [`sweep_edges`] without the `n x n` bitsets, for large `n`: the lens of
/// each edge comes from merging the endpoints' neighbour lists and keeping
/// the vertices joined to both by edges of smaller rank.
pub(crate) fn sweep_edges_lists<A: Adj>(
    e: &Edges,
    adj: &A,
    is_mst: &[bool],
) -> (Vec<u32>, Vec<u64>) {
    #[cfg(target_arch = "wasm32")]
    memory_phase::set(4);
    let m = e.len();
    let mut lens_min = memory_phase::capacity_repeat!(NONE, m, (m) as u64);
    let mut cols = Vec::new();
    for r in 0..m {
        let r32 = r as u32;
        let mut lm = NONE;
        adj.for_common2(e.u[r], e.v[r], |x, ra, rb| {
            if ra < r32 && rb < r32 {
                lm = x;
                false
            } else {
                true
            }
        });
        lens_min[r] = lm;
        if lm == NONE && !is_mst[r] {
            cols.push(key(r32, 0));
        }
    }
    cols.reverse();
    (lens_min, cols)
}

/// [`sweep_simplices`] without the `n x n` bitsets: candidate sets are
/// sorted vertex lists, and "joined below rank r" is a rank lookup.
pub(crate) fn sweep_simplices_lists<A: Adj>(
    e: &Edges,
    adj: &A,
    d: usize,
    binom: &Binom,
    prev: &PivotMap,
) -> Vec<u64> {
    #[cfg(target_arch = "wasm32")]
    memory_phase::set(4);
    debug_assert!(d >= 2);
    let mut st = ListAssembler {
        adj,
        binom,
        prev,
        r: 0,
        levels: memory_phase::capacity_repeat!(Vec::new(), d - 1, (d) as u64 - 1u64),
        chosen: memory_phase::capacity_vec!(d, (d) as u64),
        sorted: memory_phase::capacity_vec!(d, (d) as u64),
        cols: Vec::new(),
    };
    for r in 0..e.len() {
        let r32 = r as u32;
        st.r = r32;
        let lens = &mut st.levels[0];
        lens.clear();
        adj.for_common2(e.u[r], e.v[r], |x, ra, rb| {
            if ra < r32 && rb < r32 {
                lens.push(x);
            }
            true
        });
        if !st.levels[0].is_empty() {
            st.rec(0, d - 1);
        }
    }
    let mut cols = st.cols;
    cols.sort_unstable_by(|x, y| y.cmp(x));
    cols
}

struct ListAssembler<'a, A: Adj> {
    adj: &'a A,
    binom: &'a Binom,
    prev: &'a PivotMap,
    r: u32,
    levels: Vec<Vec<u32>>,
    chosen: Vec<u32>,
    sorted: Vec<u32>,
    cols: Vec<u64>,
}

impl<A: Adj> ListAssembler<'_, A> {
    /// Same recursion as `Assembler::rec`, on sorted lists.
    fn rec(&mut self, level: usize, need: usize) {
        if need == 1 {
            let x = &self.levels[level];
            for (idx, &s1) in x.iter().enumerate() {
                if idx == 0 {
                    continue; // the apparent cofacet of σ \ {s1}: cleared
                }
                if x[..idx].iter().any(|&y| self.adj.rank(y, s1) < self.r) {
                    continue; // apparent with a cofacet
                }
                self.sorted.clear();
                self.sorted.push(s1);
                self.sorted.extend(self.chosen.iter().rev());
                let k = key(self.r, self.binom.colex(&self.sorted));
                if !self.prev.contains(k) {
                    self.cols.push(k);
                }
            }
            return;
        }
        for i in 0..self.levels[level].len() {
            let s = self.levels[level][i];
            let (lo, hi) = self.levels.split_at_mut(level + 1);
            let next = &mut hi[0];
            next.clear();
            for &y in &lo[level] {
                if y >= s {
                    break;
                }
                if self.adj.rank(y, s) < self.r {
                    next.push(y);
                }
            }
            if !next.is_empty() {
                self.chosen.push(s);
                self.rec(level + 1, need - 1);
                self.chosen.pop();
            }
        }
    }
}

#[cfg(test)]
#[test]
fn multiword_contracts() {
    use super::{adj::SparseAdj, graph};
    // Pad the complete graph with isolated vertices so its common
    // neighbours straddle a word boundary. The same simplices are
    // cleared by apparent pairs using sorted lists and bit rows.
    let mut points: Vec<_> = (0..62).map(|i| 100. + i as f64 * 10.).collect();
    points.extend([0.; 7]);
    let (e, _) = graph::edges_from_points(&points, 1, 0.);
    assert_eq!(e.len(), 21);
    let adj = SparseAdj::new(&e);
    let binom = Binom::new(e.n, 6);
    let empty = PivotMap::with_capacity(1);
    for d in 2..=4 {
        let rows = sweep_simplices(&e, d, &binom, &empty);
        let lists = sweep_simplices_lists(&e, &adj, d, &binom, &empty);
        assert_eq!(rows, lists);
        assert!(rows.is_empty());
    }
}
