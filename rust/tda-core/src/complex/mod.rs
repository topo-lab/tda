//! Filtered simplicial and cubical complexes as flat arrays, built and
//! ordered without a simplex tree.
//!
//! * [`Complex::flag_from_points`], [`Complex::flag_from_matrix`],
//!   [`Complex::flag_from_edges`]: flag (clique) complexes, the Vietoris–Rips
//!   complex among them, by clique enumeration over a sorted neighbour graph
//!   (`flag.rs`). Values are GUDHI's to the bit: distances in GUDHI's order
//!   and a simplex at the maximum of its edges.
//! * [`Complex::from_flat`]: an explicit complex given as CSR arrays,
//!   validated (closed, monotone, no repeated simplex or vertex) and put in
//!   the order below (`explicit.rs`); [`Complex::from_flat_with`] can keep a
//!   builder's face/coface inversions, and [`Complex::lowered`] gives the
//!   copy with each face lowered to its smallest coface, for persistence.
//! * [`cubical_cells`]: every cell of a T-construction cubical complex in
//!   bitmap order (`cubical.rs`).
//! * [`close_simplices`]: the closure of a list of simplices, every face at
//!   the smallest value of the listed simplices containing it (`close.rs`).
//!
//! [`Complex::persistence`] reduces a complex (its lowered copy when a face
//! is valued above a coface); [`Complex::persistence_with_simplices`] also
//! gives the simplices of each pair.
//!
//! # The simplex order
//!
//! A [`Complex`] lists its simplices in one total order, a filtration order
//! (every face before its cofaces):
//!
//! 1. by filtration value (`-0` equal to `+0`);
//! 2. then by dimension;
//! 3. then lexicographically on the vertex ids in increasing order: the
//!    smallest vertices compared first, then the next smallest, and so on
//!    (the order Python's `sorted` gives the vertex lists).
//!
//! The vertex ids of a simplex are listed in increasing order, as GUDHI's
//! Python interface and Dionysus list them. A face comes before
//! every coface: its value is no larger (the complexes are monotone) and, at
//! an equal value, its dimension is smaller. The order depends on the
//! complex only, not on the order its simplices or their vertices were given
//! in.
//!
//! Inside, vertices are numbered by ordinals in DECREASING id order, and each
//! dimension is a `Block` of rows of decreasing ordinals in colex order
//! (the order of the combinatorial number system, which the clique
//! enumeration produces and the facet lookup searches). A row of decreasing
//! ordinals is the vertex list in increasing id order, and colex order on
//! the ordinals is the lexicographic order on those lists, backwards; so
//! [`Complex::prepare`] gets the order above by a stable sort by value of
//! the blocks read last row first.
//!
//! # Facets
//!
//! For persistence every simplex of dimension `d >= 1` also gets its `d + 1`
//! facets, as positions in that order: facet `j` omits the `j`-th vertex of
//! the increasing list (for an edge `[a, b]`, the positions of `[b]` and
//! `[a]`), the boundary `sum_j (-1)^j [v_0 .. v_j-hat .. v_d]`.

mod close;
mod cubical;
mod explicit;
mod flag;

pub(crate) use close::check_list_offsets;
pub use close::{close_simplices, SimplexList};
pub use cubical::{cubical_cells, CubicalCells};

use crate::sort::f64_key;
use crate::Error;

/// Most simplices a complex may have (about 2^25 = 33.5 million). A complex
/// that size needs well over a gigabyte at every stage (the enumeration, the
/// order, the facets), which is past what a 32-bit WebAssembly memory can
/// hold next to anything else; larger requests are refused up front.
pub const MAX_SIMPLICES: usize = 1 << 25;

/// Largest simplex dimension (vertex lists are at most 255 long).
pub const MAX_DIMENSION: usize = 254;

const NONE: u32 = u32::MAX;

/// Whether an explicit complex must be monotone (no face valued above one of
/// its cofaces); see [`Complex::from_flat_with`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Monotonicity {
    /// Refuse a face valued above a coface, naming both (a caller's complex).
    Require,
    /// Accept it and keep both values (a builder's own complex, whose values
    /// come from separate arithmetic per simplex).
    Keep,
}

/// The simplices of one dimension in colex order.
#[derive(Clone, Debug, Default)]
pub(crate) struct Block {
    /// Vertices per simplex (dimension + 1).
    pub width: usize,
    /// `width` vertex ordinals per simplex, strictly decreasing.
    pub verts: Vec<u32>,
    /// Value per simplex (explicit complexes; empty when `ranks` is used).
    pub values: Vec<f64>,
    /// Rank of each simplex's value in [`Complex::table`] (flag complexes;
    /// empty when `values` is used). Equal values have equal ranks.
    pub ranks: Vec<u32>,
    /// For `width >= 2`: `first[m]` is the first simplex whose largest
    /// ordinal is `>= m` (length `num_vertices + 1`); empty for dense edges.
    pub first: Vec<u32>,
    /// The facets as local indices into the block below, `width` per
    /// simplex, facet `j` omitting the row's entry `j`; empty until computed.
    pub facets: Vec<u32>,
    /// For `width >= 2`, when it fits: every row but its first (largest)
    /// vertex packed into one key, `tail_bits` per vertex, so that a facet
    /// is found by a binary search on integers. Empty otherwise.
    pub tails: Vec<u64>,
    pub tail_bits: u32,
    /// For small dense edge blocks, local positions at hi * (hi - 1) / 2 + lo.
    /// NONE marks absent edges; replaces first/tails rather than adding to them.
    edge_positions: Vec<u32>,
}

impl Block {
    fn new(width: usize) -> Self {
        Block {
            width,
            ..Block::default()
        }
    }

    pub fn len(&self) -> usize {
        self.verts.len() / self.width
    }

    #[inline(always)]
    pub fn row(&self, i: usize) -> &[u32] {
        &self.verts[i * self.width..(i + 1) * self.width]
    }

    /// Indexes sorted rows: bounded dense edge positions, or first/tails search.
    fn index_first(&mut self, nv: usize) -> Result<(), Error> {
        let w = self.width;
        if w < 2 {
            return Ok(());
        }
        if w == 2 {
            if let Some(entries) = nv.checked_mul(nv.saturating_sub(1)).map(|n| n / 2) {
                // At most 256 KiB and four slots per actual edge. Larger or
                // sparse blocks retain the packed-key binary search below.
                if entries > 0 && entries <= 1 << 16 && self.len() >= entries.div_ceil(4) {
                    let mut positions = alloc(entries, NONE)?;
                    for (i, row) in self.verts.chunks_exact(2).enumerate() {
                        let (hi, lo) = (row[0] as usize, row[1] as usize);
                        positions[hi * (hi - 1) / 2 + lo] = i as u32;
                    }
                    self.edge_positions = positions;
                    return Ok(());
                }
            }
        }
        let mut first = alloc(nv + 1, 0u32)?;
        for i in 0..self.len() {
            first[self.verts[i * w] as usize + 1] += 1;
        }
        for m in 0..nv {
            first[m + 1] += first[m];
        }
        self.first = first;
        let bits = vertex_bits(nv);
        if bits * (w as u32 - 1) <= 64 {
            let mut tails = with_capacity(self.len())?;
            for i in 0..self.len() {
                tails.push(pack(&self.verts[i * w + 1..(i + 1) * w], bits));
            }
            self.tails = tails;
            self.tail_bits = bits;
        }
        Ok(())
    }

    /// Local index of `face` (decreasing ordinals, length `self.width`).
    #[inline]
    fn find(&self, face: &[u32]) -> Option<u32> {
        let w = self.width;
        debug_assert_eq!(face.len(), w);
        if w == 1 {
            // The vertex block holds every ordinal, in order.
            return Some(face[0]);
        }
        if w == 2 && !self.edge_positions.is_empty() {
            let (hi, lo) = (face[0] as usize, face[1] as usize);
            let position = self.edge_positions[hi * (hi - 1) / 2 + lo];
            return (position != NONE).then_some(position);
        }
        let m = face[0] as usize;
        let (mut lo, mut hi) = (self.first[m] as usize, self.first[m + 1] as usize);
        let tail = &face[1..];
        if !self.tails.is_empty() {
            let key = pack(tail, self.tail_bits);
            return self.tails[lo..hi]
                .binary_search(&key)
                .ok()
                .map(|i| (lo + i) as u32);
        }
        while lo < hi {
            let mid = lo + (hi - lo) / 2;
            let row = &self.verts[mid * w + 1..(mid + 1) * w];
            match row.cmp(tail) {
                core::cmp::Ordering::Less => lo = mid + 1,
                core::cmp::Ordering::Greater => hi = mid,
                core::cmp::Ordering::Equal => return Some(mid as u32),
            }
        }
        None
    }
}

/// Bits that hold a vertex ordinal below `nv`.
pub(crate) fn vertex_bits(nv: usize) -> u32 {
    usize::BITS - (nv.max(2) - 1).leading_zeros()
}

/// Ordinals packed big-endian, `bits` each: lexicographic order of the
/// slices is the order of the keys.
#[inline(always)]
pub(crate) fn pack(ordinals: &[u32], bits: u32) -> u64 {
    let mut k = 0u64;
    for &o in ordinals {
        k = (k << bits) | u64::from(o);
    }
    k
}

/// Why [`find_facets`] stopped.
pub(crate) enum FacetError {
    /// Facet `j` of simplex `i` of the upper block is not in the lower one.
    Missing(usize, usize),
    /// The output could not be allocated.
    OutOfMemory(Error),
}

/// Facets of every simplex of `upper` as local indices into `lower`.
///
/// A missing facet is reported for the first simplex in lexicographic order
/// on the increasing vertex lists, which is the last in block order, and as
/// the first of its faces in that order, its last facet.
pub(crate) fn find_facets(lower: &Block, upper: &Block) -> Result<Vec<u32>, FacetError> {
    let w = upper.width;
    let mut out = with_capacity(upper.verts.len()).map_err(FacetError::OutOfMemory)?;
    if lower.width == 1 && w == 2 {
        // Keep vertex facets outside the general lookup loop. The dense-edge
        // branch otherwise prevents LLVM from hoisting this case, including
        // on sparse and over-budget complexes that never use the new index.
        for edge in upper.verts.chunks_exact(2) {
            out.push(edge[1]);
            out.push(edge[0]);
        }
        return Ok(out);
    }
    let mut face = [0u32; MAX_DIMENSION + 1];
    let mut missing = None;
    for i in 0..upper.len() {
        let row = upper.row(i);
        for j in 0..w {
            let mut k = 0;
            for (t, &v) in row.iter().enumerate() {
                if t != j {
                    face[k] = v;
                    k += 1;
                }
            }
            match lower.find(&face[..w - 1]) {
                Some(f) => out.push(f),
                None => {
                    missing = Some(i);
                    out.push(NONE);
                }
            }
        }
    }
    if let Some(i) = missing {
        let j = (0..w).rev().find(|&j| out[i * w + j] == NONE).unwrap_or(0);
        return Err(FacetError::Missing(i, j));
    }
    Ok(out)
}

/// The arrays in the documented order (see the module documentation).
#[derive(Clone, Debug, Default)]
struct Canon {
    /// Global index (block offset + local index) -> position in the order.
    pos: Vec<u32>,
    dims: Vec<u8>,
    values: Vec<f64>,
    offsets: Vec<u32>,
    vertices: Option<Vec<i32>>,
    facets: Option<Vec<u32>>,
}

/// Vertex ordinal -> vertex id. Ordinals run in decreasing id order (see
/// the module documentation).
#[derive(Clone, Debug)]
pub(crate) enum Ids {
    /// The ids `0 .. n`: ordinal `o` is vertex `n - 1 - o` (flag complexes).
    Reversed(usize),
    /// `ids[o]`, decreasing (explicit complexes).
    Table(Vec<i32>),
}

impl Ids {
    #[inline(always)]
    fn id(&self, ordinal: u32) -> i32 {
        match self {
            Ids::Reversed(n) => (n - 1 - ordinal as usize) as i32,
            Ids::Table(ids) => ids[ordinal as usize],
        }
    }
}

/// A filtered simplicial complex, simplices in the documented order once
/// [`Complex::prepare`] has run.
#[derive(Clone, Debug)]
pub struct Complex {
    /// Vertex ordinal -> vertex id.
    ids: Ids,
    /// The distinct values in increasing order, when the blocks hold ranks
    /// into it instead of values.
    table: Option<Vec<f64>>,
    /// Per dimension, in colex order.
    blocks: Vec<Block>,
    canon: Option<Canon>,
}

pub(crate) fn check_vertex_entries(total: usize) -> Result<(), Error> {
    if total >= u32::MAX as usize {
        return Err(Error::TooLarge(
            "the complex has more than 2^32 - 1 vertex entries".into(),
        ));
    }
    Ok(())
}

/// A `Vec` of `n` copies of `value`, or [`Error::TooLarge`] if the memory is
/// not there.
pub(crate) fn alloc<T: Clone>(n: usize, value: T) -> Result<Vec<T>, Error> {
    let mut v = Vec::new();
    memory_phase::capacity_try_reserve!(v, n, (n) as u64, try_reserve_exact)
        .map_err(|_| out_of_memory(n))?;
    memory_phase::capacity_resize!(v, n, (n) as u64, value);
    Ok(v)
}

/// An empty `Vec` with room for `n` elements, or [`Error::TooLarge`].
pub(crate) fn with_capacity<T>(n: usize) -> Result<Vec<T>, Error> {
    let mut v = Vec::new();
    memory_phase::capacity_try_reserve!(v, n, (n) as u64, try_reserve_exact)
        .map_err(|_| out_of_memory(n))?;
    Ok(v)
}

pub(crate) fn out_of_memory(n: usize) -> Error {
    Error::TooLarge(format!("out of memory allocating {n} elements"))
}

pub(crate) fn too_many(what: &str, count: usize) -> Error {
    Error::TooLarge(format!(
        "{what} would have more than {MAX_SIMPLICES} simplices ({count} or more); \
         lower the threshold or the simplex dimension"
    ))
}

impl Complex {
    fn from_blocks(ids: Ids, table: Option<Vec<f64>>, blocks: Vec<Block>) -> Self {
        Complex {
            ids,
            table,
            blocks,
            canon: None,
        }
    }

    /// Number of simplices.
    pub fn len(&self) -> usize {
        self.blocks.iter().map(Block::len).sum()
    }

    /// Whether the complex has no simplex.
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Number of simplices of each dimension.
    pub fn counts(&self) -> Vec<usize> {
        memory_phase::capacity_collect!(self.blocks.iter().map(Block::len))
    }

    /// Computes the documented order and, on request, the vertex lists and
    /// the facets in it. Idempotent; later calls only add what is missing.
    pub fn prepare(&mut self, vertices: bool, facets: bool) -> Result<(), Error> {
        if self.canon.is_none() {
            self.canon = Some(self.order()?);
        }
        if facets && self.canon.as_ref().is_some_and(|c| c.facets.is_none()) {
            self.compute_local_facets()?;
            let f = self.canonical_facets()?;
            self.canon.as_mut().unwrap().facets = Some(f);
        }
        if vertices && self.canon.as_ref().is_some_and(|c| c.vertices.is_none()) {
            let v = self.canonical_vertices()?;
            self.canon.as_mut().unwrap().vertices = Some(v);
        }
        Ok(())
    }

    /// The copy that persistence reads when a face is valued above one of
    /// its cofaces: every face lowered to the smallest value among its
    /// cofaces, taken from the top dimension down (so a vertex under an edge
    /// under a triangle takes the triangle's value), the copy in the
    /// documented order of the lowered values. `None` when no face is valued
    /// above a coface (`-0` and `+0` are equal), which is always the case for
    /// a flag complex (a simplex at the largest value of its edges) and for a
    /// complex accepted with [`Monotonicity::Require`]. The persistence of
    /// the lowered copy is that of the sublevel sets of the function
    /// `min(f(face), f(coface) for every coface)`, the smallest filtration
    /// that keeps each simplex no later than any of its cofaces. Computes the
    /// facets of `self` if it has none; `self` is otherwise unchanged.
    pub fn lowered(&mut self) -> Result<Option<Complex>, Error> {
        if self.table.is_some() {
            return Ok(None);
        }
        self.compute_local_facets()?;
        let mut inverted = false;
        'blocks: for d in 1..self.blocks.len() {
            let (lower, upper) = (&self.blocks[d - 1], &self.blocks[d]);
            let w = upper.width;
            for i in 0..upper.len() {
                let v = upper.values[i];
                for &f in &upper.facets[i * w..(i + 1) * w] {
                    if lower.values[f as usize] > v {
                        inverted = true;
                        break 'blocks;
                    }
                }
            }
        }
        if !inverted {
            return Ok(None);
        }
        let mut blocks = self.blocks.clone();
        for d in (1..blocks.len()).rev() {
            let (lo, hi) = blocks.split_at_mut(d);
            let (lower, upper) = (&mut lo[d - 1], &hi[0]);
            let w = upper.width;
            for i in 0..upper.len() {
                let v = upper.values[i];
                for &f in &upper.facets[i * w..(i + 1) * w] {
                    let fv = &mut lower.values[f as usize];
                    if *fv > v {
                        *fv = v;
                    }
                }
            }
        }
        Ok(Some(Complex::from_blocks(self.ids.clone(), None, blocks)))
    }

    fn canon(&self) -> &Canon {
        self.canon
            .as_ref()
            .expect("Complex::prepare must run before the ordered arrays are read")
    }

    /// Dimension of each simplex, in the documented order.
    pub fn dims(&self) -> &[u8] {
        &self.canon().dims
    }

    /// Value of each simplex, in the documented order (non-decreasing).
    pub fn values(&self) -> &[f64] {
        &self.canon().values
    }

    /// CSR offsets (length `len() + 1`): simplex `k` owns
    /// `vertices()[offsets[k]..offsets[k + 1]]` and, for dimension `>= 1`,
    /// `facets()[offsets[k]..offsets[k + 1]]`.
    pub fn offsets(&self) -> &[u32] {
        &self.canon().offsets
    }

    /// Vertex ids per simplex, increasing; empty unless prepared with `vertices`.
    pub fn vertices(&self) -> &[i32] {
        self.canon().vertices.as_deref().unwrap_or(&[])
    }

    /// Facets per simplex as positions in the order (facet `j` omits the
    /// `j`-th vertex of the increasing list); `u32::MAX` in the slot of a
    /// vertex. Empty unless prepared with `facets`.
    pub fn facets(&self) -> &[u32] {
        self.canon().facets.as_deref().unwrap_or(&[])
    }

    fn bases(&self) -> Vec<usize> {
        let mut bases =
            memory_phase::capacity_vec!(self.blocks.len() + 1, (self.blocks.len()) as u64 + 1u64);
        let mut at = 0;
        bases.push(0);
        for b in &self.blocks {
            at += b.len();
            bases.push(at);
        }
        bases
    }

    /// Stable sort of the simplices, given block by block (dimension, then
    /// each block last row first: lexicographic on the increasing vertex
    /// lists), by value: the documented order. A counting sort when the
    /// blocks hold value ranks, a radix sort of the values otherwise.
    fn order(&self) -> Result<Canon, Error> {
        let n = self.len();
        // Every constructor enforces the simplex limit. A width-w
        // simplex has 2^w - 1 nonempty faces, so w <= 25 at this limit.
        // Even the sum of all widths fits below the reserved index.
        const { assert!(MAX_SIMPLICES <= 1 << 25 && 25 * MAX_SIMPLICES < NONE as usize) }
        debug_assert!(n <= MAX_SIMPLICES);
        let mut pos = alloc(n, 0u32)?;
        if let Some(table) = &self.table {
            let mut start = alloc(table.len() + 1, 0u32)?;
            for b in &self.blocks {
                for &r in &b.ranks {
                    start[r as usize + 1] += 1;
                }
            }
            for r in 0..table.len() {
                start[r + 1] += start[r];
            }
            let mut base = 0usize;
            for b in &self.blocks {
                for (i, &r) in b.ranks.iter().enumerate().rev() {
                    let at = &mut start[r as usize];
                    pos[base + i] = *at;
                    *at += 1;
                }
                base += b.len();
            }
        } else {
            let mut keys: Vec<u64> = with_capacity(n)?;
            let mut order: Vec<u32> = with_capacity(n)?;
            let mut base = 0usize;
            for b in &self.blocks {
                for (i, &v) in b.values.iter().enumerate().rev() {
                    keys.push(f64_key(v));
                    order.push((base + i) as u32);
                }
                base += b.len();
            }
            radix_sort_fallible(&mut keys, &mut order)?;
            drop(keys);
            for (k, &g) in order.iter().enumerate() {
                pos[g as usize] = k as u32;
            }
        }
        let mut dims = alloc(n, 0u8)?;
        let mut values = alloc(n, 0.0f64)?;
        let mut offsets = alloc(n + 1, 0u32)?;
        let mut g = 0usize;
        for (d, b) in self.blocks.iter().enumerate() {
            for i in 0..b.len() {
                let k = pos[g] as usize;
                dims[k] = d as u8;
                values[k] = match &self.table {
                    Some(t) => t[b.ranks[i] as usize],
                    None => b.values[i],
                };
                offsets[k + 1] = (d + 1) as u32;
                g += 1;
            }
        }
        let mut total = 0u64;
        for o in offsets.iter_mut() {
            total += u64::from(*o);
            debug_assert!(total < u64::from(NONE));
            *o = total as u32;
        }
        Ok(Canon {
            pos,
            dims,
            values,
            offsets,
            vertices: None,
            facets: None,
        })
    }

    /// Facets as local indices, for every block that does not have them
    /// yet. A flag complex or a validated explicit one is closed, so nothing
    /// can be missing here.
    fn compute_local_facets(&mut self) -> Result<(), Error> {
        for d in 1..self.blocks.len() {
            if !self.blocks[d].facets.is_empty() || self.blocks[d].len() == 0 {
                continue;
            }
            let (lo, hi) = self.blocks.split_at_mut(d);
            match find_facets(&lo[d - 1], &hi[0]) {
                Ok(f) => hi[0].facets = f,
                Err(FacetError::OutOfMemory(e)) => return Err(e),
                Err(FacetError::Missing(i, j)) => {
                    return Err(Error::InvalidInput(format!(
                        "internal: facet {j} of simplex {i} of dimension {d} is missing"
                    )))
                }
            }
        }
        Ok(())
    }

    fn canonical_facets(&self) -> Result<Vec<u32>, Error> {
        let c = self.canon();
        let n = self.len();
        let mut facets = alloc(c.offsets[n] as usize, NONE)?;
        let bases = self.bases();
        for (d, b) in self.blocks.iter().enumerate().skip(1) {
            let w = b.width;
            let below = bases[d - 1];
            for i in 0..b.len() {
                let k = c.pos[bases[d] + i] as usize;
                let at = c.offsets[k] as usize;
                for j in 0..w {
                    facets[at + j] = c.pos[below + b.facets[i * w + j] as usize];
                }
            }
        }
        Ok(facets)
    }

    fn canonical_vertices(&self) -> Result<Vec<i32>, Error> {
        let c = self.canon();
        let n = self.len();
        let mut out = alloc(c.offsets[n] as usize, 0i32)?;
        let bases = self.bases();
        for (d, b) in self.blocks.iter().enumerate() {
            let w = b.width;
            for i in 0..b.len() {
                let k = c.pos[bases[d] + i] as usize;
                let at = c.offsets[k] as usize;
                // Decreasing ordinals are increasing ids.
                let row = b.row(i);
                for j in 0..w {
                    out[at + j] = self.ids.id(row[j]);
                }
            }
        }
        Ok(out)
    }
}

/// [`crate::sort::radix_sort`] with its scratch memory allocated fallibly.
pub(crate) fn radix_sort_fallible<T: Copy + Default>(
    keys: &mut Vec<u64>,
    vals: &mut Vec<T>,
) -> Result<(), Error> {
    const BITS: u32 = 11;
    const RADIX: usize = 1 << BITS;
    const MASK: u64 = (RADIX as u64) - 1;
    let n = keys.len();
    if n < 2 {
        return Ok(());
    }
    // A few dozen keys do not repay zeroing several 2048-bin histograms.
    // Keep equal keys in input order, which determines filtration tie order.
    if n <= 48 {
        for i in 1..n {
            let (key, value) = (keys[i], vals[i]);
            let mut j = i;
            while j > 0 && keys[j - 1] > key {
                keys[j] = keys[j - 1];
                vals[j] = vals[j - 1];
                j -= 1;
            }
            keys[j] = key;
            vals[j] = value;
        }
        return Ok(());
    }
    if n <= 384 {
        // Each key above its place: distinct numbers, in the stable order.
        let mut rows: Vec<u128> = with_capacity(n)?;
        rows.extend((0..).zip(&*keys).map(|(i, &k)| u128::from(k) << 32 | i));
        rows.sort_unstable();
        let mut sorted = with_capacity(n)?;
        sorted.extend(rows.iter().map(|&row| vals[row as u32 as usize]));
        for (key, row) in keys.iter_mut().zip(rows) {
            *key = (row >> 32) as u64;
        }
        *vals = sorted;
        return Ok(());
    }
    let first = keys[0];
    let mut varying = 0u64;
    let mut sorted = true;
    for w in keys.windows(2) {
        sorted &= w[0] <= w[1];
    }
    if sorted {
        return Ok(());
    }
    for &k in keys.iter() {
        varying |= k ^ first;
    }
    let mut shifts = [0u32; 6];
    let mut passes = 0;
    for p in 0..6 {
        let s = p * BITS;
        if (varying >> s) & MASK != 0 {
            shifts[passes] = s;
            passes += 1;
        }
    }
    let shifts = &shifts[..passes];
    let mut hist =
        memory_phase::capacity_repeat!(0u32, passes * RADIX, (passes) as u64 * (RADIX) as u64);
    for &k in keys.iter() {
        for (i, &s) in shifts.iter().enumerate() {
            hist[i * RADIX + ((k >> s) & MASK) as usize] += 1;
        }
    }
    let mut tk = alloc(n, 0u64)?;
    let mut tv = alloc(n, T::default())?;
    for (i, &s) in shifts.iter().enumerate() {
        let h = &mut hist[i * RADIX..(i + 1) * RADIX];
        let mut sum = 0u32;
        for c in h.iter_mut() {
            let t = *c;
            *c = sum;
            sum += t;
        }
        for (&k, &v) in keys.iter().zip(vals.iter()) {
            let b = ((k >> s) & MASK) as usize;
            let pos = h[b] as usize;
            h[b] += 1;
            tk[pos] = k;
            tv[pos] = v;
        }
        core::mem::swap(keys, &mut tk);
        core::mem::swap(vals, &mut tv);
    }
    Ok(())
}

#[cfg(test)]
mod tests;

#[cfg(test)]
mod block_contracts {
    use super::*;

    #[test]
    fn an_absent_edge_is_diagnosed_before_reduction() {
        let mut triangle =
            Complex::flag_from_edges(3, &[(0, 1, 1.), (1, 2, 1.), (0, 2, 1.)], 2).unwrap();
        let vertices = &triangle.blocks[0];
        for i in 0..3 {
            assert_eq!(vertices.find(&[i]), Some(i));
        }
        // The triangle has local row [2,1,0]. Removing [2,1] loses
        // precisely the facet obtained by deleting its third vertex.
        let b = &mut triangle.blocks[1];
        b.edge_positions[2] = NONE;
        let reason =
            Error::InvalidInput("internal: facet 2 of simplex 0 of dimension 2 is missing".into());
        assert_eq!(triangle.prepare(false, true).unwrap_err(), reason);
        assert_eq!(triangle.persistence(2).unwrap_err(), reason);
        assert_eq!(triangle.persistence_with_simplices(3).unwrap_err(), reason);
        triangle.table = None;
        assert_eq!(triangle.persistence(2).unwrap_err(), reason);
        assert_eq!(triangle.persistence_with_simplices(3).unwrap_err(), reason);
        assert_eq!(triangle.lowered().err(), Some(reason));
    }
    #[test]
    fn reducer_rejects_a_truncated_prepared_facet_table() {
        let mut edge = Complex::flag_from_edges(2, &[(0, 1, 1.)], 1).unwrap();
        edge.prepare(true, true).unwrap();
        edge.canon.as_mut().unwrap().facets.as_mut().unwrap().pop();
        let reason = Error::InvalidInput(
            "flat complex: offsets[3] = 4 is past the end of facets (3 entries)".into(),
        );
        assert_eq!(edge.persistence(3).unwrap_err(), reason);
        assert_eq!(edge.persistence_with_simplices(3).unwrap_err(), reason);
    }
    #[test]
    fn impossible_reservations_fail_before_touching_memory() {
        assert_eq!(
            alloc(usize::MAX, 0u32).unwrap_err(),
            out_of_memory(usize::MAX)
        );
        assert_eq!(
            with_capacity::<u64>(usize::MAX).unwrap_err(),
            out_of_memory(usize::MAX)
        );
    }
}

#[test]
fn dense_edge_index_overflow_contracts() {
    let mut empty = Block::new(2);
    // Even the linear fallback's byte count overflows. No allocation or
    // edge lookup should occur, and no partial index should be retained.
    assert_eq!(
        empty.index_first(usize::MAX - 1),
        Err(out_of_memory(usize::MAX))
    );
    assert!(empty.edge_positions.is_empty());
    assert!(empty.first.is_empty());
}
