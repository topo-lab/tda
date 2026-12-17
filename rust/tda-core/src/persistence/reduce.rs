//! The reductions: dimension 0 by the elder rule, dimensions >= 1 by
//! homology with the twist or by cohomology with clearing, and the pick
//! between the two. Generic over the crate's [`Field`]: over Z/2 the
//! columns carry no coefficients (symmetric differences), over Z/p a `u32`
//! per entry.

use super::diagram::{Diagram, DiagramPair};
use super::FilteredCells;
use crate::complex::alloc;
use crate::field::{is_prime, Field, Zp, Z2};
use crate::Error;

/// No column / no slot (cell indices are below `u32::MAX`).
const NONE: u32 = u32::MAX;

fn invalid(m: String) -> Error {
    Error::InvalidInput(m)
}

/// Checks a coefficient field:
/// `p` must be a prime ("coefficient field must be a prime, got {p}" for
/// `p <= 1` and for a composite). Every prime an `i32` holds is taken, up to
/// 2^31 - 1 ([`crate::MAX_MODULUS`]), where the crate's field arithmetic is
/// exact.
pub fn validate_coefficient_field(p: i32) -> Result<(), Error> {
    if p <= 1 || !is_prime(p as u32) {
        return Err(invalid(format!(
            "coefficient field must be a prime, got {p}"
        )));
    }
    Ok(())
}

/// Largest cell dimension (0 for an empty complex).
fn top_dimension<C: FilteredCells + ?Sized>(cx: &C) -> usize {
    (0..cx.num_cells())
        .map(|k| cx.dimension(k))
        .max()
        .map_or(0, |d| d as usize)
}

// ---- reading boundaries -----------------------------------------------------

/// Reads boundaries and checks their facet count (`d + 1` for a simplex; two for an edge and at least one
/// otherwise for a general cell), then that every facet precedes its coface.
struct Reader<'c, C: ?Sized> {
    cx: &'c C,
    cell_complex: bool,
    buf: Vec<u32>,
}

impl<'c, C: FilteredCells + ?Sized> Reader<'c, C> {
    fn new(cx: &'c C) -> Self {
        Reader {
            cx,
            cell_complex: cx.is_cell_complex(),
            buf: Vec::new(),
        }
    }

    /// The facets of cell `k` (dimension `d >= 1`), checked.
    #[inline]
    fn read(&mut self, k: u32, d: u32) -> Result<&[u32], Error> {
        let facets = self.cx.facets(k, &mut self.buf);
        let m = facets.len();
        let count_ok = if self.cell_complex {
            if d == 1 {
                m == 2
            } else {
                m >= 1
            }
        } else {
            m == d as usize + 1
        };
        if !count_ok {
            return Err(wrong_count(k, d, m));
        }
        if facets.iter().any(|&f| f >= k) {
            return Err(not_preceding(k));
        }
        Ok(facets)
    }

    /// The facets of cell `k` without the checks (`read` has seen it).
    fn reread(&mut self, k: u32) -> &[u32] {
        self.cx.facets(k, &mut self.buf)
    }
}

// Both checks refuse inputs that no simplicial complex, cubical complex
// or cone has: homology when it reads the cell (after the count and the order),
// cohomology after the edges' vertices, before reducing. A trusted view
// (FilteredCells::is_trusted) skips both.

/// Every facet of cell `k` (dimension `d >= 2`, facets already known to
/// precede it) has dimension `d - 1`.
fn check_facet_dimensions<C: FilteredCells + ?Sized>(
    cx: &C,
    k: u32,
    d: u32,
    facets: &[u32],
) -> Result<(), Error> {
    match facets.iter().find(|&&f| cx.dimension(f) != d - 1) {
        None => Ok(()),
        Some(&f) => Err(invalid(format!(
            "filtered complex: cell {k} of dimension {d} lists cell {f}, of dimension {}, as a facet",
            cx.dimension(f)
        ))),
    }
}

/// Cell `k` (dimension `d >= 2`) lists `f`, its smallest repeated facet,
/// more than once. Repeated rows can prevent a pivot from cancelling, so
/// the reduction loops forever. An edge may list one vertex twice (a loop;
/// no column is built from an edge's facets).
fn repeated_facet(k: u32, d: u32, f: u32) -> Error {
    invalid(format!(
        "filtered complex: cell {k} of dimension {d} lists cell {f} more than once as a facet"
    ))
}

/// Sorts a simplex's facets (or keys made from them). A simplex has `d + 1`
/// facets, three or four in most complexes, in no particular order: up to
/// four are put in order by a sorting network of branch-free
/// compare-exchanges (`min` and `max` compile to conditional selects, where
/// the comparisons of a general sort are unpredictable on such input), more
/// by the general sort.
#[inline(always)]
fn sort_small<T: Copy + Ord>(v: &mut [T]) {
    #[inline(always)]
    fn cx<T: Copy + Ord>(v: &mut [T], i: usize, j: usize) {
        let (a, b) = (v[i], v[j]);
        v[i] = a.min(b);
        v[j] = a.max(b);
    }
    match v.len() {
        0 | 1 => {}
        2 => cx(v, 0, 1),
        3 => {
            cx(v, 0, 1);
            cx(v, 1, 2);
            cx(v, 0, 1);
        }
        4 => {
            cx(v, 0, 1);
            cx(v, 2, 3);
            cx(v, 0, 2);
            cx(v, 1, 3);
            cx(v, 1, 2);
        }
        _ => v.sort_unstable(),
    }
}

/// The smallest entry of a sorted list that occurs more than once.
fn first_repeat(sorted: impl Iterator<Item = u32>) -> Option<u32> {
    let mut last = None;
    for x in sorted {
        if last == Some(x) {
            return Some(x);
        }
        last = Some(x);
    }
    None
}

// ---- dimension 0 --------------------------------------------------------------

/// Dimension 0 by the elder rule: union-find over the vertices (path
/// halving, union by size), each component remembering its oldest vertex
/// (the smallest cell index among its vertices). An edge joining two
/// components kills the younger, the one whose oldest vertex comes later.
struct ElderRule {
    /// Cell index -> slot, `NONE` for cells that are not vertices.
    slot_of: Vec<u32>,
    parent: Vec<u32>,
    size: Vec<u32>,
    /// Per root: the oldest vertex's cell index.
    oldest: Vec<u32>,
    /// The vertices, in filtration order.
    vertices: Vec<u32>,
}

impl ElderRule {
    fn new(num_cells: u32) -> Result<Self, Error> {
        Ok(ElderRule {
            slot_of: alloc(num_cells as usize, NONE)?,
            parent: Vec::new(),
            size: Vec::new(),
            oldest: Vec::new(),
            vertices: Vec::new(),
        })
    }

    /// Vertex `k` (a cell index) creates a component.
    fn add_vertex(&mut self, k: u32) {
        let s = self.parent.len() as u32;
        self.slot_of[k as usize] = s;
        self.parent.push(s);
        self.size.push(1);
        self.oldest.push(k);
        self.vertices.push(k);
    }

    /// The slots of the endpoints `a` and `b` of edge `k`, or an
    /// error naming the first of them that is not a vertex.
    #[inline]
    fn slots(&self, k: u32, a: u32, b: u32) -> Result<(u32, u32), Error> {
        let (sa, sb) = (self.slot_of[a as usize], self.slot_of[b as usize]);
        if sa == NONE || sb == NONE {
            return Err(not_a_vertex(k, if sa == NONE { a } else { b }));
        }
        Ok((sa, sb))
    }

    /// Edge `k` between the vertices of slots `sa` and `sb`
    /// ([`ElderRule::slots`]): true if it merged two components (the pair
    /// (oldest vertex of the younger one, `k`) is appended to `pairs` unless
    /// its length is zero), false if they were connected already (the edge
    /// creates a 1-cycle). No `Result` here: in the module (WebAssembly) the
    /// slot lookup was not inlined and returned its `Result` through
    /// memory, which cost this function and the lookup 86 ms a call on a 1D
    /// grid of a million pixels, against 67 ms without.
    #[inline]
    fn add_edge<C: FilteredCells + ?Sized>(
        &mut self,
        k: u32,
        sa: u32,
        sb: u32,
        cx: &C,
        pairs: &mut Vec<DiagramPair>,
    ) -> bool {
        let mut ra = self.find(sa);
        let mut rb = self.find(sb);
        if ra == rb {
            return false;
        }
        // The younger component dies: its oldest vertex is the later one.
        if self.oldest[ra as usize] > self.oldest[rb as usize] {
            core::mem::swap(&mut ra, &mut rb);
        }
        let born = self.oldest[rb as usize];
        if cx.value(k) - cx.value(born) > 0.0 {
            pairs.push(DiagramPair {
                dimension: 0,
                birth: cx.value(born),
                death: cx.value(k),
                birth_cell: born,
                death_cell: Some(k),
            });
        }
        // Union by size; the root that stays takes the elder's oldest vertex.
        if self.size[ra as usize] < self.size[rb as usize] {
            core::mem::swap(&mut ra, &mut rb);
        }
        let (ra, rb) = (ra as usize, rb as usize);
        self.parent[rb] = ra as u32;
        self.size[ra] += self.size[rb];
        self.oldest[ra] = self.oldest[ra].min(self.oldest[rb]);
        true
    }

    /// One essential class per component left, created at its oldest vertex,
    /// in the order of those vertices.
    fn essential<C: FilteredCells + ?Sized>(&mut self, cx: &C, out: &mut Vec<DiagramPair>) {
        for i in 0..self.vertices.len() {
            let k = self.vertices[i];
            let root = self.find(self.slot_of[k as usize]);
            if self.oldest[root as usize] == k {
                out.push(DiagramPair {
                    dimension: 0,
                    birth: cx.value(k),
                    death: f64::INFINITY,
                    birth_cell: k,
                    death_cell: None,
                });
            }
        }
    }

    /// Path halving.
    #[inline]
    fn find(&mut self, mut s: u32) -> u32 {
        while self.parent[s as usize] != s {
            let grand = self.parent[self.parent[s as usize] as usize];
            self.parent[s as usize] = grand;
            s = grand;
        }
        s
    }
}

/// Cell `k` of dimension `d` lists `m` facets, not the count its kind has.
#[cold]
#[inline(never)]
fn wrong_count(k: u32, d: u32, m: usize) -> Error {
    invalid(format!(
        "filtered complex: cell {k} of dimension {d} lists {m} facets"
    ))
}

/// A facet of cell `k` does not precede it.
#[cold]
#[inline(never)]
fn not_preceding(k: u32) -> Error {
    invalid(format!(
        "filtered complex: a facet of cell {k} does not precede it in the filtration order"
    ))
}

/// Edge `edge` lists `vertex`, which is not a vertex.
#[cold]
#[inline(never)]
fn not_a_vertex(edge: u32, vertex: u32) -> Error {
    invalid(format!(
        "filtered complex: edge {edge} lists cell {vertex}, which is not a vertex, as a facet"
    ))
}

// ---- reduced columns ------------------------------------------------------------

// Highest offset that survives sign extension from a compact word.
const COMPACT_LIMIT: usize = i32::MAX as usize;
type ReserveWords = fn(usize) -> Result<Vec<usize>, Error>;

/// No stored column (an offset no store reaches).
const NO_COLUMN: usize = usize::MAX;

/// An unchanged tetrahedron already has four rows in the owned boundary.
/// Arena offsets fit in isize (Vec's byte limit). The top half of usize,
/// except NO_COLUMN, can refer back to a cell. Larger ids use the arena.
#[inline]
fn deferred_tetrahedron(k: u32) -> Option<usize> {
    ((k as usize) < isize::MAX as usize).then(|| !(k as usize + 1))
}

#[inline]
fn z2_rows<'a, const DEFER: bool, C: FilteredCells + ?Sized, E: Copy>(
    owner: usize,
    cx: &C,
    store: &'a ColumnStore<E>,
    buf: &mut Vec<u32>,
    four: &'a mut [u32; 4],
) -> &'a [u32] {
    if DEFER && owner > isize::MAX as usize {
        let k = (!owner - 1) as u32;
        four.copy_from_slice(cx.facets(k, buf));
        sort_small(four);
        four
    } else {
        let (a, b) = store.range(owner);
        &store.rows[a..b]
    }
}

/// On a 64-bit host most alpha pivots need only one 32-bit word: an
/// arena offset or a complemented cell id. Widen once if either outgrows
/// the compact representation. The serial oracle uses native offsets.
struct PivotTable<const COMPACT: bool, const COMPACT_MAX: usize = COMPACT_LIMIT> {
    compact: Vec<u32>,
    wide: Vec<usize>,
}

impl<const COMPACT: bool, const COMPACT_MAX: usize> PivotTable<COMPACT, COMPACT_MAX> {
    fn new(n: usize) -> Result<Self, Error> {
        if COMPACT && usize::BITS > 32 {
            Ok(Self {
                compact: alloc(n, u32::MAX)?,
                wide: Vec::new(),
            })
        } else {
            Ok(Self {
                compact: Vec::new(),
                wide: alloc(n, NO_COLUMN)?,
            })
        }
    }

    #[inline]
    fn get(&self, row: usize) -> usize {
        if COMPACT && usize::BITS > 32 && self.wide.is_empty() {
            self.compact[row] as i32 as isize as usize
        } else {
            self.wide[row]
        }
    }

    #[inline]
    fn set(&mut self, row: usize, owner: usize, reserve: ReserveWords) -> Result<(), Error> {
        if COMPACT && usize::BITS > 32 && self.wide.is_empty() {
            if owner.min(!owner) <= COMPACT_MAX {
                self.compact[row] = owner as u32;
                return Ok(());
            }
            return self.widen(reserve).map(|()| self.wide[row] = owner);
        }
        self.wide[row] = owner;
        Ok(())
    }

    #[cold]
    fn widen(&mut self, reserve: ReserveWords) -> Result<(), Error> {
        reserve(self.compact.len()).map(|mut wide| {
            wide.extend(self.compact.iter().map(|&x| x as i32 as isize as usize));
            self.wide = wide;
            self.compact = Vec::new();
        })
    }
}

/// The reduced columns of one dimension, packed one after another, each
/// after a header entry holding its length, and found by the offset of that
/// header: the pivot table maps a row straight to its column, two dependent
/// loads per reduction step.
struct ColumnStore<E> {
    rows: Vec<u32>,
    /// Over Z/p, parallel to `rows` (the header's slot holds a copy of the
    /// first coefficient); empty over Z/2.
    coefficients: Vec<E>,
}

impl<E: Copy> ColumnStore<E> {
    fn new() -> Self {
        ColumnStore {
            rows: Vec::new(),
            coefficients: Vec::new(),
        }
    }

    /// Stores a nonempty column; returns its offset.
    fn add(&mut self, rows: &[u32], coefficients: &[E]) -> usize {
        let at = self.rows.len();
        // A column has fewer entries than the complex has cells.
        append(&mut self.rows, rows.len() as u32, rows);
        if let Some(&c) = coefficients.first() {
            append(&mut self.coefficients, c, coefficients);
        }
        at
    }

    /// The entries of the column at offset `at`: `rows[s..e]`.
    #[inline]
    fn range(&self, at: usize) -> (usize, usize) {
        let len = self.rows[at] as usize;
        (at + 1, at + 1 + len)
    }
}

/// Appends `head` then `tail` to `v`, growing it as libc++'s vector grows: a
/// new block of twice the capacity (or of what is needed), the old one copied
/// and freed. `Vec`'s own expansion calls `realloc`, and on macOS that cost the
/// column store of a Rips 2-skeleton's cohomology over Z/3 (19,700 columns,
/// 3.9 million entries) 3.5 ms a call against 2.3 ms this way, with about
/// 1,600 more minor page faults a call.
fn append<T: Copy>(v: &mut Vec<T>, head: T, tail: &[T]) {
    let need = 1 + tail.len();
    if v.capacity() - v.len() < need {
        let mut grown = memory_phase::capacity_vec!(
            v.capacity().saturating_mul(2).max(v.len() + need),
            (v.capacity().saturating_mul(2).max(v.len() + need)) as u64
        );
        grown.extend_from_slice(v);
        *v = grown;
    }
    v.push(head);
    v.extend_from_slice(tail);
}

/// The column being reduced, or the scratch the next one is merged into:
/// its entries are `rows[..len]` and, over Z/p, `coefs[..len]` (over Z/2 the
/// coefficients are `()`, which take no memory). The vectors only grow, and
/// are zero-filled when they do, so a merge writes through slices and a
/// local index. A `push` would reload and store the vector's length at every
/// entry, since a `u32` stored through the buffer may alias the length (Rust
/// has no type-based alias analysis), and that cost a tenth of the time of a
/// Rips 2-skeleton's homology over Z/2 (1.56 s against 1.42 s), which merges
/// a column of about 14 entries with one of about 3, forty million times.
struct Work<E> {
    rows: Vec<u32>,
    coefs: Vec<E>,
    len: usize,
}

impl<E: Copy> Work<E> {
    fn new() -> Self {
        Work {
            rows: Vec::new(),
            coefs: Vec::new(),
            len: 0,
        }
    }

    /// Room for `n` entries (`fill` for new coefficient slots).
    #[inline(always)]
    fn ensure(&mut self, n: usize, fill: E) {
        if self.rows.len() < n {
            self.grow(n, fill);
        }
    }

    #[cold]
    #[inline(never)]
    fn grow(&mut self, n: usize, fill: E) {
        memory_phase::capacity_resize!(self.rows, n, (n) as u64, 0);
        memory_phase::capacity_resize!(self.coefs, n, (n) as u64, fill);
    }

    #[inline]
    fn rows(&self) -> &[u32] {
        &self.rows[..self.len]
    }

    #[inline]
    fn coefs(&self) -> &[E] {
        &self.coefs[..self.len]
    }
}

/// `out = a + factor * b` for the sorted columns `a` (`rows`, `coefs`) and
/// `b` (column `owner` of `store`), the factor cancelling the entry of `a`
/// at the pivot (its last entry for homology, its first for cohomology),
/// zero sums dropped. Both columns are without a repeated
/// row (a checked view's cell listing a facet twice is refused before any
/// column is built from it; a trusted view lists none), so the pivot
/// cancels and the reduction terminates.
#[allow(clippy::too_many_arguments)]
#[inline(always)]
fn add_scaled<F: Field>(
    f: &F,
    rows: &[u32],
    coefs: &[F::E],
    store: &ColumnStore<F::E>,
    owner: usize,
    col_pivot: F::E,
    stored_pivot: F::E,
    out: &mut Work<F::E>,
) {
    let factor = f.mul(f.neg(col_pivot), f.inv(stored_pivot));
    let (s, e) = store.range(owner);
    let (b_rows, b_coefs) = (&store.rows[s..e], &store.coefficients[s..e]);
    out.ensure(rows.len() + b_rows.len(), col_pivot);
    let (out_rows, out_coefs) = (&mut out.rows[..], &mut out.coefs[..]);
    let (mut i, mut j, mut k) = (0, 0, 0);
    while i < rows.len() && j < b_rows.len() {
        let (x, y) = (rows[i], b_rows[j]);
        if x < y {
            out_rows[k] = x;
            out_coefs[k] = coefs[i];
            k += 1;
            i += 1;
        } else if y < x {
            out_rows[k] = y;
            out_coefs[k] = f.mul(factor, b_coefs[j]);
            k += 1;
            j += 1;
        } else {
            let c = f.add(coefs[i], f.mul(factor, b_coefs[j]));
            if !f.is_zero(c) {
                out_rows[k] = x;
                out_coefs[k] = c;
                k += 1;
            }
            i += 1;
            j += 1;
        }
    }
    while i < rows.len() {
        out_rows[k] = rows[i];
        out_coefs[k] = coefs[i];
        k += 1;
        i += 1;
    }
    while j < b_rows.len() {
        out_rows[k] = b_rows[j];
        out_coefs[k] = f.mul(factor, b_coefs[j]);
        k += 1;
        j += 1;
    }
    out.len = k;
}

/// `out = a Δ b` for sorted `a` and `b` (`std::set_symmetric_difference`).
/// Driven by `b`, the stored column, which is usually several times shorter
/// than the column being reduced (about 3 entries against 14 on a Rips
/// 2-skeleton, 5 against 24 on an alpha complex): for each entry of `b`, the
/// run of `a` below it is copied by a loop with one comparison per entry,
/// then the entry cancels or is inserted. Inlined into the reductions.
#[inline(always)]
fn symmetric_difference<E: Copy>(a: &[u32], b: &[u32], out: &mut Work<E>, fill: E) {
    out.ensure(a.len() + b.len(), fill);
    let buf = &mut out.rows[..];
    let (mut i, mut k) = (0, 0);
    for &y in b {
        while i < a.len() && a[i] < y {
            buf[k] = a[i];
            k += 1;
            i += 1;
        }
        if i < a.len() && a[i] == y {
            i += 1;
        } else {
            buf[k] = y;
            k += 1;
        }
    }
    while i < a.len() {
        buf[k] = a[i];
        k += 1;
        i += 1;
    }
    out.len = k;
}

/// Continue a long Z/2 homology reduction using one bit per row. Each
/// addition visits only the owner's entries. The maximum row decreases
/// strictly as its bit cancels, so the search for it crosses each word at
/// most once. Convert back to the usual sorted column for storage.
#[cold]
fn reduce_bitset<const COMPACT: bool, const LIMIT: usize, E: Copy>(
    col: &mut Work<E>,
    words: &mut Vec<u64>,
    pivot_of: &PivotTable<COMPACT, LIMIT>,
    mut toggle: impl FnMut(usize, &mut [u64]),
    fill: E,
) {
    let mut hi = *col.rows().last().expect("nonempty column") as usize / 64;
    if words.len() <= hi {
        memory_phase::capacity_resize!(words, hi + 1, (hi + 1) as u64, 0);
    }
    toggle_rows(words, col.rows());
    loop {
        let bits = words[hi];
        if bits == 0 {
            let Some(next) = hi.checked_sub(1) else {
                col.len = 0;
                return;
            };
            hi = next;
            continue;
        }
        let low = hi * 64 + (63 - bits.leading_zeros()) as usize;
        let owner = pivot_of.get(low);
        if owner == NO_COLUMN {
            break;
        }
        toggle(owner, words);
    }
    // Higher words are already zero. Empty the remaining words for reuse.
    let active = &mut words[..=hi];
    let len = active.iter().map(|bits| bits.count_ones() as usize).sum();
    col.ensure(len, fill);
    let mut i = 0;
    for (word, bits) in active.iter_mut().enumerate() {
        let mut set = core::mem::take(bits);
        while set != 0 {
            col.rows[i] = (word * 64) as u32 + set.trailing_zeros();
            set &= set - 1;
            i += 1;
        }
    }
    col.len = len;
}

#[inline]
fn toggle_rows(words: &mut [u64], rows: &[u32]) {
    for &row in rows {
        words[row as usize / 64] ^= 1u64 << (row % 64);
    }
}

/// The diagram in the documented order from the per-dimension lists.
fn assemble(finite: Vec<Vec<DiagramPair>>, essential: Vec<Vec<DiagramPair>>) -> Diagram {
    let total = finite.iter().chain(&essential).map(Vec::len).sum();
    let mut pairs = memory_phase::capacity_vec!(total, (total) as u64);
    let mut starts = memory_phase::capacity_vec!(finite.len() + 1, (finite.len()) as u64 + 1u64);
    for (f, e) in finite.iter().zip(&essential) {
        starts.push(pairs.len());
        pairs.extend_from_slice(f);
        pairs.extend_from_slice(e);
    }
    starts.push(pairs.len());
    Diagram::from_parts(pairs, starts)
}

fn essential_pair<C: FilteredCells + ?Sized>(cx: &C, d: usize, k: u32) -> DiagramPair {
    DiagramPair {
        dimension: d as u32,
        birth: cx.value(k),
        death: f64::INFINITY,
        birth_cell: k,
        death_cell: None,
    }
}

// ---- homology with the twist --------------------------------------------------

/// The persistence diagram of `cx` over Z/`field` by homology with the twist
/// (columns by decreasing dimension; a column whose cell is the pivot of a
/// reduced column one dimension up is zero and skipped), dimension 0 by the
/// elder rule. The field is checked first ([`validate_coefficient_field`]).
/// See the module documentation for the output and the errors.
pub fn persistence_diagram<C: FilteredCells + ?Sized>(
    cx: &C,
    field: i32,
) -> Result<Diagram, Error> {
    validate_coefficient_field(field)?;
    if field == 2 {
        homology::<false, COMPACT_LIMIT, _, _>(cx, || Z2, crate::complex::with_capacity)
    } else {
        homology::<false, COMPACT_LIMIT, _, _>(
            cx,
            || Zp::new(field as u32),
            crate::complex::with_capacity,
        )
    }
}

/// Serial homology for a builder that guarantees boundaries are cycles.
/// Over Z/2, project triangle boundaries away from the elder-rule forest.
pub(crate) fn cycle_diagram<C: FilteredCells>(cx: &C, field: i32) -> Result<Diagram, Error> {
    if field == 2 {
        homology::<true, COMPACT_LIMIT, _, _>(cx, || Z2, crate::complex::with_capacity)
    } else {
        persistence_diagram(cx, field)
    }
}

/// [`persistence_diagram`] over the field `make` builds (after dimension 0).
fn homology<const COMPRESS: bool, const LIMIT: usize, C: FilteredCells + ?Sized, F: Field>(
    cx: &C,
    make: impl FnOnce() -> F,
    reserve: ReserveWords,
) -> Result<Diagram, Error> {
    #[cfg(target_arch = "wasm32")]
    memory_phase::set(7);
    let n = cx.num_cells();
    if n == 0 {
        return Ok(Diagram::default());
    }
    let top = top_dimension(cx);
    let extra_checks = !cx.is_trusted();
    let mut reader = Reader::new(cx);
    let mut finite: Vec<Vec<DiagramPair>> =
        memory_phase::capacity_repeat!(Vec::new(), top + 1, (top) as u64 + 1u64);
    let mut positive = alloc(n as usize, false)?;

    // ---- dimension 0 (and the sign of every edge): the elder rule ----------
    let mut essential0 = Vec::new();
    {
        let mut h0 = ElderRule::new(n)?;
        for k in 0..n {
            match cx.dimension(k) {
                0 => {
                    h0.add_vertex(k);
                    positive[k as usize] = true;
                }
                1 => {
                    let facets = reader.read(k, 1)?;
                    let (sa, sb) = h0.slots(k, facets[0], facets[1])?;
                    if !h0.add_edge(k, sa, sb, cx, &mut finite[0]) {
                        positive[k as usize] = true;
                    }
                }
                _ => {}
            }
        }
        h0.essential(cx, &mut essential0);
    }

    // ---- dimensions >= 1: twist reduction, top dimension first ------------
    let f = make();
    let one = f.one();
    // Row -> the reduced column holding it as pivot.
    let mut pivot_of = PivotTable::<COMPRESS, LIMIT>::new(n as usize)?;
    let (mut col, mut scratch): (Work<F::E>, Work<F::E>) = (Work::new(), Work::new());
    let mut words = Vec::new();
    let mut boundary_buf = Vec::new();
    let mut four = [0; 4];
    let mut entries: Vec<u64> = Vec::new();
    for d in (2..=top).rev() {
        let mut store = ColumnStore::new();
        for k in 0..n {
            if cx.dimension(k) as usize != d {
                continue;
            }
            if pivot_of.get(k as usize) != NO_COLUMN {
                continue; // cleared: positive, paired one dimension up
            }
            let facets = reader.read(k, d as u32)?;
            if extra_checks {
                check_facet_dimensions(cx, k, d as u32, facets)?;
            }
            let m = facets.len();
            col.ensure(m, one);
            let mut original = None;
            if F::IS_Z2 {
                col.rows[..m].copy_from_slice(facets);
                sort_small(&mut col.rows[..m]);
                col.len = m;
                if extra_checks {
                    if let Some(r) = first_repeat(col.rows().iter().copied()) {
                        return Err(repeated_facet(k, d as u32, r));
                    }
                }
                // A cycle's latest edge cannot be in the prefix spanning
                // forest: its other edges already join its endpoints. Deleting
                // forest coordinates thus preserves every nonzero cycle's pivot,
                // including after addition of previously reduced cycles.
                if COMPRESS && d == 2 {
                    let mut kept = 0;
                    for i in 0..m {
                        let row = col.rows[i];
                        if positive[row as usize] {
                            col.rows[kept] = row;
                            kept += 1;
                        }
                    }
                    col.len = kept;
                }
                if COMPRESS && d == 3 && m == 4 && pivot_of.get(col.rows[3] as usize) == NO_COLUMN {
                    original = deferred_tetrahedron(k);
                }
                let mut long_merge_rows = 0usize;
                while let Some(&low) = col.rows().last() {
                    let owner = pivot_of.get(low as usize);
                    if owner == NO_COLUMN {
                        break;
                    }
                    // Keep short columns on the sparse merge. For long
                    // columns, spend at least as much on merges as on two
                    // passes over the words before switching representations.
                    if col.len >= 512 {
                        long_merge_rows += col.len;
                        if long_merge_rows >= 2 * (low as usize / 64 + 1) {
                            reduce_bitset(
                                &mut col,
                                &mut words,
                                &pivot_of,
                                |owner, w| {
                                    toggle_rows(
                                        w,
                                        z2_rows::<COMPRESS, _, _>(
                                            owner,
                                            cx,
                                            &store,
                                            &mut boundary_buf,
                                            &mut four,
                                        ),
                                    )
                                },
                                one,
                            );
                            break;
                        }
                    }
                    let rows =
                        z2_rows::<COMPRESS, _, _>(owner, cx, &store, &mut boundary_buf, &mut four);
                    symmetric_difference(col.rows(), rows, &mut scratch, one);
                    core::mem::swap(&mut col, &mut scratch);
                }
            } else {
                // Facet j carries (-1)^j. Keys `row << 1 | (j odd)` sort
                // (row, coefficient) pairs with 1 before p - 1. A trusted view listing a
                // facet twice (not refused below) also needs this order.
                entries.clear();
                for (j, &facet) in facets.iter().enumerate() {
                    entries.push((u64::from(facet) << 1) | (j as u64 & 1));
                }
                sort_small(&mut entries[..]);
                if extra_checks {
                    if let Some(r) = first_repeat(entries.iter().map(|&e| (e >> 1) as u32)) {
                        return Err(repeated_facet(k, d as u32, r));
                    }
                }
                for (t, &e) in entries.iter().enumerate() {
                    col.rows[t] = (e >> 1) as u32;
                    col.coefs[t] = f.sign(e & 1 == 1);
                }
                col.len = m;
                while let Some(&low) = col.rows().last() {
                    let owner = pivot_of.get(low as usize);
                    if owner == NO_COLUMN {
                        break;
                    }
                    let (_, b) = store.range(owner);
                    let stored_pivot = store.coefficients[b - 1];
                    let col_pivot = col.coefs[col.len - 1];
                    add_scaled(
                        &f,
                        col.rows(),
                        col.coefs(),
                        &store,
                        owner,
                        col_pivot,
                        stored_pivot,
                        &mut scratch,
                    );
                    core::mem::swap(&mut col, &mut scratch);
                }
            }
            let Some(&low) = col.rows().last() else {
                positive[k as usize] = true;
                continue;
            };
            let coefs: &[F::E] = if F::IS_Z2 { &[] } else { col.coefs() };
            pivot_of.set(
                low as usize,
                original.unwrap_or_else(|| store.add(col.rows(), coefs)),
                reserve,
            )?;
            if cx.value(k) - cx.value(low) > 0.0 {
                finite[d - 1].push(DiagramPair {
                    dimension: (d - 1) as u32,
                    birth: cx.value(low),
                    death: cx.value(k),
                    birth_cell: low,
                    death_cell: Some(k),
                });
            }
        }
    }

    // ---- assemble in the documented order ------------------------------------
    let mut essential: Vec<Vec<DiagramPair>> =
        memory_phase::capacity_repeat!(Vec::new(), top + 1, (top) as u64 + 1u64);
    for k in 0..n {
        let d = cx.dimension(k) as usize;
        if d >= 1 && positive[k as usize] && pivot_of.get(k as usize) == NO_COLUMN {
            essential[d].push(essential_pair(cx, d, k));
        }
    }
    essential[0] = essential0;
    Ok(assemble(finite, essential))
}

// ---- cohomology with clearing ---------------------------------------------------

/// The same diagram as [`persistence_diagram`], computed by cohomology for
/// the dimensions >= 1: the coboundary matrix of each dimension, columns
/// (cells) from the youngest to the oldest, a column's pivot its earliest
/// cofacet, with clearing from below (a cell that killed a class one
/// dimension down is skipped). Same pairs, same order. A truncated flag
/// complex (a Rips 2-skeleton) needs almost no work this way: its top
/// dimension is never reduced.
pub fn persistence_diagram_cohomology<C: FilteredCells + ?Sized>(
    cx: &C,
    field: i32,
) -> Result<Diagram, Error> {
    validate_coefficient_field(field)?;
    if field == 2 {
        cohomology(cx, || Z2)
    } else {
        cohomology(cx, || Zp::new(field as u32))
    }
}

/// [`persistence_diagram_cohomology`] over the field `make` builds (after dimension 0).
fn cohomology<C: FilteredCells + ?Sized, F: Field>(
    cx: &C,
    make: impl FnOnce() -> F,
) -> Result<Diagram, Error> {
    #[cfg(target_arch = "wasm32")]
    memory_phase::set(4);
    let n = cx.num_cells();
    if n == 0 {
        return Ok(Diagram::default());
    }
    let top = top_dimension(cx);
    let extra_checks = !cx.is_trusted();
    let mut reader = Reader::new(cx);
    let too_many = || {
        Error::TooLarge(format!(
            "the complex has more than {} facet incidences",
            u32::MAX
        ))
    };

    // ---- cofacets, ascending, with the parity of the facet ------------------
    let mut cof_start = alloc(n as usize + 1, 0u32)?;
    // The first cell listing a facet of the wrong dimension, and the first
    // listing a facet twice: refused (the earlier of the two cells) once the
    // checks on the edges' vertices passed.
    let mut wrong_dimension: Option<(u32, Error)> = None;
    let mut repeated: Option<(u32, Error)> = None;
    for k in 0..n {
        let d = cx.dimension(k);
        if d == 0 {
            continue;
        }
        let facets = reader.read(k, d)?;
        if extra_checks && d >= 2 && wrong_dimension.is_none() {
            if let Err(e) = check_facet_dimensions(cx, k, d, facets) {
                wrong_dimension = Some((k, e));
            }
        }
        for &facet in facets {
            let c = &mut cof_start[facet as usize + 1];
            *c = c.checked_add(1).ok_or_else(too_many)?;
        }
    }
    for k in 0..n as usize {
        cof_start[k + 1] = cof_start[k + 1]
            .checked_add(cof_start[k])
            .ok_or_else(too_many)?;
    }
    let incidences = cof_start[n as usize] as usize;
    let mut cof_rows = alloc(incidences, 0u32)?;
    // The parity of each incidence; not needed over Z/2.
    let mut cof_odd = alloc(if F::IS_Z2 { 0 } else { incidences }, false)?;
    {
        let mut fill = alloc(n as usize, 0u32)?;
        fill.copy_from_slice(&cof_start[..n as usize]);
        for k in 0..n {
            let d = cx.dimension(k);
            if d == 0 {
                continue;
            }
            let mut smallest_repeat: Option<u32> = None;
            for (j, &facet) in reader.reread(k).iter().enumerate() {
                // The slot, taken into a register before the stores below
                // (which the compiler cannot tell apart from `fill`).
                let slot = &mut fill[facet as usize];
                let at = *slot as usize;
                *slot += 1;
                // k increases: each list ascending, and a facet listed twice
                // by k finds k just before it.
                if extra_checks && at > cof_start[facet as usize] as usize && cof_rows[at - 1] == k
                {
                    smallest_repeat = Some(smallest_repeat.map_or(facet, |r| r.min(facet)));
                }
                if !F::IS_Z2 {
                    cof_odd[at] = j % 2 == 1;
                }
                cof_rows[at] = k;
            }
            if let (Some(r), true, None) = (smallest_repeat, d >= 2, &repeated) {
                repeated = Some((k, repeated_facet(k, d, r)));
            }
        }
    }

    let mut finite: Vec<Vec<DiagramPair>> =
        memory_phase::capacity_repeat!(Vec::new(), top + 1, (top) as u64 + 1u64);
    // Killed a class one dimension down.
    let mut death = alloc(n as usize, false)?;

    // ---- dimension 0: the elder rule -------------------------------------------
    let mut essential0 = Vec::new();
    {
        let mut h0 = ElderRule::new(n)?;
        for k in 0..n {
            match cx.dimension(k) {
                0 => h0.add_vertex(k),
                1 => {
                    let facets = reader.reread(k);
                    let (sa, sb) = h0.slots(k, facets[0], facets[1])?;
                    if h0.add_edge(k, sa, sb, cx, &mut finite[0]) {
                        death[k as usize] = true;
                    }
                }
                _ => {}
            }
        }
        h0.essential(cx, &mut essential0);
    }
    match (wrong_dimension, repeated) {
        (Some((a, e)), Some((b, _))) if a <= b => return Err(e),
        (_, Some((_, e))) | (Some((_, e)), None) => return Err(e),
        (None, None) => {}
    }

    // ---- dimensions 1 .. top - 1: coboundary columns, youngest first ---------
    let f = make();
    let one = f.one();
    let mut essential_cells: Vec<Vec<u32>> =
        memory_phase::capacity_repeat!(Vec::new(), top + 1, (top) as u64 + 1u64);
    // Row -> the stored column holding it as pivot.
    let mut pivot_of = alloc(n as usize, NO_COLUMN)?;
    let (mut col, mut scratch): (Work<F::E>, Work<F::E>) = (Work::new(), Work::new());
    for d in 1..top {
        let mut store = ColumnStore::new();
        for k in (0..n).rev() {
            if cx.dimension(k) as usize != d || death[k as usize] {
                continue; // cleared: killed a (d-1)-class
            }
            let (a, b) = (
                cof_start[k as usize] as usize,
                cof_start[k as usize + 1] as usize,
            );
            let m = b - a;
            col.ensure(m, one);
            col.rows[..m].copy_from_slice(&cof_rows[a..b]);
            col.len = m;
            if F::IS_Z2 {
                while let Some(&front) = col.rows().first() {
                    let owner = pivot_of[front as usize];
                    if owner == NO_COLUMN {
                        break;
                    }
                    let (s, e) = store.range(owner);
                    symmetric_difference(col.rows(), &store.rows[s..e], &mut scratch, one);
                    core::mem::swap(&mut col, &mut scratch);
                }
            } else {
                for (c, &odd) in col.coefs[..m].iter_mut().zip(&cof_odd[a..b]) {
                    *c = f.sign(odd);
                }
                while let Some(&front) = col.rows().first() {
                    let owner = pivot_of[front as usize];
                    if owner == NO_COLUMN {
                        break;
                    }
                    let (s, _) = store.range(owner);
                    let stored_pivot = store.coefficients[s];
                    let col_pivot = col.coefs[0];
                    add_scaled(
                        &f,
                        col.rows(),
                        col.coefs(),
                        &store,
                        owner,
                        col_pivot,
                        stored_pivot,
                        &mut scratch,
                    );
                    core::mem::swap(&mut col, &mut scratch);
                }
            }
            let Some(&tau) = col.rows().first() else {
                essential_cells[d].push(k);
                continue;
            };
            death[tau as usize] = true;
            let coefs: &[F::E] = if F::IS_Z2 { &[] } else { col.coefs() };
            pivot_of[tau as usize] = store.add(col.rows(), coefs);
            if cx.value(tau) - cx.value(k) > 0.0 {
                finite[d].push(DiagramPair {
                    dimension: d as u32,
                    birth: cx.value(k),
                    death: cx.value(tau),
                    birth_cell: k,
                    death_cell: Some(tau),
                });
            }
        }
    }

    // ---- the top dimension: no cofacets; what is not a death is essential -----
    if top >= 1 {
        for k in 0..n {
            if cx.dimension(k) as usize == top && !death[k as usize] {
                essential_cells[top].push(k);
            }
        }
    }

    // ---- assemble in the documented order -------------------------------------
    let mut essential: Vec<Vec<DiagramPair>> =
        memory_phase::capacity_repeat!(Vec::new(), top + 1, (top) as u64 + 1u64);
    for (d, cells) in essential_cells.iter_mut().enumerate().skip(1) {
        // Death cells are distinct: the unstable sorts order as std::sort does.
        finite[d].sort_unstable_by_key(|p| p.death_cell);
        cells.sort_unstable();
        essential[d] =
            memory_phase::capacity_collect!(cells.iter().map(|&k| essential_pair(cx, d, k)));
    }
    essential[0] = essential0;
    Ok(assemble(finite, essential))
}

// ---- the pick -------------------------------------------------------------------

/// Whether the top dimension has more cells than the one below it (a
/// truncated flag complex, such as a Rips 2-skeleton, does by far): the
/// pick of [`persistence_diagram_auto`].
pub fn top_outnumbers_below<C: FilteredCells + ?Sized>(cx: &C) -> bool {
    // A local array of counters for the dimensions below 256: no length to
    // reload after each store. A complex with a cell of dimension 256 or
    // more (a zigzag's cone over a very high-dimensional cell) has its top
    // two dimensions counted in a second pass.
    let mut count = [0u64; 256];
    let mut top = 0u32;
    for k in 0..cx.num_cells() {
        let d = cx.dimension(k);
        count[(d as usize).min(255)] += 1;
        top = top.max(d);
    }
    if top < 256 {
        let top = top as usize;
        return top >= 1 && count[top] > count[top - 1];
    }
    let (mut at_top, mut below) = (0u64, 0u64);
    for k in 0..cx.num_cells() {
        let d = cx.dimension(k);
        if d == top {
            at_top += 1;
        } else if d + 1 == top {
            below += 1;
        }
    }
    at_top > below
}

/// The diagram by whichever reduction suits the complex (both give the same
/// pairs in the same order): cohomology when the top dimension outnumbers
/// the one below ([`top_outnumbers_below`]), homology otherwise.
pub fn persistence_diagram_auto<C: FilteredCells + ?Sized>(
    cx: &C,
    field: i32,
) -> Result<Diagram, Error> {
    if top_outnumbers_below(cx) {
        persistence_diagram_cohomology(cx, field)
    } else {
        persistence_diagram(cx, field)
    }
}

#[cfg(test)]
mod bitset_contracts {
    use super::*;
    #[test]
    fn a_repeated_boundary_cancels_across_word_boundaries() {
        let support = [0, 63, 64, 129];
        let mut store = ColumnStore::<()>::new();
        let mut pivots = PivotTable::<true>::new(130).unwrap();
        pivots
            .set(129, store.add(&support, &[]), crate::complex::with_capacity)
            .unwrap();
        let toggle = |owner, words: &mut [u64]| {
            let (i, j) = store.range(owner);
            toggle_rows(words, &store.rows[i..j]);
        };
        let mut column = Work::new();
        column.rows.extend_from_slice(&support);
        column.len = support.len();
        let mut words = Vec::new();
        reduce_bitset(&mut column, &mut words, &pivots, toggle, ());
        assert!(column.rows().is_empty());
        assert_eq!(words, [0, 0, 0]);
        // Reuse the existing three words. The upper pair cancels
        // while row 17 remains below the cancelled pivot.
        let mut second = Work::new();
        second.rows.extend_from_slice(&[0, 17, 63, 64, 129]);
        second.len = 5;
        reduce_bitset(&mut second, &mut words, &pivots, toggle, ());
        assert_eq!(second.rows(), [17]);
        assert_eq!(words, [0, 0, 0]);
    }
}

#[cfg(test)]
mod deferred_tests {
    use super::*;

    #[test]
    fn compact_pivots_widen_without_losing_existing_owners() {
        let mut pivots = PivotTable::<true>::new(4).unwrap();
        pivots.set(0, 11, crate::complex::with_capacity).unwrap();
        pivots
            .set(
                1,
                deferred_tetrahedron(19).unwrap(),
                crate::complex::with_capacity,
            )
            .unwrap();
        assert_eq!(pivots.get(2), NO_COLUMN);
        // On a 32-bit target the table already stores native words.
        assert_eq!(pivots.wide.is_empty(), usize::BITS > 32);
        pivots
            .set(2, 1usize << 31, crate::complex::with_capacity)
            .unwrap();
        assert_eq!(pivots.get(2), 1usize << 31);
        assert_eq!(pivots.compact.capacity(), 0);
        assert_eq!(pivots.get(0), 11);
        assert_eq!(pivots.get(1), deferred_tetrahedron(19).unwrap());
        assert_eq!(pivots.get(3), NO_COLUMN);
    }

    #[cfg(target_pointer_width = "64")]
    #[test]
    fn growing_column_arena_widens_compact_pivots() {
        let mut store = ColumnStore::<()>::new();
        let mut pivots = PivotTable::<true, 7>::new(5).unwrap();
        pivots
            .set(
                0,
                deferred_tetrahedron(1).unwrap(),
                crate::complex::with_capacity,
            )
            .unwrap();
        for row in 1..=3 {
            let offset = store.add(&[0, 1, 2], &[]);
            pivots
                .set(row, offset, crate::complex::with_capacity)
                .unwrap();
            assert_eq!(pivots.wide.is_empty(), offset <= 7);
        }
        assert_eq!(pivots.get(0), deferred_tetrahedron(1).unwrap());
        assert_eq!((pivots.get(1), pivots.get(2), pivots.get(3)), (0, 4, 8));
        assert_eq!(pivots.get(4), NO_COLUMN);
        assert_eq!(pivots.compact.capacity(), 0);
    }

    #[test]
    fn deferred_tetrahedra_do_not_overlap_arena_offsets_or_the_empty_slot() {
        for k in [0, 1, i32::MAX as u32 - 1, i32::MAX as u32, u32::MAX - 1] {
            // Work backwards from the empty slot. On a narrow target
            // some of these words belong to the arena instead.
            let mark = NO_COLUMN - 1 - k as usize;
            assert_ne!(mark, NO_COLUMN);
            assert_eq!((!mark - 1) as u32, k);
            assert_eq!(
                deferred_tetrahedron(k),
                (mark > isize::MAX as usize).then_some(mark)
            );
        }
    }
}

#[cfg(all(test, target_pointer_width = "64"))]
#[test]
fn widening_refusal_reaches_the_reducer_and_is_recoverable() {
    // The 15 cells of one tetrahedron. Its deferred id 14 exceeds the
    // small compact limit, so the first pivot needs 15 native words.
    let points = [
        0., 0., 0., 0., 1., 0., 0., 0., 0., 1., 0., 0., 0., 0., 1., 0.,
    ];
    let view = crate::alpha::alpha_boundary_flat(&points, 0., None)
        .unwrap()
        .0;
    assert_eq!(view.num_cells(), 15);
    let reduce = || homology::<true, 7, _, _>(&view, || Z2, crate::complex::with_capacity);
    let expected = persistence_diagram(&view, 2).unwrap();
    assert_eq!(reduce().unwrap(), expected);
    // Refuse only the native-word reservation. The compact table and
    // all other allocations still use their ordinary capacities.
    let failure =
        homology::<true, 7, _, _>(&view, || Z2, |n| Err(crate::complex::out_of_memory(n)));
    assert_eq!(failure.unwrap_err(), crate::complex::out_of_memory(15));
    assert_eq!(reduce().unwrap(), expected);
}
