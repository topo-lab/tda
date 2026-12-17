//! The decomposition `D = R U` over Z/p (`p` prime, `2 <= p <= 2^31 - 1`) and
//! its update under a transposition of two adjacent cells (the module
//! documentation states the algorithm).
//!
//! Generic over the crate's [`Field`]: over Z/2 (`Z2`) the element type is
//! `()`, columns and rows carry no coefficient vectors, and additions are
//! symmetric differences; over an odd prime (`Zp`) entries carry `u32`
//! coefficients in `1..p` and every addition carries the scalar that cancels
//! the target entry.

use std::collections::BinaryHeap;

use crate::field::{Field, Zp, Z2};
use crate::grow;
use crate::persistence::{validate_coefficient_field, FilteredCells};
use crate::Error;

pub(super) const NONE: u32 = u32::MAX;

fn invalid(m: String) -> Error {
    Error::InvalidInput(m)
}

/// What a transposition did to the pairing, read as a pairing of cells.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Transposition {
    /// Every cell keeps its partner (the two pairs only exchange positions).
    Unchanged,
    /// The two transposed cells exchanged their roles: each took the other's
    /// partner (or the other's place as an unpaired, essential, creator).
    Switched,
}

/// The role of a cell in the pairing.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Role {
    /// The cell creates a class; `death` is the cell that destroys it,
    /// `None` for an essential class.
    Creator {
        /// The cell that destroys the class.
        death: Option<u32>,
    },
    /// The cell destroys the class that `birth` created.
    Destroyer {
        /// The cell that created the class.
        birth: u32,
    },
}

/// `a + b` over Z/2 for two lists sorted by cell name, written to the front
/// of `out` (grown if needed, never shrunk); returns its length. The loop
/// has no branch on the data: it always writes the smaller head and keeps
/// it unless the two heads are equal.
#[inline]
fn symmetric_difference(a: &[u32], b: &[u32], out: &mut Vec<u32>) -> usize {
    let need = a.len() + b.len();
    if out.len() < need {
        grow::resize(out, need, 0);
    }
    let out = &mut out[..need];
    let (mut i, mut j, mut k) = (0, 0, 0);
    while i < a.len() && j < b.len() {
        let (x, y) = (a[i], b[j]);
        out[k] = x.min(y);
        k += usize::from(x != y);
        i += usize::from(x <= y);
        j += usize::from(y <= x);
    }
    let rest = if i < a.len() { &a[i..] } else { &b[j..] };
    out[k..k + rest.len()].copy_from_slice(rest);
    k + rest.len()
}

/// `a + factor * b` over `F` for two sparse lists sorted by cell name,
/// written to the front of `(out_idx, out_val)` (grown if needed, never
/// shrunk); zero sums are dropped. Returns its length.
#[allow(clippy::too_many_arguments)]
#[inline]
fn combine_scaled<F: VineyardField>(
    f: &F,
    a_idx: &[u32],
    a_val: &[F::E],
    b_idx: &[u32],
    b_val: &[F::E],
    factor: F::E,
    out_idx: &mut Vec<u32>,
    out_val: &mut F::Buf,
) -> usize {
    let need = a_idx.len() + b_idx.len();
    if out_idx.len() < need {
        grow::resize(out_idx, need, 0);
        out_val.resize(need, f.zero());
    }
    let (oi, ov) = (&mut out_idx[..need], &mut out_val.as_mut_slice()[..need]);
    let (mut i, mut j, mut k) = (0, 0, 0);
    while i < a_idx.len() && j < b_idx.len() {
        let (x, y) = (a_idx[i], b_idx[j]);
        if x < y {
            oi[k] = x;
            ov[k] = a_val[i];
            k += 1;
            i += 1;
        } else if y < x {
            oi[k] = y;
            ov[k] = f.mul(factor, b_val[j]);
            k += 1;
            j += 1;
        } else {
            let c = f.add(a_val[i], f.mul(factor, b_val[j]));
            if !f.is_zero(c) {
                oi[k] = x;
                ov[k] = c;
                k += 1;
            }
            i += 1;
            j += 1;
        }
    }
    while i < a_idx.len() {
        oi[k] = a_idx[i];
        ov[k] = a_val[i];
        k += 1;
        i += 1;
    }
    while j < b_idx.len() {
        oi[k] = b_idx[j];
        ov[k] = f.mul(factor, b_val[j]);
        k += 1;
        j += 1;
    }
    k
}

/// The position of `cell` in the sorted list `list`, if present.
#[inline]
fn find_pos(list: &[u32], cell: u32) -> Option<usize> {
    if list.len() <= 16 {
        list.iter().position(|&x| x == cell)
    } else {
        list.binary_search(&cell).ok()
    }
}

/// Whether the sorted list `list` has `cell`.
#[inline]
fn has(list: &[u32], cell: u32) -> bool {
    find_pos(list, cell).is_some()
}

/// Where a cell's bit is in a signature.
#[inline(always)]
fn shift(cell: u32) -> u32 {
    cell.wrapping_mul(0x9E37_79B1) >> 26
}

/// The signature of a list of cells: the union of their bits, `skip` left
/// out. A cell whose bit is not in it is not in the list.
#[inline]
fn signature(list: &[u32], skip: u32) -> u64 {
    let mut s = 0u64;
    for &c in list {
        if c != skip {
            s |= 1u64 << shift(c);
        }
    }
    s
}

/// A set of cells with its largest member at hand: a 64-ary tree of bit
/// masks (the working column of the reduction: adding a column toggles its
/// rows, the pivot is the largest row left).
struct Pivots {
    /// `levels[0]` has one bit per cell; a bit of `levels[h + 1]` says that
    /// a word of `levels[h]` is not zero. The last level is one word.
    levels: Vec<Vec<u64>>,
}

impl Pivots {
    fn new(cells: usize) -> Pivots {
        let mut levels = Vec::new();
        let mut bits = cells.max(1);
        loop {
            let words = bits.div_ceil(64);
            levels.push(vec![0u64; words]);
            if words == 1 {
                return Pivots { levels };
            }
            bits = words;
        }
    }

    #[inline]
    fn toggle(&mut self, cell: u32) {
        let mut i = cell as usize;
        for level in self.levels.iter_mut() {
            let word = &mut level[i >> 6];
            let before = *word;
            *word = before ^ (1u64 << (i & 63));
            // The level above changes only when the word starts or stops
            // being zero, and then by the same toggle.
            if (before == 0) == (*word == 0) {
                return;
            }
            i >>= 6;
        }
    }

    #[inline]
    fn max(&self) -> Option<u32> {
        let mut i = 0usize;
        for level in self.levels.iter().rev() {
            let word = level[i];
            if word == 0 {
                return None;
            }
            i = (i << 6) | (63 - word.leading_zeros() as usize);
        }
        Some(i as u32)
    }
}

/// Where a list is in the buffer of [`Lists`].
#[derive(Clone, Copy, Debug, Default)]
struct Place {
    start: usize,
    len: u32,
    /// Room at `start`, `>= len`.
    room: u32,
}

/// Coefficient storage: zero-sized (`()`) over Z/2 so `Core<Z2>` has the exact
/// same layout as a dedicated Z/2 decomposition, and `Vec<u32>` over Z/p.
pub(super) trait CoefVec<E>: Clone + Default + core::fmt::Debug {
    fn as_slice(&self) -> &[E];
    fn as_mut_slice(&mut self) -> &mut [E];
    fn push(&mut self, value: E);
    fn extend_from_slice(&mut self, values: &[E]);
    fn resize(&mut self, new_len: usize, value: E);
}

impl CoefVec<()> for () {
    #[inline(always)]
    fn as_slice(&self) -> &[()] {
        &[]
    }
    #[inline(always)]
    fn as_mut_slice(&mut self) -> &mut [()] {
        &mut []
    }
    #[inline(always)]
    fn push(&mut self, _value: ()) {}
    #[inline(always)]
    fn extend_from_slice(&mut self, _values: &[()]) {}
    #[inline(always)]
    fn resize(&mut self, _new_len: usize, _value: ()) {}
}

impl CoefVec<u32> for Vec<u32> {
    #[inline(always)]
    fn as_slice(&self) -> &[u32] {
        self
    }
    #[inline(always)]
    fn as_mut_slice(&mut self) -> &mut [u32] {
        self
    }
    #[inline(always)]
    fn push(&mut self, value: u32) {
        grow::push(self, value);
    }
    #[inline(always)]
    fn extend_from_slice(&mut self, values: &[u32]) {
        grow::extend(self, values);
    }
    #[inline(always)]
    fn resize(&mut self, new_len: usize, value: u32) {
        grow::resize(self, new_len, value);
    }
}

/// Associates each [`Field`] with its zero-cost coefficient storage.
pub(super) trait VineyardField: Field {
    type Buf: CoefVec<Self::E>;
}

impl VineyardField for Z2 {
    type Buf = ();
}

impl VineyardField for Zp {
    type Buf = Vec<u32>;
}

/// Lists of cells, one per cell (the columns of `R`, the rows of `U`), in
/// one buffer: no allocation per list. Over Z/p a parallel coefficient buffer
/// rides alongside; over Z/2 (`B = ()`) it is zero-sized and never touched. A
/// list that outgrows its room moves to the end of the buffer with twice the
/// room it needs and abandons the old one; the room of a list never shrinks,
/// so each move at least doubles it and the abandoned rooms together are
/// smaller than the rooms in use.
#[derive(Clone, Debug)]
struct Lists<E, B: CoefVec<E>> {
    data: Vec<u32>,
    coefs: B,
    places: Vec<Place>,
    _marker: core::marker::PhantomData<E>,
}

impl<E: Copy + Default, B: CoefVec<E>> Lists<E, B> {
    fn new(lists: usize) -> Lists<E, B> {
        Lists {
            data: Vec::new(),
            coefs: B::default(),
            places: memory_phase::capacity_repeat!(Place::default(), lists, (lists) as u64),
            _marker: core::marker::PhantomData,
        }
    }

    #[inline]
    fn get(&self, i: u32) -> &[u32] {
        let p = self.places[i as usize];
        &self.data[p.start..p.start + p.len as usize]
    }

    #[inline]
    fn coefs(&self, i: u32) -> &[E] {
        let p = self.places[i as usize];
        &self.coefs.as_slice()[p.start..p.start + p.len as usize]
    }

    fn checked_coefs(&self, i: u32) -> Option<&[E]> {
        let p = self.places[i as usize];
        self.coefs.as_slice().get(p.start..p.start + p.len as usize)
    }

    /// Replaces list `i` over Z/2 (no coefficient buffer).
    #[inline]
    fn set_z2(&mut self, i: u32, content: &[u32]) {
        let p = &mut self.places[i as usize];
        if content.len() <= p.room as usize {
            self.data[p.start..p.start + content.len()].copy_from_slice(content);
            p.len = content.len() as u32;
            return;
        }
        // Exactly the need the first time (the lists of the initial
        // reduction mostly stay as they are), twice the need after.
        let room = if p.room == 0 {
            content.len()
        } else {
            2 * content.len()
        };
        *p = Place {
            start: self.data.len(),
            len: content.len() as u32,
            room: room as u32,
        };
        grow::extend(&mut self.data, content);
        grow::resize(&mut self.data, p.start + room, 0);
    }

    /// Replaces list `i` over Z/p (`content` and `content_coefs` have equal length).
    #[inline]
    fn set_zp(&mut self, i: u32, content: &[u32], content_coefs: &[E]) {
        debug_assert_eq!(content.len(), content_coefs.len());
        let p = &mut self.places[i as usize];
        if content.len() <= p.room as usize {
            self.data[p.start..p.start + content.len()].copy_from_slice(content);
            self.coefs.as_mut_slice()[p.start..p.start + content.len()]
                .copy_from_slice(content_coefs);
            p.len = content.len() as u32;
            return;
        }
        let room = if p.room == 0 {
            content.len()
        } else {
            2 * content.len()
        };
        *p = Place {
            start: self.data.len(),
            len: content.len() as u32,
            room: room as u32,
        };
        grow::extend(&mut self.data, content);
        grow::resize(&mut self.data, p.start + room, 0);
        self.coefs.extend_from_slice(content_coefs);
        self.coefs.resize(p.start + room, E::default());
    }

    /// Exchanges lists `i` and `j`.
    #[inline]
    fn swap(&mut self, i: u32, j: u32) {
        self.places.swap(i as usize, j as usize);
    }
}

/// What a transposition reads of the cell at one position of the order: two
/// neighbouring slots and, most of the time, nothing else.
#[derive(Clone, Copy, Debug)]
struct Slot {
    cell: u32,
    /// Twice the dimension, plus one if the cell destroys a class.
    kind: u32,
    /// A signature that says when a transposition with a neighbour of the
    /// same dimension needs no repair. For a cell that destroys: of its row
    /// of `U`, the cell itself left out (the cell after it must be there).
    /// For a cell that creates: of the column of `R` that ends at it, the
    /// cell itself left out (the cell before it must be there); 0 without
    /// such a column.
    sig: u64,
}

fn boundary_end(entries: usize) -> Result<u32, Error> {
    #[cfg(test)]
    let entries = crate::packed_tests::count("vineyard", entries);
    if entries >= NONE as usize {
        return Err(Error::TooLarge(
            "vineyard: the boundary matrix has 2^32 - 1 entries or more".into(),
        ));
    }
    Ok(entries as u32)
}

/// Checks that appending `add` representative cells to `cur_len` stays
/// strictly below `NONE` (`2^32 - 1`), so `u32` CSR offsets can never wrap or
/// truncate.
#[inline]
pub(super) fn check_rep_cells(cur_len: usize, add: usize) -> Result<(), Error> {
    #[cfg(test)]
    let cur_len = cur_len.saturating_add(super::PACKED_PREFIX.with(|p| p.get().0));
    if add >= (NONE as usize).saturating_sub(cur_len) {
        return Err(Error::TooLarge(
            "vineyard: representatives have 2^32 - 1 cells or more".into(),
        ));
    }
    Ok(())
}

/// Common interface used by the homotopy driver so that `vineyard` runs
/// directly on a monomorphised `Core<Z2>` or `Core<Zp>` without enum
/// dispatch per transposition, while `vineyard_with` drives `Decomposition`.
/// Packed `(offsets, cells, coefficients)` returned by [`Decomposition::extract_cycles`].
pub type ExtractedCycles = (Vec<u32>, Vec<u32>, Vec<i32>);

pub(super) trait Decomp {
    fn num_cells(&self) -> u32;
    fn dimension(&self, cell: u32) -> u32;
    fn position(&self, cell: u32) -> u32;
    fn cell_at(&self, position: u32) -> u32;
    #[cfg(debug_assertions)]
    fn order(&self) -> Vec<u32>;
    fn role(&self, cell: u32) -> Role;
    fn boundary(&self, cell: u32) -> &[u32];
    fn transpose_valid(&mut self, i: u32) -> Transposition;
    /// Extracts representative cycles for the requested classes at the current
    /// decomposition state: `(birth_cell, death_cell)` (`NONE` if essential).
    /// Returns `(offsets, cells, coefficients)` with coefficients in
    /// `(-p/2, p/2]` (all 1 over Z/2), aligned with `requests`.
    fn extract_cycles(&self, requests: &[(u32, u32)]) -> Result<ExtractedCycles, Error>;
}

/// The field-specialised RU-decomposition behind [`Decomposition`].
#[derive(Clone, Debug)]
pub(super) struct Core<F: VineyardField> {
    field: F,
    /// Cell -> position in the current order.
    pos: Vec<u32>,
    /// Position -> the cell there, its kind and its signature.
    slots: Vec<Slot>,
    /// The entry of column `c` of `R` latest in the order; `NONE` for a
    /// zero column (the cell creates a class).
    low: Vec<u32>,
    /// The column of `R` whose lowest entry is `c`, or `NONE`.
    killer: Vec<u32>,
    /// The boundary of every cell (sorted by name), CSR.
    d_offsets: Vec<u32>,
    d_rows: Vec<u32>,
    /// Coefficients of `d_rows` over Z/p; zero-sized over Z/2.
    d_coefs: F::Buf,
    /// The columns of `R`.
    r: Lists<F::E, F::Buf>,
    /// The rows of `U` of the cells that destroy a class, diagonal entry
    /// included (nonzero; 1 over Z/2). The row of a cell that creates a
    /// class is the unit row and is not stored (empty here): its column of
    /// `R` is zero, so `R U` does not depend on it.
    u: Lists<F::E, F::Buf>,
    scratch: Vec<u32>,
    scratch_coefs: F::Buf,
}

impl<F: VineyardField> Core<F> {
    pub(super) fn new<C: FilteredCells + ?Sized>(cx: &C, field: F) -> Result<Core<F>, Error> {
        // A refusal from here on is reported as building the boundary matrix.
        #[cfg(target_arch = "wasm32")]
        memory_phase::set(7);
        let n = cx.num_cells() as usize;
        if n >= NONE as usize {
            return Err(Error::TooLarge(format!(
                "vineyard: {n} cells; fewer than {NONE} are supported"
            )));
        }
        let mut dims = memory_phase::capacity_vec!(n, (n) as u64);
        let mut d_offsets = memory_phase::capacity_vec!(n + 1, (n) as u64 + 1u64);
        let mut d_rows: Vec<u32> = Vec::new();
        let mut d_coefs = F::Buf::default();
        let mut buf = Vec::new();
        let mut facet_entries: Vec<(u32, F::E)> = Vec::new();
        d_offsets.push(0u32);
        for k in 0..n as u32 {
            let d = cx.dimension(k);
            if d > u32::MAX / 2 {
                return Err(Error::TooLarge(format!(
                    "vineyard: cell {k} has dimension {d}; at most {} is supported",
                    u32::MAX / 2
                )));
            }
            dims.push(d);
            if d >= 1 {
                let facets = cx.facets(k, &mut buf);
                if facets.is_empty() {
                    return Err(invalid(format!(
                        "filtered complex: cell {k} of dimension {d} lists 0 facets"
                    )));
                }
                if F::IS_Z2 {
                    let at = d_rows.len();
                    for &f in facets {
                        if f >= k {
                            return Err(invalid(format!(
                                "filtered complex: a facet of cell {k} does not precede it in the filtration order"
                            )));
                        }
                        let e = dims[f as usize];
                        if e + 1 != d {
                            return Err(invalid(format!(
                                "filtered complex: cell {k} of dimension {d} lists cell {f}, of dimension {e}, as a facet"
                            )));
                        }
                        grow::push(&mut d_rows, f);
                    }
                    d_rows[at..].sort_unstable();
                    if let Some(w) = d_rows[at..].windows(2).find(|w| w[0] == w[1]) {
                        // An edge may list one vertex twice (a loop): its
                        // boundary is zero over Z/2.
                        if d >= 2 {
                            return Err(invalid(format!(
                                "filtered complex: cell {k} of dimension {d} lists cell {} more than once as a facet",
                                w[0]
                            )));
                        }
                        // Custom views may also supply a longer incidence
                        // list. As in the odd-prime path, cancel only equal
                        // rows. Signs coincide in characteristic two.
                        let mut write = at;
                        let mut i = at;
                        while i < d_rows.len() {
                            let first = i;
                            let row = d_rows[i];
                            i += 1;
                            while i < d_rows.len() && d_rows[i] == row {
                                i += 1;
                            }
                            if (i - first) % 2 == 1 {
                                d_rows[write] = row;
                                write += 1;
                            }
                        }
                        d_rows.truncate(write);
                    }
                } else {
                    facet_entries.clear();
                    for (idx, &f) in facets.iter().enumerate() {
                        if f >= k {
                            return Err(invalid(format!(
                                "filtered complex: a facet of cell {k} does not precede it in the filtration order"
                            )));
                        }
                        let e = dims[f as usize];
                        if e + 1 != d {
                            return Err(invalid(format!(
                                "filtered complex: cell {k} of dimension {d} lists cell {f}, of dimension {e}, as a facet"
                            )));
                        }
                        grow::push(&mut facet_entries, (f, field.sign(idx & 1 == 1)));
                    }
                    facet_entries.sort_unstable_by_key(|&(f, _)| f);
                    if let Some(w) = facet_entries.windows(2).find(|w| w[0].0 == w[1].0) {
                        if d >= 2 {
                            return Err(invalid(format!(
                                "filtered complex: cell {k} of dimension {d} lists cell {} more than once as a facet",
                                w[0].0
                            )));
                        }
                        // Combine repeated vertices of a 1-cell mod p (a loop
                        // [v, v] has boundary +v - v = 0 over every field).
                        let mut write = 0usize;
                        let mut i = 0usize;
                        while i < facet_entries.len() {
                            let f = facet_entries[i].0;
                            let mut acc = facet_entries[i].1;
                            i += 1;
                            while i < facet_entries.len() && facet_entries[i].0 == f {
                                acc = field.add(acc, facet_entries[i].1);
                                i += 1;
                            }
                            if !field.is_zero(acc) {
                                facet_entries[write] = (f, acc);
                                write += 1;
                            }
                        }
                        facet_entries.truncate(write);
                    }
                    for &(f, c) in &facet_entries {
                        grow::push(&mut d_rows, f);
                        d_coefs.push(c);
                    }
                }
            }
            d_offsets.push(boundary_end(d_rows.len())?);
        }

        let mut r = Lists::new(n);
        let mut low = memory_phase::capacity_repeat!(NONE, n, (n) as u64);
        let mut killer = memory_phase::capacity_repeat!(NONE, n, (n) as u64);
        let mut column = Pivots::new(n);
        let mut row_len = memory_phase::capacity_repeat!(0u32, n, (n) as u64);
        let mut u = Lists::new(n);

        if F::IS_Z2 {
            // The entries (k, j), k != j, of U, in the order of j; and how
            // many each row has.
            let mut entries: Vec<(u32, u32)> = Vec::new();
            let mut rest: Vec<u32> = Vec::new();
            // Cells of different dimensions share no row: one pass in the order.
            for j in 0..n {
                let boundary = &d_rows[d_offsets[j] as usize..d_offsets[j + 1] as usize];
                // The boundary is sorted by name, which is the position here.
                let Some(&last) = boundary.last() else {
                    continue;
                };
                if killer[last as usize] == NONE {
                    // No column ends at the boundary's lowest row: it is
                    // reduced as it stands.
                    low[j] = last;
                    killer[last as usize] = j as u32;
                    r.set_z2(j as u32, boundary);
                    continue;
                }
                for &f in boundary {
                    column.toggle(f);
                }
                while let Some(p) = column.max() {
                    let k = killer[p as usize];
                    if k == NONE {
                        low[j] = p;
                        killer[p as usize] = j as u32;
                        rest.clear();
                        while let Some(q) = column.max() {
                            grow::push(&mut rest, q);
                            column.toggle(q);
                        }
                        rest.reverse();
                        r.set_z2(j as u32, &rest);
                        break;
                    }
                    // Column k ends at p: adding it cancels p, and is the
                    // entry (k, j) of U.
                    for &q in r.get(k) {
                        column.toggle(q);
                    }
                    grow::push(&mut entries, (k, j as u32));
                    row_len[k as usize] += 1;
                }
            }
            // The rows of U of the cells that destroy: the diagonal entry,
            // then the entries found, which come sorted.
            let mut at = memory_phase::capacity_repeat!(0usize, n + 1, (n) as u64 + 1u64);
            for c in 0..n {
                at[c + 1] = at[c]
                    + if low[c] == NONE {
                        0
                    } else {
                        1 + row_len[c] as usize
                    };
            }
            let mut rows = memory_phase::capacity_repeat!(0u32, at[n], (at[n]) as u64);
            for c in 0..n {
                if low[c] != NONE {
                    rows[at[c]] = c as u32;
                    row_len[c] = 1;
                }
            }
            for &(k, j) in &entries {
                let k = k as usize;
                rows[at[k] + row_len[k] as usize] = j;
                row_len[k] += 1;
            }
            drop(entries);
            for c in 0..n {
                if low[c] != NONE {
                    u.set_z2(c as u32, &rows[at[c]..at[c + 1]]);
                }
            }
            drop(rows);
        } else {
            // Over Z/p: keep the working column's values in `col_vals`, with
            // `column` holding the bit mask of its nonzero rows.
            let mut col_vals = memory_phase::capacity_repeat!(field.zero(), n, (n) as u64);
            let mut entries: Vec<(u32, u32, F::E)> = Vec::new();
            let mut rest_idx: Vec<u32> = Vec::new();
            let mut rest_val: Vec<F::E> = Vec::new();
            for j in 0..n {
                let (s, e) = (d_offsets[j] as usize, d_offsets[j + 1] as usize);
                let (b_idx, b_val) = (&d_rows[s..e], &d_coefs.as_slice()[s..e]);
                let Some(&last) = b_idx.last() else {
                    continue;
                };
                if killer[last as usize] == NONE {
                    low[j] = last;
                    killer[last as usize] = j as u32;
                    r.set_zp(j as u32, b_idx, b_val);
                    continue;
                }
                for (&f, &c) in b_idx.iter().zip(b_val) {
                    col_vals[f as usize] = c;
                    column.toggle(f);
                }
                while let Some(p) = column.max() {
                    let k = killer[p as usize];
                    if k == NONE {
                        low[j] = p;
                        killer[p as usize] = j as u32;
                        rest_idx.clear();
                        rest_val.clear();
                        while let Some(q) = column.max() {
                            grow::push(&mut rest_idx, q);
                            grow::push(&mut rest_val, col_vals[q as usize]);
                            col_vals[q as usize] = field.zero();
                            column.toggle(q);
                        }
                        rest_idx.reverse();
                        rest_val.reverse();
                        r.set_zp(j as u32, &rest_idx, &rest_val);
                        break;
                    }
                    // Column k ends at p (its last entry in the initial
                    // order): subtract u_kj * R[:, k] so p cancels; U[k, j]
                    // receives +u_kj.
                    let (rk_idx, rk_val) = (r.get(k), r.coefs(k));
                    debug_assert_eq!(rk_idx.last().copied(), Some(p));
                    let rk_piv = *rk_val.last().unwrap();
                    let col_piv = col_vals[p as usize];
                    let u_kj = field.mul(col_piv, field.inv(rk_piv));
                    let neg_u_kj = field.neg(u_kj);
                    for (&q, &rc) in rk_idx.iter().zip(rk_val) {
                        let cur = col_vals[q as usize];
                        let next = field.add(cur, field.mul(neg_u_kj, rc));
                        col_vals[q as usize] = next;
                        if field.is_zero(cur) != field.is_zero(next) {
                            column.toggle(q);
                        }
                    }
                    debug_assert!(field.is_zero(col_vals[p as usize]));
                    grow::push(&mut entries, (k, j as u32, u_kj));
                    row_len[k as usize] += 1;
                }
            }
            let mut at = memory_phase::capacity_repeat!(0usize, n + 1, (n) as u64 + 1u64);
            for c in 0..n {
                at[c + 1] = at[c]
                    + if low[c] == NONE {
                        0
                    } else {
                        1 + row_len[c] as usize
                    };
            }
            let mut rows = memory_phase::capacity_repeat!(0u32, at[n], (at[n]) as u64);
            let mut row_coefs = memory_phase::capacity_repeat!(field.zero(), at[n], (at[n]) as u64);
            for c in 0..n {
                if low[c] != NONE {
                    rows[at[c]] = c as u32;
                    row_coefs[at[c]] = field.one();
                    row_len[c] = 1;
                }
            }
            for &(k, j, c) in &entries {
                let k = k as usize;
                let slot = at[k] + row_len[k] as usize;
                rows[slot] = j;
                row_coefs[slot] = c;
                row_len[k] += 1;
            }
            drop(entries);
            for c in 0..n {
                if low[c] != NONE {
                    u.set_zp(
                        c as u32,
                        &rows[at[c]..at[c + 1]],
                        &row_coefs[at[c]..at[c + 1]],
                    );
                }
            }
            drop(rows);
            drop(row_coefs);
        }

        let pos: Vec<u32> = memory_phase::capacity_collect!(0..n as u32);
        let slots: Vec<Slot> = memory_phase::capacity_collect!((0..n).map(|c| Slot {
            cell: c as u32,
            kind: 2 * dims[c] + u32::from(low[c] != NONE),
            sig: 0,
        }));
        let mut dec = Core {
            field,
            pos,
            slots,
            low,
            killer,
            d_offsets,
            d_rows,
            d_coefs,
            r,
            u,
            scratch: Vec::new(),
            scratch_coefs: F::Buf::default(),
        };
        for c in 0..n as u32 {
            dec.sign(c);
        }
        Ok(dec)
    }

    #[inline]
    fn num_cells(&self) -> u32 {
        self.slots.len() as u32
    }

    #[inline]
    fn dimension(&self, cell: u32) -> u32 {
        self.slots[self.pos[cell as usize] as usize].kind >> 1
    }

    #[inline]
    fn position(&self, cell: u32) -> u32 {
        self.pos[cell as usize]
    }

    #[inline]
    fn cell_at(&self, position: u32) -> u32 {
        self.slots[position as usize].cell
    }

    fn order(&self) -> Vec<u32> {
        self.slots.iter().map(|s| s.cell).collect()
    }

    #[inline]
    fn role(&self, cell: u32) -> Role {
        let (low, killer) = (self.low[cell as usize], self.killer[cell as usize]);
        if low != NONE {
            Role::Destroyer { birth: low }
        } else {
            Role::Creator {
                death: (killer != NONE).then_some(killer),
            }
        }
    }

    #[inline]
    fn boundary(&self, cell: u32) -> &[u32] {
        let c = cell as usize;
        &self.d_rows[self.d_offsets[c] as usize..self.d_offsets[c + 1] as usize]
    }

    #[inline]
    fn boundary_coefs(&self, cell: u32) -> &[F::E] {
        let c = cell as usize;
        &self.d_coefs.as_slice()[self.d_offsets[c] as usize..self.d_offsets[c + 1] as usize]
    }

    #[inline]
    fn r_column(&self, cell: u32) -> &[u32] {
        self.r.get(cell)
    }

    #[inline]
    fn u_row(&self, cell: u32) -> &[u32] {
        self.u.get(cell)
    }

    fn validate(&self) -> Result<(), String> {
        let n = self.num_cells();
        let mut ends_at = vec![NONE; n as usize];
        // Column j of R U: the columns of R of the rows of U that have j.
        let mut product_z2: Vec<Vec<u32>> = if F::IS_Z2 {
            vec![Vec::new(); n as usize]
        } else {
            Vec::new()
        };
        let mut product_zp: Vec<Vec<(u32, F::E)>> = if F::IS_Z2 {
            Vec::new()
        } else {
            vec![Vec::new(); n as usize]
        };
        for p in 0..n {
            let s = self.slots[p as usize];
            let c = s.cell;
            if self.pos[c as usize] != p {
                return Err(format!(
                    "position {p} holds cell {c}, whose position is {}",
                    self.pos[c as usize]
                ));
            }
            if let Some(&f) = self.boundary(c).iter().find(|&&f| self.position(f) >= p) {
                return Err(format!("facet {f} does not precede cell {c}"));
            }
            let (r, u) = (self.r_column(c), self.u_row(c));
            if !r.windows(2).all(|w| w[0] < w[1]) || !u.windows(2).all(|w| w[0] < w[1]) {
                return Err(format!("a column or a row of cell {c} is not sorted"));
            }
            if r.is_empty() != u.is_empty() {
                return Err(format!(
                    "cell {c}: a row of U is stored exactly for a nonzero column of R"
                ));
            }
            if s.kind & 1 != u32::from(!r.is_empty()) {
                return Err(format!("cell {c}: stale kind {}", s.kind));
            }
            if !u.is_empty() && !u.contains(&c) {
                return Err(format!("row {c} of U lacks its diagonal entry"));
            }
            if let Some(&x) = u
                .iter()
                .find(|&&x| self.dimension(x) != s.kind >> 1 || self.position(x) < p)
            {
                return Err(format!("U is not upper triangular: row {c} has column {x}"));
            }
            if F::IS_Z2 {
                for &j in u {
                    product_z2[j as usize].extend_from_slice(r);
                }
            } else {
                // Indices and coefficients use the same Place. Validate the
                // backing ranges before indexing a possibly damaged buffer.
                let (Some(rc), Some(uc)) = (self.r.checked_coefs(c), self.u.checked_coefs(c))
                else {
                    return Err(format!("cell {c}: mismatched coefficient length"));
                };
                if rc.iter().any(|&v| self.field.is_zero(v))
                    || uc.iter().any(|&v| self.field.is_zero(v))
                {
                    return Err(format!("cell {c}: stored zero coefficient"));
                }
                for (&j, &u_cj) in u.iter().zip(uc) {
                    let col = &mut product_zp[j as usize];
                    for (&row, &r_rc) in r.iter().zip(rc) {
                        col.push((row, self.field.mul(r_rc, u_cj)));
                    }
                }
            }
            let low = r
                .iter()
                .copied()
                .max_by_key(|&x| self.position(x))
                .unwrap_or(NONE);
            let recorded = self.low[c as usize];
            if low != recorded {
                return Err(format!(
                    "column {c} of R ends at {low}, recorded {recorded}"
                ));
            }
            if low != NONE {
                if ends_at[low as usize] != NONE {
                    return Err(format!(
                        "R is not reduced: columns {} and {c} end at {low}",
                        ends_at[low as usize]
                    ));
                }
                ends_at[low as usize] = c;
            }
        }
        for p in 0..n {
            let s = self.slots[p as usize];
            let c = s.cell;
            if F::IS_Z2 {
                let column = &mut product_z2[c as usize];
                column.sort_unstable();
                let mut sum = Vec::new();
                for group in column.chunk_by(|a, b| a == b) {
                    if group.len() % 2 == 1 {
                        sum.push(group[0]);
                    }
                }
                if sum != self.boundary(c) {
                    return Err(format!("D != R U at column {c}"));
                }
            } else {
                let column = &mut product_zp[c as usize];
                column.sort_unstable_by_key(|&(row, _)| row);
                let mut sum_idx = Vec::new();
                let mut sum_val = Vec::new();
                for group in column.chunk_by(|a, b| a.0 == b.0) {
                    let mut acc = self.field.zero();
                    for &(_, v) in group {
                        acc = self.field.add(acc, v);
                    }
                    if !self.field.is_zero(acc) {
                        sum_idx.push(group[0].0);
                        sum_val.push(acc);
                    }
                }
                if sum_idx != self.boundary(c) || sum_val != self.boundary_coefs(c) {
                    return Err(format!("D != R U at column {c}"));
                }
            }
            let killer = self.killer[c as usize];
            if killer != ends_at[c as usize] {
                return Err(format!(
                    "cell {c}: the column ending there is {}, recorded {killer}",
                    ends_at[c as usize]
                ));
            }
            if s.sig != self.signature_of(c) {
                return Err(format!("stale signature of cell {c}"));
            }
        }
        Ok(())
    }

    fn transpose(&mut self, i: u32) -> Result<Transposition, Error> {
        let n = self.slots.len();
        if (i as usize) >= n.saturating_sub(1) {
            return Err(invalid(format!(
                "no transposition at position {i} of {n} cells"
            )));
        }
        let (a, b) = (self.slots[i as usize], self.slots[i as usize + 1]);
        if b.kind >> 1 == (a.kind >> 1) + 1 && has(self.boundary(b.cell), a.cell) {
            return Err(invalid(format!(
                "the cell at position {i} (cell {}) is a facet of the cell after it (cell {}); they cannot be transposed",
                a.cell, b.cell
            )));
        }
        Ok(self.transpose_valid(i))
    }

    /// The signature a cell's slot must hold (see `Slot::sig`).
    #[inline]
    fn signature_of(&self, cell: u32) -> u64 {
        let c = cell as usize;
        if self.low[c] != NONE {
            signature(self.u.get(cell), cell)
        } else if self.killer[c] != NONE {
            signature(self.r.get(self.killer[c]), cell)
        } else {
            0
        }
    }

    /// Recomputes the signature of a cell.
    #[inline]
    fn sign(&mut self, cell: u32) {
        let sig = self.signature_of(cell);
        let p = self.pos[cell as usize] as usize;
        self.slots[p].sig = sig;
    }

    /// Over Z/2: column `dst` of `R` takes column `src`, which in `U` is:
    /// row `src` takes row `dst` (both cells destroy).
    #[inline]
    fn add_z2(&mut self, src: u32, dst: u32) {
        let len = symmetric_difference(self.r.get(src), self.r.get(dst), &mut self.scratch);
        self.r.set_z2(dst, &self.scratch[..len]);
        let len = symmetric_difference(self.u.get(src), self.u.get(dst), &mut self.scratch);
        self.u.set_z2(src, &self.scratch[..len]);
    }

    /// Over Z/p: column `dst` of `R` takes `factor * column src`, which in `U`
    /// is: row `src` takes `-factor * row dst` (both cells destroy).
    #[inline]
    fn add_scaled(&mut self, src: u32, dst: u32, factor: F::E) {
        let len = combine_scaled(
            &self.field,
            self.r.get(dst),
            self.r.coefs(dst),
            self.r.get(src),
            self.r.coefs(src),
            factor,
            &mut self.scratch,
            &mut self.scratch_coefs,
        );
        self.r.set_zp(
            dst,
            &self.scratch[..len],
            &self.scratch_coefs.as_slice()[..len],
        );
        let neg = self.field.neg(factor);
        let len = combine_scaled(
            &self.field,
            self.u.get(src),
            self.u.coefs(src),
            self.u.get(dst),
            self.u.coefs(dst),
            neg,
            &mut self.scratch,
            &mut self.scratch_coefs,
        );
        self.u.set_zp(
            src,
            &self.scratch[..len],
            &self.scratch_coefs.as_slice()[..len],
        );
    }

    #[inline]
    pub(super) fn transpose_valid(&mut self, i: u32) -> Transposition {
        let i = i as usize;
        let (sa, sb) = (self.slots[i], self.slots[i + 1]);
        self.slots[i] = sb;
        self.slots[i + 1] = sa;
        self.pos[sa.cell as usize] = i as u32 + 1;
        self.pos[sb.cell as usize] = i as u32;
        // Cells of different dimensions share no row or column. For two of
        // one dimension, a (first) and b, the exchange alone leaves a
        // decomposition unless
        //  * a destroys and U[a, b] != 0 (cases 2.1 and 3.1), or
        //  * both create and the column of R that ends at b has a, which
        //    is then its lowest entry (case 1.1).
        // If a creates, its row of U is the unit row: U[a, b] = 0 (the
        // paper sets it to 0 in cases 1 and 4); and a column that ends at a
        // has no entry at b. Either condition fails when the signature
        // lacks the other cell's bit.
        let same = (sa.kind ^ sb.kind) < 2;
        let in_row = (sa.sig >> shift(sb.cell)) & u64::from(sa.kind);
        let in_column = (sb.sig >> shift(sa.cell)) & u64::from(!(sa.kind | sb.kind));
        if !same | ((in_row | in_column) & 1 == 0) {
            return Transposition::Unchanged;
        }
        self.repair(sa.cell, sb.cell)
    }

    /// The repair for two cells of one dimension, `a` now after `b`, whose
    /// signatures allow one of the two conditions of `transpose_valid`.
    #[cold]
    #[inline(never)]
    fn repair(&mut self, a: u32, b: u32) -> Transposition {
        let (au, bu) = (a as usize, b as usize);
        let (low_a, low_b) = (self.low[au], self.low[bu]);
        if low_a == NONE {
            // Case 1: both create (were b destroying, the signature tested
            // was not b's).
            let l = self.killer[bu];
            if l == NONE {
                return Transposition::Unchanged;
            }
            let Some(idx_al) = find_pos(self.r.get(l), a) else {
                return Transposition::Unchanged;
            };
            // Column l ends at a now.
            let k = self.killer[au];
            if k == NONE {
                // a was essential: l destroys its class, and b is essential.
                self.low[l as usize] = a;
                self.killer[au] = l;
                self.killer[bu] = NONE;
                self.sign(a);
                self.sign(b);
                return Transposition::Switched;
            }
            // Case 1.1: columns k and l both end at a: the later takes the
            // other.
            if self.pos[k as usize] < self.pos[l as usize] {
                // Case 1.1.1: column l loses a and ends at b again.
                if F::IS_Z2 {
                    self.add_z2(k, l);
                } else {
                    let r_al = self.r.coefs(l)[idx_al];
                    let idx_ak = find_pos(self.r.get(k), a).unwrap();
                    let r_ak = self.r.coefs(k)[idx_ak];
                    let factor = self.field.mul(self.field.neg(r_al), self.field.inv(r_ak));
                    self.add_scaled(k, l, factor);
                }
                self.sign(k);
                self.sign(b);
                return Transposition::Unchanged;
            }
            // Case 1.1.2: column k loses a and ends at b; l ends at a.
            if F::IS_Z2 {
                self.add_z2(l, k);
            } else {
                let r_al = self.r.coefs(l)[idx_al];
                let idx_ak = find_pos(self.r.get(k), a).unwrap();
                let r_ak = self.r.coefs(k)[idx_ak];
                let factor = self.field.mul(self.field.neg(r_ak), self.field.inv(r_al));
                self.add_scaled(l, k, factor);
            }
            self.low[l as usize] = a;
            self.low[k as usize] = b;
            self.killer[au] = l;
            self.killer[bu] = k;
            self.sign(l);
            self.sign(a);
            self.sign(b);
            return Transposition::Switched;
        }
        // a destroys. U[a, b] != 0 would put an entry below the diagonal
        // after the exchange.
        let Some(idx_ab) = find_pos(self.u.get(a), b) else {
            return Transposition::Unchanged;
        };
        if low_b == NONE {
            // Case 3.1: b creates, U[a, b] = u != 0. Before the exchange,
            // subtracting u * row b (unit row) from row a clears U[a, b] and
            // copies u * column a into column b of R; after the exchange,
            // subtracting u^-1 * column b from column a zeroes column a and
            // sets row b of U to u^-1 * old row a. Rescaling column b of R by
            // u^-1 and row b of U by u keeps D = R U with U upper triangular
            // (diagonal entry U'[b, b] = u != 0): column a of R and row a of U
            // simply become b's, and a's row of U becomes the unit row. Since
            // D^2 = 0, if column l ended at b, U[a, a] R[a, l] + U[a, b] R[b, l] = 0
            // forces R[a, l] != 0, so l now ends at a.
            self.r.swap(a, b);
            self.u.swap(a, b);
            self.low[bu] = low_a;
            self.low[au] = NONE;
            self.killer[low_a as usize] = b;
            let l = self.killer[bu];
            if l != NONE {
                self.low[l as usize] = a;
                self.killer[au] = l;
                self.killer[bu] = NONE;
            }
            let (pa, pb) = (self.pos[au] as usize, self.pos[bu] as usize);
            self.slots[pa].kind &= !1;
            self.slots[pb].kind |= 1;
            self.sign(a);
            self.sign(b);
            return Transposition::Switched;
        }
        if self.pos[low_a as usize] < self.pos[low_b as usize] {
            // Case 2.1.1: column b takes (U[a, b] / U[b, b]) * column a and
            // still ends lower.
            if F::IS_Z2 {
                self.add_z2(a, b);
            } else {
                let u_ab = self.u.coefs(a)[idx_ab];
                let idx_bb = find_pos(self.u.get(b), b).unwrap();
                let u_bb = self.u.coefs(b)[idx_bb];
                let alpha = self.field.mul(u_ab, self.field.inv(u_bb));
                self.add_scaled(a, b, alpha);
            }
            self.sign(a);
            self.sign(low_b);
            return Transposition::Unchanged;
        }
        // Case 2.1.2: with gamma = U[b, b] / U[a, b], setting
        //   R'[:, b] = R[:, a] + gamma * R[:, b],  R'[:, a] = R[:, b],
        //   U'[b, :] = U[a, :],                    U'[a, :] = U[b, :] - gamma * U[a, :]
        // preserves R U (since (r_a + gamma r_b) u_a + r_b (u_b - gamma u_a) =
        // r_a u_a + r_b u_b), cancels U'[a, b] = U[b, b] - gamma U[a, b] = 0
        // leaving nonzero diagonal entries U'[b, b] = U[a, b] and
        // U'[a, a] = -gamma U[a, a], and leaves R' reduced with low(b) = low_a
        // and low(a) = low_b.
        if F::IS_Z2 {
            let len = symmetric_difference(self.r.get(a), self.r.get(b), &mut self.scratch);
            self.r.swap(a, b);
            self.r.set_z2(b, &self.scratch[..len]);
            let len = symmetric_difference(self.u.get(a), self.u.get(b), &mut self.scratch);
            self.u.swap(a, b);
            self.u.set_z2(a, &self.scratch[..len]);
        } else {
            let u_ab = self.u.coefs(a)[idx_ab];
            let idx_bb = find_pos(self.u.get(b), b).unwrap();
            let u_bb = self.u.coefs(b)[idx_bb];
            let gamma = self.field.mul(u_bb, self.field.inv(u_ab));
            let neg_gamma = self.field.neg(gamma);
            let len = combine_scaled(
                &self.field,
                self.r.get(a),
                self.r.coefs(a),
                self.r.get(b),
                self.r.coefs(b),
                gamma,
                &mut self.scratch,
                &mut self.scratch_coefs,
            );
            self.r.swap(a, b);
            self.r.set_zp(
                b,
                &self.scratch[..len],
                &self.scratch_coefs.as_slice()[..len],
            );
            let len = combine_scaled(
                &self.field,
                self.u.get(b),
                self.u.coefs(b),
                self.u.get(a),
                self.u.coefs(a),
                neg_gamma,
                &mut self.scratch,
                &mut self.scratch_coefs,
            );
            self.u.swap(a, b);
            self.u.set_zp(
                a,
                &self.scratch[..len],
                &self.scratch_coefs.as_slice()[..len],
            );
        }
        self.low[bu] = low_a;
        self.low[au] = low_b;
        self.killer[low_a as usize] = b;
        self.killer[low_b as usize] = a;
        self.sign(a);
        self.sign(b);
        self.sign(low_a);
        Transposition::Switched
    }

    /// Extracts one representative cycle per `(birth_cell, death_cell)` in
    /// `requests` (`death_cell == NONE` for an essential class), with
    /// coefficients in `(-p/2, p/2]` (all 1 over Z/2).
    ///
    /// * Finite class `(i, j)`: column `j` of `R` (`R = D V`).
    /// * Essential class `(i, NONE)`: column `i` of `V = U^-1`, solved on
    ///   demand via `U v = e_i` using a sparse column-transpose of `U` built
    ///   once for the dimensions `>= 1` that have essential classes here.
    #[cold]
    #[inline(never)]
    fn extract_cycles(&self, requests: &[(u32, u32)]) -> Result<ExtractedCycles, Error> {
        let n = self.num_cells() as usize;
        // Identify which dimensions >= 1 have at least one essential class.
        let mut max_ess_dim = 0usize;
        let mut has_ess_ge1 = false;
        for &(birth, death) in requests {
            if death == NONE {
                let d = self.dimension(birth) as usize;
                if d >= 1 {
                    has_ess_ge1 = true;
                    max_ess_dim = max_ess_dim.max(d);
                }
            }
        }
        let mut need_dim = if has_ess_ge1 {
            memory_phase::capacity_repeat!(false, max_ess_dim + 1, (max_ess_dim) as u64 + 1u64)
        } else {
            Vec::new()
        };
        if has_ess_ge1 {
            for &(birth, death) in requests {
                if death == NONE {
                    let d = self.dimension(birth) as usize;
                    if d >= 1 {
                        need_dim[d] = true;
                    }
                }
            }
        }

        // Build column-transpose of U (off-diagonal entries only) for the
        // needed dimensions >= 1, plus -U[x, x]^-1 for each destroyer over Z/p.
        let mut col_offsets: Vec<usize> = Vec::new();
        let mut col_rows = Vec::new();
        let mut col_coefs: Vec<F::E> = Vec::new();
        let mut neg_diag_inv: Vec<F::E> = Vec::new();
        if has_ess_ge1 {
            col_offsets = memory_phase::capacity_repeat!(0usize, n + 1, (n) as u64 + 1u64);
            for x in 0..n as u32 {
                if self.low[x as usize] == NONE {
                    continue;
                }
                let d = self.dimension(x) as usize;
                if d >= need_dim.len() || !need_dim[d] {
                    continue;
                }
                for &y in self.u.get(x) {
                    if y != x {
                        // The active slices in U occupy disjoint ranges
                        // of one Vec<u32>. Even the grand total fits usize.
                        col_offsets[y as usize + 1] += 1;
                    }
                }
            }
            for y in 0..n {
                col_offsets[y + 1] += col_offsets[y];
            }
            debug_assert!(col_offsets[n] <= self.u.data.len());
            let nnz = col_offsets[n];
            col_rows = memory_phase::capacity_repeat!(0u32, nnz, (nnz) as u64);
            let mut write = memory_phase::capacity_collect!(col_offsets[..n].iter().copied());
            if F::IS_Z2 {
                for x in 0..n as u32 {
                    if self.low[x as usize] == NONE {
                        continue;
                    }
                    let d = self.dimension(x) as usize;
                    if d >= need_dim.len() || !need_dim[d] {
                        continue;
                    }
                    for &y in self.u.get(x) {
                        if y != x {
                            let at = write[y as usize];
                            col_rows[at] = x;
                            write[y as usize] += 1;
                        }
                    }
                }
            } else {
                col_coefs = memory_phase::capacity_repeat!(self.field.zero(), nnz, (nnz) as u64);
                neg_diag_inv = memory_phase::capacity_repeat!(self.field.zero(), n, (n) as u64);
                for x in 0..n as u32 {
                    if self.low[x as usize] == NONE {
                        continue;
                    }
                    let d = self.dimension(x) as usize;
                    if d >= need_dim.len() || !need_dim[d] {
                        continue;
                    }
                    for (&y, &u_xy) in self.u.get(x).iter().zip(self.u.coefs(x)) {
                        if y == x {
                            neg_diag_inv[x as usize] = self.field.neg(self.field.inv(u_xy));
                        } else {
                            let at = write[y as usize];
                            col_rows[at] = x;
                            col_coefs[at] = u_xy;
                            write[y as usize] += 1;
                        }
                    }
                }
            }
        }

        // Reusable sparse back-substitution scratch (allocated only if needed).
        let mut queued = if has_ess_ge1 {
            memory_phase::capacity_repeat!(false, n, (n) as u64)
        } else {
            Vec::new()
        };
        let mut parity = if has_ess_ge1 && F::IS_Z2 {
            memory_phase::capacity_repeat!(0u8, n, (n) as u64)
        } else {
            Vec::new()
        };
        let mut acc: Vec<F::E> = if has_ess_ge1 && !F::IS_Z2 {
            memory_phase::capacity_repeat!(self.field.zero(), n, (n) as u64)
        } else {
            Vec::new()
        };
        let mut touched: Vec<u32> = Vec::new();
        let mut heap: BinaryHeap<(u32, u32)> = BinaryHeap::new();

        let mut offsets =
            memory_phase::capacity_vec!(requests.len() + 1, (requests.len()) as u64 + 1u64);
        let mut cells = Vec::new();
        let mut coefs = Vec::new();
        offsets.push(0u32);

        for &(birth, death) in requests {
            if death != NONE {
                // Finite class: column `death` of R.
                let col = self.r.get(death);
                check_rep_cells(cells.len(), col.len())?;
                grow::extend(&mut cells, col);
                if F::IS_Z2 {
                    let new_len = coefs.len() + col.len();
                    grow::resize(&mut coefs, new_len, 1);
                } else {
                    for &c in self.r.coefs(death) {
                        grow::push(&mut coefs, self.field.signed(c));
                    }
                }
            } else if self.dimension(birth) == 0 {
                // Essential H0 class: every vertex row of U is the unit row.
                check_rep_cells(cells.len(), 1)?;
                grow::push(&mut cells, birth);
                grow::push(&mut coefs, 1);
            } else {
                // Essential class in dim >= 1: solve U v = e_birth.
                let start = cells.len();
                check_rep_cells(cells.len(), 1)?;
                grow::push(&mut cells, birth);
                grow::push(&mut coefs, 1);
                touched.clear();
                let (s, e) = (col_offsets[birth as usize], col_offsets[birth as usize + 1]);
                if F::IS_Z2 {
                    for &x in &col_rows[s..e] {
                        parity[x as usize] ^= 1;
                        // Each row contains this column at most once.
                        debug_assert!(!queued[x as usize]);
                        queued[x as usize] = true;
                        grow::push(&mut touched, x);
                        grow::heap_push(&mut heap, (self.pos[x as usize], x));
                    }
                    while let Some((_, y)) = heap.pop() {
                        if parity[y as usize] == 0 {
                            continue;
                        }
                        check_rep_cells(cells.len(), 1)?;
                        grow::push(&mut cells, y);
                        grow::push(&mut coefs, 1);
                        let (ys, ye) = (col_offsets[y as usize], col_offsets[y as usize + 1]);
                        for &x in &col_rows[ys..ye] {
                            parity[x as usize] ^= 1;
                            if !queued[x as usize] {
                                queued[x as usize] = true;
                                grow::push(&mut touched, x);
                                grow::heap_push(&mut heap, (self.pos[x as usize], x));
                            }
                        }
                    }
                    for &x in &touched {
                        parity[x as usize] = 0;
                        queued[x as usize] = false;
                    }
                } else {
                    for (&x, &u_xb) in col_rows[s..e].iter().zip(&col_coefs[s..e]) {
                        acc[x as usize] = self.field.add(acc[x as usize], u_xb);
                        // Each row contains this column at most once.
                        debug_assert!(!queued[x as usize]);
                        queued[x as usize] = true;
                        grow::push(&mut touched, x);
                        grow::heap_push(&mut heap, (self.pos[x as usize], x));
                    }
                    while let Some((_, y)) = heap.pop() {
                        let sum = acc[y as usize];
                        if self.field.is_zero(sum) {
                            continue;
                        }
                        let vy = self.field.mul(neg_diag_inv[y as usize], sum);
                        check_rep_cells(cells.len(), 1)?;
                        grow::push(&mut cells, y);
                        grow::push(&mut coefs, self.field.signed(vy));
                        let (ys, ye) = (col_offsets[y as usize], col_offsets[y as usize + 1]);
                        for (&x, &u_xy) in col_rows[ys..ye].iter().zip(&col_coefs[ys..ye]) {
                            acc[x as usize] =
                                self.field.add(acc[x as usize], self.field.mul(u_xy, vy));
                            if !queued[x as usize] {
                                queued[x as usize] = true;
                                grow::push(&mut touched, x);
                                grow::heap_push(&mut heap, (self.pos[x as usize], x));
                            }
                        }
                    }
                    for &x in &touched {
                        acc[x as usize] = self.field.zero();
                        queued[x as usize] = false;
                    }
                }
                // Canonical order: sort the cycle's (cell, coef) by cell name.
                let end = cells.len();
                if end - start > 1 {
                    let mut pairs: Vec<(u32, i32)> = memory_phase::capacity_collect!(cells
                        [start..end]
                        .iter()
                        .copied()
                        .zip(coefs[start..end].iter().copied()));
                    pairs.sort_unstable_by_key(|&(c, _)| c);
                    for (k, (c, v)) in pairs.into_iter().enumerate() {
                        cells[start + k] = c;
                        coefs[start + k] = v;
                    }
                }
            }
            // Each append was checked before it wrote to the buffer.
            debug_assert!(cells.len() < NONE as usize);
            offsets.push(cells.len() as u32);
        }
        Ok((offsets, cells, coefs))
    }
}

impl<F: VineyardField> Decomp for Core<F> {
    #[inline(always)]
    fn num_cells(&self) -> u32 {
        self.num_cells()
    }
    #[inline(always)]
    fn dimension(&self, cell: u32) -> u32 {
        self.dimension(cell)
    }
    #[inline(always)]
    fn position(&self, cell: u32) -> u32 {
        self.position(cell)
    }
    #[inline(always)]
    fn cell_at(&self, position: u32) -> u32 {
        self.cell_at(position)
    }
    #[cfg(debug_assertions)]
    #[inline(always)]
    fn order(&self) -> Vec<u32> {
        self.order()
    }
    #[inline(always)]
    fn role(&self, cell: u32) -> Role {
        self.role(cell)
    }
    #[inline(always)]
    fn boundary(&self, cell: u32) -> &[u32] {
        self.boundary(cell)
    }
    #[inline(always)]
    fn transpose_valid(&mut self, i: u32) -> Transposition {
        self.transpose_valid(i)
    }
    fn extract_cycles(&self, requests: &[(u32, u32)]) -> Result<ExtractedCycles, Error> {
        self.extract_cycles(requests)
    }
}

#[derive(Clone, Debug)]
enum Inner {
    Z2(Core<Z2>),
    Zp(Core<Zp>),
}

/// A filtration order of a cell complex with the decomposition `D = R U`
/// of its boundary matrix over Z/p (`p` prime, `2 <= p <= 2^31 - 1`), kept
/// under transpositions of adjacent cells ([`Decomposition::transpose`]).
///
/// A cell is named by its index in the complex the decomposition was built
/// from (its position in the initial order) and keeps that name; its
/// position in the current order is [`Decomposition::position`]. The
/// matrices are indexed by cells: a column of `R` and a row of `U` are
/// lists of cells sorted by name, so a transposition moves no entry.
#[derive(Clone, Debug)]
pub struct Decomposition(Inner);

impl Decomposition {
    /// Reduces the boundary matrix of `cx` in the order given over `Z/coeff`
    /// (`coeff` prime, `2 <= coeff <= 2^31 - 1`) by the column algorithm,
    /// every column to the end (a column that becomes zero too: the columns
    /// added to it are its entries of `U`), with the working column a bit set
    /// that gives its largest row.
    ///
    /// Refused (`Error::InvalidInput`): a `coeff` that is not a prime in
    /// `[2, 2^31 - 1]` (checked first, with [`validate_coefficient_field`]'s
    /// message), a facet that does not precede its cell or is not one
    /// dimension below it, a repeated facet in dimension two or higher, a cell of dimension `>= 1`
    /// with no facet. That the boundary of a boundary is zero is not checked.
    pub fn new<C: FilteredCells + ?Sized>(cx: &C, coeff: i32) -> Result<Decomposition, Error> {
        validate_coefficient_field(coeff)?;
        if coeff == 2 {
            Ok(Decomposition(Inner::Z2(Core::new(cx, Z2)?)))
        } else {
            Ok(Decomposition(Inner::Zp(Core::new(
                cx,
                Zp::new(coeff as u32),
            )?)))
        }
    }

    /// The prime modulus `p` of the coefficient field `Z/p`.
    pub fn coeff(&self) -> u32 {
        match &self.0 {
            Inner::Z2(_) => 2,
            Inner::Zp(c) => c.field.modulus(),
        }
    }

    /// Number of cells.
    pub fn num_cells(&self) -> u32 {
        match &self.0 {
            Inner::Z2(c) => c.num_cells(),
            Inner::Zp(c) => c.num_cells(),
        }
    }

    /// Dimension of a cell.
    pub fn dimension(&self, cell: u32) -> u32 {
        match &self.0 {
            Inner::Z2(c) => c.dimension(cell),
            Inner::Zp(c) => c.dimension(cell),
        }
    }

    /// Position of a cell in the current order.
    #[inline]
    pub fn position(&self, cell: u32) -> u32 {
        match &self.0 {
            Inner::Z2(c) => c.position(cell),
            Inner::Zp(c) => c.position(cell),
        }
    }

    /// The cell at a position of the current order.
    #[inline]
    pub fn cell_at(&self, position: u32) -> u32 {
        match &self.0 {
            Inner::Z2(c) => c.cell_at(position),
            Inner::Zp(c) => c.cell_at(position),
        }
    }

    /// The current order: the cell at every position.
    pub fn order(&self) -> Vec<u32> {
        match &self.0 {
            Inner::Z2(c) => c.order(),
            Inner::Zp(c) => c.order(),
        }
    }

    /// The role of a cell in the pairing of the current order.
    #[inline]
    pub fn role(&self, cell: u32) -> Role {
        match &self.0 {
            Inner::Z2(c) => c.role(cell),
            Inner::Zp(c) => c.role(cell),
        }
    }

    /// The boundary of a cell: its facets, sorted by name.
    pub fn boundary(&self, cell: u32) -> &[u32] {
        match &self.0 {
            Inner::Z2(c) => c.boundary(cell),
            Inner::Zp(c) => c.boundary(cell),
        }
    }

    /// The boundary coefficients of a cell over Z/p, aligned with
    /// [`Decomposition::boundary`]; `None` over Z/2 (every entry is 1).
    pub fn boundary_coefs(&self, cell: u32) -> Option<&[u32]> {
        match &self.0 {
            Inner::Z2(_) => None,
            Inner::Zp(c) => Some(c.boundary_coefs(cell)),
        }
    }

    /// Column `cell` of `R`, sorted by name (not by position): empty for a
    /// cell that creates a class.
    pub fn r_column(&self, cell: u32) -> &[u32] {
        match &self.0 {
            Inner::Z2(c) => c.r_column(cell),
            Inner::Zp(c) => c.r_column(cell),
        }
    }

    /// Coefficients of column `cell` of `R` over Z/p, aligned with
    /// [`Decomposition::r_column`]; `None` over Z/2 (every entry is 1).
    pub fn r_coefs(&self, cell: u32) -> Option<&[u32]> {
        match &self.0 {
            Inner::Z2(_) => None,
            Inner::Zp(c) => Some(c.r.coefs(cell)),
        }
    }

    /// Row `cell` of `U`, sorted by name, for a cell that destroys a class:
    /// it holds `cell` itself, and every other entry is of the same
    /// dimension and later in the order. Empty for a cell that creates a
    /// class, whose row is the unit row.
    pub fn u_row(&self, cell: u32) -> &[u32] {
        match &self.0 {
            Inner::Z2(c) => c.u_row(cell),
            Inner::Zp(c) => c.u_row(cell),
        }
    }

    /// Coefficients of row `cell` of `U` over Z/p, aligned with
    /// [`Decomposition::u_row`]; `None` over Z/2 (every entry is 1).
    pub fn u_coefs(&self, cell: u32) -> Option<&[u32]> {
        match &self.0 {
            Inner::Z2(_) => None,
            Inner::Zp(c) => Some(c.u.coefs(cell)),
        }
    }

    /// Checks the whole state against the definitions, for tests (time
    /// proportional to the matrices): the order and the positions agree and
    /// every facet precedes its cell; `U` is upper triangular with nonzero
    /// diagonal entries within one dimension; `D = R U` over Z/p; `R` is
    /// reduced, and every lowest entry, kind and signature the decomposition
    /// keeps is the one its matrices give.
    pub fn validate(&self) -> Result<(), String> {
        match &self.0 {
            Inner::Z2(c) => c.validate(),
            Inner::Zp(c) => {
                let p = c.field.modulus();
                for cell in 0..c.num_cells() {
                    if c.r.coefs(cell).iter().any(|&v| v == 0 || v >= p)
                        || c.u.coefs(cell).iter().any(|&v| v == 0 || v >= p)
                    {
                        return Err(format!("cell {cell}: coefficient outside 1..{p}"));
                    }
                }
                c.validate()
            }
        }
    }

    /// Transposes the cells at positions `i` and `i + 1` and repairs the
    /// decomposition. Refused when `i + 1` is not a position or when the
    /// cell at `i` is a facet of the cell at `i + 1` (the result would not
    /// be a filtration order).
    pub fn transpose(&mut self, i: u32) -> Result<Transposition, Error> {
        match &mut self.0 {
            Inner::Z2(c) => c.transpose(i),
            Inner::Zp(c) => c.transpose(i),
        }
    }

    /// [`Decomposition::transpose`] without its two checks, for a
    /// transposition known to be valid (`i + 1` a position, the cell at `i`
    /// not a facet of the next). Past the last position it panics; on a
    /// facet and its cell it exchanges them, and the decomposition is then
    /// not that of a filtration order.
    #[inline]
    pub fn transpose_valid(&mut self, i: u32) -> Transposition {
        match &mut self.0 {
            Inner::Z2(c) => c.transpose_valid(i),
            Inner::Zp(c) => c.transpose_valid(i),
        }
    }
    /// Extracts one representative cycle per `(birth_cell, death_cell)` in
    /// `requests` (`death_cell == u32::MAX` for an essential class), with
    /// coefficients in `(-p/2, p/2]` (all 1 over Z/2).
    ///
    /// Refused (`Error::TooLarge`) if the extracted cycles would total `2^32 - 1`
    /// cells or more (or if the sparse transpose of `U` exceeds the address space).
    pub fn extract_cycles(&self, requests: &[(u32, u32)]) -> Result<ExtractedCycles, Error> {
        match &self.0 {
            Inner::Z2(c) => c.extract_cycles(requests),
            Inner::Zp(c) => c.extract_cycles(requests),
        }
    }
}

impl Decomp for Decomposition {
    #[inline(always)]
    fn num_cells(&self) -> u32 {
        self.num_cells()
    }
    #[inline(always)]
    fn dimension(&self, cell: u32) -> u32 {
        self.dimension(cell)
    }
    #[inline(always)]
    fn position(&self, cell: u32) -> u32 {
        self.position(cell)
    }
    #[inline(always)]
    fn cell_at(&self, position: u32) -> u32 {
        self.cell_at(position)
    }
    #[cfg(debug_assertions)]
    #[inline(always)]
    fn order(&self) -> Vec<u32> {
        self.order()
    }
    #[inline(always)]
    fn role(&self, cell: u32) -> Role {
        self.role(cell)
    }
    #[inline(always)]
    fn boundary(&self, cell: u32) -> &[u32] {
        self.boundary(cell)
    }
    #[inline(always)]
    fn transpose_valid(&mut self, i: u32) -> Transposition {
        self.transpose_valid(i)
    }
    fn extract_cycles(&self, requests: &[(u32, u32)]) -> Result<ExtractedCycles, Error> {
        self.extract_cycles(requests)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn next(state: &mut u64) -> u64 {
        *state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = *state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// `Lists` against one `Vec` per list, through expansion, shrinking and
    /// exchanges; the buffer stays within twice the rooms in use.
    #[test]
    fn lists_match_vectors() {
        let mut state = 7u64;
        let count = 40usize;
        let mut lists: Lists<(), ()> = Lists::new(count);
        let mut model: Vec<Vec<u32>> = vec![Vec::new(); count];
        for step in 0..20_000u32 {
            let i = (next(&mut state) % count as u64) as u32;
            if next(&mut state) % 5 == 0 {
                let j = (next(&mut state) % count as u64) as u32;
                lists.swap(i, j);
                model.swap(i as usize, j as usize);
            } else {
                let len = (next(&mut state) % 1500) as usize * (next(&mut state) % 2) as usize;
                let content: Vec<u32> = (0..len as u32).map(|x| x ^ step).collect();
                lists.set_z2(i, &content);
                model[i as usize] = content;
            }
            if step % 97 == 0 {
                for (k, want) in model.iter().enumerate() {
                    assert_eq!(lists.get(k as u32), &want[..], "list {k} at step {step}");
                }
                let room: usize = lists.places.iter().map(|p| p.room as usize).sum();
                assert!(lists.data.len() <= 2 * room, "step {step}");
            }
        }
    }

    /// `Lists<u32>` with parallel coefficients against `Vec<(u32, u32)>`.
    #[test]
    fn lists_zp_match_vectors() {
        let mut state = 19u64;
        let count = 32usize;
        let mut lists: Lists<u32, Vec<u32>> = Lists::new(count);
        let mut model: Vec<(Vec<u32>, Vec<u32>)> = vec![(Vec::new(), Vec::new()); count];
        for step in 0..10_000u32 {
            let i = (next(&mut state) % count as u64) as u32;
            if next(&mut state) % 5 == 0 {
                let j = (next(&mut state) % count as u64) as u32;
                lists.swap(i, j);
                model.swap(i as usize, j as usize);
            } else {
                let len = (next(&mut state) % 400) as usize * (next(&mut state) % 2) as usize;
                let idx: Vec<u32> = (0..len as u32).map(|x| x ^ step).collect();
                let val: Vec<u32> = (0..len as u32).map(|x| (x + step) % 6 + 1).collect();
                lists.set_zp(i, &idx, &val);
                model[i as usize] = (idx, val);
            }
            if step % 97 == 0 {
                for (k, (wi, wv)) in model.iter().enumerate() {
                    assert_eq!(lists.get(k as u32), &wi[..]);
                    assert_eq!(lists.coefs(k as u32), &wv[..]);
                }
                assert_eq!(lists.data.len(), lists.coefs.len());
            }
        }
    }

    /// The working column of the reduction against a sorted set.
    #[test]
    fn pivots_match_a_set() {
        let mut state = 11u64;
        for cells in [1usize, 2, 63, 64, 65, 4096, 4097, 300_000] {
            let mut column = Pivots::new(cells);
            let mut model = std::collections::BTreeSet::new();
            assert_eq!(column.max(), None);
            for _ in 0..3000 {
                let x = (next(&mut state) % cells as u64) as u32;
                column.toggle(x);
                if !model.remove(&x) {
                    model.insert(x);
                }
                assert_eq!(column.max(), model.iter().next_back().copied());
            }
            while let Some(top) = column.max() {
                assert_eq!(Some(top), model.pop_last());
                column.toggle(top);
            }
            assert!(model.is_empty());
            assert!(column.levels.iter().all(|l| l.iter().all(|&w| w == 0)));
        }
    }

    #[test]
    fn symmetric_difference_of_sorted_lists() {
        let mut state = 13u64;
        let mut out = Vec::new();
        for _ in 0..2000 {
            let mut draw = |n: u64| -> Vec<u32> {
                let mut v: Vec<u32> = (0..next(&mut state) % n)
                    .map(|_| (next(&mut state) % 40) as u32)
                    .collect();
                v.sort_unstable();
                v.dedup();
                v
            };
            let (a, b) = (draw(30), draw(30));
            let len = symmetric_difference(&a, &b, &mut out);
            let want: Vec<u32> = (0..40).filter(|x| a.contains(x) != b.contains(x)).collect();
            assert_eq!(&out[..len], &want[..]);
            assert_eq!(has(&a, 7), a.contains(&7));
        }
    }

    #[test]
    fn combine_scaled_matches_dense_mod_p() {
        let mut state = 23u64;
        for p in [3u32, 5, 251, crate::MAX_MODULUS] {
            let f = Zp::new(p);
            let (mut oi, mut ov) = (Vec::new(), Vec::new());
            for _ in 0..400 {
                let mut draw = |n: u64| -> (Vec<u32>, Vec<u32>) {
                    let mut idx: Vec<u32> = (0..next(&mut state) % n)
                        .map(|_| (next(&mut state) % 30) as u32)
                        .collect();
                    idx.sort_unstable();
                    idx.dedup();
                    let val: Vec<u32> = idx
                        .iter()
                        .map(|_| (next(&mut state) % u64::from(p - 1)) as u32 + 1)
                        .collect();
                    (idx, val)
                };
                let (ai, av) = draw(20);
                let (bi, bv) = draw(20);
                let factor = (next(&mut state) % u64::from(p - 1)) as u32 + 1;
                let len = combine_scaled(&f, &ai, &av, &bi, &bv, factor, &mut oi, &mut ov);
                let mut dense = [0u64; 30];
                for (&i, &v) in ai.iter().zip(&av) {
                    dense[i as usize] = (dense[i as usize] + u64::from(v)) % u64::from(p);
                }
                for (&i, &v) in bi.iter().zip(&bv) {
                    dense[i as usize] =
                        (dense[i as usize] + u64::from(factor) * u64::from(v)) % u64::from(p);
                }
                let want_i: Vec<u32> = (0..30u32).filter(|&i| dense[i as usize] != 0).collect();
                let want_v: Vec<u32> = want_i.iter().map(|&i| dense[i as usize] as u32).collect();
                assert_eq!(&oi[..len], &want_i[..]);
                assert_eq!(&ov[..len], &want_v[..]);
            }
        }
    }

    #[test]
    fn rep_cell_limit_refuses_overflow() {
        let limit = NONE as usize;
        assert!(check_rep_cells(0, 0).is_ok());
        assert!(check_rep_cells(limit - 2, 1).is_ok());
        for (offset, size) in [
            (limit - 1, 1),
            (limit - 2, 2),
            (10, limit - 10),
            (limit - 1, usize::MAX),
            (limit, 0),
        ] {
            assert_eq!(
                check_rep_cells(offset, size),
                Err(Error::TooLarge(
                    "vineyard: representatives have 2^32 - 1 cells or more".into()
                ))
            );
        }
        assert!(check_rep_cells(10, limit - 11).is_ok());
        assert_eq!(boundary_end(limit - 1).unwrap(), NONE - 1);
        assert_eq!(
            boundary_end(limit),
            Err(Error::TooLarge(
                "vineyard: the boundary matrix has 2^32 - 1 entries or more".into()
            ))
        );
    }
}

#[cfg(test)]
mod matrix_contracts {
    use super::*;

    struct Graph<'a>(&'a [&'a [u32]]);
    impl FilteredCells for Graph<'_> {
        fn num_cells(&self) -> u32 {
            3 + self.0.len() as u32
        }
        fn dimension(&self, i: u32) -> u32 {
            u32::from(i >= 3)
        }
        fn value(&self, i: u32) -> f64 {
            f64::from(i)
        }
        fn facets<'a>(&'a self, i: u32, _: &'a mut Vec<u32>) -> &'a [u32] {
            self.0[i as usize - 3]
        }
        fn is_cell_complex(&self) -> bool {
            true
        }
    }

    #[test]
    fn implicit_coefficients_use_no_storage() {
        let mut buf = ();
        buf.push(());
        buf.extend_from_slice(&[(), ()]);
        buf.resize(usize::MAX, ());
        assert!(buf.as_slice().is_empty());
        assert!(buf.as_mut_slice().is_empty());
        assert_eq!(std::mem::size_of_val(&buf), 0);
    }

    #[test]
    fn boundary_packing_contracts() {
        use crate::packed_tests::with_prefix;
        for p in [2, 5] {
            let graph = Graph(&[&[0, 1]]);
            let run = || Decomposition::new(&graph, p);
            let end = NONE as usize;
            assert_eq!(
                with_prefix("vineyard", end - 2, run).err(),
                Some(Error::TooLarge(
                    "vineyard: the boundary matrix has 2^32 - 1 entries or more".into()
                ))
            );
            let d = run().unwrap();
            assert_eq!(d.boundary(3), [0, 1]);
            d.validate().unwrap();
        }
    }

    #[test]
    fn signed_repetitions_and_dispatched_swaps() {
        // +v0 - v1 + v0 - v2 is 2v0 - v1 - v2, even over F2.
        for field in [2, 3, 7] {
            let g = Graph(&[&[0, 1, 0, 2]]);
            assert!(g.is_cell_complex());
            assert_eq!(g.value(3), 3.);
            let mut d = Decomposition::new(&g, field).unwrap();
            // Reconstruct the signed boundary through the same trait the driver uses.
            assert_eq!(Decomp::num_cells(&d), 4);
            assert_eq!(Decomp::dimension(&d, 3), 1);
            let mut dense = [0; 3];
            for (j, &i) in Decomp::boundary(&d, 3).iter().enumerate() {
                dense[i as usize] = d.boundary_coefs(3).map_or(1, |v| v[j]);
            }
            let p = field as u32;
            assert_eq!(dense, [2 % p, p - 1, p - 1]);
            d.validate().unwrap();
            // The first two vertices exchange places. The last vertex
            // remains the pivot, so neither partner changes.
            assert_eq!(Decomp::transpose_valid(&mut d, 0), Transposition::Unchanged);
            assert_eq!(Decomp::position(&d, 0), 1);
            assert_eq!(Decomp::position(&d, 1), 0);
            assert_eq!([d.cell_at(0), d.cell_at(1)], [1, 0]);
            // The vineyard driver looks up both directions through the
            // trait. Track its permutation independently of the reduction.
            let mut expected = [0, 1, 2, 3];
            expected.swap(0, 1);
            for (i, &cell) in expected.iter().enumerate() {
                assert_eq!(Decomp::cell_at(&d, i as u32), cell);
                assert_eq!(Decomp::position(&d, cell), i as u32);
            }
            #[cfg(debug_assertions)]
            assert_eq!(Decomp::order(&d), expected);
            assert_eq!(Decomp::role(&d, 3), Role::Destroyer { birth: 2 });
            assert_eq!(
                Decomp::extract_cycles(&d, &[(1, NONE)]).unwrap(),
                (vec![0, 1], vec![1], vec![1])
            );
            d.validate().unwrap();
        }
    }

    #[test]
    fn validator_identifies_one_corrupt_invariant_at_a_time() {
        let graph = Graph(&[&[0, 1], &[0, 2]]);
        let good = Core::new(&graph, Z2).unwrap();
        good.validate().unwrap();
        let check = |mutate: fn(&mut Core<Z2>), msg: &str| {
            let mut c = good.clone();
            mutate(&mut c);
            assert_eq!(c.validate().unwrap_err(), msg);
        };
        check(
            |c| c.pos[1] = 0,
            "position 1 holds cell 1, whose position is 0",
        );
        check(|c| c.d_rows[1] = 4, "facet 4 does not precede cell 3");
        check(
            |c| c.r.set_z2(3, &[1, 0]),
            "a column or a row of cell 3 is not sorted",
        );
        check(
            |c| c.u.set_z2(3, &[]),
            "cell 3: a row of U is stored exactly for a nonzero column of R",
        );
        check(|c| c.slots[3].kind = 2, "cell 3: stale kind 2");
        check(
            |c| c.u.set_z2(3, &[4]),
            "row 3 of U lacks its diagonal entry",
        );
        check(
            |c| c.u.set_z2(4, &[3, 4]),
            "U is not upper triangular: row 4 has column 3",
        );
        check(|c| c.low[3] = 0, "column 3 of R ends at 1, recorded 0");
        check(
            |c| {
                c.r.set_z2(4, &[0, 1]);
                c.low[4] = 1;
            },
            "R is not reduced: columns 3 and 4 end at 1",
        );
        check(|c| c.d_rows[0] = 2, "D != R U at column 3");
        check(
            |c| c.killer[0] = 4,
            "cell 0: the column ending there is 4294967295, recorded 4",
        );
        check(|c| c.slots[2].sig ^= 1, "stale signature of cell 2");
        let mut prime = Core::new(&graph, Zp::new(5)).unwrap();
        prime.validate().unwrap();
        prime.d_coefs[0] = 2;
        assert_eq!(prime.validate().unwrap_err(), "D != R U at column 3");
        prime.d_coefs[0] = 1;
        for i in [0, 5] {
            prime.r.coefs[0] = i;
            assert_eq!(
                Decomposition(Inner::Zp(prime.clone()))
                    .validate()
                    .unwrap_err(),
                "cell 3: coefficient outside 1..5"
            );
        }
        prime.r.coefs[0] = 0;
        assert_eq!(
            prime.validate().unwrap_err(),
            "cell 3: stored zero coefficient"
        );
    }

    #[test]
    fn two_essential_vertices_have_no_death_to_exchange() {
        let g = Graph(&[]);
        let mut binary = Core::new(&g, Z2).unwrap();
        let mut odd = Core::new(&g, Zp::new(3)).unwrap();
        assert_eq!(binary.repair(0, 1), Transposition::Unchanged);
        assert_eq!(odd.repair(0, 1), Transposition::Unchanged);
        binary.validate().unwrap();
        odd.validate().unwrap();
    }

    #[test]
    fn short_coefficient_buffers_are_reported_before_indexing() {
        let graph = Graph(&[&[0, 1]]);
        for matrix in ["R", "U"] {
            let mut core = Core::new(&graph, Zp::new(5)).unwrap();
            if matrix == "R" {
                core.r.coefs.clear();
            } else {
                core.u.coefs.clear();
            }
            assert_eq!(
                core.validate().unwrap_err(),
                "cell 3: mismatched coefficient length"
            );
        }
        let mut core = Core::new(&graph, Zp::new(5)).unwrap();
        core.u.coefs[0] = 0;
        assert_eq!(
            core.validate().unwrap_err(),
            "cell 3: stored zero coefficient"
        );
    }
}
