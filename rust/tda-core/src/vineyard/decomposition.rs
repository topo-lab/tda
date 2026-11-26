//! The decomposition `D = R U` over Z/2 and its update under a transposition
//! of two adjacent cells (the module documentation states the algorithm).

use crate::grow;
use crate::persistence::FilteredCells;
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

/// Whether the sorted list `list` has `cell`.
#[inline]
fn has(list: &[u32], cell: u32) -> bool {
    if list.len() <= 16 {
        list.contains(&cell)
    } else {
        list.binary_search(&cell).is_ok()
    }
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

/// Lists of cells, one per cell (the columns of `R`, the rows of `U`), in
/// one buffer: no allocation per list. A list that outgrows its room moves
/// to the end of the buffer with twice the room it needs and abandons the
/// old one; the room of a list never shrinks, so each move at least
/// doubles it and the abandoned rooms together are smaller than the rooms
/// in use.
#[derive(Clone, Debug)]
struct Lists {
    data: Vec<u32>,
    places: Vec<Place>,
}

impl Lists {
    fn new(lists: usize) -> Lists {
        Lists {
            data: Vec::new(),
            places: memory_phase::capacity_repeat!(Place::default(), lists, (lists) as u64),
        }
    }

    #[inline]
    fn get(&self, i: u32) -> &[u32] {
        let p = self.places[i as usize];
        &self.data[p.start..p.start + p.len as usize]
    }

    /// Replaces list `i`.
    #[inline]
    fn set(&mut self, i: u32, content: &[u32]) {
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

/// A filtration order of a cell complex with the decomposition `D = R U`
/// of its boundary matrix over Z/2, kept under transpositions of adjacent
/// cells ([`Decomposition::transpose`]).
///
/// A cell is named by its index in the complex the decomposition was built
/// from (its position in the initial order) and keeps that name; its
/// position in the current order is [`Decomposition::position`]. The
/// matrices are indexed by cells: a column of `R` and a row of `U` are
/// lists of cells sorted by name, so a transposition moves no entry.
#[derive(Clone, Debug)]
pub struct Decomposition {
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
    /// The columns of `R`.
    r: Lists,
    /// The rows of `U` of the cells that destroy a class, diagonal entry
    /// included. The row of a cell that creates a class is the unit row and
    /// is not stored (empty here): its column of `R` is zero, so `R U` does
    /// not depend on it.
    u: Lists,
    scratch: Vec<u32>,
}

impl Decomposition {
    /// Reduces the boundary matrix of `cx` in the order given by the column
    /// algorithm, every column to the end (a column that becomes zero too:
    /// the columns added to it are its entries of `U`), with the working
    /// column a bit set that gives its largest row.
    ///
    /// Refused (`Error::InvalidInput`): a facet that does not precede its
    /// cell or is not one dimension below it, a facet listed twice, a cell
    /// of dimension `>= 1` with no facet. That the boundary of a boundary
    /// is zero is not checked.
    pub fn new<C: FilteredCells + ?Sized>(cx: &C) -> Result<Decomposition, Error> {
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
        let mut buf = Vec::new();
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
                    d_rows.truncate(at);
                }
            }
            if d_rows.len() >= NONE as usize {
                return Err(Error::TooLarge(
                    "vineyard: the boundary matrix has 2^32 - 1 entries or more".into(),
                ));
            }
            d_offsets.push(d_rows.len() as u32);
        }

        let mut r = Lists::new(n);
        let mut low = memory_phase::capacity_repeat!(NONE, n, (n) as u64);
        let mut killer = memory_phase::capacity_repeat!(NONE, n, (n) as u64);
        let mut column = Pivots::new(n);
        // The entries (k, j), k != j, of U, in the order of j; and how many
        // each row has.
        let mut entries: Vec<(u32, u32)> = Vec::new();
        let mut row_len = memory_phase::capacity_repeat!(0u32, n, (n) as u64);
        let mut rest: Vec<u32> = Vec::new();
        // Cells of different dimensions share no row: one pass in the order.
        for j in 0..n {
            let boundary = &d_rows[d_offsets[j] as usize..d_offsets[j + 1] as usize];
            // The boundary is sorted by name, which is the position here.
            let Some(&last) = boundary.last() else {
                continue;
            };
            if killer[last as usize] == NONE {
                // No column ends at the boundary's lowest row: it is reduced
                // as it stands.
                low[j] = last;
                killer[last as usize] = j as u32;
                r.set(j as u32, boundary);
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
                    r.set(j as u32, &rest);
                    break;
                }
                // Column k ends at p: adding it cancels p, and is the entry
                // (k, j) of U.
                for &q in r.get(k) {
                    column.toggle(q);
                }
                grow::push(&mut entries, (k, j as u32));
                row_len[k as usize] += 1;
            }
        }
        // The rows of U of the cells that destroy: the diagonal entry, then
        // the entries found, which come sorted.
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
        let mut u = Lists::new(n);
        for c in 0..n {
            if low[c] != NONE {
                u.set(c as u32, &rows[at[c]..at[c + 1]]);
            }
        }
        drop(rows);

        let pos: Vec<u32> = memory_phase::capacity_collect!(0..n as u32);
        let slots: Vec<Slot> = memory_phase::capacity_collect!((0..n).map(|c| Slot {
            cell: c as u32,
            kind: 2 * dims[c] + u32::from(low[c] != NONE),
            sig: 0,
        }));
        let mut dec = Decomposition {
            pos,
            slots,
            low,
            killer,
            d_offsets,
            d_rows,
            r,
            u,
            scratch: Vec::new(),
        };
        for c in 0..n as u32 {
            dec.sign(c);
        }
        Ok(dec)
    }

    /// Number of cells.
    pub fn num_cells(&self) -> u32 {
        self.slots.len() as u32
    }

    /// Dimension of a cell.
    pub fn dimension(&self, cell: u32) -> u32 {
        self.slots[self.pos[cell as usize] as usize].kind >> 1
    }

    /// Position of a cell in the current order.
    #[inline]
    pub fn position(&self, cell: u32) -> u32 {
        self.pos[cell as usize]
    }

    /// The cell at a position of the current order.
    #[inline]
    pub fn cell_at(&self, position: u32) -> u32 {
        self.slots[position as usize].cell
    }

    /// The current order: the cell at every position.
    pub fn order(&self) -> Vec<u32> {
        self.slots.iter().map(|s| s.cell).collect()
    }

    /// The role of a cell in the pairing of the current order.
    #[inline]
    pub fn role(&self, cell: u32) -> Role {
        let (low, killer) = (self.low[cell as usize], self.killer[cell as usize]);
        if low != NONE {
            Role::Destroyer { birth: low }
        } else {
            Role::Creator {
                death: (killer != NONE).then_some(killer),
            }
        }
    }

    /// The boundary of a cell: its facets, sorted by name.
    pub fn boundary(&self, cell: u32) -> &[u32] {
        let c = cell as usize;
        &self.d_rows[self.d_offsets[c] as usize..self.d_offsets[c + 1] as usize]
    }

    /// Column `cell` of `R`, sorted by name (not by position): empty for a
    /// cell that creates a class.
    pub fn r_column(&self, cell: u32) -> &[u32] {
        self.r.get(cell)
    }

    /// Row `cell` of `U`, sorted by name, for a cell that destroys a class:
    /// it holds `cell` itself, and every other entry is of the same
    /// dimension and later in the order. Empty for a cell that creates a
    /// class, whose row is the unit row.
    pub fn u_row(&self, cell: u32) -> &[u32] {
        self.u.get(cell)
    }

    /// Checks the whole state against the definitions, for tests (time
    /// proportional to the matrices): the order and the positions agree and
    /// every facet precedes its cell; `U` is upper triangular with a unit
    /// diagonal within one dimension; `D = R U`; `R` is reduced, and every
    /// lowest entry, kind and signature the decomposition keeps is the one
    /// its matrices give.
    pub fn validate(&self) -> Result<(), String> {
        let n = self.num_cells();
        let mut ends_at = vec![NONE; n as usize];
        // Column j of R U: the columns of R of the rows of U that have j.
        let mut product: Vec<Vec<u32>> = vec![Vec::new(); n as usize];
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
            for &j in u {
                product[j as usize].extend_from_slice(r);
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
            let column = &mut product[c as usize];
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

    /// Transposes the cells at positions `i` and `i + 1` and repairs the
    /// decomposition. Refused when `i + 1` is not a position or when the
    /// cell at `i` is a facet of the cell at `i + 1` (the result would not
    /// be a filtration order).
    pub fn transpose(&mut self, i: u32) -> Result<Transposition, Error> {
        let n = self.slots.len();
        if i as usize + 1 >= n {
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

    /// Column `dst` of `R` takes column `src`, which in `U` is: row `src`
    /// takes row `dst` (both cells destroy).
    #[inline]
    fn add(&mut self, src: u32, dst: u32) {
        let len = symmetric_difference(self.r.get(src), self.r.get(dst), &mut self.scratch);
        self.r.set(dst, &self.scratch[..len]);
        let len = symmetric_difference(self.u.get(src), self.u.get(dst), &mut self.scratch);
        self.u.set(src, &self.scratch[..len]);
    }

    /// [`Decomposition::transpose`] without its two checks, for a
    /// transposition known to be valid (`i + 1` a position, the cell at `i`
    /// not a facet of the next). Past the last position it panics; on a
    /// facet and its cell it exchanges them, and the decomposition is then
    /// not that of a filtration order.
    #[inline]
    pub fn transpose_valid(&mut self, i: u32) -> Transposition {
        let i = i as usize;
        let (sa, sb) = (self.slots[i], self.slots[i + 1]);
        self.slots[i] = sb;
        self.slots[i + 1] = sa;
        self.pos[sa.cell as usize] = i as u32 + 1;
        self.pos[sb.cell as usize] = i as u32;
        // Cells of different dimensions share no row or column. For two of
        // one dimension, a (first) and b, the exchange alone leaves a
        // decomposition unless
        //  * a destroys and U[a, b] = 1 (cases 2.1 and 3.1), or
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
    /// signatures allow one of the two conditions of
    /// [`Decomposition::transpose_valid`].
    fn repair(&mut self, a: u32, b: u32) -> Transposition {
        let (au, bu) = (a as usize, b as usize);
        let (low_a, low_b) = (self.low[au], self.low[bu]);
        if low_a == NONE {
            // Case 1: both create (were b destroying, the signature tested
            // was not b's).
            let l = self.killer[bu];
            if l == NONE || !has(self.r.get(l), a) {
                return Transposition::Unchanged;
            }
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
                self.add(k, l);
                self.sign(k);
                self.sign(b);
                return Transposition::Unchanged;
            }
            // Case 1.1.2: column k loses a and ends at b; l ends at a.
            self.add(l, k);
            self.low[l as usize] = a;
            self.low[k as usize] = b;
            self.killer[au] = l;
            self.killer[bu] = k;
            self.sign(l);
            self.sign(a);
            self.sign(b);
            return Transposition::Switched;
        }
        // a destroys. U[a, b] = 1 would put an entry below the diagonal
        // after the exchange: row b is first added to row a, which in R
        // adds column a to column b.
        if !has(self.u.get(a), b) {
            return Transposition::Unchanged;
        }
        if low_b == NONE {
            // Case 3.1: b creates. Its unit row leaves row a with only the
            // entry (a, b) gone, and column b of R becomes a copy of column
            // a; after the exchange the two columns end at the same row and
            // the first (b's) is added to the second (a's), which becomes
            // zero, and row a to row b, which becomes what row a was. In
            // all: column a of R and row a of U become b's. b destroys what
            // a destroyed; a creates, and the column that ended at b, which
            // has a, ends at a.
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
            // Case 2.1.1: column b takes column a and still ends lower.
            self.add(a, b);
            self.sign(a);
            self.sign(low_b);
            return Transposition::Unchanged;
        }
        // Case 2.1.2: column b takes column a and now ends where column a
        // does; after the exchange it is the first of the two and is added
        // to the second, a's, which leaves there what column b was. In all:
        // the two columns of R exchange their contents and b's then takes
        // a's; the two rows of U exchange theirs and a's then takes b's.
        let len = symmetric_difference(self.r.get(a), self.r.get(b), &mut self.scratch);
        self.r.swap(a, b);
        self.r.set(b, &self.scratch[..len]);
        let len = symmetric_difference(self.u.get(a), self.u.get(b), &mut self.scratch);
        self.u.swap(a, b);
        self.u.set(a, &self.scratch[..len]);
        self.low[bu] = low_a;
        self.low[au] = low_b;
        self.killer[low_a as usize] = b;
        self.killer[low_b as usize] = a;
        self.sign(a);
        self.sign(b);
        self.sign(low_a);
        Transposition::Switched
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

    /// `Lists` against one `Vec` per list, through growth, shrinking and
    /// exchanges; the buffer stays within twice the rooms in use.
    #[test]
    fn lists_match_vectors() {
        let mut state = 7u64;
        let count = 40usize;
        let mut lists = Lists::new(count);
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
                lists.set(i, &content);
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
}
