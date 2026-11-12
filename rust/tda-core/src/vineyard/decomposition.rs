//! The decomposition `R = D V` over Z/2 and its update under a transposition
//! of two adjacent cells (the module documentation states the algorithm).

use std::collections::BinaryHeap;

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

/// `a + b` over Z/2 for two columns sorted by cell id, appended to `out`.
#[inline]
fn symmetric_difference(a: &[u32], b: &[u32], out: &mut Vec<u32>) {
    out.reserve(a.len() + b.len());
    let (mut i, mut j) = (0, 0);
    while i < a.len() && j < b.len() {
        let (x, y) = (a[i], b[j]);
        if x < y {
            out.push(x);
            i += 1;
        } else if y < x {
            out.push(y);
            j += 1;
        } else {
            i += 1;
            j += 1;
        }
    }
    out.extend_from_slice(&a[i..]);
    out.extend_from_slice(&b[j..]);
}

/// Whether the sorted column `col` has the row `cell`.
#[inline]
fn has(col: &[u32], cell: u32) -> bool {
    if col.len() <= 8 {
        col.contains(&cell)
    } else {
        col.binary_search(&cell).is_ok()
    }
}

/// The largest entry of a heap of rows counted mod 2 (removed), or `None`
/// when everything cancels.
fn pop_pivot(heap: &mut BinaryHeap<u32>) -> Option<u32> {
    while let Some(p) = heap.pop() {
        let mut odd = true;
        while heap.peek() == Some(&p) {
            heap.pop();
            odd = !odd;
        }
        if odd {
            return Some(p);
        }
    }
    None
}

/// A filtration order of a cell complex with the decomposition `R = D V`
/// of its boundary matrix over Z/2, kept under transpositions of adjacent
/// cells ([`Decomposition::transpose`]).
///
/// A cell is named by its index in the complex the decomposition was built
/// from (its position in the initial order) and keeps that name; its
/// position in the current order is [`Decomposition::position`]. The
/// matrices are indexed by cells: column `c` of `R` and of `V` is a list of
/// cells sorted by name, so a transposition moves no entry.
#[derive(Clone, Debug)]
pub struct Decomposition {
    dims: Vec<u32>,
    /// Cell -> position in the current order.
    pos: Vec<u32>,
    /// Position -> cell.
    cell_at: Vec<u32>,
    /// The boundary of every cell (sorted by name), CSR.
    d_offsets: Vec<u32>,
    d_rows: Vec<u32>,
    r: Vec<Vec<u32>>,
    v: Vec<Vec<u32>>,
    /// The entry of column `c` of `R` latest in the current order; `NONE`
    /// for a zero column.
    low: Vec<u32>,
    /// The column of `R` whose lowest entry is `c`, or `NONE`.
    killer: Vec<u32>,
    scratch: Vec<u32>,
}

impl Decomposition {
    /// Reduces the boundary matrix of `cx` in the order given: the column
    /// algorithm, by decreasing dimension, the column of a cell that a
    /// reduced column one dimension up has as its lowest entry not reduced
    /// (it is zero) and its column of `V` set to that reduced column, a
    /// cycle that ends at the cell.
    ///
    /// Refused (`Error::InvalidInput`): a facet that does not precede its
    /// cell or is not one dimension below it, a facet listed twice, a cell
    /// of dimension `>= 1` with no facet. That the boundary of a boundary
    /// is zero is not checked.
    pub fn new<C: FilteredCells + ?Sized>(cx: &C) -> Result<Decomposition, Error> {
        let n = cx.num_cells() as usize;
        if n >= NONE as usize {
            return Err(Error::TooLarge(format!(
                "vineyard: {n} cells; fewer than {NONE} are supported"
            )));
        }
        let mut dims = Vec::with_capacity(n);
        let mut d_offsets = Vec::with_capacity(n + 1);
        let mut d_rows: Vec<u32> = Vec::new();
        let mut buf = Vec::new();
        let mut top = 0u32;
        d_offsets.push(0u32);
        for k in 0..n as u32 {
            let d = cx.dimension(k);
            dims.push(d);
            top = top.max(d);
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
                    d_rows.push(f);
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

        let mut by_dim: Vec<Vec<u32>> = vec![Vec::new(); top as usize + 1];
        if n > 0 {
            for (k, &d) in dims.iter().enumerate() {
                by_dim[d as usize].push(k as u32);
            }
        }
        let mut r: Vec<Vec<u32>> = vec![Vec::new(); n];
        let mut v: Vec<Vec<u32>> = vec![Vec::new(); n];
        let mut low = vec![NONE; n];
        let mut killer = vec![NONE; n];
        let mut heap: BinaryHeap<u32> = BinaryHeap::new();
        let mut chain: Vec<u32> = Vec::new();
        for cells in by_dim.iter().skip(1).rev() {
            for &j in cells {
                let ju = j as usize;
                if killer[ju] != NONE {
                    // Cleared: the column is zero, and V's is a cycle that
                    // ends at j, the reduced column that has j lowest.
                    v[ju] = r[killer[ju] as usize].clone();
                    continue;
                }
                heap.clear();
                heap.extend(&d_rows[d_offsets[ju] as usize..d_offsets[ju + 1] as usize]);
                chain.clear();
                chain.push(j);
                while let Some(p) = pop_pivot(&mut heap) {
                    let k = killer[p as usize];
                    if k == NONE {
                        low[ju] = p;
                        killer[p as usize] = j;
                        let col = &mut r[ju];
                        col.push(p);
                        while let Some(q) = pop_pivot(&mut heap) {
                            col.push(q);
                        }
                        col.reverse();
                        break;
                    }
                    // Column k has p lowest: adding it cancels p.
                    let other = &r[k as usize];
                    heap.extend(&other[..other.len() - 1]);
                    chain.extend_from_slice(&v[k as usize]);
                }
                chain.sort_unstable();
                let col = &mut v[ju];
                let mut i = 0;
                while i < chain.len() {
                    let mut e = i + 1;
                    while e < chain.len() && chain[e] == chain[i] {
                        e += 1;
                    }
                    if (e - i) % 2 == 1 {
                        col.push(chain[i]);
                    }
                    i = e;
                }
            }
        }
        if let Some(vertices) = by_dim.first() {
            for &j in vertices {
                let ju = j as usize;
                v[ju] = if killer[ju] != NONE {
                    r[killer[ju] as usize].clone()
                } else {
                    vec![j]
                };
            }
        }
        let order: Vec<u32> = (0..n as u32).collect();
        Ok(Decomposition {
            dims,
            pos: order.clone(),
            cell_at: order,
            d_offsets,
            d_rows,
            r,
            v,
            low,
            killer,
            scratch: Vec::new(),
        })
    }

    /// Number of cells.
    pub fn num_cells(&self) -> u32 {
        self.dims.len() as u32
    }

    /// Dimension of a cell.
    pub fn dimension(&self, cell: u32) -> u32 {
        self.dims[cell as usize]
    }

    /// Position of a cell in the current order.
    pub fn position(&self, cell: u32) -> u32 {
        self.pos[cell as usize]
    }

    /// The cell at a position of the current order.
    pub fn cell_at(&self, position: u32) -> u32 {
        self.cell_at[position as usize]
    }

    /// The current order: the cell at every position.
    pub fn order(&self) -> &[u32] {
        &self.cell_at
    }

    /// The role of a cell in the pairing of the current order.
    pub fn role(&self, cell: u32) -> Role {
        let c = cell as usize;
        if self.low[c] != NONE {
            Role::Destroyer { birth: self.low[c] }
        } else {
            let k = self.killer[c];
            Role::Creator {
                death: (k != NONE).then_some(k),
            }
        }
    }

    /// The boundary of a cell: its facets, sorted by name.
    pub fn boundary(&self, cell: u32) -> &[u32] {
        let c = cell as usize;
        &self.d_rows[self.d_offsets[c] as usize..self.d_offsets[c + 1] as usize]
    }

    /// Column `cell` of `R`, sorted by name (not by position).
    pub fn r_column(&self, cell: u32) -> &[u32] {
        &self.r[cell as usize]
    }

    /// Column `cell` of `V`, sorted by name; it holds `cell` itself, and
    /// every other entry is of the same dimension and earlier in the order.
    pub fn v_column(&self, cell: u32) -> &[u32] {
        &self.v[cell as usize]
    }

    /// Transposes the cells at positions `i` and `i + 1` and repairs the
    /// decomposition. Refused when `i + 1` is not a position or when the
    /// cell at `i` is a facet of the cell at `i + 1` (the result would not
    /// be a filtration order).
    pub fn transpose(&mut self, i: u32) -> Result<Transposition, Error> {
        let n = self.cell_at.len();
        if i as usize + 1 >= n {
            return Err(invalid(format!(
                "no transposition at position {i} of {n} cells"
            )));
        }
        let (a, b) = (self.cell_at[i as usize], self.cell_at[i as usize + 1]);
        if self.dims[b as usize] == self.dims[a as usize] + 1 && has(self.boundary(b), a) {
            return Err(invalid(format!(
                "the cell at position {i} (cell {a}) is a facet of the cell after it (cell {b}); they cannot be transposed"
            )));
        }
        Ok(self.transpose_valid(i))
    }

    /// `column[dst] += column[src]` in `R` and in `V`.
    #[inline]
    fn add(&mut self, src: u32, dst: u32) {
        let (s, d) = (src as usize, dst as usize);
        for m in [&mut self.r, &mut self.v] {
            if m[s].is_empty() {
                continue;
            }
            self.scratch.clear();
            symmetric_difference(&m[s], &m[d], &mut self.scratch);
            std::mem::swap(&mut m[d], &mut self.scratch);
        }
    }

    /// [`Decomposition::transpose`] without its two checks, for a
    /// transposition known to be valid (`i + 1` a position, the cell at `i`
    /// not a facet of the next). Past the last position it panics; on a
    /// facet and its cell it exchanges them, and the decomposition is then
    /// not that of a filtration order.
    #[inline]
    pub fn transpose_valid(&mut self, i: u32) -> Transposition {
        let i = i as usize;
        let (a, b) = (self.cell_at[i], self.cell_at[i + 1]);
        let (au, bu) = (a as usize, b as usize);
        self.cell_at[i] = b;
        self.cell_at[i + 1] = a;
        self.pos[au] = i as u32 + 1;
        self.pos[bu] = i as u32;
        if self.dims[au] != self.dims[bu] {
            return Transposition::Unchanged;
        }
        // V[i, i + 1] = 1: after the exchange V would not be upper
        // triangular unless column a is first added to column b.
        let linked = self.v[bu].len() > 1 && has(&self.v[bu], a);
        let (low_a, low_b) = (self.low[au], self.low[bu]);
        if low_a == NONE {
            // a creates a class: its column of R is zero, so the addition
            // changes V only.
            if linked {
                let (s, d) = (au, bu);
                self.scratch.clear();
                symmetric_difference(&self.v[s], &self.v[d], &mut self.scratch);
                std::mem::swap(&mut self.v[d], &mut self.scratch);
            }
            if low_b != NONE {
                // Case 4: b destroys. The rows of a and b are exchanged; b's
                // is the lowest of no column and a's stays the lowest of its
                // column, which has no entry in b's.
                return Transposition::Unchanged;
            }
            // Case 1: both create. The column that has b lowest may have a,
            // which is now below b.
            let l = self.killer[bu];
            if l == NONE || !has(&self.r[l as usize], a) {
                return Transposition::Unchanged;
            }
            let k = self.killer[au];
            if k == NONE {
                // a was essential: column l now ends at a, and b is
                // essential.
                self.low[l as usize] = a;
                self.killer[au] = l;
                self.killer[bu] = NONE;
                return Transposition::Switched;
            }
            // Columns k and l both end at a now: the later takes the other.
            if self.pos[k as usize] < self.pos[l as usize] {
                // Case 1.1.1: column l loses a and ends at b again.
                self.add(k, l);
                return Transposition::Unchanged;
            }
            // Case 1.1.2: column k loses a and ends at b; l ends at a.
            self.add(l, k);
            self.low[k as usize] = b;
            self.low[l as usize] = a;
            self.killer[au] = l;
            self.killer[bu] = k;
            return Transposition::Switched;
        }
        // a destroys (cases 2 and 3). Without the link the two columns
        // exchange positions and nothing else changes: the row of a is the
        // lowest of no column.
        if !linked {
            return Transposition::Unchanged;
        }
        if low_b != NONE && self.pos[low_a as usize] < self.pos[low_b as usize] {
            // Case 2.1.1: column b takes column a and still ends lower.
            self.add(a, b);
            return Transposition::Unchanged;
        }
        // Cases 2.1.2 and 3.1. Column b takes column a, the two exchange
        // positions, and the sum, now first, ends where column a does (b's
        // own column ends higher, or is zero), so it is added to column a,
        // which leaves there what column b was. In all: the two columns
        // exchange their contents and b's then takes a's, in R and in V.
        self.scratch.clear();
        symmetric_difference(&self.v[au], &self.v[bu], &mut self.scratch);
        self.v.swap(au, bu);
        std::mem::swap(&mut self.v[bu], &mut self.scratch);
        self.r.swap(au, bu);
        self.low[bu] = low_a;
        self.low[au] = low_b;
        self.killer[low_a as usize] = b;
        if low_b != NONE {
            // Case 2.1.2.
            self.scratch.clear();
            symmetric_difference(&self.r[au], &self.r[bu], &mut self.scratch);
            std::mem::swap(&mut self.r[bu], &mut self.scratch);
            self.killer[low_b as usize] = a;
        } else {
            // Case 3.1: b created a class and now destroys the one a
            // destroyed; a creates. The column that had b lowest has a (or
            // b's column of V, a cycle, plus that column would be a cycle
            // ending at a, which creates none), and a is now below b.
            let l = self.killer[bu];
            if l != NONE {
                self.low[l as usize] = a;
                self.killer[au] = l;
                self.killer[bu] = NONE;
            }
        }
        Transposition::Switched
    }
}
