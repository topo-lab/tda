//! Zigzag persistence over GF(p) by conversion to one standard filtration.
//!
//! This is the FastZigzag conversion [13](https://topolab.ai/tda/docs/references/#dey-and-hou-2022) (§3), extended to GF(p)
//! by carrying orientation signs. The read-back follows Dionysus 2's
//! `zigzag-cone.h` (BSD-3) value convention.
//!
//! Input: a sequence of operations on cells of a fixed simplicial complex,
//! `∅ = K_0 ↔ K_1 ↔ … ↔ K_m`, where operation `t` turns `K_t` into `K_{t+1}`
//! by inserting or removing one cell.
//!
//! 1. Non-repetitive form (§3.1 step 1): every insertion creates a new *copy*
//!    of the cell, so a cell removed and inserted again becomes two cells of a
//!    Δ-complex. A copy `c` has a birth `b(c)` (its insertion) and a death
//!    `d(c)` (its removal, or +∞).
//! 2. Up-down filtration and extended persistence (§3.2–3.3, Propositions 9,
//!    15, 19): one ordinary filtration of `1 + 2M` cells over an apex `w`:
//!    `{w}`, then the `M` copies in increasing `b(c)`, then the cone cells
//!    `w·c` in decreasing `d(c)` (cells never removed first, by increasing
//!    dimension, so a cone cell follows the cone cells of its faces).
//!    With signs, `∂(w·c) = c − w` for a vertex and `∂(w·c) = c − w·∂c`
//!    otherwise, so `∂∂ = 0` over every field.
//! 3. Persistence pairs of that filtration over GF(p). By default the
//!    anti-transposed coboundary matrix is reduced (persistent cohomology,
//!    dimension `q` then `q + 1`, with clearing; [12](https://topolab.ai/tda/docs/references/#de-silva-morozov-and-vejdemo-johansson-2011): the pairs are those of homology), with a
//!    coefficient-free path for GF(2); [`Reduction::Homology`] reduces the
//!    boundary matrix with the twist in [8](https://topolab.ai/tda/docs/references/#chen-and-kerber-2011) instead. For `H_q`
//!    only cells of dimension `≤ q + 1` enter and only the pairs that can
//!    carry a `q`-bar are computed.
//! 4. Read-back. Give `{w}` the value −∞, a copy `c` the value `b(c)` and a
//!    cone cell `w·c` the value `d(c)`. For a persistence pair `(i, j)`
//!    (creator `i`): the zigzag bar is created by operation `min(v_i, v_j)`
//!    and destroyed by operation `max(v_i, v_j)`; its dimension is `dim i` if
//!    `v_i ≤ v_j` and `dim i − 1` otherwise; a pair with both values +∞ lies
//!    entirely after the last operation and is dropped. These four cases are
//!    the ordinary, extended (both orders) and relative pairs of
//!    Propositions 15 and 19.
//!
//! The paper works over Z/2; nothing in steps 1–4 depends on the field once
//! the cone boundary carries signs (the Diamond Principle and the
//! extended-persistence correspondence hold over any field). The tests check
//! the result against dense linear algebra over several primes.
//!
//! Output convention: a bar `(birth, death)` in OPERATION indices persists in
//! the complexes `K_{birth+1}, …, K_{death}`; `death == NEVER` means it persists up
//! to and including `K_m`.

use crate::ladder::error::LadderError;
use crate::ladder::field::Field;

/// A cell complex the zigzag runs over: dimensions and signed boundaries.
pub trait CellComplex {
    fn cell_count(&self) -> usize;
    fn cell_dim(&self, cell: usize) -> u8;
    /// Codimension-1 faces; face `i` carries the sign `(−1)^i`.
    fn cell_faces(&self, cell: usize) -> &[u32];
}

impl CellComplex for crate::ladder::complex::LadderFiltration {
    fn cell_count(&self) -> usize {
        self.len()
    }
    fn cell_dim(&self, cell: usize) -> u8 {
        self.dim(cell)
    }
    fn cell_faces(&self, cell: usize) -> &[u32] {
        self.faces(cell)
    }
}

/// One operation of a zigzag filtration.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Op {
    Insert(u32),
    Remove(u32),
}

/// "Never destroyed".
pub const NEVER: u32 = u32::MAX;

/// A bar of the zigzag barcode, in operation indices: persisting in
/// `K_{birth+1} ..= K_{death}` (`death == NEVER`: persisting through the end).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct Bar {
    pub dim: u8,
    pub birth: u32,
    pub death: u32,
}

impl Bar {
    /// Persists in the complex `K_t` (t = number of operations applied).
    #[inline]
    pub fn alive_at(&self, t: u32) -> bool {
        self.birth < t && (self.death == NEVER || t <= self.death)
    }
}

const NONE: u32 = u32::MAX;
const INF: i64 = i64::MAX;

/// Step 1 and 2: copies and the cone order.
struct Cone {
    m: u32,
    dim: Vec<u8>,
    birth: Vec<u32>,
    death: Vec<u32>,
    face_off: Vec<u32>,
    faces: Vec<u32>, // copy indices, in the order of the removed vertex
    cone_rank: Vec<u32>,
    cone_copy: Vec<u32>,
}

impl Cone {
    fn build<C: CellComplex>(cx: &C, ops: &[Op], max_dim: u8) -> Result<Cone, LadderError> {
        let n_cells = cx.cell_count();
        let mut live = vec![NONE; n_cells];
        let mut live_cofaces: Vec<u32> = Vec::new();
        let mut c = Cone {
            m: 0,
            dim: Vec::new(),
            birth: Vec::new(),
            death: Vec::new(),
            face_off: vec![0],
            faces: Vec::new(),
            cone_rank: Vec::new(),
            cone_copy: Vec::new(),
        };
        let mut removed_at: Vec<u32> = Vec::new(); // in operation order
        for (t, op) in ops.iter().enumerate() {
            match *op {
                Op::Insert(s) => {
                    let s = s as usize;
                    if s >= n_cells {
                        return Err(LadderError::invalid(format!("operation {t}: no cell {s}")));
                    }
                    if live[s] != NONE {
                        return Err(LadderError::invalid(format!(
                            "operation {t}: cell {s} is inserted while present"
                        )));
                    }
                    let d = cx.cell_dim(s);
                    if d > max_dim {
                        continue; // irrelevant to the requested homology
                    }
                    for &f in cx.cell_faces(s) {
                        let fc = live[f as usize];
                        if fc == NONE {
                            return Err(LadderError::invalid(format!(
                                "operation {t}: cell {s} is inserted before its face {f}"
                            )));
                        }
                        c.faces.push(fc);
                        live_cofaces[fc as usize] += 1;
                    }
                    c.face_off.push(c.faces.len() as u32);
                    c.dim.push(d);
                    c.birth.push(t as u32);
                    c.death.push(NEVER);
                    live_cofaces.push(0);
                    live[s] = c.m;
                    c.m += 1;
                }
                Op::Remove(s) => {
                    let s = s as usize;
                    if s >= n_cells {
                        return Err(LadderError::invalid(format!("operation {t}: no cell {s}")));
                    }
                    if cx.cell_dim(s) > max_dim {
                        continue;
                    }
                    let cp = live[s];
                    if cp == NONE {
                        return Err(LadderError::invalid(format!(
                            "operation {t}: cell {s} is removed while absent"
                        )));
                    }
                    if live_cofaces[cp as usize] != 0 {
                        return Err(LadderError::invalid(format!(
                            "operation {t}: cell {s} is removed while a coface is present"
                        )));
                    }
                    let (a, b) = (
                        c.face_off[cp as usize] as usize,
                        c.face_off[cp as usize + 1] as usize,
                    );
                    for k in a..b {
                        live_cofaces[c.faces[k] as usize] -= 1;
                    }
                    c.death[cp as usize] = t as u32;
                    removed_at.push(cp);
                    live[s] = NONE;
                }
            }
        }
        // Cone block: never-removed copies by increasing dimension, then the
        // removed ones by decreasing removal (the operation list backwards).
        let m = c.m as usize;
        c.cone_rank = vec![NONE; m];
        c.cone_copy = Vec::with_capacity(m);
        let max_d = c.dim.iter().copied().max().unwrap_or(0);
        for d in 0..=max_d {
            for k in 0..m {
                if c.death[k] == NEVER && c.dim[k] == d {
                    c.cone_rank[k] = c.cone_copy.len() as u32;
                    c.cone_copy.push(k as u32);
                }
            }
        }
        for &k in removed_at.iter().rev() {
            c.cone_rank[k as usize] = c.cone_copy.len() as u32;
            c.cone_copy.push(k);
        }
        Ok(c)
    }

    #[inline]
    fn size(&self) -> u32 {
        1 + 2 * self.m
    }

    #[inline]
    fn dim_of(&self, pos: u32) -> u8 {
        if pos == 0 {
            0
        } else if pos <= self.m {
            self.dim[(pos - 1) as usize]
        } else {
            self.dim[self.cone_copy[(pos - 1 - self.m) as usize] as usize] + 1
        }
    }

    #[inline]
    fn value_of(&self, pos: u32) -> i64 {
        if pos == 0 {
            i64::MIN
        } else if pos <= self.m {
            self.birth[(pos - 1) as usize] as i64
        } else {
            let d = self.death[self.cone_copy[(pos - 1 - self.m) as usize] as usize];
            if d == NEVER {
                INF
            } else {
                d as i64
            }
        }
    }

    /// Signed boundary of the cell at `pos`, sorted by row.
    fn boundary(&self, field: Field, pos: u32, out: &mut Vec<(u32, u32)>) {
        out.clear();
        if pos == 0 {
            return;
        }
        if pos <= self.m {
            let k = (pos - 1) as usize;
            let (a, b) = (self.face_off[k] as usize, self.face_off[k + 1] as usize);
            for (i, &f) in self.faces[a..b].iter().enumerate() {
                out.push((1 + f, field.sign(i)));
            }
            out.sort_unstable_by_key(|e| e.0);
            return;
        }
        let k = self.cone_copy[(pos - 1 - self.m) as usize] as usize;
        if self.dim[k] == 0 {
            // ∂(w·v) = v − w
            out.push((0, field.neg(1)));
            out.push((1 + k as u32, 1));
            return;
        }
        // ∂(w·c) = c − Σ_i (−1)^i w·f_i
        out.push((1 + k as u32, 1));
        let (a, b) = (self.face_off[k] as usize, self.face_off[k + 1] as usize);
        for (i, &f) in self.faces[a..b].iter().enumerate() {
            out.push((1 + self.m + self.cone_rank[f as usize], field.sign(i + 1)));
        }
        out[1..].sort_unstable_by_key(|e| e.0);
    }
}

/// `x ← x + a·y` for sorted sparse columns.
fn axpy(field: Field, x: &[(u32, u32)], a: u32, y: &[(u32, u32)], out: &mut Vec<(u32, u32)>) {
    out.clear();
    out.reserve(x.len() + y.len());
    let (mut i, mut j) = (0, 0);
    while i < x.len() && j < y.len() {
        match x[i].0.cmp(&y[j].0) {
            std::cmp::Ordering::Less => {
                out.push(x[i]);
                i += 1;
            }
            std::cmp::Ordering::Greater => {
                out.push((y[j].0, field.mul(a, y[j].1)));
                j += 1;
            }
            std::cmp::Ordering::Equal => {
                let v = field.add(x[i].1, field.mul(a, y[j].1));
                if v != 0 {
                    out.push((x[i].0, v));
                }
                i += 1;
                j += 1;
            }
        }
    }
    out.extend_from_slice(&x[i..]);
    for &(r, v) in &y[j..] {
        out.push((r, field.mul(a, v)));
    }
}

impl Cone {
    /// Cofaces of every copy: `(coface copy, index of the face in its list)`.
    fn coface_lists(&self) -> (Vec<u32>, Vec<(u32, u32)>) {
        let m = self.m as usize;
        let mut count = vec![0u32; m + 1];
        for &f in &self.faces {
            count[f as usize + 1] += 1;
        }
        for k in 0..m {
            count[k + 1] += count[k];
        }
        let mut fill = count.clone();
        let mut out = vec![(0u32, 0u32); self.faces.len()];
        for s in 0..m {
            let (a, b) = (self.face_off[s] as usize, self.face_off[s + 1] as usize);
            for (i, &f) in self.faces[a..b].iter().enumerate() {
                out[fill[f as usize] as usize] = (s as u32, i as u32);
                fill[f as usize] += 1;
            }
        }
        (count, out)
    }

    /// Signed coboundary of the cell at `pos`, as `(size − 1 − coface, coeff)`
    /// sorted ascending (the anti-transposed indexing of the cohomology
    /// reduction).
    fn coboundary(
        &self,
        field: Field,
        cof: &(Vec<u32>, Vec<(u32, u32)>),
        pos: u32,
        out: &mut Vec<(u32, u32)>,
    ) {
        out.clear();
        let last = self.size() - 1;
        if pos == 0 {
            // the apex: −w·v for every vertex copy v
            for (k, &d) in self.dim.iter().enumerate() {
                if d == 0 {
                    out.push((last - (1 + self.m + self.cone_rank[k]), field.neg(1)));
                }
            }
        } else if pos <= self.m {
            let c = (pos - 1) as usize;
            let (a, b) = (cof.0[c] as usize, cof.0[c + 1] as usize);
            for &(s, i) in &cof.1[a..b] {
                out.push((last - (1 + s), field.sign(i as usize)));
            }
            out.push((last - (1 + self.m + self.cone_rank[c]), 1));
        } else {
            let c = self.cone_copy[(pos - 1 - self.m) as usize] as usize;
            let (a, b) = (cof.0[c] as usize, cof.0[c + 1] as usize);
            for &(s, i) in &cof.1[a..b] {
                out.push((
                    last - (1 + self.m + self.cone_rank[s as usize]),
                    field.sign(i as usize + 1),
                ));
            }
        }
        out.sort_unstable_by_key(|e| e.0);
    }
}

impl Cone {
    /// [`Cone::coboundary`] without coefficients (GF(2)).
    fn coboundary_indices(&self, cof: &(Vec<u32>, Vec<(u32, u32)>), pos: u32, out: &mut Vec<u32>) {
        out.clear();
        let last = self.size() - 1;
        if pos == 0 {
            for (k, &d) in self.dim.iter().enumerate() {
                if d == 0 {
                    out.push(last - (1 + self.m + self.cone_rank[k]));
                }
            }
            out.sort_unstable();
        } else if pos <= self.m {
            let c = (pos - 1) as usize;
            let (a, b) = (cof.0[c] as usize, cof.0[c + 1] as usize);
            // The cone cell w·c is later than every copy, so it comes first in
            // anti-transposed order; copies are listed by increasing index,
            // i.e. decreasing anti-transposed index.
            out.push(last - (1 + self.m + self.cone_rank[c]));
            out.extend(cof.1[a..b].iter().rev().map(|&(s, _)| last - (1 + s)));
        } else {
            let c = self.cone_copy[(pos - 1 - self.m) as usize] as usize;
            let (a, b) = (cof.0[c] as usize, cof.0[c + 1] as usize);
            out.extend(
                cof.1[a..b]
                    .iter()
                    .map(|&(s, _)| last - (1 + self.m + self.cone_rank[s as usize])),
            );
            out.sort_unstable();
        }
    }
}

/// `x ← x + y` over GF(2) for sorted index columns.
fn xor_into(x: &[u32], y: &[u32], out: &mut Vec<u32>) {
    out.clear();
    out.reserve(x.len() + y.len());
    let (mut i, mut j) = (0, 0);
    while i < x.len() && j < y.len() {
        match x[i].cmp(&y[j]) {
            std::cmp::Ordering::Less => {
                out.push(x[i]);
                i += 1;
            }
            std::cmp::Ordering::Greater => {
                out.push(y[j]);
                j += 1;
            }
            std::cmp::Ordering::Equal => {
                i += 1;
                j += 1;
            }
        }
    }
    out.extend_from_slice(&x[i..]);
    out.extend_from_slice(&y[j..]);
}

/// [`reduce_columns`] over GF(2): no coefficients; reduced columns live in
/// one arena.
fn reduce_columns_gf2(
    order: &[u32],
    column: &mut dyn FnMut(u32, &mut Vec<u32>),
    pivot_of: &mut [u32],
    skip: &mut [bool],
    pairs: &mut Vec<(u32, u32)>,
) {
    let mut arena: Vec<u32> = Vec::new();
    let mut span: Vec<(u32, u32)> = vec![(0, 0); pivot_of.len()];
    let mut col = Vec::new();
    let mut scratch = Vec::new();
    for &j in order {
        if skip[j as usize] {
            continue;
        }
        column(j, &mut col);
        while let Some(&low) = col.last() {
            let k = pivot_of[low as usize];
            if k == NONE {
                break;
            }
            let (a, len) = span[k as usize];
            xor_into(&col, &arena[a as usize..(a + len) as usize], &mut scratch);
            std::mem::swap(&mut col, &mut scratch);
        }
        if let Some(&low) = col.last() {
            pivot_of[low as usize] = j;
            skip[low as usize] = true;
            pairs.push((j, low));
            span[j as usize] = (arena.len() as u32, col.len() as u32);
            arena.extend_from_slice(&col);
        }
    }
}

/// Produces the column of a cell into a buffer.
type ColumnFn<'a> = dyn FnMut(u32, &mut Vec<(u32, u32)>) + 'a;

/// Reduce sparse columns left to right (`order`), skipping `skip`ped ones;
/// returns `(column, pivot row)` pairs and marks pivot rows in `skip`.
fn reduce_columns(
    field: Field,
    order: &[u32],
    column: &mut ColumnFn<'_>,
    pivot_of: &mut [u32],
    skip: &mut [bool],
    pairs: &mut Vec<(u32, u32)>,
) {
    let mut stored: Vec<Vec<(u32, u32)>> = vec![Vec::new(); pivot_of.len()];
    let mut col = Vec::new();
    let mut scratch = Vec::new();
    for &j in order {
        if skip[j as usize] {
            continue;
        }
        column(j, &mut col);
        while let Some(&(low, a)) = col.last() {
            let k = pivot_of[low as usize];
            if k == NONE {
                break;
            }
            // stored columns have low coefficient 1
            axpy(field, &col, field.neg(a), &stored[k as usize], &mut scratch);
            std::mem::swap(&mut col, &mut scratch);
        }
        if let Some(&(low, a)) = col.last() {
            if a != 1 {
                let inv = field.inv(a);
                for e in col.iter_mut() {
                    e.1 = field.mul(e.1, inv);
                }
            }
            pivot_of[low as usize] = j;
            skip[low as usize] = true;
            pairs.push((j, low));
            stored[j as usize] = std::mem::take(&mut col);
        }
    }
}

/// Persistence pairs `(creator, destroyer)` of the cone filtration that
/// involve cells of dimension `q` or `q + 1` as creators, by reducing the
/// boundary matrix (homology, columns of dimension `q + 2` then `q + 1`, with
/// clearing).
fn pairs_by_homology(cone: &Cone, field: Field, q: u8) -> Vec<(u32, u32)> {
    let size = cone.size();
    let mut by_dim: [Vec<u32>; 2] = [Vec::new(), Vec::new()];
    for pos in 1..size {
        let d = cone.dim_of(pos);
        if d == q + 1 {
            by_dim[0].push(pos);
        } else if d == q + 2 {
            by_dim[1].push(pos);
        }
    }
    let mut pivot_of = vec![NONE; size as usize];
    let mut cleared = vec![false; size as usize];
    let mut raw = Vec::new();
    for block in [1usize, 0] {
        reduce_columns(
            field,
            &by_dim[block],
            &mut |j, out| cone.boundary(field, j, out),
            &mut pivot_of,
            &mut cleared,
            &mut raw,
        );
    }
    // (column = destroyer, low = creator)
    raw.into_iter().map(|(j, low)| (low, j)).collect()
}

/// The same pairs by reducing the anti-transposed coboundary matrix
/// (cohomology, columns of dimension `q` then `q + 1`, with clearing). The
/// pairs are those of homology ([12](https://topolab.ai/tda/docs/references/#de-silva-morozov-and-vejdemo-johansson-2011)); in
/// practice far fewer column additions are needed, as for Ripser.
fn pairs_by_cohomology(cone: &Cone, field: Field, q: u8) -> Vec<(u32, u32)> {
    let size = cone.size();
    let last = size - 1;
    let cof = cone.coface_lists();
    // Columns in anti-transposed index r = last − pos, increasing r.
    let mut by_dim: [Vec<u32>; 2] = [Vec::new(), Vec::new()];
    for r in 0..size {
        let pos = last - r;
        let d = cone.dim_of(pos);
        if d == q {
            by_dim[0].push(r);
        } else if d == q + 1 {
            by_dim[1].push(r);
        }
    }
    let mut pivot_of = vec![NONE; size as usize];
    let mut cleared = vec![false; size as usize];
    let mut raw = Vec::new();
    for block in [0usize, 1] {
        if field.p() == 2 {
            reduce_columns_gf2(
                &by_dim[block],
                &mut |r, out| cone.coboundary_indices(&cof, last - r, out),
                &mut pivot_of,
                &mut cleared,
                &mut raw,
            );
        } else {
            reduce_columns(
                field,
                &by_dim[block],
                &mut |r, out| cone.coboundary(field, &cof, last - r, out),
                &mut pivot_of,
                &mut cleared,
                &mut raw,
            );
        }
    }
    // (column = creator, low = destroyer), back to positions
    raw.into_iter()
        .map(|(r, low)| (last - r, last - low))
        .collect()
}

/// Which reduction [`barcode_with`] uses.
#[cfg_attr(not(test), allow(dead_code))]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Reduction {
    Homology,
    Cohomology,
}

/// The zigzag barcode in homology dimension `q` (bars of other dimensions are
/// not computed: only cells of dimension `≤ q + 1` are used, and only the
/// pairs of the cone filtration that can carry a `q`-bar are found).
pub fn barcode<C: CellComplex>(
    cx: &C,
    ops: &[Op],
    field: Field,
    q: u8,
) -> Result<Vec<Bar>, LadderError> {
    barcode_with(cx, ops, field, q, Reduction::Cohomology)
}

/// [`barcode`] with an explicit choice of reduction (both give the same
/// pairs; the tests run both).
pub fn barcode_with<C: CellComplex>(
    cx: &C,
    ops: &[Op],
    field: Field,
    q: u8,
    reduction: Reduction,
) -> Result<Vec<Bar>, LadderError> {
    let cone = Cone::build(cx, ops, q + 1)?;
    if cone.m == 0 {
        return Ok(Vec::new());
    }
    let pairs = match reduction {
        Reduction::Homology => pairs_by_homology(&cone, field, q),
        Reduction::Cohomology => pairs_by_cohomology(&cone, field, q),
    };
    let mut bars = Vec::new();
    for (i, j) in pairs {
        let (vi, vj) = (cone.value_of(i), cone.value_of(j));
        let (birth, death, dim) = if vi <= vj {
            (vi, vj, cone.dim_of(i))
        } else {
            (vj, vi, cone.dim_of(i) - 1)
        };
        if dim != q || birth == INF {
            continue;
        }
        debug_assert!(
            birth >= 0,
            "the apex is never a creator of a reduced column"
        );
        bars.push(Bar {
            dim,
            birth: birth as u32,
            death: if death == INF { NEVER } else { death as u32 },
        });
    }
    bars.sort_unstable();
    Ok(bars)
}

/// For each bar, the contiguous range `[lo, hi]` of checkpoints it persists
/// at, given checkpoint complex indices in non-decreasing order; bars that persist at
/// no checkpoint are omitted.
pub fn checkpoint_ranges(bars: &[Bar], checkpoints: &[u32]) -> Vec<(usize, usize)> {
    let mut out = Vec::with_capacity(bars.len());
    for b in bars {
        // alive at t iff birth < t <= death
        let lo = checkpoints.partition_point(|&t| t <= b.birth);
        let hi_excl = if b.death == NEVER {
            checkpoints.len()
        } else {
            checkpoints.partition_point(|&t| t <= b.death)
        };
        if lo < hi_excl {
            out.push((lo, hi_excl - 1));
        }
    }
    out
}

/// `cover[x][y]` = number of ranges `[lo, hi]` with `lo ≤ x` and `hi ≥ y`,
/// for checkpoints `x ≤ y` (row-major `k × k`, zero below the diagonal).
pub fn cover_counts(ranges: &[(usize, usize)], k: usize) -> Vec<u64> {
    let mut h = vec![0u64; k * k];
    for &(lo, hi) in ranges {
        h[lo * k + hi] += 1;
    }
    // prefix over lo (ascending), suffix over hi (descending)
    let mut c = vec![0u64; k * k];
    for x in 0..k {
        for y in (0..k).rev() {
            let mut v = h[x * k + y];
            if x > 0 {
                v += c[(x - 1) * k + y];
            }
            if y + 1 < k {
                v += c[x * k + y + 1];
            }
            if x > 0 && y + 1 < k {
                v -= c[(x - 1) * k + y + 1];
            }
            c[x * k + y] = v;
        }
    }
    c
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ladder::complex::LadderFiltration;
    use crate::ladder::homology::{induced, subcomplex_homology};
    use crate::ladder::linalg::Mat;
    use crate::ladder::models::random_ladder_dim;
    use crate::ladder::repr::zigzag_rank;
    use crate::ladder::rng::SplitMix64;

    /// A random cell-wise zigzag on the simplices of `lf`: insert a cell whose
    /// faces are present or remove one with no present coface. Cells come and
    /// go repeatedly, so the sequence is repetitive.
    fn random_ops(rng: &mut SplitMix64, lf: &LadderFiltration, len: usize) -> Vec<Op> {
        let n = lf.len();
        let mut cofaces = vec![Vec::new(); n];
        for s in 0..n {
            for &f in lf.faces(s) {
                cofaces[f as usize].push(s);
            }
        }
        let mut present = vec![false; n];
        let mut ops = Vec::new();
        while ops.len() < len {
            let insert = rng.chance(0.62);
            let cands: Vec<usize> = (0..n)
                .filter(|&s| {
                    if insert {
                        !present[s] && lf.faces(s).iter().all(|&f| present[f as usize])
                    } else {
                        present[s] && cofaces[s].iter().all(|&c| !present[c])
                    }
                })
                .collect();
            if cands.is_empty() {
                continue;
            }
            let s = cands[rng.below(cands.len() as u64) as usize];
            present[s] = insert;
            ops.push(if insert {
                Op::Insert(s as u32)
            } else {
                Op::Remove(s as u32)
            });
        }
        ops
    }

    #[test]
    fn cone_and_column_contracts() {
        let lf = random_ladder_dim(&mut SplitMix64::new(17), 1, 6, 0.7, 0.6, 0.4);
        for op in [Op::Insert(lf.len() as u32), Op::Remove(lf.len() as u32)] {
            let err = Cone::build(&lf, &[op], 2).err().unwrap();
            assert!(err.to_string().contains("operation 0: no cell"));
        }
        let cone = Cone::build(&lf, &[], 2).unwrap();
        assert_eq!(cone.value_of(0), i64::MIN);
        for p in [2, 3, 7] {
            let field = Field::new(p).unwrap();
            let mut out = vec![(12, 1)];
            cone.boundary(field, 0, &mut out);
            assert!(out.is_empty());
            axpy(field, &[(1, 1)], p - 1, &[(1, 1), (4, 1)], &mut out);
            assert_eq!(out, [(4, p - 1)]);
        }
    }

    /// For every window `[i, j]` of complexes, the number of bars that persist at both
    /// ends equals the multiplicity of the full interval of the zigzag module
    /// restricted to the window, computed densely as rank(lim → colim).
    #[test]
    fn barcode_matches_dense_zigzag_ranks() {
        let mut rng = SplitMix64::new(17);
        for trial in 0..60 {
            let lf = random_ladder_dim(&mut rng, 1, 6, 0.7, 0.6, 0.4);
            let ops = random_ops(&mut rng, &lf, 26);
            let mut states = vec![vec![false; lf.len()]];
            for op in &ops {
                let mut s = states.last().unwrap().clone();
                match *op {
                    Op::Insert(c) => s[c as usize] = true,
                    Op::Remove(c) => s[c as usize] = false,
                }
                states.push(s);
            }
            for p in [2u32, 3, 5] {
                let f = Field::new(p).unwrap();
                for q in 0..=2u8 {
                    let bars = barcode_with(&lf, &ops, f, q, Reduction::Homology).unwrap();
                    let cobars = barcode_with(&lf, &ops, f, q, Reduction::Cohomology).unwrap();
                    assert_eq!(bars, cobars, "homology and cohomology pairs differ");
                    assert!(bars.iter().all(|b| b.dim == q));
                    let hs: Vec<_> = states
                        .iter()
                        .map(|st| subcomplex_homology(&lf, f, q, &|s| st[s]))
                        .collect();
                    let maps: Vec<(bool, Mat)> = ops
                        .iter()
                        .enumerate()
                        .map(|(t, op)| match op {
                            Op::Insert(_) => (true, induced(f, &hs[t], &hs[t + 1])),
                            Op::Remove(_) => (false, induced(f, &hs[t + 1], &hs[t])),
                        })
                        .collect();
                    let m = ops.len();
                    for i in 0..=m {
                        for j in i..=m {
                            let dims: Vec<usize> =
                                hs[i..=j].iter().map(|h| h.basis.cols()).collect();
                            let want = zigzag_rank(f, &dims, &maps[i..j]);
                            let got = bars
                                .iter()
                                .filter(|b| b.alive_at(i as u32) && b.alive_at(j as u32))
                                .count();
                            assert_eq!(got, want, "trial {trial} p={p} q={q} window [{i},{j}]");
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn rejects_invalid_sequences() {
        let lf = LadderFiltration::from_simplices(
            1,
            &[vec![0], vec![1], vec![0, 1]],
            &[1, 1, 1],
            &[1, 1, 1],
        )
        .unwrap();
        let f = Field::gf2();
        assert!(barcode(&lf, &[Op::Insert(2)], f, 0).is_err()); // face missing
        assert!(barcode(&lf, &[Op::Remove(0)], f, 0).is_err()); // absent
        let ok = [Op::Insert(0), Op::Insert(1), Op::Insert(2)];
        assert!(barcode(&lf, &ok, f, 0).is_ok());
        let bad = [Op::Insert(0), Op::Insert(1), Op::Insert(2), Op::Remove(0)];
        assert!(barcode(&lf, &bad, f, 0).is_err()); // coface present
        assert!(barcode(&lf, &[Op::Insert(0), Op::Insert(0)], f, 0).is_err());
    }

    #[test]
    fn cover_counts_by_definition() {
        let mut rng = SplitMix64::new(2);
        for _ in 0..50 {
            let k = rng.range(1, 7) as usize;
            let ranges: Vec<(usize, usize)> = (0..rng.range(0, 12))
                .map(|_| {
                    let a = rng.below(k as u64) as usize;
                    let b = rng.range(a as u64, k as u64 - 1) as usize;
                    (a, b)
                })
                .collect();
            let c = cover_counts(&ranges, k);
            for x in 0..k {
                for y in x..k {
                    let want = ranges
                        .iter()
                        .filter(|&&(lo, hi)| lo <= x && hi >= y)
                        .count() as u64;
                    assert_eq!(c[x * k + y], want);
                }
            }
        }
    }
}
