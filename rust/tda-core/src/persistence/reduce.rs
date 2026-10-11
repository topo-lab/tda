//! The reductions: dimension 0 by the elder rule, dimensions >= 1 by
//! homology with the twist or by cohomology with clearing, and the pick
//! between the two. A line-by-line port of src/geom/twist_persistence.hpp;
//! the comments name the C++ where the two differ. Generic over the crate's
//! [`Field`]: over Z/2 the columns carry no coefficients (the C++'s
//! symmetric differences), over Z/p a `u32` per entry.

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

/// Checks a coefficient field as the C++ `validate_coefficient_field` does:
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
        .map_or(0, usize::from)
}

// ---- reading boundaries -----------------------------------------------------

/// Reads boundaries and checks them as the C++ `BoundaryReader` does: the
/// facet count (`d + 1` for a simplex; two for an edge and at least one
/// otherwise for a general cell), then that every facet precedes its coface.
/// The C++ copies a boundary into a buffer of `top + 1` entries (simplicial)
/// before counting it; here a view hands over a slice, so a cell listing
/// more facets is counted, not written past the buffer.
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
    fn read(&mut self, k: u32, d: u8) -> Result<&[u32], Error> {
        let facets = self.cx.facets(k, &mut self.buf);
        let m = facets.len();
        let count_ok = if self.cell_complex {
            if d == 1 {
                m == 2
            } else {
                m >= 1
            }
        } else {
            m == usize::from(d) + 1
        };
        if !count_ok {
            return Err(invalid(format!(
                "filtered complex: cell {k} of dimension {d} lists {m} facets"
            )));
        }
        if facets.iter().any(|&f| f >= k) {
            return Err(invalid(format!(
                "filtered complex: a facet of cell {k} does not precede it in the filtration order"
            )));
        }
        Ok(facets)
    }

    /// The facets of cell `k` without the checks (`read` has seen it).
    fn reread(&mut self, k: u32) -> &[u32] {
        self.cx.facets(k, &mut self.buf)
    }
}

// The two checks below are not made by the C++. Both refuse inputs that no
// simplicial complex, cubical complex or cone has, where the C++ would first
// reduce with what they catch, after every check the C++ makes up to that
// point: homology when it reads the cell (after the count and the order),
// cohomology after the edges' vertices, before reducing. A trusted view
// (FilteredCells::is_trusted) skips both.

/// Every facet of cell `k` (dimension `d >= 2`, facets already known to
/// precede it) has dimension `d - 1`. The C++ reduces such a column anyway:
/// meaningless pairs, and a row whose pivot entry was set in another
/// dimension's column store.
fn check_facet_dimensions<C: FilteredCells + ?Sized>(
    cx: &C,
    k: u32,
    d: u8,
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
/// more than once. The C++ sorts such a column without merging the repeated
/// rows, so a pivot can stop cancelling, and the reduction then loops
/// forever (reproduced over Z/2 and Z/3). An edge may list one vertex twice
/// (a loop; no column is built from an edge's facets).
fn repeated_facet(k: u32, d: u8, f: u32) -> Error {
    invalid(format!(
        "filtered complex: cell {k} of dimension {d} lists cell {f} more than once as a facet"
    ))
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

    /// Edge `k` between the vertices `a` and `b`: true if it merged two
    /// components (the pair (oldest vertex of the younger one, `k`) is
    /// appended to `pairs` unless its length is zero), false if `a` and `b`
    /// were connected already (the edge creates a 1-cycle).
    fn add_edge<C: FilteredCells + ?Sized>(
        &mut self,
        k: u32,
        a: u32,
        b: u32,
        cx: &C,
        pairs: &mut Vec<DiagramPair>,
    ) -> Result<bool, Error> {
        let sa = self.slot(a, k)?;
        let mut ra = self.find(sa);
        let sb = self.slot(b, k)?;
        let mut rb = self.find(sb);
        if ra == rb {
            return Ok(false);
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
        Ok(true)
    }

    /// One essential class per component left, born at its oldest vertex,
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

    fn slot(&self, vertex: u32, edge: u32) -> Result<u32, Error> {
        let s = self.slot_of[vertex as usize];
        if s == NONE {
            return Err(invalid(format!(
                "filtered complex: edge {edge} lists cell {vertex}, which is not a vertex, as a facet"
            )));
        }
        Ok(s)
    }

    /// Path halving.
    fn find(&mut self, mut s: u32) -> u32 {
        while self.parent[s as usize] != s {
            let grand = self.parent[self.parent[s as usize] as usize];
            self.parent[s as usize] = grand;
            s = grand;
        }
        s
    }
}

// ---- reduced columns ------------------------------------------------------------

/// The reduced columns of one dimension, packed one after another.
struct ColumnStore<E> {
    rows: Vec<u32>,
    /// Empty over Z/2.
    coefficients: Vec<E>,
    /// Per stored column, plus a sentinel.
    start: Vec<usize>,
}

impl<E: Copy> ColumnStore<E> {
    fn new() -> Self {
        ColumnStore {
            rows: Vec::new(),
            coefficients: Vec::new(),
            start: vec![0],
        }
    }

    /// Stores a column; returns its index.
    fn add(&mut self, rows: &[u32], coefficients: &[E]) -> u32 {
        self.rows.extend_from_slice(rows);
        self.coefficients.extend_from_slice(coefficients);
        self.start.push(self.rows.len());
        (self.start.len() - 2) as u32
    }

    #[inline]
    fn range(&self, c: u32) -> (usize, usize) {
        (self.start[c as usize], self.start[c as usize + 1])
    }
}

/// `col += factor * column owner`, the factor cancelling the entry of `col`
/// at the pivot (its last entry for homology, its first for cohomology).
/// Both columns are sorted ascending without a repeated row (a cell listing
/// a facet twice is refused before any column is built from it), so the
/// pivot cancels and the reduction terminates; the C++'s merge.
#[allow(clippy::too_many_arguments)]
fn add_scaled<F: Field>(
    f: &F,
    col: &mut Vec<u32>,
    coef: &mut Vec<F::E>,
    store: &ColumnStore<F::E>,
    owner: u32,
    col_pivot: F::E,
    stored_pivot: F::E,
    scratch: &mut Vec<u32>,
    scratch_coef: &mut Vec<F::E>,
) {
    let factor = f.mul(f.neg(col_pivot), f.inv(stored_pivot));
    let (a, b) = store.range(owner);
    let (rows, coefficients) = (&store.rows[a..b], &store.coefficients[a..b]);
    scratch.clear();
    scratch_coef.clear();
    let (mut i, mut j) = (0, 0);
    while i < col.len() || j < rows.len() {
        if j == rows.len() || (i < col.len() && col[i] < rows[j]) {
            scratch.push(col[i]);
            scratch_coef.push(coef[i]);
            i += 1;
        } else if i == col.len() || rows[j] < col[i] {
            scratch.push(rows[j]);
            scratch_coef.push(f.mul(factor, coefficients[j]));
            j += 1;
        } else {
            let c = f.add(coef[i], f.mul(factor, coefficients[j]));
            if !f.is_zero(c) {
                scratch.push(col[i]);
                scratch_coef.push(c);
            }
            i += 1;
            j += 1;
        }
    }
    core::mem::swap(col, scratch);
    core::mem::swap(coef, scratch_coef);
}

/// `out = a Δ b` for sorted `a` and `b` (`std::set_symmetric_difference`).
fn symmetric_difference(a: &[u32], b: &[u32], out: &mut Vec<u32>) {
    out.clear();
    let (mut i, mut j) = (0, 0);
    while i < a.len() && j < b.len() {
        match a[i].cmp(&b[j]) {
            core::cmp::Ordering::Less => {
                out.push(a[i]);
                i += 1;
            }
            core::cmp::Ordering::Greater => {
                out.push(b[j]);
                j += 1;
            }
            core::cmp::Ordering::Equal => {
                i += 1;
                j += 1;
            }
        }
    }
    out.extend_from_slice(&a[i..]);
    out.extend_from_slice(&b[j..]);
}

/// The diagram in the documented order from the per-dimension lists.
fn assemble(finite: Vec<Vec<DiagramPair>>, essential: Vec<Vec<DiagramPair>>) -> Diagram {
    let total = finite.iter().chain(&essential).map(Vec::len).sum();
    let mut pairs = Vec::with_capacity(total);
    let mut starts = Vec::with_capacity(finite.len() + 1);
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
        homology(cx, || Z2)
    } else {
        homology(cx, || Zp::new(field as u32))
    }
}

/// [`persistence_diagram`] over the field `make` builds (where the C++
/// builds its `Field`: after dimension 0).
fn homology<C: FilteredCells + ?Sized, F: Field>(
    cx: &C,
    make: impl FnOnce() -> F,
) -> Result<Diagram, Error> {
    let n = cx.num_cells();
    if n == 0 {
        return Ok(Diagram::default());
    }
    let top = top_dimension(cx);
    let extra_checks = !cx.is_trusted();
    let mut reader = Reader::new(cx);
    let mut finite: Vec<Vec<DiagramPair>> = vec![Vec::new(); top + 1];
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
                    let (a, b) = (facets[0], facets[1]);
                    if !h0.add_edge(k, a, b, cx, &mut finite[0])? {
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
    // Row -> the reduced column holding it as pivot.
    let mut pivot_of = alloc(n as usize, NONE)?;
    let (mut col, mut scratch): (Vec<u32>, Vec<u32>) = (Vec::new(), Vec::new());
    let (mut coef, mut scratch_coef): (Vec<F::E>, Vec<F::E>) = (Vec::new(), Vec::new());
    let mut entries: Vec<(u32, bool)> = Vec::new();
    for d in (2..=top).rev() {
        let mut store = ColumnStore::new();
        for k in 0..n {
            if usize::from(cx.dimension(k)) != d {
                continue;
            }
            if pivot_of[k as usize] != NONE {
                continue; // cleared: positive, paired one dimension up
            }
            let facets = reader.read(k, d as u8)?;
            if extra_checks {
                check_facet_dimensions(cx, k, d as u8, facets)?;
            }
            if F::IS_Z2 {
                col.clear();
                col.extend_from_slice(facets);
                col.sort_unstable();
                if extra_checks {
                    if let Some(r) = first_repeat(col.iter().copied()) {
                        return Err(repeated_facet(k, d as u8, r));
                    }
                }
                while let Some(&low) = col.last() {
                    let owner = pivot_of[low as usize];
                    if owner == NONE {
                        break;
                    }
                    let (a, b) = store.range(owner);
                    symmetric_difference(&col, &store.rows[a..b], &mut scratch);
                    core::mem::swap(&mut col, &mut scratch);
                }
                coef.clear();
            } else {
                // Facet j carries (-1)^j. The C++ sorts (row, coefficient)
                // pairs, 1 before p - 1: here (row, j odd) pairs, the same
                // order, which a trusted view listing a facet twice (not
                // refused below) also needs to reduce as the C++ does.
                entries.clear();
                for (j, &facet) in facets.iter().enumerate() {
                    entries.push((facet, j % 2 == 1));
                }
                entries.sort_unstable();
                if extra_checks {
                    if let Some(r) = first_repeat(entries.iter().map(|e| e.0)) {
                        return Err(repeated_facet(k, d as u8, r));
                    }
                }
                col.clear();
                coef.clear();
                for &(row, odd) in &entries {
                    col.push(row);
                    coef.push(f.sign(odd));
                }
                while let Some(&low) = col.last() {
                    let owner = pivot_of[low as usize];
                    if owner == NONE {
                        break;
                    }
                    let (_, b) = store.range(owner);
                    let stored_pivot = store.coefficients[b - 1];
                    let col_pivot = coef[coef.len() - 1];
                    add_scaled(
                        &f,
                        &mut col,
                        &mut coef,
                        &store,
                        owner,
                        col_pivot,
                        stored_pivot,
                        &mut scratch,
                        &mut scratch_coef,
                    );
                }
            }
            let Some(&low) = col.last() else {
                positive[k as usize] = true;
                continue;
            };
            pivot_of[low as usize] = store.add(&col, &coef);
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
    let mut essential: Vec<Vec<DiagramPair>> = vec![Vec::new(); top + 1];
    for k in 0..n {
        let d = usize::from(cx.dimension(k));
        if d >= 1 && positive[k as usize] && pivot_of[k as usize] == NONE {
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

/// [`persistence_diagram_cohomology`] over the field `make` builds (where
/// the C++ builds its `Field`: after dimension 0).
fn cohomology<C: FilteredCells + ?Sized, F: Field>(
    cx: &C,
    make: impl FnOnce() -> F,
) -> Result<Diagram, Error> {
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
    // checks the C++ makes before reducing (the edges' vertices) passed.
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
                let at = &mut fill[facet as usize];
                // k increases: each list ascending, and a facet listed twice
                // by k finds k just before it.
                if extra_checks
                    && *at > cof_start[facet as usize]
                    && cof_rows[*at as usize - 1] == k
                {
                    smallest_repeat = Some(smallest_repeat.map_or(facet, |r| r.min(facet)));
                }
                if !F::IS_Z2 {
                    cof_odd[*at as usize] = j % 2 == 1;
                }
                cof_rows[*at as usize] = k;
                *at += 1;
            }
            if let (Some(r), true, None) = (smallest_repeat, d >= 2, &repeated) {
                repeated = Some((k, repeated_facet(k, d, r)));
            }
        }
    }

    let mut finite: Vec<Vec<DiagramPair>> = vec![Vec::new(); top + 1];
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
                    let (a, b) = (facets[0], facets[1]);
                    if h0.add_edge(k, a, b, cx, &mut finite[0])? {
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
    let mut essential_cells: Vec<Vec<u32>> = vec![Vec::new(); top + 1];
    // Row -> the stored column holding it as pivot.
    let mut pivot_of = alloc(n as usize, NONE)?;
    let (mut col, mut scratch): (Vec<u32>, Vec<u32>) = (Vec::new(), Vec::new());
    let (mut coef, mut scratch_coef): (Vec<F::E>, Vec<F::E>) = (Vec::new(), Vec::new());
    for d in 1..top {
        let mut store = ColumnStore::new();
        for k in (0..n).rev() {
            if usize::from(cx.dimension(k)) != d || death[k as usize] {
                continue; // cleared: killed a (d-1)-class
            }
            let (a, b) = (
                cof_start[k as usize] as usize,
                cof_start[k as usize + 1] as usize,
            );
            col.clear();
            col.extend_from_slice(&cof_rows[a..b]);
            if F::IS_Z2 {
                coef.clear();
                while let Some(&front) = col.first() {
                    let owner = pivot_of[front as usize];
                    if owner == NONE {
                        break;
                    }
                    let (s, e) = store.range(owner);
                    symmetric_difference(&col, &store.rows[s..e], &mut scratch);
                    core::mem::swap(&mut col, &mut scratch);
                }
            } else {
                coef.clear();
                coef.extend(cof_odd[a..b].iter().map(|&odd| f.sign(odd)));
                while let Some(&front) = col.first() {
                    let owner = pivot_of[front as usize];
                    if owner == NONE {
                        break;
                    }
                    let (s, _) = store.range(owner);
                    let stored_pivot = store.coefficients[s];
                    let col_pivot = coef[0];
                    add_scaled(
                        &f,
                        &mut col,
                        &mut coef,
                        &store,
                        owner,
                        col_pivot,
                        stored_pivot,
                        &mut scratch,
                        &mut scratch_coef,
                    );
                }
            }
            let Some(&tau) = col.first() else {
                essential_cells[d].push(k);
                continue;
            };
            death[tau as usize] = true;
            pivot_of[tau as usize] = store.add(&col, &coef);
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
            if usize::from(cx.dimension(k)) == top && !death[k as usize] {
                essential_cells[top].push(k);
            }
        }
    }

    // ---- assemble in the documented order -------------------------------------
    let mut essential: Vec<Vec<DiagramPair>> = vec![Vec::new(); top + 1];
    for (d, cells) in essential_cells.iter_mut().enumerate().skip(1) {
        // Death cells are distinct: the unstable sorts order as std::sort does.
        finite[d].sort_unstable_by_key(|p| p.death_cell);
        cells.sort_unstable();
        essential[d] = cells.iter().map(|&k| essential_pair(cx, d, k)).collect();
    }
    essential[0] = essential0;
    Ok(assemble(finite, essential))
}

// ---- the pick -------------------------------------------------------------------

/// Whether the top dimension has more cells than the one below it (a
/// truncated flag complex, such as a Rips 2-skeleton, does by far): the
/// pick of [`persistence_diagram_auto`].
pub fn top_outnumbers_below<C: FilteredCells + ?Sized>(cx: &C) -> bool {
    let mut count: Vec<u64> = Vec::new();
    for k in 0..cx.num_cells() {
        let d = usize::from(cx.dimension(k));
        if count.len() <= d {
            count.resize(d + 1, 0);
        }
        count[d] += 1;
    }
    count.len() >= 2 && count[count.len() - 1] > count[count.len() - 2]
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
