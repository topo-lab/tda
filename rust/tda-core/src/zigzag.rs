//! Zigzag persistence over Z/2 by conversion to one ordinary filtration.
//! Recorded outputs are in `tests/fixtures/zigzag/`; the binding is `zigzag`
//! in `rust/tda-wasm/src/api.rs`.
//!
//! The conversion is from [13](https://topolab.ai/tda/docs/references/#dey-and-hou-2022).
//!
//! # The conversion
//!
//! Input: `N` operations, each the insertion or the removal of one cell,
//! `K_0 <-> K_1 <-> ... <-> K_N`.
//!
//! 1. Non-repetitive form (paper, Section 3, step 1): a cell id that is
//!    inserted, removed and inserted again becomes two *copies*. A copy `c`
//!    has a birth `b(c)` (the operation that inserts it), a death `d(c)`
//!    (the one that removes it, or none) and a boundary naming the copies of
//!    its faces that are in the complex at `b(c)`.
//! 2. The cone (extended persistence): one ordinary filtration of `1 + 2M`
//!    cells (`M` copies) over an apex `w`: position 0 `{w}`, positions
//!    `1..=M` the copies by increasing `b(c)`, positions `M+1..=2M` the cone
//!    cells `w*c` by decreasing `d(c)`, the copies never removed first, by
//!    increasing dimension (so a cone cell follows the cone cells of its
//!    faces), then the others in the reverse order of their removals. Over
//!    Z/2: `d(w*v) = v + w` for a vertex `v`, `d(w*c) = c + sum w*t` over
//!    the faces `t` of `c` otherwise.
//! 3. The pairs of that filtration over Z/2 by the cohomology reduction of
//!    [`crate::persistence`] (coboundary columns youngest first, with
//!    clearing; dimension 0 by the elder rule), on the cone as a general
//!    cell complex whose cell `k` is valued `k`: the pairing of the index
//!    filtration, with the cells of each pair. The cone is contractible, so
//!    every cell but the apex is paired.
//! 4. Read-back. Value the apex -infinity, a copy `c` `b(c)`, a cone cell
//!    `w*c` `d(c)` (+infinity if `c` is never removed). A pair `(i, j)`,
//!    `i` the creator, is the bar from `min(v_i, v_j)` to `max(v_i, v_j)`,
//!    of the dimension of `i` if `v_i <= v_j` and one less otherwise, and is
//!    dropped when its birth is +infinity (a pair among cells never
//!    removed). The four cases are the four interval types of the paper
//!    (closed-open, closed-closed, open-open, open-closed).
//!
//! # Output
//!
//! The bars in the order of the reduction's pairs (by the creator's
//! dimension in the cone, the finite pairs by death cell), each `(dimension,
//! birth, death)`: `birth` the operation after which the class exists,
//! `death` the operation after which it no longer does, none (-1 in the flat
//! output) for a class that persists after the last operation. With values, every
//! bar of nonzero length on the operations' values: each endpoint the value
//! of its operation, copied through, +infinity for none, the two swapped
//! when the values decrease.
//!
//! # The input contract
//!
//! `Error::InvalidInput`: every face of an inserted cell is in the complex
//! at that moment and has one dimension less, listed once; a vertex has no
//! face, an edge exactly two, every other cell at least one, and the faces
//! of a cell of dimension 2 or more form a cycle (over Z/2: every cell of two
//! dimensions less is a face of an even number of them); a cell is not
//! inserted while it is in the complex, nor removed while it is not or while
//! one of its cofaces is (the message names the
//! latest inserted one in the complex, looking further while the id found is
//! negative). Values must
//! be monotone and not NaN when asked for, every number in a message spelled
//! as `std::to_string` spells a double.

use std::collections::HashMap;
use std::hash::{BuildHasherDefault, Hasher};

use crate::persistence::{persistence_diagram_cohomology, FilteredCells};
use crate::Error;

fn invalid(m: String) -> Error {
    Error::InvalidInput(m)
}

/// A double as `std::to_string` writes it (`printf("%f")`): six
/// digits after the point, correctly rounded (ties to even), every digit of
/// a large value, `inf`, `-inf`, `nan` and `-nan` for the others. Rust's
/// fixed-precision formatting is exact with ties to even, so it is
/// `{:.6}` (checked against musl in the fixtures).
fn c_fixed(x: f64) -> String {
    if x.is_nan() {
        if x.is_sign_negative() { "-nan" } else { "nan" }.to_string()
    } else if x.is_infinite() {
        if x > 0.0 { "inf" } else { "-inf" }.to_string()
    } else {
        format!("{x:.6}")
    }
}

// ---- the operations ------------------------------------------------------------

/// The operations of a zigzag, read from flat records.
#[derive(Clone, Debug, Default)]
pub struct ZigzagOps {
    /// Per operation: an insertion.
    insert: Vec<bool>,
    cell: Vec<i32>,
    /// The record's dimension for an insertion, 0 for a removal.
    dim: Vec<i32>,
    value: Vec<f64>,
    /// Per operation, the start of its boundary in `boundary` (plus a
    /// sentinel); a removal's boundary is kept and never read.
    start: Vec<usize>,
    boundary: Vec<i32>,
}

impl ZigzagOps {
    /// Reads flat records `[op_type, cell_id, dimension, filtration,
    /// boundary_size, boundary...]`: a record cut
    /// short, a field that is not a 32-bit integer (op_type, cell_id,
    /// dimension, boundary_size, a boundary id; the filtration is any
    /// double), an op_type other than 0 (insert) or 1 (remove), or a
    /// boundary_size out of range is refused, naming the record. A removal's
    /// dimension reads as 0 and its boundary is ignored.
    pub fn from_records(data: &[f64]) -> Result<ZigzagOps, Error> {
        let integer = |x: f64, record: usize, what: &str| -> Result<i32, Error> {
            // Rust's float-to-integer cast saturates (NaN becomes zero).
            // Only an exact i32 survives the round trip, including -0.0.
            let n = x as i32;
            if f64::from(n) != x {
                return Err(invalid(format!(
                    "zigzag: record {record}: {what} must be a 32-bit integer, got {}",
                    c_fixed(x)
                )));
            }
            Ok(n)
        };
        // Every record has at least five numbers. Reserve each column once
        // from this upper bound; malformed records still go through exactly
        // the checks below, in the same order.
        let capacity = data.len() / 5;
        let mut start = memory_phase::capacity_vec!(capacity + 1, (capacity) as u64 + 1u64);
        start.push(0);
        let mut ops = ZigzagOps {
            insert: memory_phase::capacity_vec!(capacity, (capacity) as u64),
            cell: memory_phase::capacity_vec!(capacity, (capacity) as u64),
            dim: memory_phase::capacity_vec!(capacity, (capacity) as u64),
            value: memory_phase::capacity_vec!(capacity, (capacity) as u64),
            start,
            boundary: Vec::new(),
        };
        let mut i = 0;
        while i < data.len() {
            let record = ops.len();
            if i + 5 > data.len() {
                return Err(invalid(format!(
                    "zigzag: record {record} is cut short ({} numbers left; a record has op_type, \
                     cell_id, dimension, filtration, boundary_size and the boundary)",
                    data.len() - i
                )));
            }
            let op_type = integer(data[i], record, "op_type")?;
            let cell = integer(data[i + 1], record, "cell_id")?;
            let dimension = integer(data[i + 2], record, "dimension")?;
            let value = data[i + 3];
            let boundary_size = integer(data[i + 4], record, "boundary_size")?;
            i += 5;
            if op_type != 0 && op_type != 1 {
                return Err(invalid(format!(
                    "zigzag: record {record}: op_type must be 0 (insert) or 1 (remove), got {op_type}"
                )));
            }
            if boundary_size < 0 || boundary_size as usize > data.len() - i {
                return Err(invalid(format!(
                    "zigzag: record {record} is cut short (boundary_size {boundary_size}, {} numbers left)",
                    data.len() - i
                )));
            }
            for _ in 0..boundary_size {
                ops.boundary
                    .push(integer(data[i], record, "a boundary id")?);
                i += 1;
            }
            ops.insert.push(op_type == 0);
            ops.cell.push(cell);
            ops.dim.push(if op_type == 0 { dimension } else { 0 });
            ops.value.push(value);
            ops.start.push(ops.boundary.len());
        }
        Ok(ops)
    }

    /// Number of operations.
    pub fn len(&self) -> usize {
        self.insert.len()
    }

    /// Whether there is no operation.
    pub fn is_empty(&self) -> bool {
        self.insert.is_empty()
    }

    /// The face ids operation `t` lists.
    fn faces(&self, t: usize) -> &[i32] {
        &self.boundary[self.start[t]..self.start[t + 1]]
    }

    /// Checks the values of a filtered zigzag: none is NaN, and
    /// they are monotone (all non-decreasing or all non-increasing; equal
    /// values, -0 and +0 among them, take no side), a bar's endpoints being
    /// the values of the operations that create and destroy it.
    pub fn check_monotone(&self) -> Result<(), Error> {
        let mut direction = 0i32;
        for i in 0..self.len() {
            let f = self.value[i];
            if f.is_nan() {
                return Err(invalid(format!(
                    "zigzag: operation {i} has a NaN filtration value"
                )));
            }
            if i == 0 {
                continue;
            }
            let before = self.value[i - 1];
            let step = if f > before {
                1
            } else if f < before {
                -1
            } else {
                0
            };
            if step != 0 && direction != 0 && step != direction {
                return Err(invalid(format!(
                    "zigzag: filtration values must be monotone (all non-decreasing or all \
                     non-increasing); operation {i} goes from {} to {} after the values went \
                     the other way",
                    c_fixed(before),
                    c_fixed(f)
                )));
            }
            if step != 0 {
                direction = step;
            }
        }
        Ok(())
    }
}

// ---- the cone ----------------------------------------------------------------------

/// No copy / not removed.
const NONE: u32 = u32::MAX;

/// A hash of a cell id, for the map of the copies in the complex: one
/// multiplication, its high half folded into the low one (the map indexes
/// buckets with the low bits). Cell ids are the caller's.
#[derive(Default)]
struct IdHasher(u64);

impl Hasher for IdHasher {
    fn write(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.0 = (self.0.rotate_left(8) ^ u64::from(b)).wrapping_mul(0x9E37_79B9_7F4A_7C15);
        }
    }

    #[inline]
    fn write_i32(&mut self, n: i32) {
        let h = u64::from(n as u32).wrapping_mul(0x9E37_79B9_7F4A_7C15);
        self.0 = h ^ (h >> 32);
    }

    #[inline]
    fn finish(&self) -> u64 {
        self.0
    }
}

type LiveMap = HashMap<i32, u32, BuildHasherDefault<IdHasher>>;

/// The copy of each cell id in the complex. Operations whose cell ids span
/// at most about four times as many values as there are operations (ids
/// numbered from some base, as the package's own complexes number them) use
/// a table indexed by the id, others the hash map.
enum Live {
    Table { base: i64, copy: Vec<u32> },
    Map(LiveMap),
}

impl Live {
    fn new(ops: &ZigzagOps) -> Live {
        let n = ops.len();
        let lo = ops.cell.iter().copied().min().unwrap_or(0);
        let hi = ops.cell.iter().copied().max().unwrap_or(0);
        let span = i64::from(hi) - i64::from(lo) + 1;
        if span <= 4 * n as i64 + 64 {
            Live::Table {
                base: i64::from(lo),
                copy: memory_phase::capacity_repeat!(NONE, span as usize, (span as usize) as u64),
            }
        } else {
            Live::Map(LiveMap::with_capacity_and_hasher(
                n.min(1 << 20),
                Default::default(),
            ))
        }
    }

    #[inline]
    fn get(&self, id: i32) -> Option<u32> {
        match self {
            Live::Table { base, copy } => usize::try_from(i64::from(id) - base)
                .ok()
                .and_then(|i| copy.get(i))
                .copied()
                .filter(|&c| c != NONE),
            Live::Map(map) => map.get(&id).copied(),
        }
    }

    /// `id` is the cell id of an operation, so in the table's range.
    #[inline]
    fn insert(&mut self, id: i32, c: u32) {
        match self {
            Live::Table { base, copy } => copy[(i64::from(id) - *base) as usize] = c,
            Live::Map(map) => {
                map.insert(id, c);
            }
        }
    }

    #[inline]
    fn remove(&mut self, id: i32) {
        match self {
            Live::Table { base, copy } => copy[(i64::from(id) - *base) as usize] = NONE,
            Live::Map(map) => {
                map.remove(&id);
            }
        }
    }
}

/// Steps 1 and 2: the copies (spells) of the cell ids and the cone order.
struct Cone {
    /// Per copy: dimension (checked non-negative), birth and death
    /// operations (`NONE`: never removed), faces `faces[start[c]..start[c +
    /// 1]]` as copy indices, sorted.
    dim: Vec<u32>,
    birth: Vec<u32>,
    death: Vec<u32>,
    start: Vec<u32>,
    faces: Vec<u32>,
    /// Copy -> its rank in the cone block, and back.
    cone_rank: Vec<u32>,
    cone_copy: Vec<u32>,
    max_dim: u32,
}

fn too_many_operations(n: usize) -> Error {
    Error::TooLarge(format!(
        "zigzag: {n} operations; at most {} are read",
        i32::MAX
    ))
}

fn check_operation_count(n: usize) -> Result<(), Error> {
    if n > i32::MAX as usize {
        return Err(too_many_operations(n));
    }
    Ok(())
}

fn boundary_end(len: usize, n: usize) -> Result<u32, Error> {
    #[cfg(test)]
    let len = crate::packed_tests::count("zigzag", len);
    u32::try_from(len).map_err(|_| too_many_operations(n))
}

fn facet_end(len: u64) -> Result<u32, Error> {
    u32::try_from(len)
        .map_err(|_| Error::TooLarge("zigzag: the cone has more than 2^32 - 1 facets".to_string()))
}

impl Cone {
    /// Step 1: check the input contract.
    fn build(ops: &ZigzagOps) -> Result<Cone, Error> {
        let n = ops.len();
        check_operation_count(n)?;
        let mut cone = Cone {
            dim: Vec::new(),
            birth: Vec::new(),
            death: Vec::new(),
            start: vec![0],
            faces: Vec::new(),
            cone_rank: Vec::new(),
            cone_copy: Vec::new(),
            max_dim: 0,
        };
        // Per copy: the number of its cofaces in the complex.
        let mut live_cofaces: Vec<u32> = Vec::new();
        // The copies removed, in the order of their removals.
        let mut removed: Vec<u32> = Vec::new();
        // The faces of the faces of the cell being inserted.
        let mut second: Vec<u32> = Vec::new();
        let mut live = Live::new(ops);
        let refuse = |t: usize, what: String| invalid(format!("zigzag: operation {t} {what}"));
        for t in 0..n {
            let id = ops.cell[t];
            if ops.insert[t] {
                let dim = ops.dim[t];
                if dim < 0 {
                    return Err(refuse(t, format!("inserts cell {id} of dimension {dim}")));
                }
                if live.get(id).is_some() {
                    return Err(refuse(
                        t,
                        format!("inserts cell {id}, which is already in the complex"),
                    ));
                }
                let listed = ops.faces(t);
                let count = listed.len();
                if dim == 0 && count != 0 {
                    return Err(refuse(t, format!("inserts the vertex {id} with faces")));
                }
                if dim == 1 && count != 2 {
                    let faces = if count == 1 { "face" } else { "faces" };
                    return Err(refuse(
                        t,
                        format!(
                            "inserts the edge {id} with {count} {faces}; an edge has two vertices"
                        ),
                    ));
                }
                if dim >= 2 && count == 0 {
                    return Err(refuse(
                        t,
                        format!("inserts cell {id} of dimension {dim} with no face"),
                    ));
                }
                let begin = cone.faces.len();
                for &face in listed {
                    let Some(f) = live.get(face) else {
                        return Err(refuse(
                            t,
                            format!("inserts cell {id} with the face {face}, which is not in the complex"),
                        ));
                    };
                    let face_dim = cone.dim[f as usize] as i64;
                    if face_dim != i64::from(dim) - 1 {
                        return Err(refuse(
                            t,
                            format!(
                                "inserts cell {id} of dimension {dim} with the face {face} of dimension {face_dim}"
                            ),
                        ));
                    }
                    cone.faces.push(f);
                }
                // Face copies come in the caller's order; the boundary is
                // read sorted.
                cone.faces[begin..].sort_unstable();
                if let Some(w) = cone.faces[begin..].windows(2).find(|w| w[0] == w[1]) {
                    let named = ops.cell[cone.birth[w[0] as usize] as usize];
                    return Err(refuse(
                        t,
                        format!("inserts cell {id}, which lists the face {named} twice"),
                    ));
                }
                if dim >= 2 {
                    // Over Z/2 the boundary of a boundary is zero: every cell
                    // of dimension dim - 2 is a face of an even number of the
                    // listed faces.
                    second.clear();
                    for &f in &cone.faces[begin..] {
                        second.extend_from_slice(cone.faces_of(f as usize));
                    }
                    second.sort_unstable();
                    let mut k = 0;
                    while k < second.len() {
                        let g = second[k];
                        let run = second[k..].iter().take_while(|&&x| x == g).count();
                        if run % 2 == 1 {
                            let named = ops.cell[cone.birth[g as usize] as usize];
                            return Err(refuse(
                                t,
                                format!(
                                    "inserts cell {id}, whose faces do not form a cycle: the cell {named} \
                                     is a face of {run} of them, an odd number"
                                ),
                            ));
                        }
                        k += run;
                    }
                }
                for &f in &cone.faces[begin..] {
                    live_cofaces[f as usize] += 1;
                }
                let copy = cone.dim.len() as u32;
                cone.dim.push(dim as u32);
                cone.birth.push(t as u32);
                cone.death.push(NONE);
                let end = boundary_end(cone.faces.len(), n)?;
                cone.start.push(end);
                live_cofaces.push(0);
                live.insert(id, copy);
                cone.max_dim = cone.max_dim.max(dim as u32);
            } else {
                let Some(c) = live.get(id) else {
                    return Err(refuse(
                        t,
                        format!("removes cell {id}, which is not in the complex"),
                    ));
                };
                if live_cofaces[c as usize] != 0 {
                    // Name one coface: from the latest copy
                    // down, among the copies in the complex, the first whose
                    // boundary holds c, looking further while the id found
                    // is negative (its "none yet" mark).
                    let mut coface = -1i32;
                    let mut k = cone.dim.len();
                    while k > 0 && coface < 0 {
                        k -= 1;
                        if cone.death[k] != NONE {
                            continue;
                        }
                        if cone.faces_of(k).contains(&c) {
                            coface = ops.cell[cone.birth[k] as usize];
                        }
                    }
                    return Err(refuse(
                        t,
                        format!(
                            "removes cell {id} while its coface {coface} is still in the complex"
                        ),
                    ));
                }
                for k in cone.start[c as usize]..cone.start[c as usize + 1] {
                    live_cofaces[cone.faces[k as usize] as usize] -= 1;
                }
                cone.death[c as usize] = t as u32;
                removed.push(c);
                live.remove(id);
            }
        }
        cone.order(&removed);
        Ok(cone)
    }

    /// The faces of copy `c`, as copy indices.
    fn faces_of(&self, c: usize) -> &[u32] {
        &self.faces[self.start[c] as usize..self.start[c + 1] as usize]
    }

    /// Number of copies.
    fn copies(&self) -> u32 {
        self.dim.len() as u32
    }

    /// Step 2: the cone block's order. The copies never removed first, by
    /// increasing dimension and then by copy (a counting sort), then the removed ones (`removed`, in
    /// the order of their removals) in decreasing order of removal.
    fn order(&mut self, removed: &[u32]) {
        let m = self.dim.len();
        self.cone_rank = memory_phase::capacity_repeat!(NONE, m, (m) as u64);
        self.cone_copy = memory_phase::capacity_repeat!(NONE, m, (m) as u64);
        let mut first = memory_phase::capacity_repeat!(
            0u32,
            self.max_dim as usize + 2,
            (self.max_dim as usize) as u64 + 2u64
        );
        for c in 0..m {
            if self.death[c] == NONE {
                first[self.dim[c] as usize + 1] += 1;
            }
        }
        for d in 0..=self.max_dim as usize {
            first[d + 1] += first[d];
        }
        let mut r = first[self.max_dim as usize + 1];
        for c in 0..m {
            if self.death[c] == NONE {
                let slot = &mut first[self.dim[c] as usize];
                self.cone_rank[c] = *slot;
                self.cone_copy[*slot as usize] = c as u32;
                *slot += 1;
            }
        }
        for &c in removed.iter().rev() {
            self.cone_rank[c as usize] = r;
            self.cone_copy[r as usize] = c;
            r += 1;
        }
    }

    /// Dimension of the cell at position `p` of the cone filtration.
    fn dimension_of(&self, p: u32) -> u32 {
        let m = self.copies();
        if p == 0 {
            0
        } else if p <= m {
            self.dim[(p - 1) as usize]
        } else {
            self.dim[self.cone_copy[(p - 1 - m) as usize] as usize] + 1
        }
    }

    /// Value of the cell at position `p`: the apex -infinity, a copy its
    /// birth, a cone cell its copy's death (+infinity: never removed).
    fn value_of(&self, p: u32) -> i64 {
        let m = self.copies();
        if p == 0 {
            i64::MIN
        } else if p <= m {
            i64::from(self.birth[(p - 1) as usize])
        } else {
            match self.death[self.cone_copy[(p - 1 - m) as usize] as usize] {
                NONE => i64::MAX,
                d => i64::from(d),
            }
        }
    }

    /// The cone filtration as flat arrays: every cell's dimension and its
    /// facets, sorted, as positions.
    fn view(&self) -> Result<ConeView, Error> {
        let m = self.copies() as usize;
        // One copy of each face in either block, one base per
        // cone cell, and the apex once more for each coned vertex.
        // Both input counts fit u32. Check in u64 before allocating.
        let vertices = self.dim.iter().filter(|&&d| d == 0).count();
        let entries = facet_end(2 * self.faces.len() as u64 + m as u64 + vertices as u64)?;
        let size = 1 + 2 * m;
        let mut dims = memory_phase::capacity_vec!(size, (size) as u64);
        let mut offsets = memory_phase::capacity_vec!(size + 1, (size) as u64 + 1u64);
        let mut facets: Vec<u32> =
            memory_phase::capacity_vec!(entries as usize, u64::from(entries));
        // The apex.
        dims.push(0);
        offsets.push(0);
        // The copies: their faces, already sorted.
        for c in 0..m {
            offsets.push(facets.len() as u32);
            dims.push(self.dim[c]);
            facets.extend(self.faces_of(c).iter().map(|&f| 1 + f));
        }
        // The cone cells: d(w*v) = w + v; d(w*c) = c + sum of the w*t.
        for r in 0..m {
            offsets.push(facets.len() as u32);
            let c = self.cone_copy[r] as usize;
            dims.push(self.dim[c] + 1);
            if self.dim[c] == 0 {
                facets.push(0);
                facets.push(1 + c as u32);
            } else {
                facets.push(1 + c as u32);
                let from = facets.len();
                facets.extend(
                    self.faces_of(c)
                        .iter()
                        .map(|&t| 1 + m as u32 + self.cone_rank[t as usize]),
                );
                facets[from..].sort_unstable();
            }
        }
        debug_assert_eq!(facets.len(), entries as usize);
        offsets.push(entries);
        Ok(ConeView {
            dims,
            offsets,
            facets,
        })
    }
}

/// The cone filtration as the reducer reads a general cell complex: cell `k`
/// valued `k` (so the reduction pairs the index filtration), its facets as
/// built by [`Cone::view`]. Trusted: every facet of a cell has one
/// dimension less and none is listed twice, which the operations' checks
/// guarantee.
struct ConeView {
    dims: Vec<u32>,
    offsets: Vec<u32>,
    facets: Vec<u32>,
}

impl FilteredCells for ConeView {
    fn num_cells(&self) -> u32 {
        self.dims.len() as u32
    }

    #[inline]
    fn dimension(&self, k: u32) -> u32 {
        self.dims[k as usize]
    }

    #[inline]
    fn value(&self, k: u32) -> f64 {
        f64::from(k)
    }

    #[inline]
    fn facets<'a>(&'a self, k: u32, _buf: &'a mut Vec<u32>) -> &'a [u32] {
        let k = k as usize;
        &self.facets[self.offsets[k] as usize..self.offsets[k + 1] as usize]
    }

    fn is_cell_complex(&self) -> bool {
        true
    }

    fn is_trusted(&self) -> bool {
        true
    }
}

// ---- the bars --------------------------------------------------------------------------

/// One bar of a zigzag, on operation indices: the class exists after
/// operation `birth` and no longer after operation `death` (`None`: persisting
/// after the last operation).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ZigzagBar {
    /// Homology dimension.
    pub dimension: u32,
    /// The operation after which the class exists.
    pub birth: u32,
    /// The operation after which it no longer does.
    pub death: Option<u32>,
}

/// The zigzag's bars over Z/2, in the order of the reduction's pairs (see
/// the module documentation), or a refusal of an operation that
/// does not make a zigzag of cell complexes.
pub fn zigzag_bars(ops: &ZigzagOps) -> Result<Vec<ZigzagBar>, Error> {
    if ops.is_empty() {
        return Ok(Vec::new());
    }
    Cone::build(ops).and_then(reduce_cone)
}

fn reduce_cone(cone: Cone) -> Result<Vec<ZigzagBar>, Error> {
    let mut bars = Vec::new();
    // A valid first operation inserts a cell. Removals retain its copy.
    let view = cone.view()?;
    // Position 0 is the apex: its class never dies and is the only one the
    // reduction leaves unpaired.
    let diagram = persistence_diagram_cohomology(&view, 2)?;
    for pair in diagram.pairs() {
        let Some(j) = pair.death_cell else {
            continue;
        };
        let i = pair.birth_cell;
        let (vi, vj) = (cone.value_of(i), cone.value_of(j));
        // A creator of dimension 0 is a copy of a vertex, never later than
        // its destroyer, so the dimension drops only from 1 on.
        let (birth, death, dimension) = if vi <= vj {
            (vi, vj, cone.dimension_of(i))
        } else {
            (vj, vi, cone.dimension_of(i).saturating_sub(1))
        };
        if birth == i64::MAX {
            continue; // a pair among cells never removed
        }
        bars.push(ZigzagBar {
            dimension,
            birth: birth as u32,
            death: if death == i64::MAX {
                None
            } else {
                Some(death as u32)
            },
        });
    }
    Ok(bars)
}

/// What the module's `zigzagPersistenceFlat` returns: the bars as
/// `[dimension, birth, death (-1: persisting at the end)]` per bar, and, when
/// values were asked for, `[dimension, birth, death]` on the values per bar
/// of nonzero length.
#[derive(Clone, Debug, PartialEq)]
pub struct ZigzagOutput {
    /// The bars on operation indices.
    pub indices: Vec<f64>,
    /// The bars on the operations' values, when asked for.
    pub values: Option<Vec<f64>>,
}

/// Zigzag persistence of flat records (see [`ZigzagOps::from_records`]) as
/// the module's `zigzagPersistenceFlat` computes it: the records read, the
/// values checked when asked for ([`ZigzagOps::check_monotone`]), the bars
/// ([`zigzag_bars`]), and with values each bar's endpoints the values of its
/// operations, copied through (+infinity for a bar that persists at the end),
/// swapped so that birth <= death, a bar of length zero left out (the
/// difference `death - birth > 0` decides).
pub fn zigzag_persistence(records: &[f64], with_values: bool) -> Result<ZigzagOutput, Error> {
    let ops = ZigzagOps::from_records(records)?;
    if with_values {
        ops.check_monotone()?;
    }
    let bars = zigzag_bars(&ops)?;
    let mut indices = memory_phase::capacity_vec!(3 * bars.len(), 3u64 * (bars.len()) as u64);
    for b in &bars {
        indices.push(f64::from(b.dimension));
        indices.push(f64::from(b.birth));
        indices.push(b.death.map_or(-1.0, f64::from));
    }
    let values = with_values.then(|| {
        let mut out = memory_phase::capacity_vec!(3 * bars.len(), 3u64 * (bars.len()) as u64);
        for b in &bars {
            let mut birth = ops.value[b.birth as usize];
            let mut death = b.death.map_or(f64::INFINITY, |d| ops.value[d as usize]);
            if birth > death {
                core::mem::swap(&mut birth, &mut death);
            }
            // NaN (+inf - +inf) is not > 0: left out.
            if death - birth > 0.0 {
                out.extend_from_slice(&[f64::from(b.dimension), birth, death]);
            }
        }
        out
    });
    Ok(ZigzagOutput { indices, values })
}

#[cfg(test)]
mod cone_contracts {
    use super::*;
    #[test]
    #[cfg(target_pointer_width = "64")]
    fn edge_offset_contracts() {
        use crate::packed_tests::with_prefix;
        let ops = ZigzagOps::from_records(&[
            0., 0., 0., 0., 0., 0., 1., 0., 0., 0., 0., 2., 1., 1., 2., 0., 1.,
        ])
        .unwrap();
        let end = u32::MAX as usize;
        let build = || Cone::build(&ops);
        assert_eq!(
            with_prefix("zigzag", end - 2, build).unwrap().start.last(),
            Some(&u32::MAX)
        );
        assert_eq!(
            with_prefix("zigzag", end - 1, build).err(),
            Some(too_many_operations(3))
        );
        assert_eq!(build().unwrap().start, [0, 0, 0, 2]);
    }
    #[test]
    fn limits_apex_and_signed_nan() {
        check_operation_count(i32::MAX as usize).unwrap();
        assert!(
            matches!(check_operation_count(i32::MAX as usize+1),Err(Error::TooLarge(m)) if m.contains("2147483648 operations"))
        );
        assert_eq!(facet_end(u64::from(u32::MAX)).unwrap(), u32::MAX);
        assert_eq!(boundary_end(u32::MAX as usize, 1).unwrap(), u32::MAX);
        for max in [u32::MAX as usize, usize::MAX] {
            let Some(overflow) = max.checked_add(1) else {
                assert_eq!(max, usize::MAX);
                continue;
            };
            assert!(
                matches!(facet_end(overflow as u64),Err(Error::TooLarge(m)) if m.contains("facets"))
            );
            assert!(
                matches!(boundary_end(overflow,100000),Err(Error::TooLarge(m)) if m.contains("100000 operations"))
            );
        }
        let ops = ZigzagOps::from_records(&[0., 42., 0., 1., 0., 1., 42., 0., 2., 0.]).unwrap();
        let cone = Cone::build(&ops).unwrap();
        assert_eq!(cone.copies(), 1);
        assert_eq!(cone.dimension_of(0), 0);
        assert_eq!(cone.view().unwrap().facets, [0, 1]);
        assert_eq!(
            [cone.value_of(0), cone.value_of(1), cone.value_of(2)],
            [i64::MIN, 0, 1]
        );
        for (nan, label) in [(f64::NAN, "nan"), (-f64::NAN, "-nan")] {
            assert!(
                matches!(ZigzagOps::from_records(&[0.,nan,0.,0.,0.]),Err(Error::InvalidInput(m)) if m.ends_with(&format!("got {label}")))
            );
        }
    }
    #[test]
    #[cfg(target_pointer_width = "64")]
    fn zigzag_contracts_refuse_oversized_arrays_before_materializing_the_cone() {
        let n = i32::MAX as usize + 1;
        let ops = ZigzagOps {
            insert: vec![false; n],
            ..Default::default()
        };
        assert_eq!(zigzag_bars(&ops).unwrap_err(), too_many_operations(n));
        let ops = ZigzagOps::from_records(&[0., 42., 0., 1., 0.]).unwrap();
        let mut c = Cone::build(&ops).unwrap();
        // Only the boundary length is needed to reject the expansion.
        c.faces = vec![0; n];
        assert_eq!(
            reduce_cone(c).unwrap_err(),
            Error::TooLarge("zigzag: the cone has more than 2^32 - 1 facets".into())
        );
    }
    #[test]
    fn hasher_accepts_byte_streams_in_chunks() {
        let mut whole = IdHasher::default();
        whole.write(&[1, 2, 3]);
        let mut parts = IdHasher::default();
        parts.write(&[1]);
        assert_eq!(parts.finish(), 0x9e37_79b9_7f4a_7c15);
        parts.write(&[2, 3]);
        assert_eq!(parts.finish(), whole.finish());
    }
}
