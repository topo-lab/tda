//! Persistence vineyards over Z/p (`p` prime, `2 <= p <= 2^31 - 1`): the
//! pairing of a filtered complex kept under transpositions of adjacent cells
//! in linear time each, and the vines of a straight-line homotopy between
//! filtrations of one complex.
//!
//! After [9](https://topolab.ai/tda/docs/references/#cohen-steiner-edelsbrunner-and-morozov-2006) (Section 3 for the update,
//! Section 4 for the homotopy).
//!
//! # The decomposition
//!
//! `D` is the boundary matrix of the complex in a filtration order (every
//! facet before its cell), over `Z/p`. The column algorithm reduces it to
//! `R = D V` with `V` upper triangular and invertible and `R` reduced (no
//! two nonzero columns end at the same row); with `U` the inverse of `V`
//! that is `D = R U`, the paper's RU-decomposition. The cell of a zero
//! column of `R` creates a class, the cell of a nonzero column destroys the
//! class created by the cell of the column's lowest entry, and that pairing
//! depends on the order and the field only (the paper's Pairing Uniqueness
//! Lemma).
//!
//! [`Decomposition`] holds `R` by columns and `U` by rows, as the paper
//! does. A column operation on `R`, "add `alpha` times column `k` to column
//! `l`", is in `U` the row operation "subtract `alpha` times row `l` from
//! row `k`". The row of `U` of a cell that creates a class multiplies a zero
//! column of `R`, so `R U` does not depend on it: it is kept equal to the
//! unit row and is not stored (this is the paper's "we may set
//! `U[i, i + 1] = 0`" of its cases 1 and 4, taken once and for all). Over
//! odd primes, `U` is kept invertible upper triangular (nonzero diagonal
//! entries, not necessarily 1), which keeps cases 2.1.2 and 3.1 to the same
//! fused column/row update and swap as over Z/2.
//!
//! # A transposition
//!
//! Exchanging the cells at positions `i` and `i + 1` (never a facet and its
//! cell) exchanges rows and columns `i` and `i + 1` of `D`. Cells of
//! different dimensions share no row or column of `R` or `U`, so nothing
//! else changes. For cells `a` (at `i`) and `b` (at `i + 1`) of one
//! dimension, the paper's cases, as [`Decomposition::transpose`] handles
//! them (column `c`, row `c`: those of cell `c`):
//!
//! * Case 1, `a` and `b` both create: if a column `l` ends at `b` and has
//!   `a`, it ends at `a` after the exchange. With a column `k` ending at
//!   `a` too, the later of `k` and `l` cancels its entry at `a` using the
//!   other: 1.1.1 (`k` before `l`) the pairing is unchanged, 1.1.2 (`l`
//!   before `k`) `a` and `b` exchange their destroyers. With no column `k`
//!   (`a` essential, a case the paper's list leaves to "there are no columns
//!   k and l" although the pairing changes), `l` now destroys `a`'s class
//!   and `b` is essential. Otherwise (case 1.2) the exchange alone.
//! * Case 2, both destroy. If `U[a, b] != 0`, a multiple of row `b` is
//!   subtracted from row `a` (and the corresponding multiple of column `a`
//!   added to column `b` in `R`) so that `U` stays upper triangular after
//!   the exchange: 2.1.1 (column `a` ends above column `b`) `R` is reduced;
//!   2.1.2 (it ends below) the two columns end at the same row after the
//!   exchange and the first cancels the second: `a` and `b` exchange the
//!   classes they destroy. If `U[a, b] = 0` (2.2) the exchange alone.
//! * Case 3, `a` destroys and `b` creates. If `U[a, b] != 0` (3.1) column
//!   `a` of `R` and row `a` of `U` become `b`'s (after the rescaling that
//!   keeps `U[b, b] = U_old[a, b] != 0`); `b` destroys what `a` destroyed
//!   and `a` creates what `b` created. If `U[a, b] = 0` (3.2) the exchange
//!   alone.
//! * Case 4, `a` creates and `b` destroys: the exchange alone.
//!
//! Each case is at most one column addition in `R` and one row addition in
//! `U` after the paper's two are merged where one undoes part of the other
//! (2.1.2, 3.1): linear time. A column or a row is a list of cells sorted
//! by the cells' fixed names, not by position (the paper's Figure 5 keeps
//! its lists sorted by the original row indices for the same reason), so
//! the exchange itself moves nothing, and the lowest entry of every column
//! is kept up to date from the case analysis, without scanning a column.
//!
//! Most transpositions need no repair. To see that without reading a
//! column or a row, each position keeps a 64-bit signature next to its
//! cell: of row `a` of `U` for a cell that destroys, of the column of `R`
//! that ends at it for a cell that creates. The two conditions under which
//! something must be repaired (`U[a, b] != 0`; or both create and the
//! column ending at `b` has `a`) fail whenever the other cell's bit is not
//! in the signature, and only otherwise is the list itself searched.
//!
//! # The homotopy
//!
//! [`vineyard`] takes a complex in a filtration order, its values there
//! (frame 0, non-decreasing along the order) and further frames of values
//! on the same cells, every frame monotone (no facet valued above its
//! cell). Between frames `m` and `m + 1` the value of a cell at time
//! `m + s` is `(1 - s) f_m + s f_(m+1)` (the paper's straight-line
//! homotopy, monotone throughout). The order follows the values: two cells
//! are transposed when the value of the later falls strictly below the
//! value of the earlier, and cells of equal value keep their order, so a
//! facet is never transposed with its cell. The transpositions of one
//! frame are exactly the inversions between the order at its start and the
//! stable sort of that order by the next frame's values, each made once,
//! in the order of the times at which the two lines cross (a kinetic sort:
//! a priority queue of the crossings of adjacent cells). Crossing times
//! are computed in double precision; crossings at times equal to within
//! rounding may be taken in either order, and which pairs are transposed
//! does not depend on rounding.
//!
//! A vine is one class followed through time. Between transpositions that
//! switch the pairing it is carried by one pair of cells (or one cell, if
//! essential) and its birth and death are linear in time; at a switch
//! ([`Transposition::Switched`]) the two transposed cells, whose values are
//! equal there, exchange their roles, and each of the two vines continues
//! with the other cell. [`Vineyard`] lists every vine as its breakpoints: time
//! 0, each switch, each frame, with the birth, the death and the cells
//! that carry the vine from that breakpoint on. The dimension of a vine is
//! constant.
//!
//! # Representative cycles
//!
//! When [`RepresentativesRequest`] is passed, a snapshot of the decomposition
//! is captured at each requested time `t` in `[0, number of frames - 1]`:
//! every transposition with crossing time `<= t` is applied before the
//! snapshot at `t` is taken. In particular, at `t = 0` on a multi-frame
//! input, tied cells whose order reverses in frame 1 transpose at `t = 0`
//! before the `t = 0` snapshot is taken, whereas a 1-frame input performs no
//! transpositions.
//!
//! # Entry points
//!
//! [`simplicial_vineyard`] takes a caller's simplicial complex and its
//! frames of values. [`cubical_vineyard`] takes frames of an image or a
//! volume of one shape (the T-construction cubical complex, valued by each
//! frame). [`rips_vineyard`] takes frames of a moving point cloud (one flag
//! complex for all of them, valued by the longest edge at each frame).

mod cubical;
mod decomposition;
mod rips;

use std::cmp::{Ordering, Reverse};
use std::collections::BinaryHeap;

pub use cubical::cubical_vineyard;
pub use decomposition::{Decomposition, Role, Transposition};
pub use rips::{rips_vineyard, RipsVineyard};

use crate::complex::{Complex, Monotonicity};
use crate::field::{Zp, Z2};
use crate::grow;
use crate::persistence::{validate_coefficient_field, FilteredCells, FlatComplex};
use crate::Error;
use decomposition::{check_rep_cells, Core, Decomp, NONE};

#[cfg(test)]
thread_local! {
    // Stand in for a prefix of packed cells and breakpoints already emitted,
    // so overflow tests need only allocate the final small chunk.
    static PACKED_PREFIX: std::cell::Cell<(usize,usize)> = const { std::cell::Cell::new((0,0)) };
}

fn invalid(m: String) -> Error {
    Error::InvalidInput(m)
}

/// Which representative cycles to extract during a vineyard computation.
#[derive(Clone, Copy, Debug)]
pub struct RepresentativesRequest<'a> {
    /// Times at which to extract representative cycles, each finite and in
    /// `[0, number of frames - 1]`. Output follows this order.
    ///
    /// Every transposition with crossing time `<= t` is applied before the
    /// snapshot at `t` is taken (at `t = 0`, tied cells in a multi-frame input
    /// whose order reverses in frame 1 transpose before the `t = 0` snapshot,
    /// whereas a 1-frame input performs no transpositions).
    pub times: &'a [f64],
    /// Homology dimensions to include; `None` includes all dimensions,
    /// `Some(&[])` returns none.
    pub dims: Option<&'a [u32]>,
}

/// Representative cycles of a vineyard at requested times.
///
/// Representative `r` stands for vine `vines[r]` (an index into the enclosing
/// [`Vineyard`]) at time `times[r]`, with homology dimension `dims[r]`,
/// birth `births[r]` and death `deaths[r]` at that time. Its cycle is the
/// linear combination of `cells[offsets[r]..offsets[r + 1]]` with coefficients
/// `coefficients[offsets[r]..offsets[r + 1]]` in `(-p/2, p/2]` (all 1 over
/// Z/2).
///
/// Every transposition with crossing time `<= t` is applied before the
/// snapshot at `t` is taken (in particular, at `t = 0` a multi-frame input
/// applies any `t = 0` tie-breaking transpositions before taking the snapshot,
/// whereas a 1-frame input has none).
///
/// Ordered by requested time, then by vine index.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct VineyardRepresentatives {
    /// Requested time of each representative.
    pub times: Vec<f64>,
    /// Vine index in the enclosing [`Vineyard`].
    pub vines: Vec<u32>,
    /// Homology dimension of each representative.
    pub dims: Vec<u32>,
    /// Birth of the vine at `times[r]`.
    pub births: Vec<f64>,
    /// Death of the vine at `times[r]`, `f64::INFINITY` for an essential class.
    pub deaths: Vec<f64>,
    /// CSR offsets into `cells` and `coefficients` (length `count + 1`).
    pub offsets: Vec<u32>,
    /// Cells of each cycle: indices into the input complex for
    /// [`simplicial_vineyard`], bitmap positions for [`cubical_vineyard`],
    /// indices into the returned complex for [`rips_vineyard`].
    pub cells: Vec<u32>,
    /// Coefficient of each cell in `(-p/2, p/2]`; all 1 over Z/2.
    pub coefficients: Vec<i32>,
}

impl VineyardRepresentatives {
    /// Number of representatives.
    pub fn len(&self) -> usize {
        self.vines.len()
    }

    /// Whether there is no representative.
    pub fn is_empty(&self) -> bool {
        self.vines.is_empty()
    }

    /// Remaps every cell index through `map` and sorts each representative's
    /// `(cell, coefficient)` pairs by cell index.
    pub(super) fn remap_cells(&mut self, map: &[u32]) {
        for r in 0..self.vines.len() {
            let (s, e) = (self.offsets[r] as usize, self.offsets[r + 1] as usize);
            for c in &mut self.cells[s..e] {
                *c = map[*c as usize];
            }
            if e - s > 1 {
                let mut pairs: Vec<(u32, i32)> = memory_phase::capacity_collect!(self.cells[s..e]
                    .iter()
                    .copied()
                    .zip(self.coefficients[s..e].iter().copied()));
                pairs.sort_unstable_by_key(|&(c, _)| c);
                for (k, (c, v)) in pairs.into_iter().enumerate() {
                    self.cells[s + k] = c;
                    self.coefficients[s + k] = v;
                }
            }
        }
    }
}

/// The vines of a homotopy ([`vineyard`]). Vine `v` has the breakpoints
/// `offsets[v]..offsets[v + 1]` of the breakpoint arrays, in time order: its
/// state at time 0, at every switch of its pairing, and at every frame.
/// Between two breakpoints its birth and death are linear in time.
///
/// The vines come by dimension, and within a dimension in the order of the
/// diagram at time 0 ([`crate::persistence::Diagram`]): the classes with a
/// death by the position of their death cell, then the essential classes
/// by the position of their birth cell.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Vineyard {
    /// Homology dimension of each vine.
    pub dims: Vec<u32>,
    /// Vine `v` owns the breakpoints `offsets[v]..offsets[v + 1]`.
    pub offsets: Vec<u32>,
    /// Time of each breakpoint: frame `m` is at time `m`.
    pub times: Vec<f64>,
    /// Birth at each breakpoint.
    pub births: Vec<f64>,
    /// Death at each breakpoint, `f64::INFINITY` for an essential class.
    pub deaths: Vec<f64>,
    /// The cell that creates the class from each breakpoint to the next.
    pub birth_cells: Vec<u32>,
    /// The cell that destroys it, `u32::MAX` for an essential class.
    pub death_cells: Vec<u32>,
    /// Number of transpositions made.
    pub transpositions: u64,
    /// Number of transpositions that switched the pairing.
    pub switches: u64,
    /// Representative cycles at requested times; `None` when not requested.
    pub representatives: Option<VineyardRepresentatives>,
}

impl Vineyard {
    /// Number of vines.
    pub fn len(&self) -> usize {
        self.dims.len()
    }

    /// Whether there is no vine.
    pub fn is_empty(&self) -> bool {
        self.dims.is_empty()
    }
}

/// The crossings of adjacent cells still to come in one frame, earliest
/// first: a calendar queue. A crossing of `a` (before `b`) at time `t` in
/// `[0, 1]` is the key `(bits of t, a, b)`, and the keys come out in
/// increasing order. The frame is cut into equal spans of time; a crossing
/// waits in the list of its span, and only the crossings of the span being
/// played are in a heap. A crossing computed earlier than the span being
/// played (two times equal to within rounding) joins that heap and comes
/// out next.
/// Spans of a frame per cell of the complex (see [`Crossings`]).
const SPANS_PER_CELL: usize = 2;

struct Crossings {
    spans: Vec<Vec<Reverse<u128>>>,
    /// The span being played; its crossings and any earlier one are in `due`.
    playing: usize,
    due: BinaryHeap<Reverse<u128>>,
}

impl Crossings {
    fn new(cells: usize) -> Crossings {
        let spans = (SPANS_PER_CELL * cells).clamp(1, 1 << 20);
        Crossings {
            spans: vec![Vec::new(); spans],
            playing: 0,
            due: BinaryHeap::new(),
        }
    }

    /// Back to time 0 (every list is empty once a frame has been played).
    fn rewind(&mut self) {
        debug_assert!(self.due.is_empty() && self.spans.iter().all(Vec::is_empty));
        self.playing = 0;
    }

    #[inline]
    fn push(&mut self, t: f64, a: u32, b: u32) {
        // `t + 0.0` is +0 for -0, so the bits of `t` are ordered as `t`.
        let key = (u128::from((t + 0.0).to_bits()) << 64) | (u128::from(a) << 32) | u128::from(b);
        let last = self.spans.len() - 1;
        let span = ((t * self.spans.len() as f64) as usize).min(last);
        if span <= self.playing {
            grow::heap_push(&mut self.due, Reverse(key));
        } else {
            grow::push(&mut self.spans[span], Reverse(key));
        }
    }

    /// The earliest crossing left: its time and its two cells.
    #[inline]
    fn pop(&mut self) -> Option<(f64, u32, u32)> {
        loop {
            if let Some(Reverse(key)) = self.due.pop() {
                return Some((
                    f64::from_bits((key >> 64) as u64),
                    (key >> 32) as u32,
                    key as u32,
                ));
            }
            let next = self.spans[self.playing + 1..]
                .iter()
                .position(|s| !s.is_empty())?;
            self.playing += 1 + next;
            grow::heap_extend(&mut self.due, self.spans[self.playing].drain(..));
        }
    }
}

/// When the line from `a0` to `a1` and the line from `b0` to `b1`
/// (`a0 <= b0`, `a1 > b1`) cross, in `[0, 1]`.
#[inline]
fn crossing_time(a0: f64, a1: f64, b0: f64, b1: f64) -> f64 {
    let (lead, fall) = (b0 - a0, a1 - b1);
    let sum = lead + fall;
    let t = if sum.is_finite() && sum > 0.0 {
        lead / sum
    } else {
        // The differences or their sum overflowed: scale first.
        let (lead, fall) = (b0 * 0.25 - a0 * 0.25, a1 * 0.25 - b1 * 0.25);
        let sum = lead + fall;
        // Each scaled gap is at most MAX/2. At least one was large
        // enough for the original addition or subtraction to overflow.
        debug_assert!(sum.is_finite() && sum > 0.0);
        lead / sum
    };
    t.clamp(0.0, 1.0)
}

#[inline]
fn lerp(a: f64, b: f64, s: f64) -> f64 {
    let v = (1.0 - s) * a + s * b;
    if v.is_finite() {
        return v;
    }
    // A constant segment stays constant even when an overshoot makes
    // one of the two products overflow. Rescaling can lose one ulp.
    if a == b {
        return a;
    }
    // When |a| or |b| exceeds f64::MAX / 2, `(1 - s) * a + s * b` can round
    // to ±Infinity; scale by 0.5, interpolate, then scale back, clamping to
    // finite bounds so a finite class never turns essential.
    let half = (1.0 - s) * (a * 0.5) + s * (b * 0.5);
    (half * 2.0).clamp(-f64::MAX, f64::MAX)
}

#[derive(Clone, Copy)]
struct Breakpoint {
    vine: u32,
    birth_cell: u32,
    death_cell: u32,
    time: f64,
    birth: f64,
    death: f64,
}

fn group_breakpoints(count: usize, breakpoints: &[Breakpoint]) -> (Vec<usize>, Vec<Breakpoint>) {
    // Raw breakpoints can outnumber those kept after the persistence filter.
    // Use full-width ends until filtering. Fill backwards for stability,
    // leaving the starts in the same buffer and the final sentinel intact.
    let mut start = memory_phase::capacity_repeat!(0usize, count + 1, (count) as u64 + 1u64);
    for k in breakpoints {
        start[k.vine as usize] += 1;
    }
    for v in 1..count {
        start[v] += start[v - 1];
    }
    start[count] = breakpoints.len();
    let mut sorted: Vec<Breakpoint> = breakpoints.to_vec();
    for k in breakpoints.iter().rev() {
        let at = &mut start[k.vine as usize];
        *at -= 1;
        sorted[*at] = *k;
    }
    (start, sorted)
}

/// The birth and death cells of the class `cell` is in.
#[inline]
fn class_of<D: Decomp>(dec: &D, cell: u32) -> (u32, u32) {
    match dec.role(cell) {
        Role::Creator { death } => (cell, death.unwrap_or(NONE)),
        Role::Destroyer { birth } => (birth, cell),
    }
}

/// Validates frame values and builds the starting value vector.
fn check_frames<C: FilteredCells + ?Sized>(cx: &C, frames: &[&[f64]]) -> Result<Vec<f64>, Error> {
    let n = cx.num_cells() as usize;
    let cur: Vec<f64> = memory_phase::capacity_collect!((0..n as u32).map(|k| cx.value(k)));
    if let Some(k) = cur.iter().position(|v| !v.is_finite()) {
        return Err(invalid(format!(
            "the value of cell {k} is {}; every value must be finite",
            cur[k]
        )));
    }
    if let Some(k) = cur.windows(2).position(|w| w[1] < w[0]) {
        return Err(invalid(format!(
            "the values decrease along the order: cell {} has the value {}, below the value {} of cell {k}",
            k + 1,
            cur[k + 1],
            cur[k]
        )));
    }
    for (m, f) in frames.iter().enumerate() {
        if f.len() != n {
            return Err(invalid(format!(
                "frame {} has {} values for {n} cells",
                m + 1,
                f.len()
            )));
        }
        if let Some(k) = f.iter().position(|v| !v.is_finite()) {
            return Err(invalid(format!(
                "frame {}: the value of cell {k} is {}; every value must be finite",
                m + 1,
                f[k]
            )));
        }
    }
    Ok(cur)
}

/// Validates `representatives.times` against `[0, max_time]`.
pub(super) fn check_rep_request(
    req: Option<RepresentativesRequest<'_>>,
    max_time: f64,
) -> Result<(), Error> {
    if let Some(r) = req {
        for (i, &t) in r.times.iter().enumerate() {
            if !t.is_finite() || !(0.0..=max_time).contains(&t) {
                return Err(invalid(format!(
                    "representatives.times[{i}] must be between 0 and {max_time}, got {t}"
                )));
            }
        }
    }
    Ok(())
}

/// One raw representative snapshot at a distinct requested time, before
/// `min_persistence` filtering remaps internal vine ids to output indices.
struct TimeSnapshot {
    raw_vines: Vec<u32>,
    dims: Vec<u32>,
    births: Vec<f64>,
    deaths: Vec<f64>,
    offsets: Vec<u32>,
    cells: Vec<u32>,
    coefs: Vec<i32>,
}

/// Captures representative cycles for every class persisting (`death > birth`,
/// or essential) in the requested dimensions at the current decomposition state.
#[cold]
#[inline(never)]
fn snapshot_at<D: Decomp>(
    dec: &D,
    vine: &[u32],
    dim_filter: Option<&[u32]>,
    value_of: &dyn Fn(u32) -> f64,
) -> Result<TimeSnapshot, Error> {
    let n = dec.num_cells();
    let mut entries: Vec<(u32, u32, u32, u32, f64, f64)> = Vec::new();
    for c in 0..n {
        if let Role::Creator { death } = dec.role(c) {
            let dim = dec.dimension(c);
            if let Some(ds) = dim_filter {
                if ds.binary_search(&dim).is_err() {
                    continue;
                }
            }
            let birth = value_of(c);
            let (death_cell, death_val) = match death {
                Some(d) => (d, value_of(d)),
                None => (NONE, f64::INFINITY),
            };
            if death_val > birth {
                grow::push(
                    &mut entries,
                    (vine[c as usize], dim, c, death_cell, birth, death_val),
                );
            }
        }
    }
    entries.sort_unstable_by_key(|&(v, _, _, _, _, _)| v);
    let requests: Vec<(u32, u32)> =
        memory_phase::capacity_collect!(entries.iter().map(|&(_, _, b, d, _, _)| (b, d)));
    let (offsets, cells, coefs) = dec.extract_cycles(&requests)?;
    Ok(TimeSnapshot {
        raw_vines: memory_phase::capacity_collect!(entries.iter().map(|&(v, _, _, _, _, _)| v)),
        dims: memory_phase::capacity_collect!(entries.iter().map(|&(_, dim, _, _, _, _)| dim)),
        births: memory_phase::capacity_collect!(entries.iter().map(|&(_, _, _, _, b, _)| b)),
        deaths: memory_phase::capacity_collect!(entries.iter().map(|&(_, _, _, _, _, d)| d)),
        offsets,
        cells,
        coefs,
    })
}

/// Captures snapshots for all queued query times strictly before `limit` in
/// frame `m`. Marked cold so the hot transposition loop stays compact.
#[cold]
#[inline(never)]
#[allow(clippy::too_many_arguments)]
fn drain_snapshots_before<D: Decomp>(
    dec: &D,
    vine: &[u32],
    dim_filter: Option<&[u32]>,
    lines: &[[f64; 2]],
    m: usize,
    limit: f64,
    unique_times: &[f64],
    next_q: &mut usize,
    snapshots: &mut [Option<TimeSnapshot>],
) -> Result<(), Error> {
    while *next_q < unique_times.len() && unique_times[*next_q] < limit {
        let s = unique_times[*next_q] - m as f64;
        let value_of = |c: u32| {
            if s == 0.0 {
                lines[c as usize][0]
            } else {
                lerp(lines[c as usize][0], lines[c as usize][1], s)
            }
        };
        snapshots[*next_q] = Some(snapshot_at(dec, vine, dim_filter, &value_of)?);
        *next_q += 1;
    }
    Ok(())
}

/// Assembles the output [`VineyardRepresentatives`] in requested `times` order,
/// remapping internal vine ids through the `min_persistence` filter.
#[cold]
#[inline(never)]
fn build_representatives(
    req_times: &[f64],
    unique_times: &[f64],
    snapshots: &[Option<TimeSnapshot>],
    remap: &[u32],
) -> Result<VineyardRepresentatives, Error> {
    let mut rep_out = VineyardRepresentatives {
        offsets: vec![0],
        ..VineyardRepresentatives::default()
    };
    for &orig_t in req_times {
        let t = orig_t + 0.0;
        let idx = unique_times
            .binary_search_by(|x| x.total_cmp(&t))
            .expect("query time recorded");
        let snap = snapshots[idx].as_ref().expect("snapshot taken");
        for k in 0..snap.raw_vines.len() {
            let final_vine = remap[snap.raw_vines[k] as usize];
            if final_vine == NONE {
                continue;
            }
            let (s, e) = (snap.offsets[k] as usize, snap.offsets[k + 1] as usize);
            check_rep_cells(rep_out.cells.len(), e - s)?;
            grow::push(&mut rep_out.times, t);
            grow::push(&mut rep_out.vines, final_vine);
            grow::push(&mut rep_out.dims, snap.dims[k]);
            grow::push(&mut rep_out.births, snap.births[k]);
            grow::push(&mut rep_out.deaths, snap.deaths[k]);
            grow::extend(&mut rep_out.cells, &snap.cells[s..e]);
            grow::extend(&mut rep_out.coefficients, &snap.coefs[s..e]);
            grow::push(&mut rep_out.offsets, rep_out.cells.len() as u32);
        }
    }
    Ok(rep_out)
}

/// Runs the straight-line homotopy on any [`Decomp`] implementation.
fn drive_homotopy<D, F>(
    mut dec: D,
    mut cur: Vec<f64>,
    frames: &[&[f64]],
    min_persistence: f64,
    reps: Option<RepresentativesRequest<'_>>,
    mut observe: F,
) -> Result<Vineyard, Error>
where
    D: Decomp,
    F: FnMut(&D, u32, f64, Transposition),
{
    let n = dec.num_cells() as usize;
    for (m, f) in frames.iter().enumerate() {
        for k in 0..n as u32 {
            for &facet in dec.boundary(k) {
                if f[facet as usize] > f[k as usize] {
                    return Err(invalid(format!(
                        "frame {} is not monotone: cell {k} has the value {}, below the value {} of its facet {facet}",
                        m + 1,
                        f[k as usize],
                        f[facet as usize]
                    )));
                }
            }
        }
    }

    // Distinct sorted query times when representatives are requested.
    let mut unique_times: Vec<f64> = Vec::new();
    let mut snapshots: Vec<Option<TimeSnapshot>> = Vec::new();
    let mut next_q = 0usize;
    let dim_filter: Option<Vec<u32>> = if let Some(req) = reps {
        unique_times = memory_phase::capacity_collect!(req.times.iter().map(|&t| t + 0.0));
        unique_times.sort_by(f64::total_cmp);
        unique_times.dedup_by(|a, b| a.to_bits() == b.to_bits());
        snapshots = memory_phase::capacity_collect!((0..unique_times.len()).map(|_| None));
        req.dims.map(|ds| {
            let mut v = memory_phase::capacity_collect!(ds.iter().copied());
            v.sort_unstable();
            v.dedup();
            v
        })
    } else {
        None
    };

    // The vines, in the order of the diagram at time 0.
    let mut creators: Vec<u32> = Vec::new();
    for c in 0..n as u32 {
        if matches!(dec.role(c), Role::Creator { .. }) {
            grow::push(&mut creators, c);
        }
    }
    let key = |c: u32| match dec.role(c) {
        Role::Creator { death: Some(d) } => (dec.dimension(c), false, d),
        _ => (dec.dimension(c), true, c),
    };
    creators.sort_unstable_by_key(|&c| key(c));
    let count = creators.len();
    let mut vine = memory_phase::capacity_repeat!(NONE, n, (n) as u64);
    let mut breakpoints: Vec<Breakpoint> = memory_phase::capacity_vec!(
        count * (frames.len() + 1),
        (count) as u64 * ((frames.len()) as u64 + 1u64)
    );
    let mut dims = memory_phase::capacity_vec!(count, (count) as u64);
    for (id, &c) in creators.iter().enumerate() {
        vine[c as usize] = id as u32;
        dims.push(dec.dimension(c));
        if let Role::Creator { death: Some(d) } = dec.role(c) {
            vine[d as usize] = id as u32;
        }
    }
    drop(creators);
    let frame_breakpoints =
        |dec: &D, vine: &[u32], values: &[f64], time: f64, breakpoints: &mut Vec<Breakpoint>| {
            for c in 0..n as u32 {
                if let Role::Creator { death } = dec.role(c) {
                    grow::push(
                        breakpoints,
                        Breakpoint {
                            vine: vine[c as usize],
                            birth_cell: c,
                            death_cell: death.unwrap_or(NONE),
                            time,
                            birth: values[c as usize],
                            death: death.map_or(f64::INFINITY, |d| values[d as usize]),
                        },
                    );
                }
            }
        };
    frame_breakpoints(&dec, &vine, &cur, 0.0, &mut breakpoints);

    let (mut transpositions, mut switches) = (0u64, 0u64);
    // Every cell's value at the start and at the end of the frame.
    let mut lines: Vec<[f64; 2]> = memory_phase::capacity_repeat!([0.0; 2], n, (n) as u64);
    let mut queue = Crossings::new(n);
    for (m, next) in frames.iter().enumerate() {
        for (c, line) in lines.iter_mut().enumerate() {
            *line = [cur[c], next[c]];
        }
        // The order at the end of the frame is the stable sort of the
        // current one by the frame's values: two cells are to be
        // transposed exactly when the earlier ends strictly above the
        // later.
        #[cfg(debug_assertions)]
        let target = {
            let mut t = dec.order();
            t.sort_by(|&x, &y| {
                next[x as usize]
                    .partial_cmp(&next[y as usize])
                    .unwrap_or(Ordering::Equal)
            });
            t
        };
        queue.rewind();
        let schedule = |lines: &[[f64; 2]], queue: &mut Crossings, a: u32, b: u32| {
            let (la, lb) = (lines[a as usize], lines[b as usize]);
            if la[1] > lb[1] {
                queue.push(crossing_time(la[0], la[1], lb[0], lb[1]), a, b);
            }
        };
        for i in 1..n as u32 {
            schedule(&lines, &mut queue, dec.cell_at(i - 1), dec.cell_at(i));
        }
        let mut now = 0.0f64;
        while let Some((t, a, b)) = queue.pop() {
            let i = dec.position(a);
            if dec.position(b) != i.wrapping_add(1) {
                // No longer adjacent; queued again if they meet again.
                continue;
            }
            now = now.max(t);
            if next_q < unique_times.len() && unique_times[next_q] < m as f64 + now {
                drain_snapshots_before(
                    &dec,
                    &vine,
                    dim_filter.as_deref(),
                    &lines,
                    m,
                    m as f64 + now,
                    &unique_times,
                    &mut next_q,
                    &mut snapshots,
                )?;
            }
            let outcome = dec.transpose_valid(i);
            transpositions += 1;
            if outcome == Transposition::Switched {
                switches += 1;
                vine.swap(a as usize, b as usize);
                for x in [a, b] {
                    let (birth_cell, death_cell) = class_of(&dec, x);
                    let at = |c: u32| lerp(lines[c as usize][0], lines[c as usize][1], now);
                    grow::push(
                        &mut breakpoints,
                        Breakpoint {
                            vine: vine[x as usize],
                            birth_cell,
                            death_cell,
                            time: m as f64 + now,
                            birth: at(birth_cell),
                            death: if death_cell == NONE {
                                f64::INFINITY
                            } else {
                                at(death_cell)
                            },
                        },
                    );
                }
            }
            observe(&dec, i, m as f64 + now, outcome);
            // b is now at i and a at i + 1: their new neighbours.
            if i > 0 {
                schedule(&lines, &mut queue, dec.cell_at(i - 1), b);
            }
            if (i as usize) + 2 < n {
                schedule(&lines, &mut queue, a, dec.cell_at(i + 2));
            }
        }
        if next_q < unique_times.len() {
            drain_snapshots_before(
                &dec,
                &vine,
                dim_filter.as_deref(),
                &lines,
                m,
                (m + 1) as f64,
                &unique_times,
                &mut next_q,
                &mut snapshots,
            )?;
        }
        #[cfg(debug_assertions)]
        debug_assert_eq!(dec.order(), target);
        cur.copy_from_slice(next);
        frame_breakpoints(&dec, &vine, &cur, (m + 1) as f64, &mut breakpoints);
    }
    if next_q < unique_times.len() {
        // Any remaining query time equals the final frame time (including t = 0
        // when there is only one frame).
        let value_of = |c: u32| cur[c as usize];
        while next_q < unique_times.len() {
            snapshots[next_q] = Some(snapshot_at(&dec, &vine, dim_filter.as_deref(), &value_of)?);
            next_q += 1;
        }
    }

    // Breakpoints by vine (they were recorded in time order), then the filter.
    let (start, sorted) = group_breakpoints(count, &breakpoints);
    drop(breakpoints);
    let mut out = Vineyard {
        offsets: vec![0],
        transpositions,
        switches,
        ..Vineyard::default()
    };
    let mut remap = if reps.is_some() {
        memory_phase::capacity_repeat!(NONE, count, (count) as u64)
    } else {
        Vec::new()
    };
    for v in 0..count {
        let ks = &sorted[start[v]..start[v + 1]];
        if !ks.iter().any(|k| k.death - k.birth > min_persistence) {
            continue;
        }
        if reps.is_some() {
            remap[v] = out.dims.len() as u32;
        }
        out.dims.push(dims[v]);
        for k in ks {
            out.times.push(k.time);
            out.births.push(k.birth);
            out.deaths.push(k.death);
            out.birth_cells.push(k.birth_cell);
            out.death_cells.push(k.death_cell);
        }
        let written = out.times.len();
        #[cfg(test)]
        let written = written.saturating_add(PACKED_PREFIX.with(|p| p.get().1));
        if written >= NONE as usize {
            return Err(Error::TooLarge(
                "vineyard: the vines have 2^32 - 1 breakpoints or more".into(),
            ));
        }
        out.offsets.push(out.times.len() as u32);
    }

    if let Some(req) = reps {
        out.representatives = Some(build_representatives(
            req.times,
            &unique_times,
            &snapshots,
            &remap,
        )?);
    }
    Ok(out)
}

fn no_observe<D>(_: &D, _: u32, _: f64, _: Transposition) {}

/// The vines of the homotopy through `frames` of the complex `cx`, whose
/// own values are frame 0 (at time 0; `frames[m]` is at time `m + 1`), over
/// `Z/coeff` (`coeff` prime, `2 <= coeff <= 2^31 - 1`). The module
/// documentation defines the homotopy and the vines.
///
/// `min_persistence` leaves out the vines whose `death - birth` is at most
/// that at every breakpoint (with 0, the vines that never leave the diagonal);
/// essential vines are always kept. When `representatives` is `Some`, one
/// representative cycle is returned per requested time and kept vine persisting
/// (`death > birth`, or essential) in the requested dimensions at that time;
/// every transposition with crossing time `<= t` is applied before the snapshot
/// at `t` is taken (so at `t = 0` on a multi-frame input, tied cells that
/// reverse in frame 1 transpose before the `t = 0` snapshot).
///
/// Refused (`Error::InvalidInput`): what [`Decomposition::new`] refuses (a
/// bad `coeff` is checked first); a requested time outside `[0, frames.len()]`
/// or not finite; a frame of another length than the complex; a value that is
/// not finite; values of `cx` that decrease along its order; a frame with a
/// facet valued above its cell.
pub fn vineyard<C: FilteredCells + ?Sized>(
    cx: &C,
    frames: &[&[f64]],
    min_persistence: f64,
    coeff: i32,
    representatives: Option<RepresentativesRequest<'_>>,
) -> Result<Vineyard, Error> {
    validate_coefficient_field(coeff)?;
    check_rep_request(representatives, frames.len() as f64)?;
    let cur = check_frames(cx, frames)?;
    if coeff == 2 {
        let dec = Core::new(cx, Z2)?;
        drive_homotopy(
            dec,
            cur,
            frames,
            min_persistence,
            representatives,
            no_observe,
        )
    } else {
        let dec = Core::new(cx, Zp::new(coeff as u32))?;
        drive_homotopy(
            dec,
            cur,
            frames,
            min_persistence,
            representatives,
            no_observe,
        )
    }
}

/// [`vineyard`], calling `observe(decomposition, position, time, outcome)`
/// after every transposition: the decomposition after it, the position `i`
/// of the pair transposed (`i` and `i + 1`), the time and what it did.
pub fn vineyard_with<C, F>(
    cx: &C,
    frames: &[&[f64]],
    min_persistence: f64,
    coeff: i32,
    representatives: Option<RepresentativesRequest<'_>>,
    observe: F,
) -> Result<Vineyard, Error>
where
    C: FilteredCells + ?Sized,
    F: FnMut(&Decomposition, u32, f64, Transposition),
{
    validate_coefficient_field(coeff)?;
    check_rep_request(representatives, frames.len() as f64)?;
    let cur = check_frames(cx, frames)?;
    let dec = Decomposition::new(cx, coeff)?;
    drive_homotopy(dec, cur, frames, min_persistence, representatives, observe)
}

/// The ids of simplex `i`, for messages.
fn ids(vertices: &[i32], offsets: &[u32], i: usize) -> String {
    let row = &vertices[offsets[i] as usize..offsets[i + 1] as usize];
    let list: Vec<String> = row.iter().map(|v| v.to_string()).collect();
    format!("[{}]", list.join(", "))
}

/// [`vineyard`] of a simplicial complex given as the flat arrays of
/// [`Complex::from_flat`], in any order, with `frames[0]` its values at
/// time 0 and `frames[m]` those at time `m`, one per simplex in the
/// input's order. The cells of the result are indices into the input.
///
/// The order at time 0 is the documented order of a [`Complex`] valued by
/// `frames[0]` (by value, then dimension, then lexicographically on the
/// increasing vertex lists): the pairing at time 0 is that of
/// [`crate::persistence`] on the same complex.
///
/// Refused: a `coeff` that is not a prime in `[2, 2^31 - 1]` (checked first),
/// what [`Complex::from_flat`] refuses (a complex that is not closed, a
/// repeated simplex or vertex), no frame, a frame of another length, a value
/// that is not finite, a frame that is not monotone.
pub fn simplicial_vineyard(
    vertices: &[i32],
    offsets: &[u32],
    frames: &[&[f64]],
    min_persistence: f64,
    coeff: i32,
    representatives: Option<RepresentativesRequest<'_>>,
) -> Result<Vineyard, Error> {
    validate_coefficient_field(coeff)?;
    let Some(first) = frames.first() else {
        return Err(invalid("at least one frame of values is required".into()));
    };
    check_rep_request(representatives, (frames.len() - 1) as f64)?;
    let n = first.len();
    // Valued by its input index, the complex comes back in the input's
    // order, with every facet as an input index.
    let index: Vec<f64> = (0..n).map(|i| i as f64).collect();
    let mut complex = Complex::from_flat_with(vertices, offsets, &index, Monotonicity::Keep)?;
    drop(index);
    for (m, f) in frames.iter().enumerate() {
        if f.len() != n {
            return Err(invalid(format!(
                "frame {m} has {} values for {n} simplices",
                f.len()
            )));
        }
        if let Some(i) = f.iter().position(|v| !v.is_finite()) {
            return Err(invalid(format!(
                "frame {m}: the value of simplex {i} is {}; every value must be finite",
                f[i]
            )));
        }
    }
    if n == 0 {
        return Ok(Vineyard {
            offsets: vec![0],
            representatives: representatives.map(|_| VineyardRepresentatives {
                offsets: vec![0],
                ..VineyardRepresentatives::default()
            }),
            ..Vineyard::default()
        });
    }
    complex.prepare(true, true)?;
    let (dims, rows, facets, starts) = (
        complex.dims(),
        complex.vertices(),
        complex.facets(),
        complex.offsets(),
    );
    let row = |i: usize| &rows[starts[i] as usize..starts[i + 1] as usize];
    for (m, f) in frames.iter().enumerate() {
        for i in 0..n {
            if dims[i] == 0 {
                continue;
            }
            for &facet in &facets[starts[i] as usize..starts[i + 1] as usize] {
                let facet = facet as usize;
                if f[facet] > f[i] {
                    return Err(invalid(format!(
                        "frame {m} is not monotone: simplex {i} {} has the value {}, below the value {} of its face {} (simplex {facet}); a face must enter no later than its cofaces",
                        ids(rows, starts, i),
                        f[i],
                        f[facet],
                        ids(rows, starts, facet),
                    )));
                }
            }
        }
    }
    // The documented order at time 0.
    let mut order: Vec<u32> = (0..n as u32).collect();
    order.sort_unstable_by(|&x, &y| {
        let (x, y) = (x as usize, y as usize);
        first[x]
            .partial_cmp(&first[y])
            .unwrap_or(Ordering::Equal)
            .then(dims[x].cmp(&dims[y]))
            .then_with(|| row(x).cmp(row(y)))
    });
    let mut place = vec![0u32; n];
    for (k, &i) in order.iter().enumerate() {
        place[i as usize] = k as u32;
    }
    let mut o_dims = Vec::with_capacity(n);
    let mut o_values = Vec::with_capacity(n);
    let mut o_offsets = Vec::with_capacity(n + 1);
    let mut o_facets: Vec<u32> = Vec::with_capacity(facets.len());
    o_offsets.push(0u32);
    for &i in &order {
        let i = i as usize;
        o_dims.push(dims[i]);
        o_values.push(first[i]);
        if dims[i] > 0 {
            for &facet in &facets[starts[i] as usize..starts[i + 1] as usize] {
                o_facets.push(place[facet as usize]);
            }
        }
        o_offsets.push(o_facets.len() as u32);
    }
    drop(complex);
    drop(place);
    let later: Vec<Vec<f64>> = frames[1..]
        .iter()
        .map(|f| order.iter().map(|&i| f[i as usize]).collect())
        .collect();
    let later: Vec<&[f64]> = later.iter().map(Vec::as_slice).collect();
    let view = FlatComplex::simplicial(&o_dims, &o_values, &o_offsets, &o_facets)
        .expect("the permutation preserves the prepared complex's facet counts");
    let mut out = vineyard(&view, &later, min_persistence, coeff, representatives)?;
    for c in out.birth_cells.iter_mut() {
        *c = order[*c as usize];
    }
    for c in out.death_cells.iter_mut() {
        if *c != NONE {
            *c = order[*c as usize];
        }
    }
    if let Some(reps) = out.representatives.as_mut() {
        reps.remap_cells(&order);
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::lerp;

    #[test]
    fn lerp_stays_finite_and_matches_exact_when_finite() {
        let vals = [
            -f64::MAX,
            -f64::MAX * 0.75,
            -f64::MAX * 0.5,
            -1.0,
            -f64::MIN_POSITIVE,
            -f64::from_bits(1),
            0.0,
            f64::from_bits(1),
            f64::MIN_POSITIVE,
            1.0,
            f64::MAX * 0.5,
            f64::MAX * 0.75,
            f64::MAX,
        ];
        let ts = [
            0.0,
            f64::from_bits(0x3ca0_0000_0000_0000), // 2^-53
            0.1,
            0.25 + 2.0f64.powi(-54),
            1.0 / 3.0,
            0.5,
            2.0 / 3.0,
            0.9,
            1.0 - 2.0f64.powi(-53),
            1.0,
        ];
        let check = |a, b, s| {
            let got = lerp(a, b, s);
            assert!(got.is_finite(), "lerp({a}, {b}, {s}) = {got}");
            let old = (1.0 - s) * a + s * b;
            if old.is_finite() {
                assert_eq!(
                    got.to_bits(),
                    old.to_bits(),
                    "bit mismatch for lerp({a}, {b}, {s})"
                );
            }
            got
        };
        for &a in &vals {
            for &b in &vals {
                for &s in &ts {
                    check(a, b, s);
                }
            }
        }
        // Even if a slight overshoot pushes `(1 - s) * a + s * b` to ±Infinity,
        // `lerp` falls back to scaled interpolation and stays finite.
        assert_eq!(check(f64::MAX, f64::MAX, 1.0 + 1e-12), f64::MAX);
        assert_eq!(check(-f64::MAX, -f64::MAX, 1.0 + 1e-12), -f64::MAX);
        for sign in [-1., 1.] {
            let end = sign * f64::MAX;
            assert_eq!(check(end * 0.5, end, 1. + 1e-12), end);
        }
    }
}

#[test]
fn frame_contracts() {
    let cx = FlatComplex::simplicial(&[0], &[0.], &[0, 0], &[]).unwrap();
    assert!(Vineyard::default().is_empty());
    for p in [2, 3] {
        let cycles = Some(RepresentativesRequest {
            times: &[0.],
            dims: None,
        });
        let one = vineyard(&cx, &[&[1.]], 0., p, cycles).unwrap();
        assert_eq!((one.len(), one.is_empty()), (1, false));
        let cycles = one.representatives.unwrap();
        assert_eq!((cycles.len(), cycles.is_empty()), (1, false));
        assert!(
            matches!(vineyard(&cx,&[&[0.],&[f64::NEG_INFINITY]],0.,p,None),Err(Error::InvalidInput(m)) if m.contains("frame 2") && m.contains("cell 0"))
        );
    }
    assert_eq!(crossing_time(-f64::MAX, f64::MAX, f64::MAX, -f64::MAX), 0.5);
}

#[cfg(test)]
mod packing_contracts {
    use super::*;

    fn prefix<T>(
        cells: usize,
        breakpoints: usize,
        run: impl FnOnce() -> Result<T, Error>,
    ) -> Result<T, Error> {
        PACKED_PREFIX.with(|p| p.set((cells, breakpoints)));
        let result = run();
        PACKED_PREFIX.with(|p| p.set((0, 0)));
        result
    }
    fn cells_error() -> Error {
        Error::TooLarge("vineyard: representatives have 2^32 - 1 cells or more".into())
    }

    #[test]
    fn breakpoint_grouping_preserves_even_the_order_of_equal_times() {
        let breakpoints: Vec<_> = [3, 0, 3, 2, 0, 3, 2, 3]
            .into_iter()
            .enumerate()
            .map(|(i, vine)| Breakpoint {
                vine,
                birth_cell: i as u32,
                death_cell: NONE,
                time: (i / 4) as f64,
                birth: 0.,
                death: f64::INFINITY,
            })
            .collect();
        let (starts, sorted) = group_breakpoints(5, &breakpoints);
        assert_eq!(starts, [0, 2, 2, 4, 8, 8]);
        let mut reference = breakpoints.clone();
        reference.sort_by_key(|k| k.vine);
        let keys = |items: &[Breakpoint]| {
            items
                .iter()
                .map(|k| (k.vine, k.time, k.birth_cell))
                .collect::<Vec<_>>()
        };
        assert_eq!(keys(&sorted), keys(&reference));
        assert_eq!(group_breakpoints(0, &[]).0, [0]);
    }
    #[test]
    fn finite_and_essential_cycles_stop_before_the_sentinel() {
        // A triangle graph. Two edges kill components and the last creates
        // a hole with the three edges as its unique nonzero binary cycle.
        let graph = FlatComplex::simplicial(
            &[0, 0, 0, 1, 1, 1],
            &[0., 0., 0., 1., 2., 3.],
            &[0, 0, 0, 0, 2, 4, 6],
            &[0, 1, 1, 2, 0, 2],
        )
        .unwrap();
        let end = NONE as usize;
        for p in [2, 5] {
            let dec = Decomposition::new(&graph, p).unwrap();
            assert_eq!(dec.role(5), Role::Creator { death: None });
            for (request, want) in [
                ((0, NONE), vec![0]),
                ((1, 3), vec![0, 1]),
                ((5, NONE), vec![3, 4, 5]),
            ] {
                let run = || dec.extract_cycles(&[request]);
                let good = run().unwrap();
                assert_eq!(good.0, [0, want.len() as u32]);
                assert_eq!(good.1, want);
                assert_eq!(good.2.len(), want.len());
                if request.0 == 5 {
                    let c = &good.2;
                    assert_eq!((c[0] - c[1]).rem_euclid(p), 0);
                    assert_eq!((c[0] + c[2]).rem_euclid(p), 0);
                    assert_eq!(c[2], 1);
                }
                for room in 0..want.len() {
                    assert_eq!(prefix(end - 1 - room, 0, run).unwrap_err(), cells_error());
                }
                assert_eq!(prefix(end - 1 - want.len(), 0, run).unwrap(), good);
            }
        }
    }
    #[test]
    fn snapshot_failures_reach_each_driver_and_the_combined_output() {
        let end = NONE as usize;
        let cx = FlatComplex::simplicial(&[0, 0], &[0., 2.], &[0, 0, 0], &[]).unwrap();
        for p in [2, 5] {
            // A query before the crossing, between the crossing and frame
            // end, and on the final frame take three distinct drain paths.
            for time in [0.25, 0.75, 1.] {
                let req = Some(RepresentativesRequest {
                    times: &[time],
                    dims: None,
                });
                let run = || vineyard(&cx, &[&[2., 0.]], 0., p, req);
                assert_eq!(prefix(end - 2, 0, run).unwrap_err(), cells_error());
                let got = run().unwrap();
                assert_eq!(got.transpositions, 1);
                let reps = got.representatives.unwrap();
                assert_eq!(reps.offsets, [0, 1, 2]);
                assert_eq!(reps.times, [time, time]);
                assert_eq!(reps.coefficients, [1, 1]);
                assert_eq!(reps.births, [0., 2.].map(|v| lerp(v, 2. - v, time)));
            }
            // Each snapshot fits on its own. Only copying the second
            // occurrence to the final flattened buffer exhausts the room.
            let req = Some(RepresentativesRequest {
                times: &[0., 0.],
                dims: None,
            });
            let run = || vineyard_with(&cx, &[], 0., p, req, no_observe);
            assert_eq!(prefix(end - 4, 0, run).unwrap_err(), cells_error());
            assert_eq!(
                prefix(end - 5, 0, run)
                    .unwrap()
                    .representatives
                    .unwrap()
                    .cells,
                [0, 1, 0, 1]
            );
            let err =
                Error::TooLarge("vineyard: the vines have 2^32 - 1 breakpoints or more".into());
            let points = || rips_vineyard(&[&[0., 2.]], 1, 0., 0, 0., p, None);
            assert_eq!(prefix(0, end - 2, points).unwrap_err(), err);
            assert!(prefix(0, end - 3, points).is_ok());
            let image = || cubical_vineyard(&[1], &[&[0.]], 0., p, None);
            assert_eq!(prefix(0, end - 1, image).unwrap_err(), err);
            assert_eq!(image().unwrap().dims, [0]);
        }
    }

    #[test]
    fn malformed_boundaries_and_frames_are_refused_before_observation() {
        let cx = FlatComplex::simplicial(&[1], &[0.], &[0, 0], &[]).unwrap();
        for p in [2, 5] {
            let mut observations = 0;
            let mut watch = |frames: &[&[f64]]| {
                vineyard_with(&cx, frames, 0., p, None, |_, _, _, _| observations += 1)
            };
            assert_eq!(
                watch(&[&[]]).unwrap_err(),
                invalid("frame 1 has 0 values for 1 cells".into())
            );
            let bad = invalid("filtered complex: cell 0 of dimension 1 lists 0 facets".into());
            assert_eq!(watch(&[]).unwrap_err(), bad);
            assert_eq!(vineyard(&cx, &[], 0., p, None).unwrap_err(), bad);
            assert_eq!(observations, 0);
        }
    }
}
