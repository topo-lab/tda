//! Persistence vineyards over Z/p (`p` prime, `2 <= p <= 2^31 - 1`): the
//! pairing of a filtered complex kept under transpositions of adjacent cells
//! in linear time each, and the vines of a straight-line homotopy between
//! filtrations of one complex.
//!
//! After David Cohen-Steiner, Herbert Edelsbrunner and Dmitriy
//! Morozov, "Vines and vineyards by updating persistence in linear time",
//! Proc. 22nd Annual Symposium on Computational Geometry (SoCG), 2006,
//! pp. 119-126, doi:10.1145/1137856.1137877 (Section 3 for the update,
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
//! with the other cell. [`Vineyard`] lists every vine as its knots: time
//! 0, each switch, each frame, with the birth, the death and the cells
//! that carry the vine from that knot on. The dimension of a vine is
//! constant.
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
use decomposition::{Core, Decomp, NONE};

fn invalid(m: String) -> Error {
    Error::InvalidInput(m)
}

/// The vines of a homotopy ([`vineyard`]). Vine `v` has the knots
/// `offsets[v]..offsets[v + 1]` of the knot arrays, in time order: its
/// state at time 0, at every switch of its pairing, and at every frame.
/// Between two knots its birth and death are linear in time.
///
/// The vines come by dimension, and within a dimension in the order of the
/// diagram at time 0 ([`crate::persistence::Diagram`]): the classes with a
/// death by the position of their death cell, then the essential classes
/// by the position of their birth cell.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Vineyard {
    /// Homology dimension of each vine.
    pub dims: Vec<u32>,
    /// Vine `v` owns the knots `offsets[v]..offsets[v + 1]`.
    pub offsets: Vec<u32>,
    /// Time of each knot: frame `m` is at time `m`.
    pub times: Vec<f64>,
    /// Birth at each knot.
    pub births: Vec<f64>,
    /// Death at each knot, `f64::INFINITY` for an essential class.
    pub deaths: Vec<f64>,
    /// The cell that creates the class from each knot to the next.
    pub birth_cells: Vec<u32>,
    /// The cell that destroys it, `u32::MAX` for an essential class.
    pub death_cells: Vec<u32>,
    /// Number of transpositions made.
    pub transpositions: u64,
    /// Number of transpositions that switched the pairing.
    pub switches: u64,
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
        if sum.is_finite() && sum > 0.0 {
            lead / sum
        } else {
            0.5
        }
    };
    t.clamp(0.0, 1.0)
}

#[inline]
fn lerp(a: f64, b: f64, s: f64) -> f64 {
    let v = (1.0 - s) * a + s * b;
    if v.is_finite() {
        return v;
    }
    // When |a| or |b| exceeds f64::MAX / 2, `(1 - s) * a + s * b` can round
    // to ±Infinity; scale by 0.5, interpolate, then scale back, clamping to
    // finite bounds so a finite class never turns essential.
    let half = (1.0 - s) * (a * 0.5) + s * (b * 0.5);
    (half * 2.0).clamp(-f64::MAX, f64::MAX)
}

#[derive(Clone, Copy)]
struct Knot {
    vine: u32,
    birth_cell: u32,
    death_cell: u32,
    time: f64,
    birth: f64,
    death: f64,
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

/// Runs the straight-line homotopy on any [`Decomp`] implementation.
fn drive_homotopy<D, F>(
    mut dec: D,
    mut cur: Vec<f64>,
    frames: &[&[f64]],
    min_persistence: f64,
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
    let mut knots: Vec<Knot> = memory_phase::capacity_vec!(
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
    let frame_knots = |dec: &D, vine: &[u32], values: &[f64], time: f64, knots: &mut Vec<Knot>| {
        for c in 0..n as u32 {
            if let Role::Creator { death } = dec.role(c) {
                grow::push(
                    knots,
                    Knot {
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
    frame_knots(&dec, &vine, &cur, 0.0, &mut knots);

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
            let outcome = dec.transpose_valid(i);
            transpositions += 1;
            if outcome == Transposition::Switched {
                switches += 1;
                vine.swap(a as usize, b as usize);
                for x in [a, b] {
                    let (birth_cell, death_cell) = class_of(&dec, x);
                    let at = |c: u32| lerp(lines[c as usize][0], lines[c as usize][1], now);
                    grow::push(
                        &mut knots,
                        Knot {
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
        #[cfg(debug_assertions)]
        debug_assert_eq!(dec.order(), target);
        cur.copy_from_slice(next);
        frame_knots(&dec, &vine, &cur, (m + 1) as f64, &mut knots);
    }

    // Knots by vine (they were recorded in time order), then the filter.
    let mut start = memory_phase::capacity_repeat!(0u32, count + 1, (count) as u64 + 1u64);
    for k in &knots {
        start[k.vine as usize + 1] += 1;
    }
    for v in 0..count {
        start[v + 1] += start[v];
    }
    let mut slot = start.clone();
    let mut sorted: Vec<Knot> = knots.clone();
    for k in &knots {
        let at = &mut slot[k.vine as usize];
        sorted[*at as usize] = *k;
        *at += 1;
    }
    drop(knots);
    let mut out = Vineyard {
        offsets: vec![0],
        transpositions,
        switches,
        ..Vineyard::default()
    };
    for v in 0..count {
        let ks = &sorted[start[v] as usize..start[v + 1] as usize];
        if !ks.iter().any(|k| k.death - k.birth > min_persistence) {
            continue;
        }
        out.dims.push(dims[v]);
        for k in ks {
            out.times.push(k.time);
            out.births.push(k.birth);
            out.deaths.push(k.death);
            out.birth_cells.push(k.birth_cell);
            out.death_cells.push(k.death_cell);
        }
        if out.times.len() >= NONE as usize {
            return Err(Error::TooLarge(
                "vineyard: the vines have 2^32 - 1 knots or more".into(),
            ));
        }
        out.offsets.push(out.times.len() as u32);
    }
    Ok(out)
}

/// The vines of the homotopy through `frames` of the complex `cx`, whose
/// own values are frame 0 (at time 0; `frames[m]` is at time `m + 1`), over
/// `Z/coeff` (`coeff` prime, `2 <= coeff <= 2^31 - 1`). The module
/// documentation defines the homotopy and the vines.
///
/// `min_persistence` leaves out the vines whose `death - birth` is at most
/// that at every knot (with 0, the vines that never leave the diagonal);
/// essential vines are always kept.
///
/// Refused (`Error::InvalidInput`): what [`Decomposition::new`] refuses (a
/// bad `coeff` is checked first); a frame of another length than the complex;
/// a value that is not finite; values of `cx` that decrease along its order;
/// a frame with a facet valued above its cell.
pub fn vineyard<C: FilteredCells + ?Sized>(
    cx: &C,
    frames: &[&[f64]],
    min_persistence: f64,
    coeff: i32,
) -> Result<Vineyard, Error> {
    validate_coefficient_field(coeff)?;
    let cur = check_frames(cx, frames)?;
    if coeff == 2 {
        let dec = Core::new(cx, Z2)?;
        drive_homotopy(dec, cur, frames, min_persistence, |_, _, _, _| {})
    } else {
        let dec = Core::new(cx, Zp::new(coeff as u32))?;
        drive_homotopy(dec, cur, frames, min_persistence, |_, _, _, _| {})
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
    observe: F,
) -> Result<Vineyard, Error>
where
    C: FilteredCells + ?Sized,
    F: FnMut(&Decomposition, u32, f64, Transposition),
{
    validate_coefficient_field(coeff)?;
    let cur = check_frames(cx, frames)?;
    let dec = Decomposition::new(cx, coeff)?;
    drive_homotopy(dec, cur, frames, min_persistence, observe)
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
) -> Result<Vineyard, Error> {
    validate_coefficient_field(coeff)?;
    let Some(first) = frames.first() else {
        return Err(invalid("at least one frame of values is required".into()));
    };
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
    let view = FlatComplex::simplicial(&o_dims, &o_values, &o_offsets, &o_facets)?;
    let mut out = vineyard(&view, &later, min_persistence, coeff)?;
    for c in out.birth_cells.iter_mut() {
        *c = order[*c as usize];
    }
    for c in out.death_cells.iter_mut() {
        if *c != NONE {
            *c = order[*c as usize];
        }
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
        for &a in &vals {
            for &b in &vals {
                for &s in &ts {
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
                }
            }
        }
        // Even if a slight overshoot pushes `(1 - s) * a + s * b` to ±Infinity,
        // `lerp` falls back to scaled interpolation and stays finite.
        assert!(lerp(f64::MAX, f64::MAX, 1.0 + 1e-12).is_finite());
        assert!(lerp(-f64::MAX, -f64::MAX, 1.0 + 1e-12).is_finite());
    }
}
