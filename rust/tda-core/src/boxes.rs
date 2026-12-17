//! The box filtration of a point cover in R^2 or R^3 ([2](https://topolab.ai/tda/docs/references/#alvarado-gupta-and-krishnamoorthy)).
//!
//! The construction follows the paper:
//!
//! * every point is a degenerate pivot box `[x, x]`; at step `j` it grows
//!   inside the open l-infinity neighbourhood of radius `j * pi` around its
//!   pivot by the paper's rule (Eq. 2a-2b), solved exactly as the LARGEST
//!   minimiser of an L-natural-convex function: steepest descent over the
//!   `2^(2d) - 1` directions `+-1_S` with a closed-form line search, then
//!   zero-cost widening moves;
//! * an edge is created at the first step where two boxes meet (exact interval
//!   comparisons), a simplex when its edges have (Lemma 2.24, Helly for
//!   boxes: the flag complex of the intersection graph is the nerve);
//! * every value is a multiple of `pi`.
//!
//! The flag expansion is the core's ([`Complex::flag_from_edges`]).
//!
//! When the buffer of every box at every step (at most 2^28 - 1 doubles)
//! cannot be allocated, the result is [`Error::TooLarge`] with a message
//! saying so.

// `!(x > 0.0)` is true for NaN, where `x <= 0.0` is not.
#![allow(clippy::neg_cmp_op_on_partial_ord, clippy::needless_range_loop)]

use crate::complex::Complex;
use core::fmt;

/// Largest ambient dimension, so at most 6 expansion variables (axis x side).
const MAX_DIM: usize = 3;
const MAX_VARS: usize = 2 * MAX_DIM;

type Expansion = [f64; MAX_VARS];

/// Most doubles the boxes of every step may take, `2^28 - 1` (2 GiB): the
/// most a `std::vector<double>` holds in the 32-bit module, and the header's
/// `kBoxMaxExtentDoubles`.
pub const MAX_EXTENT_DOUBLES: usize = (1 << 28) - 1;

/// Spare capacity left after kept box extents (`keep_extents`), so that a
/// caller can append the builder's 10 numbers in place: the C ABI hands the
/// extents over without a second buffer of their size.
pub const EXTRA_CAPACITY: usize = 10;

/// A refusal of [`box_filtration`].
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Error {
    /// An argument the builder refuses; a `RangeError` in JavaScript.
    /// Invalid input. An argument fails the documented preconditions.
    Invalid(String),
    /// More than the builder can hold; an `Error` in JavaScript. The flag
    /// builder's own limit arrives with the core's `input too large: ` prefix.
    TooLarge(String),
}

impl Error {
    /// The message.
    pub fn message(&self) -> &str {
        match self {
            Error::Invalid(m) | Error::TooLarge(m) => m,
        }
    }
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.message())
    }
}

impl std::error::Error for Error {}

impl From<Error> for crate::Error {
    /// Preserve the builder's message, including any existing prefix.
    fn from(error: Error) -> Self {
        match error {
            Error::Invalid(m) => Self::InvalidInput(m),
            Error::TooLarge(m) => Self::TooLarge(m),
        }
    }
}

impl From<crate::Error> for Error {
    /// The flag builder's errors with the core's prefix (an invalid edge cannot
    /// occur: the builder makes its own).
    fn from(e: crate::Error) -> Self {
        match e {
            crate::Error::InvalidInput(_) => Error::Invalid(e.to_string()),
            crate::Error::TooLarge(_) => Error::TooLarge(e.to_string()),
        }
    }
}

/// `std::max(a, b)`: `a` unless `a < b`.
#[inline]
fn cmax(a: f64, b: f64) -> f64 {
    if a < b {
        b
    } else {
        a
    }
}

/// `std::min(a, b)`: `a` unless `b < a`.
#[inline]
fn cmin(a: f64, b: f64) -> f64 {
    if b < a {
        b
    } else {
        a
    }
}

/// One box-expansion instance (Eq. 2a-2b reduced to the `2 * dimension`
/// expansion variables, `w_x` eliminated in closed form).
struct Problem {
    num_vars: usize,
    /// How far each axis-side may still grow.
    cap: Expansion,
    /// How far each neighbourhood point sticks out past the current box on
    /// each axis-side (0 inside).
    excess: Vec<Expansion>,
}

#[derive(Default)]
struct Solution {
    expansion: Expansion,
    descent_steps: usize,
    hit_iteration_cap: bool,
}

/// Eq. (2a) with `w_x` eliminated, as a function of the expansion vector.
fn expansion_cost(problem: &Problem, alpha: f64, z: &Expansion) -> f64 {
    let mut coverage = 0.0;
    for r in &problem.excess {
        let mut worst = 0.0; // the {0} branch of Eq. (1)
        for k in 0..problem.num_vars {
            let slack = r[k] - z[k];
            if slack > worst {
                worst = slack;
            }
        }
        coverage += worst;
    }
    let mut width = 0.0;
    for &zk in &z[..problem.num_vars] {
        width += zk;
    }
    alpha * coverage + (1.0 - alpha) * width
}

/// Buffers reused across the line searches of one expansion.
#[derive(Default)]
struct Scratch {
    in_slack: Vec<f64>,
    out_slack: Vec<f64>,
    breaks: Vec<f64>,
}

#[derive(Clone, Copy, Default)]
struct LineSearch {
    step: f64,
    delta: f64,
}

/// Exact line search along `z + direction * lambda * 1_S` (`S` = `mask`),
/// stopping at the LAST breakpoint whose incoming slope is still
/// non-positive: the largest minimiser of the ray.
fn line_search(
    problem: &Problem,
    alpha: f64,
    z: &Expansion,
    mask: u32,
    direction: i32,
    scratch: &mut Scratch,
) -> LineSearch {
    let mut result = LineSearch::default();
    let mut subset_size = 0usize;
    let mut max_step = f64::INFINITY;
    for k in 0..problem.num_vars {
        if (mask >> k) & 1 == 0 {
            continue;
        }
        subset_size += 1;
        let room = if direction > 0 {
            problem.cap[k] - z[k]
        } else {
            z[k]
        };
        if room < max_step {
            max_step = room;
        }
    }
    if subset_size == 0 || !(max_step > 0.0) {
        return result;
    }

    let num_points = problem.excess.len();
    memory_phase::capacity_resize!(scratch.in_slack, num_points, (num_points) as u64, 0.0);
    memory_phase::capacity_resize!(scratch.out_slack, num_points, (num_points) as u64, 0.0);
    scratch.breaks.clear();
    for (p, r) in problem.excess.iter().enumerate() {
        let mut in_best = f64::NEG_INFINITY;
        let mut out_best = 0.0; // the {0} branch never leaves S's complement
        for k in 0..problem.num_vars {
            let slack = r[k] - z[k];
            if (mask >> k) & 1 != 0 {
                if slack > in_best {
                    in_best = slack;
                }
            } else if slack > out_best {
                out_best = slack;
            }
        }
        scratch.in_slack[p] = in_best;
        scratch.out_slack[p] = out_best;
        // A breakpoint that rounds to zero is snapped away:
        // left in, the walk livelocks on it.
        let snap = 1.0e-12 * (1.0 + in_best.abs() + out_best.abs());
        if direction > 0 {
            let t = in_best - out_best;
            if t > snap {
                scratch.breaks.push(t);
            }
        } else {
            let t = out_best - in_best;
            scratch.breaks.push(if t > snap { t } else { 0.0 });
        }
    }
    let num_breaks = scratch.breaks.len();
    // The header sorts the breakpoints and walks the segments while the slope
    // is still non-positive. The slope is a difference of alpha * (a count)
    // and (1 - alpha) * |S|, compared with a relative guard (Example 2.2's
    // tie): it depends on the segment's index, not on the breakpoints. So the
    // walk ends at the first index `stop` where the guard fails, whatever the
    // breakpoints are, and lands on the breakpoint `stop - 1` of the sorted
    // order (or on `max_step` past the last one, or earlier once a
    // breakpoint reaches `max_step`: the order is ascending, so then the
    // breakpoint `stop - 1` reaches it too). One order statistic replaces
    // the sort: the same value, the same bits (the breakpoints are finite
    // and none is -0, so equal values are equal bits).
    let width_term = (1.0 - alpha) * subset_size as f64;
    let mut stop = num_breaks + 1;
    for i in 0..=num_breaks {
        let coverage_term = if direction > 0 {
            alpha * (num_breaks - i) as f64
        } else {
            alpha * i as f64
        };
        let penalty = if direction > 0 {
            width_term
        } else {
            coverage_term
        };
        let benefit = if direction > 0 {
            coverage_term
        } else {
            width_term
        };
        let slack = 1.0e-12 * (penalty + benefit + 1.0);
        if penalty > benefit + slack {
            stop = i;
            break;
        }
    }
    let step = if stop == 0 {
        0.0
    } else {
        let right = if stop - 1 < num_breaks {
            *scratch
                .breaks
                .select_nth_unstable_by(stop - 1, f64::total_cmp)
                .1
        } else {
            max_step
        };
        if right >= max_step {
            max_step
        } else {
            right
        }
    };
    if !(step > 0.0) {
        return result;
    }

    let mut coverage_delta = 0.0;
    let signed_step = f64::from(direction) * step;
    for p in 0..num_points {
        let before = cmax(scratch.in_slack[p], scratch.out_slack[p]);
        let after = cmax(scratch.in_slack[p] - signed_step, scratch.out_slack[p]);
        coverage_delta += after - before;
    }
    result.step = step;
    result.delta = alpha * coverage_delta + (1.0 - alpha) * signed_step * subset_size as f64;
    result
}

/// Relative guard separating "this move changes the cost" from rounding.
fn descent_tolerance(reference: f64) -> f64 {
    1.0e-12 * (1.0 + reference.abs())
}

/// Moves the expansion vector along a direction, landing exactly on the
/// feasible box's faces.
fn apply_step(problem: &Problem, mask: u32, direction: i32, step: f64, expansion: &mut Expansion) {
    for k in 0..problem.num_vars {
        if (mask >> k) & 1 == 0 {
            continue;
        }
        let cap = problem.cap[k];
        let mut moved = expansion[k] + f64::from(direction) * step;
        if moved >= cap || cap - moved <= 1.0e-12 * (1.0 + cap) {
            moved = cap;
        }
        if moved <= 0.0 || moved <= 1.0e-12 * (1.0 + cap) {
            moved = 0.0;
        }
        expansion[k] = moved;
    }
}

/// The LARGEST optimal expansion: steepest descent over `+-1_S`, then
/// zero-cost growing moves, widest first.
fn solve_expansion(problem: &Problem, alpha: f64, scratch: &mut Scratch) -> Solution {
    let mut solution = Solution::default();
    // The header also keeps the cost after every move; nothing reads it but
    // this tolerance, which is taken from the cost at zero expansion.
    let tolerance = descent_tolerance(expansion_cost(problem, alpha, &solution.expansion));
    if problem.num_vars == 0 {
        return solution;
    }

    let num_masks = 1u32 << problem.num_vars;
    let iteration_cap = 256 + 8 * problem.excess.len() + 16 * problem.num_vars;

    let mut iterations = 0usize;
    let mut improving = true;
    while improving {
        if iterations >= iteration_cap {
            solution.hit_iteration_cap = true;
            break;
        }
        iterations += 1;
        improving = false;
        let mut best_delta = -tolerance;
        let mut best_step = 0.0;
        let mut best_mask = 0;
        let mut best_direction = 0;
        for mask in 1..num_masks {
            for direction in [1, -1] {
                let c = line_search(
                    problem,
                    alpha,
                    &solution.expansion,
                    mask,
                    direction,
                    scratch,
                );
                if c.step > 0.0 && c.delta < best_delta {
                    best_delta = c.delta;
                    best_step = c.step;
                    best_mask = mask;
                    best_direction = direction;
                }
            }
        }
        if best_direction != 0 {
            apply_step(
                problem,
                best_mask,
                best_direction,
                best_step,
                &mut solution.expansion,
            );
            solution.descent_steps += 1;
            improving = true;
        }
    }

    // Phase 2: largest optimal expansion, only growing moves at zero cost.
    let mut widened = true;
    while widened {
        if iterations >= iteration_cap {
            solution.hit_iteration_cap = true;
            break;
        }
        iterations += 1;
        widened = false;
        let mut best_width = 0.0;
        let mut best_step = 0.0;
        let mut best_mask = 0;
        for mask in 1..num_masks {
            let c = line_search(problem, alpha, &solution.expansion, mask, 1, scratch);
            if !(c.step > 0.0) {
                continue;
            }
            if !(c.delta.abs() <= tolerance) {
                continue;
            }
            let gained = c.step * mask.count_ones() as f64;
            if gained > best_width {
                best_width = gained;
                best_step = c.step;
                best_mask = mask;
            }
        }
        if best_mask != 0 {
            apply_step(problem, best_mask, 1, best_step, &mut solution.expansion);
            solution.descent_steps += 1;
            widened = true;
        }
    }
    solution
}

/// The box filtration and its diagnostics.
#[derive(Debug)]
pub struct BoxFiltration {
    /// The flag complex of the box-intersection graph (by Helly, the nerve),
    /// vertex `i` the box of point `i`, values `j * step_size`.
    pub complex: Complex,
    /// With `keep_extents`, every box at every step: step after step, box
    /// after box, the `dimension` lower then the `dimension` upper
    /// coordinates (`(num_steps + 1) * num_boxes * 2 * dimension` values);
    /// empty otherwise.
    /// Optional box extents at each step, including step zero. For each box store the lower coordinates followed by the upper coordinates. Flat order is step, box, lower then upper coordinates.
    pub box_extents: Vec<f64>,
    /// 2 or 3.
    pub dimension: i32,
    /// The number of points.
    pub num_boxes: i32,
    /// m: filtration values run over `{0, pi, ..., m * pi}`.
    pub num_steps: i32,
    /// pi.
    pub step_size: f64,
    /// The weight α.
    pub alpha: f64,
    /// Edges of the 1-skeleton, before the dimension cap.
    pub num_edges: usize,
    /// The last step at which an edge was created.
    pub max_birth_step: i32,
    /// Expansion subproblems solved (`num_boxes * num_steps`).
    pub num_expansions: usize,
    /// Descent and widening moves over all subproblems.
    pub num_descent_steps: usize,
    /// Subproblems that hit their iteration cap; must be 0.
    pub num_iteration_cap_hits: usize,
}

/// Whether the boxes of `steps + 1` steps, `per_step` doubles each, stay
/// within [`MAX_EXTENT_DOUBLES`], decided without forming the product.
fn extents_fit(steps: usize, per_step: usize) -> bool {
    !(steps + 1 > MAX_EXTENT_DOUBLES / per_step)
}

const STEP_TOO_SMALL: &str = "box_filtration: step size too small for this point cloud";

fn box_count(count: usize) -> Result<i32, Error> {
    i32::try_from(count)
        .map_err(|_| Error::Invalid(format!("box_filtration: {count} points are too many")))
}

fn validate_cloud(points: &[f64], dim: usize) -> Result<i32, Error> {
    if points.len() % dim != 0 {
        return Err(Error::Invalid(
            "box_filtration: coordinate count is not a multiple of the dimension".into(),
        ));
    }
    if points.iter().any(|c| !c.is_finite()) {
        return Err(Error::Invalid(
            "box_filtration: coordinates must be finite".into(),
        ));
    }

    box_count(points.len() / dim)
}

/// Smallest `j` with the whole cloud inside `B(V, j * pi)` for some pivot
/// box `V` (the paper's m), capped by `max_steps` when that is positive
/// (`box_filtration_step_count`). The neighbourhood is open: the next
/// integer above the ratio, not its ceiling. A count past the i32 range is
/// refused unless the cap is below it.
fn step_count(points: &[f64], dim: usize, step_size: f64, max_steps: i32) -> Result<usize, Error> {
    let count = points.len() / dim;
    if count < 2 {
        return Ok(0);
    }
    let mut best = f64::INFINITY;
    for p in 0..count {
        let mut reach = 0.0;
        for q in 0..count {
            for i in 0..dim {
                let d = (points[p * dim + i] - points[q * dim + i]).abs();
                if d > reach {
                    reach = d;
                }
            }
        }
        if reach < best {
            best = reach;
        }
    }
    if !(best > 0.0) {
        return Ok(0);
    }
    let ratio = best / step_size;
    if !ratio.is_finite() {
        return Err(Error::Invalid(STEP_TOO_SMALL.into()));
    }
    // m = floor(ratio) + 1 in double: an integer below 2^53, or far above
    // any cap and any int.
    let m = ratio.floor() + 1.0;
    if max_steps > 0 && m > f64::from(max_steps) {
        return Ok(max_steps as usize);
    }
    if m > f64::from(i32::MAX) {
        return Err(Error::Invalid(STEP_TOO_SMALL.into()));
    }
    Ok(m as usize)
}

/// Builds the box filtration.
///
/// * `dimension`: 2 or 3; `points`: `dimension` coordinates per point;
/// * `step_size`: pi > 0, the step length and the value grid;
/// * `alpha`: in [0, 1]; 0 never grows, 1 grows to the whole neighbourhood;
/// * `max_steps`: cap on m, non-positive for the paper's m;
/// * `max_simplex_dim`: the largest simplex dimension;
/// * `keep_extents`: return the boxes of every step.
pub fn box_filtration(
    points: &[f64],
    dimension: i32,
    step_size: f64,
    alpha: f64,
    max_steps: i32,
    max_simplex_dim: i32,
    keep_extents: bool,
) -> Result<BoxFiltration, Error> {
    if dimension != 2 && dimension != 3 {
        return Err(Error::Invalid(format!(
            "box_filtration: dimension must be 2 or 3, got {dimension}"
        )));
    }
    if !(step_size > 0.0) || !step_size.is_finite() {
        return Err(Error::Invalid(
            "box_filtration: step size must be positive".into(),
        ));
    }
    if !(alpha >= 0.0) || !(alpha <= 1.0) {
        return Err(Error::Invalid(
            "box_filtration: alpha must lie in [0,1]".into(),
        ));
    }
    if max_simplex_dim < 0 {
        return Err(Error::Invalid(
            "box_filtration: max_simplex_dimension must be non-negative".into(),
        ));
    }
    let dim = dimension as usize;
    let num_boxes = validate_cloud(points, dim)?;
    let count = num_boxes as usize;
    let mut out = BoxFiltration {
        complex: Complex::flag_from_edges(0, &[], 0)?,
        box_extents: Vec::new(),
        dimension,
        num_boxes,
        num_steps: 0,
        step_size,
        alpha,
        num_edges: 0,
        max_birth_step: 0,
        num_expansions: 0,
        num_descent_steps: 0,
        num_iteration_cap_hits: 0,
    };
    if count == 0 {
        return Ok(out);
    }

    let steps = step_count(points, dim, step_size, max_steps)?;
    out.num_steps = steps as i32;

    // Every box at every step, (steps + 1) * count * 2 * dim values, checked
    // before the product is formed.
    let stride = 2 * dim;
    let per_step = stride * count;
    if !extents_fit(steps, per_step) {
        return Err(Error::TooLarge(format!(
            "input too large: box_filtration: the boxes of {count} points at {} steps exceed 2^28 - 1 doubles; \
             use a larger stepSize or a smaller maxSteps",
            steps + 1
        )));
    }
    let total = (steps + 1) * per_step;
    let mut extents: Vec<f64> = Vec::new();
    let spare = if keep_extents { EXTRA_CAPACITY } else { 0 };
    if memory_phase::capacity_try_reserve!(
        extents,
        total + spare,
        (total) as u64 + (spare) as u64,
        try_reserve_exact
    )
    .is_err()
    {
        return Err(Error::TooLarge(format!(
            "input too large: box_filtration: the boxes of {count} points at {} steps do not fit in memory; \
             use a larger stepSize or a smaller maxSteps",
            steps + 1
        )));
    }
    memory_phase::capacity_resize!(extents, total, (total) as u64, 0.0);

    let mut lower = points.to_vec();
    let mut upper = points.to_vec();
    let pivot = points;
    let record = |extents: &mut [f64], step: usize, lower: &[f64], upper: &[f64]| {
        for b in 0..count {
            let at = step * per_step + b * stride;
            extents[at..at + dim].copy_from_slice(&lower[b * dim..b * dim + dim]);
            extents[at + dim..at + stride].copy_from_slice(&upper[b * dim..b * dim + dim]);
        }
    };
    record(&mut extents, 0, &lower, &upper);

    let mut problem = Problem {
        num_vars: stride,
        cap: [0.0; MAX_VARS],
        excess: Vec::new(),
    };
    let mut scratch = Scratch::default();
    let mut next_lower = lower.clone();
    let mut next_upper = upper.clone();

    for step in 1..=steps {
        let reach = step as f64 * step_size;
        for b in 0..count {
            let base = b * dim;
            // N[j] = B(V, j * pi) around the PIVOT box, open (2.1.1).
            problem.excess.clear();
            for p in 0..count {
                let at = p * dim;
                let mut inside = true;
                let mut i = 0;
                while i < dim && inside {
                    let lo = pivot[base + i] - reach;
                    let hi = pivot[base + i] + reach;
                    inside = points[at + i] > lo && points[at + i] < hi;
                    i += 1;
                }
                if !inside {
                    continue;
                }
                let mut excess = [0.0; MAX_VARS];
                for i in 0..dim {
                    let below = lower[base + i] - points[at + i];
                    let above = points[at + i] - upper[base + i];
                    excess[2 * i] = if below > 0.0 { below } else { 0.0 };
                    excess[2 * i + 1] = if above > 0.0 { above } else { 0.0 };
                }
                problem.excess.push(excess);
            }
            for i in 0..dim {
                problem.cap[2 * i] = lower[base + i] - (pivot[base + i] - reach);
                problem.cap[2 * i + 1] = (pivot[base + i] + reach) - upper[base + i];
                if !(problem.cap[2 * i] > 0.0) {
                    problem.cap[2 * i] = 0.0;
                }
                if !(problem.cap[2 * i + 1] > 0.0) {
                    problem.cap[2 * i + 1] = 0.0;
                }
            }

            let solution = solve_expansion(&problem, alpha, &mut scratch);
            out.num_expansions += 1;
            out.num_descent_steps += solution.descent_steps;
            if solution.hit_iteration_cap {
                out.num_iteration_cap_hits += 1;
            }

            for i in 0..dim {
                // Snapping to the neighbourhood face when the cap binds keeps
                // alpha = 1 exactly the l-infinity ball of radius j * pi.
                next_lower[base + i] = if solution.expansion[2 * i] >= problem.cap[2 * i] {
                    pivot[base + i] - reach
                } else {
                    lower[base + i] - solution.expansion[2 * i]
                };
                next_upper[base + i] = if solution.expansion[2 * i + 1] >= problem.cap[2 * i + 1] {
                    pivot[base + i] + reach
                } else {
                    upper[base + i] + solution.expansion[2 * i + 1]
                };
            }
        }
        core::mem::swap(&mut lower, &mut next_lower);
        core::mem::swap(&mut upper, &mut next_upper);
        record(&mut extents, step, &lower, &upper);
    }

    // Edge births: each axis closes monotonically (Lemma 2.25), so a pair is
    // born at the first step where every axis overlaps.
    let extent = |step: usize, b: usize, i: usize, up: bool| -> f64 {
        extents[step * per_step + b * stride + if up { dim + i } else { i }]
    };
    let mut edges: Vec<(u32, u32, f64)> = Vec::new();
    for a in 0..count {
        for b in a + 1..count {
            let mut born = None;
            for step in 0..=steps {
                let mut meets = true;
                let mut i = 0;
                while i < dim && meets {
                    let lo = cmax(extent(step, a, i, false), extent(step, b, i, false));
                    let hi = cmin(extent(step, a, i, true), extent(step, b, i, true));
                    meets = lo <= hi;
                    i += 1;
                }
                if meets {
                    born = Some(step);
                    break;
                }
            }
            let Some(born) = born else { continue };
            out.num_edges += 1;
            if born as i32 > out.max_birth_step {
                out.max_birth_step = born as i32;
            }
            if max_simplex_dim >= 1 {
                edges.push((a as u32, b as u32, born as f64 * step_size));
            }
        }
    }
    // By Lemma 2.24 the flag complex of the intersection graph IS the nerve.
    out.complex = Complex::flag_from_edges(count, &edges, max_simplex_dim as usize)?;
    if keep_extents {
        out.box_extents = extents;
    }
    Ok(out)
}

/// The persistence of the box filtration in one call, as the npm package's
/// `boxFiltrationPersistence(points, { stepSize, alpha, maxSteps,
/// maxSimplexDim, coeff })`: [`box_filtration`] without the extents, then
/// [`Complex::persistence`] of its complex over Z/`coeff_field`. Homology up
/// to `max_simplex_dim`. An empty complex has an empty diagram (the field is
/// still checked).
///
/// The npm options: `stepSize` is `step_size` and `alpha` is `alpha`
/// (required); `maxSteps` is `max_steps` (npm's default, the paper's m, is a
/// non-positive value here); `maxSimplexDim` is `max_simplex_dim` (default
/// 3); `coeff` is `coeff_field` (default 2); `minPersistence` (default 0) is
/// [`crate::min_persistence::keeps_pair`] applied to the pairs; `complex: true`
/// and `boxExtents` are [`box_filtration`] and [`Complex::persistence`]
/// called apart.
///
/// # Errors
///
/// Those of [`box_filtration`], then those of [`Complex::persistence`]
/// through `From<crate::Error>` (with the core's prefix).
pub fn box_filtration_persistence(
    points: &[f64],
    dimension: i32,
    step_size: f64,
    alpha: f64,
    max_steps: i32,
    max_simplex_dim: i32,
    coeff_field: i32,
) -> Result<Vec<crate::Pair>, Error> {
    let mut b = box_filtration(
        points,
        dimension,
        step_size,
        alpha,
        max_steps,
        max_simplex_dim,
        false,
    )?;
    Ok(b.complex.persistence(coeff_field)?.to_pairs())
}
#[cfg(test)]
mod native_oracles;

#[cfg(test)]
mod tests {
    /// The size limit admits exactly `MAX_EXTENT_DOUBLES` doubles at most:
    /// `(steps + 1) * per_step` up to it fits, one step more does not. A
    /// test on `>=` (an off-by-one the builder could reach only
    /// with a 2 GiB buffer) refuses the largest that fits.
    #[test]
    fn the_extent_limit_admits_its_bound() {
        for per_step in [4, 6, 12, 4 * 1000, 6 * 777, MAX_EXTENT_DOUBLES] {
            let steps = MAX_EXTENT_DOUBLES / per_step - 1;
            assert!(super::extents_fit(steps, per_step));
            assert!((steps + 1) * per_step <= MAX_EXTENT_DOUBLES);
            assert!(!super::extents_fit(steps + 1, per_step));
        }
    }

    use super::*;

    #[test]
    fn expansion_roundoff_contracts() {
        let problem = Problem {
            num_vars: 1,
            cap: [100.; MAX_VARS],
            excess: vec![],
        };
        // Slope is inside the tie guard, but the total cost of the
        // proposed 100-unit move exceeds the tolerance at the origin.
        let alpha = 1. - 5e-13;
        let mut scratch = Scratch::default();
        let start = [0.; MAX_VARS];
        let c = line_search(&problem, alpha, &start, 1, 1, &mut scratch);
        assert_eq!(c.step, 100.);
        assert_eq!(c.delta, 100. * (1. - alpha));
        assert_eq!(
            solve_expansion(&problem, alpha, &mut scratch).expansion,
            start
        );
        // Unit expansion is smaller than an ulp on either side of this site.
        let b = box_filtration(&[1e100, -1e100, 2e100, -1e100], 2, 1., 1., 1, 0, true).unwrap();
        assert_eq!(b.num_expansions, 2);
        assert_eq!(b.box_extents.len(), 16);
        assert_eq!(b.box_extents[..8], b.box_extents[8..]);
    }

    #[test]
    fn expansion_contracts() {
        let problem = Problem {
            num_vars: 0,
            cap: [0.; MAX_VARS],
            excess: vec![],
        };
        let s = solve_expansion(&problem, 0.5, &mut Scratch::default());
        assert_eq!(s.expansion, [0.; MAX_VARS]);
        assert_eq!(s.descent_steps, 0);
        assert!(!s.hit_iteration_cap);
        assert_eq!(box_count(i32::MAX as usize).unwrap(), i32::MAX);
        assert!(
            matches!(box_count(i32::MAX as usize+1),Err(Error::Invalid(m)) if m.contains("too many"))
        );
        for err in [
            crate::Error::InvalidInput("point".into()),
            crate::Error::TooLarge("edge".into()),
        ] {
            let expected = err.to_string();
            let actual = Error::from(err);
            assert_eq!(actual.to_string(), expected);
        }
        assert!(box_filtration_persistence(&PAIR, 0, 0.5, 0.5, 3, 1, 2).is_err());
        assert!(
            matches!(box_filtration_persistence(&PAIR,2,0.5,0.5,3,1,4),Err(Error::Invalid(m)) if m.contains("prime"))
        );
    }

    const PAIR: [f64; 4] = [0.0, 0.0, 1.0, 0.0];

    #[test]
    fn the_step_count_is_the_next_integer_above_the_ratio() {
        // Open neighbourhoods: extent 1 over pi = 0.5 is 2, so m = 3, not 2.
        assert_eq!(step_count(&PAIR, 2, 0.5, 0), Ok(3));
        assert_eq!(step_count(&PAIR, 2, 0.3, 0), Ok(4));
        assert_eq!(step_count(&PAIR[..2], 2, 0.5, 0), Ok(0));
        assert_eq!(step_count(&[1.0, 1.0, 1.0, 1.0], 2, 0.5, 0), Ok(0));
    }

    #[test]
    fn the_cap_applies_before_the_int_range() {
        assert_eq!(step_count(&PAIR, 2, 1e-10, 3), Ok(3));
        assert_eq!(
            step_count(&PAIR, 2, 1e-10, 0),
            Err(Error::Invalid(STEP_TOO_SMALL.into()))
        );
        // extent / pi just below 2^31 - 1: m = 2^31 - 1 is still an int.
        assert_eq!(
            step_count(&PAIR, 2, 1.0 / 2_147_483_646.5, 0),
            Ok(i32::MAX as usize)
        );
        assert_eq!(
            step_count(&PAIR, 2, 1.0 / 2_147_483_647.5, 0),
            Err(Error::Invalid(STEP_TOO_SMALL.into()))
        );
    }

    #[test]
    fn weight_one_fills_the_open_neighbourhood_up_to_its_face() {
        // alpha = 1: every box grows to the l-infinity ball of radius j * pi,
        // snapped exactly to the faces.
        let b = box_filtration(&PAIR, 2, 0.25, 1.0, 0, 1, true).unwrap();
        assert_eq!(b.num_steps, 5);
        let at = |step: usize, i: usize| &b.box_extents[step * 8 + i * 4..step * 8 + i * 4 + 4];
        assert_eq!(at(1, 0), &[-0.25, -0.25, 0.25, 0.25]);
        assert_eq!(at(2, 1), &[0.5, -0.5, 1.5, 0.5]);
        // They first meet at step 2 (0.5 + 0.5 = 1).
        assert_eq!(b.max_birth_step, 2);
        assert_eq!(b.num_iteration_cap_hits, 0);
    }

    #[test]
    fn kept_extents_leave_room_for_the_builders_numbers() {
        // Append the 10 numbers to the extents in place, avoiding a second buffer
        // of the size of the extents.
        let b = box_filtration(&PAIR, 2, 0.25, 0.5, 0, 1, true).unwrap();
        assert!(b.box_extents.capacity() >= b.box_extents.len() + EXTRA_CAPACITY);
    }

    #[test]
    fn weight_zero_keeps_the_initial_box() {
        let b = box_filtration(&PAIR, 2, 0.25, 0.0, 0, 1, true).unwrap();
        assert!(b
            .box_extents
            .chunks(4)
            .all(|c| c[0] == c[2] && c[1] == c[3]));
        assert_eq!(b.num_edges, 0);
    }
}
