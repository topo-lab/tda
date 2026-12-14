//! The planar coupled alpha complex of a two-colour cloud ([37](https://topolab.ai/tda/docs/references/#reani-and-bobrowski-2021), Definition 3.1 and Section 4.2, equation (7)): the nerve of the
//! sets `B(p, r) ∩ Vor(p, points of p's colour)`, each simplex valued by the
//! smallest squared radius at which they meet.
//!
//! The builder follows the published definition and computes in IEEE
//! binary128 arithmetic ([`binary128`]). Recorded outputs are in
//! `tests/fixtures/coupled_alpha/`.
//!
//! For each site p, its closed ball is cut by its own colour's Voronoi cell.
//! A simplex is created at `min_x max_{p in simplex} |x − p|²` over the
//! intersection of its vertices' cells. The planar convex minimizer is an
//! unconstrained minimal enclosing ball centre, a minimum on one cell
//! boundary (a projected site or a switch of the active distance), or the
//! crossing of two boundaries: every candidate is enumerated and checked
//! against every cell with a relative tolerance of 1e-12. No triangulation,
//! perturbation or flag completion.
//!
//! The output is the requested skeleton (dimension 0 to 3). Dimension 3 holds
//! the whole nerve for generic planar input; degenerate closed-cell
//! intersections can have faces of higher dimension, which are not
//! enumerated. Dimension 2 keeps the full nerve's H0 and H1 and their maps.
//! Labels are input indices, coincident points included.

pub mod binary128;

use crate::complex::{Complex, Monotonicity};
use binary128::F128;
use std::collections::HashMap;

/// At most this many points (the subsets are enumerated as 32-bit masks).
pub const POINT_LIMIT: usize = 24;

const ZERO: F128 = F128::ZERO;
const ONE: F128 = F128::ONE;
const TWO: F128 = F128::TWO;

/// 1e-12 rounded to binary128.
const TOLERANCE: F128 = F128::from_bits(0x3fd7_1979_9812_dea1_1197_f27f_0f6e_885d);

/// The two kinds of refusal.
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum CoupledAlphaError {
    /// An invalid argument or an unrepresentable squared radius.
    InvalidArgument(String),
    /// Coordinate span beyond the arithmetic's range.
    Overflow(String),
}

impl core::fmt::Display for CoupledAlphaError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            CoupledAlphaError::InvalidArgument(m) | CoupledAlphaError::Overflow(m) => {
                f.write_str(m)
            }
        }
    }
}

impl std::error::Error for CoupledAlphaError {}

/// The simplices of a coupled alpha complex as CSR arrays: the vertex ids
/// (input indices, increasing within a simplex) of simplex `k` are
/// `vertices[offsets[k]..offsets[k + 1]]`, its value `values[k]`. Simplices
/// come by dimension, then in lexicographic order of their vertex lists.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct CoupledAlphaSimplices {
    /// Vertex ids, concatenated.
    pub vertices: Vec<i32>,
    /// `len + 1` offsets into `vertices`, starting at 0.
    pub offsets: Vec<u32>,
    /// Squared-radius birth per simplex.
    pub values: Vec<f64>,
}

impl CoupledAlphaSimplices {
    /// The simplices as an explicit [`Complex`] in the documented order, with
    /// [`Monotonicity::Keep`] (the builder already raised every value to its
    /// facets', so nothing is kept above a coface).
    ///
    /// # Errors
    ///
    /// The refusals of [`Complex::from_flat_with`] (none on what
    /// [`coupled_alpha_complex_2d`] returns but [`crate::Error::TooLarge`]
    /// when memory runs out).
    pub fn complex(&self) -> Result<Complex, crate::Error> {
        Complex::from_flat_with(
            &self.vertices,
            &self.offsets,
            &self.values,
            Monotonicity::Keep,
        )
    }
}

#[derive(Clone, Copy)]
struct Point {
    x: F128,
    y: F128,
}

/// A closed half-plane `x·cx + y·cy <= b` with a unit normal `(x, y)`.
#[derive(Clone, Copy)]
struct Halfspace {
    x: F128,
    y: F128,
    b: F128,
}

#[inline]
fn distance2(a: Point, b: Point) -> F128 {
    let x = a.x - b.x;
    let y = a.y - b.y;
    x * x + y * y
}

/// The half-plane of the points at least as close to p as to q. Callers skip
/// coincident sites.
#[inline]
fn bisector(p: Point, q: Point) -> Halfspace {
    let x = q.x - p.x;
    let y = q.y - p.y;
    let length = x.hypot(y);
    Halfspace {
        x: x / length,
        y: y / length,
        b: (x * (p.x + q.x) / TWO + y * (p.y + q.y) / TWO) / length,
    }
}

/// The crossing of two boundary lines, if they are not parallel and it is finite.
#[inline]
fn intersection(a: Halfspace, b: Halfspace) -> Option<Point> {
    let determinant = a.x * b.y - a.y * b.x;
    // No angle threshold: a thin but nonparallel cell must not be discarded.
    if determinant.equals(ZERO) {
        return None;
    }
    let p = Point {
        x: (a.b * b.y - a.y * b.b) / determinant,
        y: (a.x * b.b - a.b * b.x) / determinant,
    };
    (p.x.is_finite() && p.y.is_finite()).then_some(p)
}

/// `std::max(a, b)`: `a < b ? b : a`.
#[inline]
fn max128(a: F128, b: F128) -> F128 {
    if a.lt(b) {
        b
    } else {
        a
    }
}

/// `std::min(a, b)`: `b < a ? b : a`.
#[inline]
fn min128(a: F128, b: F128) -> F128 {
    if b.lt(a) {
        b
    } else {
        a
    }
}

/// The candidate search for one simplex's birth (normalized units), with
/// the cells of its vertices.
struct Search<'a> {
    points: &'a [Point],
    simplex: &'a [usize],
    cells: Vec<Halfspace>,
    best: F128,
}

impl Search<'_> {
    /// Takes `p` if it lies in every cell (within the tolerance) and lowers
    /// the best value found. Returns whether the candidate was feasible.
    fn consider(&mut self, p: Point) -> bool {
        if !p.x.is_finite() || !p.y.is_finite() {
            return false;
        }
        for h in &self.cells {
            let ax = h.x * p.x;
            let ay = h.y * p.y;
            let tolerance = TOLERANCE * (ONE + h.b.abs() + ax.abs() + ay.abs());
            if (ax + ay).gt(h.b + tolerance) {
                return false;
            }
        }
        let mut value = ZERO;
        for &i in self.simplex {
            value = max128(value, distance2(p, self.points[i]));
            if value.ge(self.best) {
                return true;
            }
        }
        self.best = value;
        true
    }
}

/// The squared radius (normalized units) at which the cells of `simplex`
/// meet, or +∞ if they never do. For an edge also report whether its
/// midpoint lies in both cells. In that case it is a minimizer.
fn birth(points: &[Point], colors: &[u8], simplex: &[usize]) -> (F128, bool) {
    let mut cells = Vec::new();
    for &i in simplex {
        for (j, &q) in points.iter().enumerate() {
            if colors[i] != colors[j] || distance2(points[i], q).equals(ZERO) {
                continue;
            }
            cells.push(bisector(points[i], q));
        }
    }
    let mut s = Search {
        points,
        simplex,
        cells,
        best: F128::INFINITY,
    };

    let mut midpoint = false;
    // Unconstrained minima: a planar minimal enclosing ball has at most three
    // support points.
    for &i in simplex {
        s.consider(points[i]);
    }
    for i in 0..simplex.len() {
        let a = points[simplex[i]];
        for j in i + 1..simplex.len() {
            let b = points[simplex[j]];
            let feasible = s.consider(Point {
                x: (a.x + b.x) / TWO,
                y: (a.y + b.y) / TWO,
            });
            midpoint |= simplex.len() == 2 && feasible;
            for &k in &simplex[j + 1..] {
                let c = points[k];
                let bx = b.x - a.x;
                let by = b.y - a.y;
                let cx = c.x - a.x;
                let cy = c.y - a.y;
                let det = TWO * (bx * cy - by * cx);
                if det.equals(ZERO) {
                    continue;
                }
                let bb = bx * bx + by * by;
                let cc = cx * cx + cy * cy;
                s.consider(Point {
                    x: a.x + (bb * cy - by * cc) / det,
                    y: a.y + (bx * cc - bb * cx) / det,
                });
            }
        }
    }
    // On a boundary line the maximum of the quadratics is smallest at a
    // projected site or where the active distance switches. The ends of
    // feasible boundary segments come from the two-boundary loop below.
    for c in 0..s.cells.len() {
        let h = s.cells[c];
        for &i in simplex {
            let p = points[i];
            let t = h.b - h.x * p.x - h.y * p.y;
            s.consider(Point {
                x: p.x + t * h.x,
                y: p.y + t * h.y,
            });
        }
        for i in 0..simplex.len() {
            for j in i + 1..simplex.len() {
                let a = points[simplex[i]];
                let b = points[simplex[j]];
                if distance2(a, b).equals(ZERO) {
                    continue;
                }
                if let Some(p) = intersection(h, bisector(a, b)) {
                    s.consider(p);
                }
            }
        }
    }
    for i in 0..s.cells.len() {
        for j in i + 1..s.cells.len() {
            if let Some(p) = intersection(s.cells[i], s.cells[j]) {
                s.consider(p);
            }
        }
    }
    (s.best, midpoint)
}

/// A halfway value can move to the wrong side of a rounding boundary
/// when divided by the span and multiplied back, even in binary128.
/// Round the squared half-length once from the original coordinates.
fn midpoint_radius_squared(coords: &[f64], edge: &[usize]) -> f64 {
    use crate::geometry::power_sphere::{squared_radius_scaled, WeightedPoint};
    let site = |i: usize| WeightedPoint {
        p: [coords[2 * i], coords[2 * i + 1], 0.],
        w: 0.,
    };
    squared_radius_scaled(&[site(edge[0]), site(edge[1])], 0)
}

/// `std::to_string(double)`: C's `%f`.
fn c_fixed(x: f64) -> String {
    if x.is_nan() {
        if x.is_sign_negative() { "-nan" } else { "nan" }.to_string()
    } else if x.is_infinite() {
        if x < 0.0 { "-inf" } else { "inf" }.to_string()
    } else {
        format!("{x:.6}")
    }
}

/// The coupled alpha complex of the planar points `coords` (`[x, y]` per
/// point) with one colour per point (exactly 0 or 1), simplices of squared
/// radius at most `max_squared_radius` (inclusive; 0 is a real cutoff,
/// +∞ keeps everything) up to dimension `max_simplex_dimension` (0 to 3).
///
/// Values: a vertex is created at 0; a simplex at its birth in binary128,
/// rounded to the nearest double and raised to the largest value of its
/// facets (so the complex is monotone). A simplex whose facet is missing
/// (empty intersection or cut off) is missing too.
/// If a nonzero squared radius rounds to zero or a squared radius overflows,
/// a [`CoupledAlphaError::InvalidArgument`] is raised. Rescale the points by
/// a factor and the cutoff by its square.
/// At the limits of the double range a feasible edge midpoint uses
/// the exact squared half-length.
pub fn coupled_alpha_complex_2d(
    coords: &[f64],
    colors: &[f64],
    max_squared_radius: f64,
    max_simplex_dimension: i32,
) -> Result<CoupledAlphaSimplices, CoupledAlphaError> {
    let invalid = |m: &str| {
        Err(CoupledAlphaError::InvalidArgument(format!(
            "coupled_alpha_complex_2d: {m}"
        )))
    };
    for (i, &c) in colors.iter().enumerate() {
        if c != 0.0 && c != 1.0 {
            return invalid(&format!(
                "colors must be 0 or 1, got {} at point {i}",
                c_fixed(c)
            ));
        }
    }
    if coords.len() % 2 != 0 || colors.len() != coords.len() / 2 {
        return invalid("expected [x,y] per binary color");
    }
    if colors.len() > POINT_LIMIT {
        return invalid("at most 24 labelled points");
    }
    if max_squared_radius.is_nan() || max_squared_radius < 0.0 {
        return invalid("squared radius must be non-negative");
    }
    if !(0..=3).contains(&max_simplex_dimension) {
        return invalid("skeleton dimension must be 0..3");
    }
    if coords.iter().any(|x| !x.is_finite()) {
        return invalid("coordinates must be finite");
    }
    let colors: Vec<u8> = memory_phase::capacity_collect!(colors.iter().map(|&c| c as u8));
    let n = colors.len();
    let mut out = CoupledAlphaSimplices {
        offsets: vec![0],
        ..Default::default()
    };
    if n == 0 {
        return Ok(out);
    }

    // Translate and scale to unit size before subtracting squared norms; the
    // emitted radii keep the original scale. The tolerance is relative to
    // these units.
    let mut lo_x = F128::from_f64(coords[0]);
    let mut hi_x = lo_x;
    let mut lo_y = F128::from_f64(coords[1]);
    let mut hi_y = lo_y;
    for i in 0..n {
        let x = F128::from_f64(coords[2 * i]);
        let y = F128::from_f64(coords[2 * i + 1]);
        lo_x = min128(lo_x, x);
        hi_x = max128(hi_x, x);
        lo_y = min128(lo_y, y);
        hi_y = max128(hi_y, y);
    }
    let scale = max128(hi_x - lo_x, hi_y - lo_y);
    // The endpoints are finite binary64 numbers. Even the widest
    // span, twice f64::MAX, is below 2^1025 and fits in binary128.
    debug_assert!(scale.is_finite());
    let divisor = if scale.equals(ZERO) { ONE } else { scale };
    let cx = lo_x + (hi_x - lo_x) / TWO;
    let cy = lo_y + (hi_y - lo_y) / TWO;
    let normalize = |cx: F128, cy: F128| -> Vec<Point> {
        memory_phase::capacity_collect!((0..n).map(|i| Point {
            x: (F128::from_f64(coords[2 * i]) - cx) / divisor,
            y: (F128::from_f64(coords[2 * i + 1]) - cy) / divisor,
        }))
    };
    let points = normalize(cx, cy);

    let mut births: HashMap<u32, f64> = HashMap::new();
    let mut simplex: Vec<usize> = memory_phase::capacity_vec!(4, 4u64);
    for size in 1..=n.min(max_simplex_dimension as usize + 1) {
        // Every `size`-subset in lexicographic order, as index lists.
        simplex.clear();
        simplex.extend(0..size);
        loop {
            let mask = simplex.iter().fold(0u32, |m, &i| m | 1 << i);
            let mut emitted = true;
            let mut face_max = 0.0f64;
            if size > 1 {
                for &i in &simplex {
                    match births.get(&(mask & !(1 << i))) {
                        // `std::max(face_max, face)`.
                        Some(&face) => face_max = if face_max < face { face } else { face_max },
                        None => {
                            emitted = false; // an impossible or cut-off face
                            break;
                        }
                    }
                }
            }
            if emitted {
                let (mut normalized, mut midpoint) = birth(&points, &colors, &simplex);
                // A distant point can make the translation erase a short
                // edge even in binary128. Recompute around one endpoint.
                if size > 1 && normalized.equals(ZERO) {
                    let first = 2 * simplex[0];
                    if simplex[1..]
                        .iter()
                        .any(|&i| coords[2 * i..2 * i + 2] != coords[first..first + 2])
                    {
                        let local = normalize(
                            F128::from_f64(coords[first]),
                            F128::from_f64(coords[first + 1]),
                        );
                        (normalized, midpoint) = birth(&local, &colors, &simplex);
                    }
                }
                // Not finite: the cells never meet.
                if normalized.is_finite() {
                    let physical = normalized * divisor * divisor;
                    let mut rounded = physical.to_f64();
                    if midpoint && (rounded <= f64::MIN_POSITIVE || rounded >= f64::MAX) {
                        rounded = midpoint_radius_squared(coords, &simplex);
                    }
                    if !rounded.is_finite() {
                        return invalid(crate::alpha::OVERFLOW);
                    }
                    if rounded == 0.0 && !normalized.equals(ZERO) {
                        return invalid(crate::alpha::UNDERFLOW);
                    }
                    let value = face_max.max(rounded);
                    if value <= max_squared_radius {
                        births.insert(mask, value);
                        out.vertices.extend(simplex.iter().map(|&i| i as i32));
                        out.offsets.push(out.vertices.len() as u32);
                        out.values.push(value);
                    }
                }
            }
            // The next subset in lexicographic order.
            let mut k = size;
            while k > 0 && simplex[k - 1] == n - size + k - 1 {
                k -= 1;
            }
            if k == 0 {
                break;
            }
            simplex[k - 1] += 1;
            for t in k..size {
                simplex[t] = simplex[t - 1] + 1;
            }
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn nonfinite_candidates_cannot_supersede_a_feasible_center() {
        let origin = Point { x: ZERO, y: ZERO };
        let mut search = Search {
            points: &[origin],
            simplex: &[0],
            // The origin lies on the feasible side of x <= 1.
            cells: vec![Halfspace {
                x: ONE,
                y: ZERO,
                b: ONE,
            }],
            best: F128::INFINITY,
        };
        assert!(search.consider(Point { x: ONE, y: ZERO }));
        assert!(!search.consider(Point {
            x: F128::INFINITY,
            y: ZERO
        }));
        assert!(!search.consider(Point {
            x: ZERO,
            y: F128::INFINITY
        }));
        // An equal-distance witness is still feasible. A point
        // outside the cell cannot replace the current minimum.
        assert!(search.consider(Point { x: ZERO, y: ONE }));
        assert!(!search.consider(Point { x: TWO, y: ZERO }));
        assert!(search.best.equals(ONE));
        assert!(search.consider(origin));
        assert!(search.best.equals(ZERO));
    }
}
#[test]
fn coupled_span_contracts_extreme_finite_sites_and_invalid_candidates() {
    let huge = F128::from_f64(f64::MAX);
    let span = huge - F128::from_f64(-f64::MAX);
    assert!(span.is_finite() && span.gt(huge));
    assert!((span / TWO).equals(huge));
    let origin = Point { x: ZERO, y: ZERO };
    let mut search = Search {
        points: &[origin],
        simplex: &[0],
        cells: vec![],
        best: ONE,
    };
    for p in [
        Point {
            x: F128::INFINITY,
            y: ZERO,
        },
        Point {
            x: ZERO,
            y: F128::from_f64(f64::NAN),
        },
    ] {
        search.consider(p);
        assert!(search.best.equals(ONE));
    }
    search.consider(origin);
    assert!(search.best.equals(ZERO));
}
