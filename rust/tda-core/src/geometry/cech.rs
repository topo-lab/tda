//! The full Čech complex in any dimension and its value rule.
//! Recorded outputs are in `tests/fixtures/{cech_dcech,geometry_witness}/`;
//! bindings are in `rust/tda-wasm/src/api/geometry.rs`.
//!
//! A simplex enters iff the radius of the smallest ball enclosing its
//! vertices is `<= max_radius`; its value is that radius (not squared).
//! Construction: the proximity graph (all pairs, edge value `0.5 * |a - b|`),
//! then clique expansion level by level ([`super::nerve`]).
//!
//! The value rule (GUDHI's `assign_MEB_filtration`, `MEB_filtration.h`, MIT,
//! on the Rust core's enclosing-ball code; justified from the definition
//! of the smallest enclosing ball): for a simplex `s` and a vertex `v` of
//! it, if `v` lies in the ball of `s` without `v`, that ball is the ball of
//! `s`; otherwise every vertex is on the boundary of the ball of `s`. So
//!
//! 1. the facets are tried in a fixed order, the one without the largest
//!    vertex first (the expansion parent), then without the next largest, ...,
//!    and the first whose ball contains the opposite vertex gives its ball,
//!    copied;
//! 2. otherwise the ball is computed from the vertices.
//!
//! **Points in dimension 1 to 4**: the
//! containment test of rule 1 is exact and rule 2 is the circumscribed ball
//! of the simplex, whose radius is within 2^-44 of the exact one
//! ([`super::circumball`], which states the contract). In
//! **dimension 5 and up**, the test has a relative slack of 1e-10 and rule
//! 2 runs Welzl's algorithm ([`super::ball`]) on the vertices in
//! lexicographic order of their coordinates (ties to the smaller id), with
//! the radius `sqrt(max(r2, 0))` (`std::max`); no accuracy is stated
//! there.
//!
//! The value of a kept simplex is raised to the largest value of its facets
//! (GUDHI's `make_filtration_non_decreasing`): equal balls computed from
//! different subsets can round apart, and the raise keeps the complex a
//! filtration (a raised value stays within the contract: the exact radii are
//! monotone). A candidate with a facet that was not kept is never computed.
//!
//! [`ball_values`] applies the same rule to a complex given as levels with
//! facet tables (the Delaunay–Čech complex), so a simplex of both complexes
//! gets the same value bit for bit.
//!
//! [`cech_persistence`] is the persistence of the Čech complex in one call,
//! as the npm package's `cechPersistence`: for points in dimension 1 to 3 on
//! the Delaunay–Čech complex. Its diagram agrees with the full Čech diagram
//! below `max_simplex_dimension` ([`persistence_complex`]).

use super::circumball::{self, Ball};
use super::nerve::{
    self, BudgetExceeded, Certificate, Closure, Cutoff, Edges, Facet, InheritFrom, Nerve,
    NerveOptions, NerveRule,
};
use super::{ball, cpp_max, dist2, restore_length, scaled_points, VALUE_OVERFLOW, VALUE_UNDERFLOW};
use crate::alpha::{delaunay_cech_bulk, Bulk};
use crate::complex::{too_many, Complex, Monotonicity, MAX_SIMPLICES};
use crate::grow;
use crate::persistence::Diagram;
use crate::{Error, Pair};

/// `detail_cech::ball_contains`: the containment test of [`super::ball`] on
/// a center and a squared radius.
#[inline(always)]
pub fn ball_contains(center: &[f64], r2: f64, p: &[f64]) -> bool {
    let d2 = dist2(p, center);
    d2 <= r2 + 1e-10 * (d2 + r2.abs())
}

/// The ball of the edge `{a, b}`: writes the midpoint, returns
/// `(radius, r2)` = `(0.5 * |a - b|, |a - b|^2 / 4)` (the radius is the square
/// root of `r2` bit for bit: division by 4 and the square root commute
/// exactly).
#[inline]
pub fn edge_ball(a: &[f64], b: &[f64], center: &mut [f64]) -> (f64, f64) {
    let d2 = dist2(a, b);
    for (c, (x, y)) in center.iter_mut().zip(a.iter().zip(b)) {
        *c = 0.5 * (x + y);
    }
    (0.5 * d2.sqrt(), d2 / 4.0)
}

/// Reusable buffers of [`simplex_ball`].
#[derive(Clone, Debug, Default)]
pub struct BallScratch {
    ids: Vec<u32>,
    points: Vec<f64>,
}

/// Rule (2): the ball of the vertices `s` from scratch, the points in
/// lexicographic order of their coordinates (ties to the smaller id). Writes
/// the center, returns `r2`. Coordinates must not be NaN (a NaN coordinate
/// has no edge, so no simplex of the builders reaches here with one).
fn ball_from_scratch(
    points: &[f64],
    dim: usize,
    s: &[u32],
    center: &mut [f64],
    scratch: &mut BallScratch,
) -> f64 {
    let point = |v: u32| &points[v as usize * dim..(v as usize + 1) * dim];
    let before = |a: u32, b: u32| {
        let (pa, pb) = (point(a), point(b));
        for d in 0..dim {
            if pa[d] != pb[d] {
                return pa[d] < pb[d];
            }
        }
        a < b
    };
    // `before` is a strict total order, so the sorted order is unique; an
    // insertion sort cannot fail on any comparator.
    let ids = &mut scratch.ids;
    ids.clear();
    ids.extend_from_slice(s);
    for i in 1..ids.len() {
        let v = ids[i];
        let mut j = i;
        while j > 0 && before(v, ids[j - 1]) {
            ids[j] = ids[j - 1];
            j -= 1;
        }
        ids[j] = v;
    }
    scratch.points.clear();
    for &v in ids.iter() {
        scratch.points.extend_from_slice(point(v));
    }
    // Dimension 5 and up only (1 to 4 take `circumball`), where
    // `min_enclosing_ball` runs this same vector form.
    ball::min_enclosing_ball_generic(&scratch.points, dim, center)
}

/// `detail_cech::simplex_ball` on the simplex `s` (ascending, at least 3
/// vertices): `facet_ball(j)` gives the center and squared radius of the
/// facet omitting `s[j]`, or `None`. Facets are tried for `j = m - 1` down
/// to 0 (rule 1), else rule (2). Writes the center; returns
/// `(radius, r2)` with `radius = sqrt(max(r2, 0))`.
pub fn simplex_ball<'f>(
    points: &[f64],
    dim: usize,
    s: &[u32],
    mut facet_ball: impl FnMut(usize) -> Option<(&'f [f64], f64)>,
    center: &mut [f64],
    scratch: &mut BallScratch,
) -> (f64, f64) {
    for j in (0..s.len()).rev() {
        if let Some((fc, fr2)) = facet_ball(j) {
            let p = &points[s[j] as usize * dim..(s[j] as usize + 1) * dim];
            if ball_contains(fc, fr2, p) {
                center.copy_from_slice(fc);
                return (cpp_max(fr2, 0.0).sqrt(), fr2);
            }
        }
    }
    let r2 = ball_from_scratch(points, dim, s, center, scratch);
    (cpp_max(r2, 0.0).sqrt(), r2)
}

/// The Čech value rule as a [`NerveRule`]: the witness of a simplex is its
/// ball, `dim` center coordinates then the squared radius.
struct CechRule<'a> {
    points: &'a [f64],
    dim: usize,
    scratch: BallScratch,
}

impl NerveRule for CechRule<'_> {
    fn witness_len(&self) -> usize {
        self.dim + 1
    }

    #[inline]
    fn covers(&mut self, facet: &Facet<'_>, opposite: u32) -> bool {
        let dim = self.dim;
        let p = &self.points[opposite as usize * dim..(opposite as usize + 1) * dim];
        ball_contains(&facet.witness[..dim], facet.witness[dim], p)
    }

    #[inline]
    fn inherit(&mut self, facet: &Facet<'_>, witness: &mut [f64]) -> Certificate {
        witness.copy_from_slice(facet.witness);
        let radius = cpp_max(facet.witness[self.dim], 0.0).sqrt();
        Certificate {
            value: radius,
            upper: radius,
        }
    }

    fn solve(&mut self, simplex: &[u32], witness: &mut [f64]) -> Certificate {
        let dim = self.dim;
        let (center, r2) = witness.split_at_mut(dim);
        r2[0] = ball_from_scratch(self.points, dim, simplex, center, &mut self.scratch);
        let radius = cpp_max(r2[0], 0.0).sqrt();
        Certificate {
            value: radius,
            upper: radius,
        }
    }
}

/// The value rule in dimension `D` (1 to 4) on [`circumball`]: the witness
/// of a simplex is its [`Ball`].
struct ExactRule<'a, const D: usize> {
    points: &'a [f64],
    /// The largest facet radius among the facets tried for the current
    /// candidate, and its error bound (for [`circumball::snap_to_facet`]).
    top: f64,
    top_err: f64,
}

impl<const D: usize> NerveRule for ExactRule<'_, D> {
    fn witness_len(&self) -> usize {
        Ball::<D>::WITNESS_LEN
    }

    #[inline]
    fn covers(&mut self, facet: &Facet<'_>, opposite: u32) -> bool {
        let b = Ball::<D>::read(facet.witness);
        if b.radius > self.top {
            (self.top, self.top_err) = (b.radius, b.radius_error_bound);
        }
        circumball::contains(self.points, &b, opposite)
    }

    #[inline]
    fn inherit(&mut self, facet: &Facet<'_>, witness: &mut [f64]) -> Certificate {
        self.top = f64::NEG_INFINITY;
        witness.copy_from_slice(facet.witness);
        let radius = Ball::<D>::read(facet.witness).radius;
        Certificate {
            value: radius,
            upper: radius,
        }
    }

    /// Called after every facet was tried (`InheritFrom::Facets` with
    /// `Closure::BeforeValue`): `top` is the largest facet radius.
    fn solve(&mut self, simplex: &[u32], witness: &mut [f64]) -> Certificate {
        let b = circumball::circumscribed::<D>(self.points, simplex, self.top, self.top_err);
        self.top = f64::NEG_INFINITY;
        b.write(witness);
        Certificate {
            value: b.radius,
            upper: b.radius,
        }
    }
}

fn check_radius(radius: f64, a: &[f64], b: &[f64]) -> Result<(), Error> {
    if !radius.is_finite() {
        return Err(Error::InvalidInput(VALUE_OVERFLOW.into()));
    }
    if radius == 0.0 && a != b {
        return Err(Error::InvalidInput(VALUE_UNDERFLOW.into()));
    }
    Ok(())
}

fn budget(limit: usize) -> Error {
    Error::TooLarge(format!(
        "cech_complex: more than {limit} simplices; use a smaller maxRadius or maxSimplexDim"
    ))
}

/// The edges of the full Čech complex in dimension `D` (1 to 4) and its
/// expansion.
fn exact_nerve<const D: usize>(
    points: &[f64],
    max_radius: f64,
    max_dimension: usize,
    max_simplices: usize,
) -> Result<Nerve, Error> {
    let n = points.len() / D;
    let wlen = Ball::<D>::WITNESS_LEN;
    let (mut u, mut v, mut values, mut witnesses) =
        (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    if max_dimension >= 1 {
        let mut w = memory_phase::capacity_repeat!(0.0f64, wlen, (wlen) as u64);
        // The edges' balls are read by the triangles only.
        let certified = max_dimension >= 2;
        for i in 0..n {
            let pi = &points[i * D..(i + 1) * D];
            for j in i + 1..n {
                // A certified edge above the cutoff needs no ball.
                let d2 = dist2(pi, &points[j * D..(j + 1) * D]);
                if (EDGE_CERTIFIED_LO..=EDGE_CERTIFIED_HI).contains(&d2)
                    && !(0.5 * d2.sqrt() <= max_radius)
                {
                    continue;
                }
                let b = circumball::edge_ball::<D>(points, i as u32, j as u32);
                check_radius(b.radius, pi, &points[j * D..(j + 1) * D])?;
                if b.radius <= max_radius {
                    edge_budget(n, u.len(), max_simplices).map_err(|b| budget(b.limit))?;
                    grow::push(&mut u, i as u32);
                    grow::push(&mut v, j as u32);
                    grow::push(&mut values, b.radius);
                    if certified {
                        b.write(&mut w);
                        grow::extend(&mut witnesses, &w);
                    }
                }
            }
        }
    }
    let edges = Edges {
        u: &u,
        v: &v,
        values: &values,
        uppers: &values,
        witnesses: &witnesses,
    };
    let mut rule = ExactRule::<D> {
        points,
        top: f64::NEG_INFINITY,
        top_err: 0.0,
    };
    let opts = NerveOptions {
        max_dimension,
        max_simplices,
        inherit_from: InheritFrom::Facets,
        closure: Closure::BeforeValue,
        cutoff: Cutoff::AtMost(max_radius),
    };
    let nerve = nerve::expand(n, &edges, &mut rule, &opts).map_err(|b| budget(b.limit))?;
    if nerve
        .levels
        .iter()
        .skip(2)
        .flat_map(|l| &l.values)
        .any(|v| !v.is_finite())
    {
        return Err(Error::InvalidInput(VALUE_OVERFLOW.into()));
    }
    Ok(nerve)
}

/// Refuses one more edge when the `n` vertices and the `edges` kept so far
/// already make `max_simplices` simplices ([`nerve::expand`]'s budget,
/// applied before the edge list grows past it).
#[inline]
fn edge_budget(n: usize, edges: usize, max_simplices: usize) -> Result<(), BudgetExceeded> {
    if n + edges >= max_simplices {
        Err(BudgetExceeded {
            limit: max_simplices,
        })
    } else {
        Ok(())
    }
}

/// The squared lengths at which [`circumball::edge_ball`]'s radius is
/// `0.5 * sqrt(d2)` (2^-1000 to 2^1000).
const EDGE_CERTIFIED_LO: f64 = 9.332636185032189e-302;
const EDGE_CERTIFIED_HI: f64 = 1.0715086071862673e301;

/// Every vertex set whose smallest enclosing ball
/// has radius `<= max_radius`, closed under faces, up to
/// `max_simplex_dimension`, as a [`Nerve`] (vertices, then each dimension in
/// lexicographic order).
///
/// Refusals, in order: `dim` 0, a points
/// length not a multiple of `dim`, `max_radius <= 0` (a NaN passes and keeps
/// no edge), a negative `max_simplex_dimension`; more than `max_simplices`
/// simplices is [`Error::TooLarge`].
/// If a nonzero radius rounds to zero or a radius overflows, an
/// [`Error::InvalidInput`] is raised. Rescale the points and the cutoff by
/// the same factor.
pub fn cech_complex(
    points: &[f64],
    dim: usize,
    max_radius: f64,
    max_simplex_dimension: i32,
    max_simplices: usize,
) -> Result<Nerve, Error> {
    #[cfg(target_arch = "wasm32")]
    memory_phase::set(6);
    if dim == 0 {
        return Err(Error::InvalidInput(
            "cech_complex: dim must be positive".into(),
        ));
    }
    if points.len() % dim != 0 {
        return Err(Error::InvalidInput(
            "cech_complex: points length must be a multiple of dim".into(),
        ));
    }
    if max_radius <= 0.0 {
        return Err(Error::InvalidInput(
            "cech_complex: max_radius must be positive".into(),
        ));
    }
    if max_simplex_dimension < 0 {
        return Err(Error::InvalidInput(
            "cech_complex: max_simplex_dimension must be non-negative".into(),
        ));
    }
    let n = points.len() / dim;
    let max_dimension = max_simplex_dimension as usize;
    let budget = || budget(max_simplices);
    if (1..=circumball::MAX_DIM).contains(&dim) {
        if max_dimension >= 1 && n > max_simplices {
            return Err(budget());
        }
        return match dim {
            1 => exact_nerve::<1>(points, max_radius, max_dimension, max_simplices),
            2 => exact_nerve::<2>(points, max_radius, max_dimension, max_simplices),
            3 => exact_nerve::<3>(points, max_radius, max_dimension, max_simplices),
            _ => exact_nerve::<4>(points, max_radius, max_dimension, max_simplices),
        };
    }

    // Welzl uses squared distances. Change units before squaring and
    // restore radii once, including at the subnormal boundary.
    if max_dimension > 0 {
        if let Some((scaled, exponent)) = scaled_points(points)? {
            let mut cutoff = libm::scalbn(max_radius, -exponent);
            if cutoff == 0.0 {
                cutoff = f64::from_bits(1);
            }
            let mut nerve =
                cech_complex(&scaled, dim, cutoff, max_simplex_dimension, max_simplices)?;
            for level in &mut nerve.levels {
                for value in &mut level.values {
                    *value = restore_length(*value, exponent)?;
                }
            }
            return Ok(nerve);
        }
    }
    // The proximity graph: pairs i < j with |p_i - p_j| / 2 <= max_radius,
    // in lexicographic order, with their balls.
    let (mut u, mut v, mut values, mut witnesses) =
        (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    if max_dimension >= 1 {
        if n > max_simplices {
            return Err(budget());
        }
        let mut center = memory_phase::capacity_repeat!(0.0f64, dim, (dim) as u64);
        let certified = max_dimension >= 2;
        for i in 0..n {
            let pi = &points[i * dim..(i + 1) * dim];
            for j in i + 1..n {
                let (half, r2) = edge_ball(pi, &points[j * dim..(j + 1) * dim], &mut center);
                check_radius(half, pi, &points[j * dim..(j + 1) * dim])?;
                if half <= max_radius {
                    edge_budget(n, u.len(), max_simplices).map_err(|_| budget())?;
                    grow::push(&mut u, i as u32);
                    grow::push(&mut v, j as u32);
                    grow::push(&mut values, half);
                    if certified {
                        grow::extend(&mut witnesses, &center);
                        grow::push(&mut witnesses, r2);
                    }
                }
            }
        }
    }
    let edges = Edges {
        u: &u,
        v: &v,
        values: &values,
        uppers: &values,
        witnesses: &witnesses,
    };
    let mut rule = CechRule {
        points,
        dim,
        scratch: BallScratch::default(),
    };
    let opts = NerveOptions {
        max_dimension,
        max_simplices,
        inherit_from: InheritFrom::Facets,
        closure: Closure::BeforeValue,
        cutoff: Cutoff::AtMost(max_radius),
    };
    nerve::expand(n, &edges, &mut rule, &opts).map_err(|_| budget())
}

/// The checks of the Čech entry points on their arguments, in order:
/// `dimension` positive, `len` a multiple of it, at least 2 points,
/// `max_radius > 0` (NaN passes), `max_simplex_dimension >= 0`. Returns the
/// number of points.
pub fn check(
    len: usize,
    dimension: i32,
    max_radius: f64,
    max_simplex_dimension: i32,
) -> Result<usize, Error> {
    if dimension <= 0 {
        return Err(Error::InvalidInput(format!(
            "Dimension must be positive, got {dimension}"
        )));
    }
    let dim = dimension as usize;
    if len % dim != 0 {
        return Err(Error::InvalidInput(format!(
            "Points length must be multiple of dimension, got {len} points with dimension {dimension}"
        )));
    }
    let n = len / dim;
    if n < 2 {
        return Err(Error::InvalidInput(format!(
            "Need at least 2 points for Čech complex, got {n}"
        )));
    }
    if max_radius <= 0.0 {
        return Err(Error::InvalidInput(
            "cech_complex: max_radius must be positive".into(),
        ));
    }
    if max_simplex_dimension < 0 {
        return Err(Error::InvalidInput(
            "cech_complex: max_simplex_dimension must be non-negative".into(),
        ));
    }
    Ok(n)
}

/// The full Čech complex as the module's `cechComplex` builds it: [`check`],
/// then [`cech_complex`] with the explicit complex's limit
/// ([`MAX_SIMPLICES`]) as its budget, refused while it is built
/// ([`Error::TooLarge`], "the Čech complex would have more than ..."), then
/// the explicit complex in the documented order. Refusals carry no prefix; the explicit complex's own refusals (none can
/// occur on the builder's output) carry `invalid input: ` in front.
pub fn cech_complex_checked(
    points: &[f64],
    dimension: i32,
    max_radius: f64,
    max_simplex_dimension: i32,
) -> Result<Complex, Error> {
    check(points.len(), dimension, max_radius, max_simplex_dimension)?;
    let nerve = cech_complex(
        points,
        dimension as usize,
        max_radius,
        max_simplex_dimension,
        MAX_SIMPLICES,
    )
    .map_err(checked_refusal)?;
    complex_of(&nerve)
}

fn checked_refusal(error: Error) -> Error {
    match error {
        Error::TooLarge(_) => too_many("the Čech complex", MAX_SIMPLICES + 1),
        e => e,
    }
}

/// A builder's nerve as an explicit complex (simplices in the order found;
/// [`Monotonicity::Keep`]), with the explicit path's own refusal prefixes.
pub(crate) fn complex_of(nerve: &Nerve) -> Result<Complex, Error> {
    let count = nerve.len();
    let total: usize = nerve.levels.iter().map(|l| l.vertices.len()).sum();
    crate::complex::check_vertex_entries(total)?;
    let mut vertices = memory_phase::capacity_vec!(total, (total) as u64);
    let mut offsets = memory_phase::capacity_vec!(count + 1, (count) as u64 + 1u64);
    let mut values = memory_phase::capacity_vec!(count, (count) as u64);
    offsets.push(0u32);
    for level in &nerve.levels {
        for (row, &value) in level.vertices.chunks_exact(level.width).zip(&level.values) {
            vertices.extend(row.iter().map(|&x| x as i32));
            offsets.push(vertices.len() as u32);
            values.push(value);
        }
    }
    Complex::from_flat_with(&vertices, &offsets, &values, Monotonicity::Keep)
        .map_err(super::explicit_error)
}

/// One dimension of a complex whose values [`ball_values`] computes:
/// `simplices` holds `d + 1` ascending vertex ids per simplex, `facets` the
/// `d + 1` facet indices into the level below (facet `j` omits vertex `j`;
/// unused for edges), `values` receives the radii.
#[derive(Debug)]
pub struct BallLevel<'a> {
    /// Vertex ids, `d + 1` per simplex.
    pub simplices: &'a [u32],
    /// Facet indices into the level below, `d + 1` per simplex (`d >= 2`).
    pub facets: &'a [u32],
    /// One value per simplex, written.
    pub values: &'a mut [f64],
}

/// The Čech value rule over a given complex, dimension by dimension:
/// an edge's ball is its diametral ball, a higher simplex's from its facets' balls, by
/// [`circumball::simplex_ball`] in dimension 1 to 4 (the values of
/// [`cech_complex`], within the contract of [`circumball`]) and by
/// [`simplex_ball`] above. `levels[0]` stands for dimension 1. No monotonicity repair
/// (the caller's). Refuses arrays of inconsistent lengths or out-of-range
/// ids, and nonzero radii that round to zero or infinity.
pub fn ball_values(points: &[f64], dim: usize, levels: &mut [BallLevel<'_>]) -> Result<(), Error> {
    let bad = |m: &str| Err(Error::InvalidInput(format!("ball_values: {m}")));
    if dim == 0 || points.len() % dim != 0 {
        return bad("points length must be a positive multiple of dim");
    }
    let n = points.len() / dim;
    let mut lower_count = n;
    for (k, level) in levels.iter().enumerate() {
        let m = k + 2;
        let count = level.values.len();
        if level.simplices.len() != count * m || (k > 0 && level.facets.len() != count * m) {
            return bad("simplices, facets and values of a dimension must agree in length");
        }
        if level.simplices.iter().any(|&v| v as usize >= n) {
            return bad("vertex id out of range");
        }
        if k > 0 && level.facets.iter().any(|&f| f as usize >= lower_count) {
            return bad("facet index out of range");
        }
        lower_count = count;
    }
    match dim {
        1 => values_exact::<1>(points, levels),
        2 => values_exact::<2>(points, levels),
        3 => values_exact::<3>(points, levels),
        4 => values_exact::<4>(points, levels),
        _ => {
            if let Some((scaled, exponent)) = scaled_points(points)? {
                ball_values(&scaled, dim, levels)?;
                for level in levels {
                    for v in &mut *level.values {
                        *v = restore_length(*v, exponent)?;
                    }
                }
                return Ok(());
            }
            values_any(points, dim, levels)
        }
    }
    let point = |i: u32| &points[i as usize * dim..(i as usize + 1) * dim];
    for (k, level) in levels.iter().enumerate() {
        for (row, &v) in level.simplices.chunks_exact(k + 2).zip(&*level.values) {
            check_radius(v, point(row[0]), point(row[1]))?;
        }
    }
    Ok(())
}

/// [`ball_values`] in dimension `D` (1 to 4) on [`circumball`]: the same
/// rule, the same order of facets, the balls of the full Čech builder. A ball
/// is kept only for a simplex above it that reads it: not an edge's, nor one
/// of the last level.
fn values_exact<const D: usize>(points: &[f64], levels: &mut [BallLevel<'_>]) {
    let end = levels.len();
    let mut lower: Vec<Ball<D>> = Vec::new();
    for (k, level) in levels.iter_mut().enumerate() {
        let m = k + 2;
        let count = level.values.len();
        let mut balls = Vec::new();
        let kept = 0 < k && k + 1 < end;
        if kept {
            memory_phase::capacity_reserve!(balls, count, (count) as u64, reserve);
        }
        for (i, value) in level.values.iter_mut().enumerate() {
            let row = &level.simplices[i * m..(i + 1) * m];
            let of_facet = |j: usize| match *row {
                [a, b, c] => {
                    let (a, b) = [(b, c), (a, c), (a, b)][j];
                    circumball::edge_ball(points, a, b)
                }
                _ => lower[level.facets[i * m + j] as usize],
            };
            let ball: Option<Ball<D>> = match *row {
                [a, b] => Some(circumball::edge_ball(points, a, b)),
                [a, b, c] => circumball::triangle_ball(points, [a, b, c]),
                _ => None,
            };
            let ball = ball.unwrap_or_else(|| circumball::simplex_ball(points, row, of_facet));
            *value = ball.radius;
            if kept {
                balls.push(ball);
            }
        }
        lower = balls;
    }
}

/// [`ball_values`] in dimension 5 and up, on slices: Welzl, containment
/// with a relative slack of 1e-10.
fn values_any(points: &[f64], dim: usize, levels: &mut [BallLevel<'_>]) {
    let point = |v: u32| &points[v as usize * dim..(v as usize + 1) * dim];
    let mut centers: Vec<f64> = Vec::new();
    let mut r2s: Vec<f64> = Vec::new();
    let mut lower_centers: Vec<f64> = Vec::new();
    let mut lower_r2s: Vec<f64> = Vec::new();
    let mut scratch = BallScratch::default();
    for (k, level) in levels.iter_mut().enumerate() {
        let m = k + 2;
        let count = level.values.len();
        core::mem::swap(&mut lower_centers, &mut centers);
        core::mem::swap(&mut lower_r2s, &mut r2s);
        centers.clear();
        memory_phase::capacity_resize!(centers, count * dim, (count) as u64 * (dim) as u64, 0.0);
        r2s.clear();
        memory_phase::capacity_resize!(r2s, count, (count) as u64, 0.0);
        for i in 0..count {
            let row = &level.simplices[i * m..(i + 1) * m];
            let center = &mut centers[i * dim..(i + 1) * dim];
            if m == 2 {
                let (radius, r2) = edge_ball(point(row[0]), point(row[1]), center);
                level.values[i] = radius;
                r2s[i] = r2;
            } else {
                let facets = &level.facets[i * m..(i + 1) * m];
                let (lc, lr) = (&lower_centers, &lower_r2s);
                let (radius, r2) = simplex_ball(
                    points,
                    dim,
                    row,
                    |j| {
                        let f = facets[j] as usize;
                        Some((&lc[f * dim..(f + 1) * dim], lr[f]))
                    },
                    center,
                    &mut scratch,
                );
                level.values[i] = radius;
                r2s[i] = r2;
            }
        }
    }
}

/// The complex [`cech_persistence`] reduces.
#[derive(Clone, Debug)]
pub enum PersistenceComplex {
    /// Points in dimension 1 to 3: the Delaunay–Čech complex
    /// ([`delaunay_cech_bulk`] with the Čech checks), whose persistence
    /// agrees with that of the full Čech complex below `max_simplex_dimension`.
    DelaunayCech(Bulk),
    /// Points in any other dimension: the full Čech complex
    /// ([`cech_complex_checked`]).
    Cech(Complex),
}

impl PersistenceComplex {
    /// The persistence diagram over Z/`coeff_field`: [`Bulk::persistence`]
    /// or [`Complex::persistence`]. An empty complex has an empty diagram
    /// (the field is still checked).
    ///
    /// # Errors
    ///
    /// The reducer's: "coefficient field must be a prime, got {p}"; and
    /// [`Error::TooLarge`] when memory runs out.
    pub fn persistence(&mut self, coeff_field: i32) -> Result<Diagram, Error> {
        match self {
            PersistenceComplex::DelaunayCech(b) => b.persistence(coeff_field),
            PersistenceComplex::Cech(c) => c.persistence(coeff_field),
        }
    }
}

/// The complex whose persistence is that of the Čech complex of `points`
/// (`dimension` coordinates per point) with simplices of radius at most
/// `max_radius` up to dimension `max_simplex_dimension`: for `dimension` 1
/// to 3 the Delaunay–Čech complex, otherwise the full Čech complex. The
/// checks of [`check`] come first either way, with their messages.
///
/// # Errors
///
/// The refusals of [`check`], then those of [`delaunay_cech_bulk`] or
/// [`cech_complex_checked`]; no prefix.
pub fn persistence_complex(
    points: &[f64],
    dimension: i32,
    max_radius: f64,
    max_simplex_dimension: i32,
) -> Result<PersistenceComplex, Error> {
    if (1..=3).contains(&dimension) {
        delaunay_cech_bulk(points, dimension, max_radius, max_simplex_dimension, true)
            .map(PersistenceComplex::DelaunayCech)
    } else {
        cech_complex_checked(points, dimension, max_radius, max_simplex_dimension)
            .map(PersistenceComplex::Cech)
    }
}

/// The persistence of the Čech complex of `points` in one call, as the npm
/// package's `cechPersistence(points, { maxRadius, maxSimplexDim, coeff })`:
/// [`persistence_complex`], then [`PersistenceComplex::persistence`].
/// For Hₖ, set `max_simplex_dimension` to at least k + 1. Missing simplices
/// can leave cycles unfilled in the highest dimension retained.
///
/// The npm options: `maxRadius` is `max_radius` (positive, `f64::INFINITY`
/// allowed; required); `maxSimplexDim` is `max_simplex_dimension` (default
/// 3); `coeff` is `coeff_field` (default 2); `minPersistence` (default 0) is
/// [`crate::min_persistence::keeps_pair`] applied to the pairs; `complex: true`
/// is [`persistence_complex`] and [`PersistenceComplex::persistence`] called
/// apart.
///
/// # Errors
///
/// Those of [`persistence_complex`], then of
/// [`PersistenceComplex::persistence`].
pub fn cech_persistence(
    points: &[f64],
    dimension: i32,
    max_radius: f64,
    max_simplex_dimension: i32,
    coeff_field: i32,
) -> Result<Vec<Pair>, Error> {
    let diagram = match persistence_complex(points, dimension, max_radius, max_simplex_dimension)? {
        PersistenceComplex::DelaunayCech(b) => b.into_persistence(coeff_field, false).map(|r| r.0),
        PersistenceComplex::Cech(mut c) => c.persistence(coeff_field),
    };
    diagram.map(|diagram| diagram.to_pairs())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn xorshift(seed: u64) -> impl FnMut() -> f64 {
        let mut s = seed;
        move || {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            (s >> 11) as f64 / 9007199254740992.0
        }
    }

    /// Every vertex set whose enclosing ball is within the radius, by brute
    /// force over subsets (closed and monotone by construction of the
    /// builder; the brute force checks membership and the value bounds).
    #[test]
    fn membership_matches_brute_force_balls() {
        let mut u = xorshift(3);
        for dim in 1..=5usize {
            for n in [5usize, 8] {
                let pts: Vec<f64> = (0..n * dim).map(|_| u()).collect();
                let r = 0.45;
                let nerve = cech_complex(&pts, dim, r, 4, usize::MAX).unwrap();
                let mut kept = std::collections::HashMap::new();
                for level in &nerve.levels {
                    for (row, &v) in level.vertices.chunks_exact(level.width).zip(&level.values) {
                        kept.insert(row.to_vec(), v);
                    }
                }
                for mask in 1u32..(1 << n) {
                    let ids: Vec<u32> = (0..n as u32).filter(|i| mask & (1 << i) != 0).collect();
                    if ids.len() > 5 {
                        continue;
                    }
                    let sub: Vec<f64> = ids
                        .iter()
                        .flat_map(|&i| pts[i as usize * dim..(i as usize + 1) * dim].to_vec())
                        .collect();
                    let mut c = vec![0.0; dim];
                    let radius = ball::min_enclosing_ball(&sub, dim, &mut c).max(0.0).sqrt();
                    match kept.get(&ids) {
                        Some(&v) => {
                            assert!(
                                radius <= r * (1.0 + 1e-12),
                                "{ids:?} kept at {v}, ball {radius}"
                            );
                            assert!(
                                (v - radius).abs() <= 1e-12 * (1.0 + radius),
                                "{ids:?}: {v} vs {radius}"
                            );
                        }
                        None => assert!(
                            radius > r * (1.0 - 1e-12),
                            "{ids:?} missing, ball {radius} <= {r}"
                        ),
                    }
                }
            }
        }
    }

    #[test]
    fn refusals_have_the_cpp_texts() {
        let p = [0.0, 1.0, 2.0, 3.0];
        let msg = |r: Result<Nerve, Error>| match r {
            Err(Error::InvalidInput(m)) | Err(Error::TooLarge(m)) => m,
            Ok(_) => "ok".into(),
        };
        assert_eq!(
            msg(cech_complex(&p, 0, 1.0, 1, 9)),
            "cech_complex: dim must be positive"
        );
        assert_eq!(
            msg(cech_complex(&p[..3], 2, 1.0, 1, 9)),
            "cech_complex: points length must be a multiple of dim"
        );
        assert_eq!(
            msg(cech_complex(&p, 2, 0.0, 1, 9)),
            "cech_complex: max_radius must be positive"
        );
        assert_eq!(
            msg(cech_complex(&p, 2, 1.0, -1, 9)),
            "cech_complex: max_simplex_dimension must be non-negative"
        );
        assert_eq!(
            msg(cech_complex(&p, 1, 10.0, 3, 9)),
            "cech_complex: more than 9 simplices; use a smaller maxRadius or maxSimplexDim"
        );
        assert_eq!(msg(cech_complex(&p, 1, 10., 3, 15)), "ok");
        // A NaN radius passes the check and keeps no edge.
        assert_eq!(cech_complex(&p, 1, f64::NAN, 3, 9).unwrap().len(), 4);
    }

    #[test]
    fn budget_through_the_checked_entry_is_too_large() {
        let e = crate::complex::too_many("the Čech complex", MAX_SIMPLICES + 1);
        assert_eq!(checked_refusal(Error::TooLarge("budget".into())), e);
        let invalid = cech_complex(&[0.; 4], 2, 0., 1, 9).unwrap_err();
        assert_eq!(checked_refusal(invalid.clone()), invalid);
        assert_eq!(e,Error::TooLarge("the Čech complex would have more than 33554432 simplices (33554433 or more); lower the threshold or the simplex dimension".into()));
        assert!(e.to_string().starts_with(
            "input too large: the Čech complex would have more than 33554432 simplices"
        ));
    }

    #[test]
    fn ball_values_match_the_builder() {
        let mut u = xorshift(11);
        let dim = 3;
        let n = 7;
        let pts: Vec<f64> = (0..n * dim).map(|_| u()).collect();
        let nerve = cech_complex(&pts, dim, 10.0, 3, usize::MAX).unwrap();
        // The whole simplex up to dimension 3, with facet tables.
        let mut levels: Vec<(Vec<u32>, Vec<u32>, Vec<f64>)> = Vec::new();
        for l in &nerve.levels[1..] {
            let rows: Vec<u32> = l.vertices.clone();
            let mut facets = Vec::new();
            if l.width > 2 {
                let lower = &nerve.levels[l.width - 2];
                for row in l.vertices.chunks_exact(l.width) {
                    for j in 0..l.width {
                        let f: Vec<u32> = row
                            .iter()
                            .enumerate()
                            .filter(|&(t, _)| t != j)
                            .map(|(_, &x)| x)
                            .collect();
                        let at = lower
                            .vertices
                            .chunks_exact(lower.width)
                            .position(|r| r == f.as_slice())
                            .unwrap();
                        facets.push(at as u32);
                    }
                }
            }
            levels.push((rows, facets, vec![0.0; l.len()]));
        }
        let mut views: Vec<BallLevel<'_>> = levels
            .iter_mut()
            .map(|(s, f, v)| BallLevel {
                simplices: s,
                facets: f,
                values: v,
            })
            .collect();
        ball_values(&pts, dim, &mut views).unwrap();
        for (k, l) in nerve.levels[1..].iter().enumerate() {
            for (i, &want) in l.values.iter().enumerate() {
                // The builder raises to the facets; the plain values are never above.
                assert!(levels[k].2[i] <= want);
                assert!(want - levels[k].2[i] <= 1e-15);
            }
        }
    }
}

#[cfg(test)]
mod cech_contracts {
    use super::*;

    #[test]
    fn simplex_edge_and_vertex_limits_in_dimension_five() {
        let separated = [0., 0., 0., 0., 0., 1., 0., 0., 0., 0., 10., 0., 0., 0., 0.];
        // Only the short edge survives, including its half-distance.
        for (dim, count) in [(0, 3), (1, 4), (2, 4)] {
            let n = cech_complex(&separated, 5, 0.5, dim, 4).unwrap();
            assert_eq!(n.len(), count);
        }
        // Three coincident points have three edges and a triangle even at tiny radius.
        for budget in [2, 5, 6] {
            assert!(
                matches!(cech_complex(&[0.;15],5,0.01,2,budget), Err(Error::TooLarge(m)) if m.contains(&format!("more than {budget}")))
            );
        }
        assert_eq!(cech_complex(&[0.; 15], 5, 0.01, 2, 7).unwrap().len(), 7);
        assert!(
            matches!(cech_complex_checked(&vec![0.; MAX_SIMPLICES+1],1,1.,1),Err(Error::TooLarge(m)) if m.contains("Čech complex"))
        );
        crate::complex::check_vertex_entries(u32::MAX as usize - 1).unwrap();
        assert!(
            matches!(crate::complex::check_vertex_entries(u32::MAX as usize),Err(Error::TooLarge(m)) if m.contains("vertex entries"))
        );
    }

    #[cfg(target_pointer_width = "64")]
    #[test]
    fn packed_nerve_contracts_refuse_the_vertex_sentinel_before_copying() {
        let mut n = cech_complex(&[0., 2.], 1, 1., 1, 3).unwrap();
        // Only the lengths should be read. Together the two levels
        // reach u32::MAX exactly, including the edge's two entries.
        n.levels[0].vertices = vec![0; u32::MAX as usize - 2];
        assert_eq!(n.levels[1].vertices.len(), 2);
        assert_eq!(
            complex_of(&n).err(),
            crate::complex::check_vertex_entries(u32::MAX as usize).err()
        );
        assert!(matches!(complex_of(&n),Err(Error::TooLarge(m)) if m.contains("vertex entries")));
    }

    #[test]
    fn malformed_nerve_and_bad_coefficient_field() {
        let mut n = cech_complex(&[0., 2.], 1, 1., 1, 3).unwrap();
        n.levels[0].values[1] = f64::NAN;
        assert!(
            matches!(complex_of(&n),Err(Error::InvalidInput(m)) if m.starts_with("invalid input: ") && m.contains("NaN"))
        );
        assert!(
            matches!(super::super::explicit_error(Error::TooLarge("limit".into())),Error::TooLarge(m) if m=="limit")
        );
        assert!(cech_persistence(&[], 1, 1., 1, 2).is_err());
        // The Delaunay–Čech complex, and in dimension 4 the full one, each
        // reduced in its own arrays and kept.
        let mut apart = [0.; 8];
        apart[4] = 2.;
        for (points, dimension) in [(&[0., 2.][..], 1), (&apart[..], 4)] {
            for p in [2, 4, 5] {
                let bars = cech_persistence(points, dimension, 1., 1, p);
                let mut kept = persistence_complex(points, dimension, 1., 1).unwrap();
                assert_eq!(bars, kept.persistence(p).map(|d| d.to_pairs()));
                match bars {
                    Ok(bars) => assert!(bars
                        .iter()
                        .any(|b| b.dim == 0 && b.birth == 0. && b.death == 1.)),
                    Err(e) => assert_eq!(
                        e,
                        Error::InvalidInput("coefficient field must be a prime, got 4".into())
                    ),
                }
            }
        }
    }
}
