//! The weighted alpha complex in 3D and the Delaunay–Čech complex of points
//! in dimension 1 to 3, from points to persistence, on the regular
//! triangulations of [`crate::triangulation`]. The weighted alpha values
//! are within 2^-44 of the definition's exact values ([`weighted`]).
//! Fixture comparisons: `tests/alpha_dcech_fixtures.rs`,
//! `tests/alpha_native_recorded.rs`, `tests/cech_dcech_recorded.rs`.

// H. Edelsbrunner, "The union of balls and its dual shape", Discrete Comput. Geom. 13, 1995; Edelsbrunner and Mücke, "Three-dimensional alpha shapes", ACM Trans. Graph. 13, 1994.
//! * [`weighted`]: the weighted alpha filtration: a simplex that is not attached (Gabriel) enters at the
//!   squared radius of its orthogonal sphere, an attached one with its first
//!   coface that attaches it. Lower affine rank (exact, [`frame`]):
//!   coplanar clouds are triangulated in 2D in two of their own coordinates,
//!   collinear ones by a 1D regular triangulation along one coordinate,
//!   both with the heights of the points in space; coincident ones keep the
//!   heaviest point.
//! * [`delaunay_cech`]: every face of the Delaunay triangulation valued by
//!   its smallest enclosing ball's radius (the full Čech builder's value
//!   rule).
//! * [`order`]: the documented filtration order (value, dimension,
//!   lexicographic) with a cutoff and a dimension cap.
//! * `diagram`: the persistence diagram and the simplices of the weighted
//!   alpha filtration of points that span space, from the triangulation alone.
//!
//! Both builders keep each dimension as one sorted array of vertex tuples
//! with a facet table ([`Filtration`]); the order ([`FiltrationOrder`]) and
//! the reducer read them in place ([`Bulk`]).
//!
//! Entry points (bindings in `rust/tda-wasm/src/api/alpha.rs`):
//! [`alpha_bulk`], [`delaunay_cech_bulk`], with tables of faces; of the alpha
//! complex the persistence in one call, [`alpha_persistence`], the simplices,
//! [`alpha_complex`], or both, [`alpha_diagram_and_complex`]. The
//! Delaunay–Čech complex's persistence in one call is the Čech complex's,
//! [`crate::geometry::cech::cech_persistence`].

// `!(a > b)` is true for NaN.
#![allow(clippy::needless_range_loop, clippy::neg_cmp_op_on_partial_ord)]

mod boundary;
mod diagram;
pub use boundary::{
    alpha_boundary_flat, alpha_complex, alpha_diagram_and_complex, AlphaBoundary,
    AlphaDiagramAndComplex, AlphaRows,
};
pub mod delaunay_cech;
pub mod faces;
pub mod flatten;
pub mod frame;
pub mod order;
pub mod weighted;

#[cfg(test)]
mod tests;

use crate::geometry::cpp_to_string;
use crate::persistence::{persistence_diagram, validate_coefficient_field, Diagram, FilteredCells};
use crate::triangulation::linked_triangulation_3d;
use crate::{Error, Pair};

pub(crate) const UNDERFLOW: &str =
    "a nonzero squared radius rounds to zero in double precision; rescale the points";
pub(crate) const OVERFLOW: &str = "a squared radius overflows double precision; rescale the points";

/// A filtration in bulk form. Dimension `d` (`0 <= d <= dimension`) holds
/// `count(d)` simplices: simplex `i` is `simplices[d][(d + 1) i ..][..d + 1]`,
/// its vertex ids ascending; the simplices of a dimension are in strict
/// lexicographic order. `values[d][i]` is its value. For `d >= 1`,
/// `facets[d][(d + 1) i + s]` is the index, in dimension `d - 1`, of the
/// facet that omits the `s`-th vertex.
#[derive(Clone, Debug, PartialEq)]
pub struct Filtration {
    /// Top dimension, -1 for none.
    pub dimension: i32,
    /// Vertex ids per dimension.
    pub simplices: [Vec<u32>; 4],
    /// Values per dimension.
    pub values: [Vec<f64>; 4],
    /// Facet indices per dimension (`facets[0]` empty).
    pub facets: [Vec<u32>; 4],
}

impl Default for Filtration {
    fn default() -> Self {
        Filtration {
            dimension: -1,
            simplices: Default::default(),
            values: Default::default(),
            facets: Default::default(),
        }
    }
}

impl Filtration {
    /// Number of simplices of dimension `d`.
    #[inline]
    pub fn count(&self, d: usize) -> usize {
        if self.dimension < 0 || d > self.dimension as usize {
            0
        } else {
            self.simplices[d].len() / (d + 1)
        }
    }
}

/// The documented order of the simplices of a [`Filtration`] that a cutoff
/// and a dimension cap keep. A simplex is named by its id, `base[d] + i` for
/// simplex `i` of dimension `d`.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct FiltrationOrder {
    /// The first id of each dimension `0..=3`, then the number of ids.
    pub base: [u32; 5],
    /// `order[r]` is the id of the `r`-th simplex.
    pub order: Vec<u32>,
    /// `rank[id]` is its position in `order`, or [`FiltrationOrder::ABSENT`].
    pub rank: Vec<u32>,
}

impl FiltrationOrder {
    /// The rank of a simplex the order leaves out.
    pub const ABSENT: u32 = u32::MAX;

    /// The dimension of `id` and its index in that dimension.
    #[inline]
    pub fn locate_in(base: &[u32; 5], id: u32) -> (usize, usize) {
        // (Counted without branches: in the order of the values nobody can
        // predict the dimension.)
        let d = [1, 2, 3].map(|d| usize::from(id >= base[d]));
        let d = d[0] + d[1] + d[2];
        (d, (id - base[d]) as usize)
    }

    /// The dimension of `id` and its index in that dimension.
    #[inline]
    pub fn locate(&self, id: u32) -> (usize, usize) {
        Self::locate_in(&self.base, id)
    }
}

/// A bulk filtration with the order of what a cutoff keeps: the complex the
/// module's alpha and Delaunay–Čech entry points return.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Bulk {
    /// Every simplex of the triangulation, with its value.
    pub filtration: Filtration,
    /// The kept simplices in the documented order.
    pub order: FiltrationOrder,
}

/// The kept simplices as flat arrays: vertex ids (ascending per simplex),
/// CSR offsets and values, in the documented order.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct FlatSimplices {
    /// Concatenated vertex ids.
    pub vertices: Vec<i32>,
    /// `len + 1` offsets into `vertices`.
    pub offsets: Vec<u32>,
    /// One value per simplex.
    pub values: Vec<f64>,
}

impl FlatSimplices {
    /// `rows` with `vertex_entries` vertices in all.
    fn of<'a>(
        rows: impl ExactSizeIterator<Item = (&'a [u32], f64)>,
        vertex_entries: usize,
    ) -> Self {
        let n = rows.len();
        let mut out = FlatSimplices {
            vertices: Vec::new(),
            offsets: memory_phase::capacity_vec!(n + 1, (n) as u64 + 1u64),
            values: memory_phase::capacity_vec!(n, (n) as u64),
        };
        let total = vertex_entries;
        memory_phase::capacity_reserve!(out.vertices, total, (total) as u64, reserve);
        out.offsets.push(0);
        for (row, value) in rows {
            out.vertices.extend(row.iter().map(|&v| v as i32));
            out.offsets.push(out.vertices.len() as u32);
            out.values.push(value);
        }
        out
    }
}

impl Bulk {
    /// Number of simplices kept.
    pub fn len(&self) -> usize {
        self.order.order.len()
    }

    /// Whether no simplex is kept.
    pub fn is_empty(&self) -> bool {
        self.order.order.is_empty()
    }

    /// The kept simplices as flat arrays, in the documented order.
    pub fn flat(&self) -> FlatSimplices {
        let f = &self.filtration;
        let order = &self.order.order;
        let entries = order.iter().map(|&id| self.order.locate(id).0 + 1).sum();
        let row = |&id: &u32| {
            let (d, i) = self.order.locate(id);
            let row = &f.simplices[d][i * (d + 1)..(i + 1) * (d + 1)];
            (row, f.values[d][i])
        };
        FlatSimplices::of(order.iter().map(row), entries)
    }

    /// The persistence diagram of the kept complex over Z/`field`: homology
    /// with the twist on the arrays in place (every check of the reducer
    /// made).
    pub fn persistence(&self, field: i32) -> Result<Diagram, Error> {
        let view = RankedView::new(self);
        persistence_diagram(&view, field)
    }
}

/// The [`FilteredCells`] of a [`Bulk`]: cell `r` is the id `order[r]`, and
/// facet `j` omits its `j`-th largest vertex. Untrusted (the reducer makes
/// all its checks), as the C ABI view it replaces.
struct RankedView<'a> {
    bulk: &'a Bulk,
    dims: Vec<u8>,
}

impl<'a> RankedView<'a> {
    fn new(bulk: &'a Bulk) -> Self {
        let dims = memory_phase::capacity_collect!(bulk.order.order.iter().map(|&id| bulk
            .order
            .locate(id)
            .0
            as u8));
        RankedView { bulk, dims }
    }
}

impl FilteredCells for RankedView<'_> {
    fn num_cells(&self) -> u32 {
        self.bulk.order.order.len() as u32
    }

    #[inline]
    fn dimension(&self, k: u32) -> u32 {
        u32::from(self.dims[k as usize])
    }

    #[inline]
    fn value(&self, k: u32) -> f64 {
        let (d, i) = self.bulk.order.locate(self.bulk.order.order[k as usize]);
        self.bulk.filtration.values[d][i]
    }

    #[inline]
    fn facets<'b>(&'b self, k: u32, buf: &'b mut Vec<u32>) -> &'b [u32] {
        let o = &self.bulk.order;
        let (d, i) = o.locate(o.order[k as usize]);
        let m = if d > 0 { d + 1 } else { 0 };
        memory_phase::capacity_resize!(buf, m, (m) as u64, 0);
        if d > 0 {
            let row = &self.bulk.filtration.facets[d][i * m..(i + 1) * m];
            let below = o.base[d - 1] as usize;
            for (out, &f) in buf.iter_mut().zip(row.iter().rev()) {
                *out = o.rank[below + f as usize];
            }
        }
        buf
    }
}

/// The weighted alpha complex of `coords` (`[x, y, z, weight]` per point)
/// with checks in this order:
/// the length, at least one point, non-negative weights (quoting the weight
/// with C's `%f`), then the builder's own refusals before the cutoff.
/// If a nonzero squared radius rounds to zero or a squared radius overflows,
/// an [`Error::InvalidInput`] is raised. Rescale the points by a factor and
/// the weights and cutoff by its square.
/// Simplices valued above `max_squared_radius` are left out. A non-positive
/// cutoff (or NaN) keeps everything.
pub fn alpha_bulk(coords: &[f64], max_squared_radius: f64) -> Result<Bulk, Error> {
    alpha_bulk_flat(coords, max_squared_radius, None).map(|(b, _)| b)
}

fn alpha_filtration(coords: &[f64]) -> Result<Filtration, Error> {
    check_rows(coords)?;
    weighted::weighted_alpha_filtration(coords)
}

fn check_rows(coords: &[f64]) -> Result<(), Error> {
    if coords.len() % 4 != 0 {
        return Err(Error::InvalidInput(format!(
            "coords length must be a multiple of 4 (x,y,z,weight per point), got {}",
            coords.len()
        )));
    }
    let n = coords.len() / 4;
    if n < 1 {
        return Err(Error::InvalidInput(format!(
            "Need at least 1 point(s), got {n}"
        )));
    }
    for i in 0..n {
        let w = coords[4 * i + 3];
        if w < 0.0 {
            return Err(Error::InvalidInput(format!(
                "Weight at point {i} must be non-negative, got {}",
                cpp_to_string(w)
            )));
        }
    }
    Ok(())
}

fn threshold(max_squared_radius: f64) -> f64 {
    if max_squared_radius > 0.0 {
        max_squared_radius
    } else {
        f64::INFINITY
    }
}

fn ordered_bulk(filtration: Filtration, threshold: f64, dimension: usize) -> Result<Bulk, Error> {
    let order = order::filtration_order(&filtration, threshold, dimension)?;
    Ok(Bulk { filtration, order })
}

/// [`alpha_bulk`] with opt-in flattening ([`flatten`]): with
/// `Some(tolerance)` (a finite number `>= 0`, checked first) a cloud of full
/// exact rank whose least-squares line or plane moves no point farther than
/// `tolerance` times its extent is replaced by its projection, rows
/// `[u, v, 0, w]` or `[t, 0, 0, w]`, and the complex is theirs; what was done
/// is returned beside it. `None` is [`alpha_bulk`].
pub fn alpha_bulk_flat(
    coords: &[f64],
    max_squared_radius: f64,
    relative_projection_tolerance: Option<f64>,
) -> Result<(Bulk, Option<flatten::ProjectionInfo>), Error> {
    let (filtration, projection_info) =
        alpha_filtration_flat(coords, relative_projection_tolerance)?;
    ordered_bulk(filtration, threshold(max_squared_radius), 3).map(|bulk| (bulk, projection_info))
}

fn alpha_filtration_flat(
    coords: &[f64],
    relative_projection_tolerance: Option<f64>,
) -> Result<(Filtration, Option<flatten::ProjectionInfo>), Error> {
    Ok(match projected(coords, relative_projection_tolerance)? {
        Some((rows, info)) => (alpha_filtration(&rows)?, Some(info)),
        None => (alpha_filtration(coords)?, None),
    })
}

/// The rows that take the place of `coords` with opt-in flattening
/// ([`alpha_bulk_flat`]), and what was done; `None` when nothing is.
fn projected(
    coords: &[f64],
    relative_projection_tolerance: Option<f64>,
) -> Result<Option<(Vec<f64>, flatten::ProjectionInfo)>, Error> {
    let Some(tolerance) = relative_projection_tolerance else {
        return Ok(None);
    };
    flatten::check_tolerance(tolerance)?;
    // Leave validation errors to the original unprojected pipeline.
    if coords.len() % 4 != 0
        || coords.len() < 4
        || coords.iter().any(|x| !x.is_finite())
        || coords.chunks_exact(4).any(|r| r[3] < 0.0)
    {
        return Ok(None);
    }
    let projection = flatten::project(coords, 3, tolerance);
    Ok(projection.map(|p| (p.rows(coords), p.projection_info())))
}

/// The Delaunay–Čech complex of `points` (`dimension` coordinates per point,
/// 1 to 3): the simplices of dimension `<= max_simplex_dimension` valued
/// `<= max_radius`. With `cech_checks` (the Čech persistence entry point)
/// the Čech checks ([`crate::geometry::cech::check`]) come first: at least
/// two points, `cech_complex:` texts for the radius and the cap.
/// If a nonzero radius rounds to zero or a radius overflows, an
/// [`Error::InvalidInput`] is raised. Rescale the points and the cutoff by
/// the same factor.
pub fn delaunay_cech_bulk(
    points: &[f64],
    dimension: i32,
    max_radius: f64,
    max_simplex_dimension: i32,
    cech_checks: bool,
) -> Result<Bulk, Error> {
    let bad = |m: String| Err(Error::InvalidInput(m));
    if cech_checks {
        crate::geometry::cech::check(points.len(), dimension, max_radius, max_simplex_dimension)?;
    }
    if dimension <= 0 {
        return bad(format!("Dimension must be positive, got {dimension}"));
    }
    if dimension > 3 {
        return bad(format!(
            "Delaunay–Čech complex needs points in dimension 1, 2 or 3, got {dimension} (cechComplex takes any dimension)"
        ));
    }
    let dim = dimension as usize;
    if points.len() % dim != 0 {
        return bad(format!(
            "Points length must be multiple of dimension, got {} points with dimension {dimension}",
            points.len()
        ));
    }
    if points.is_empty() {
        return bad("Need at least 1 point for Delaunay–Čech complex, got 0".into());
    }
    if !(max_radius > 0.0) {
        return bad(format!(
            "Max radius must be positive, got {}",
            cpp_to_string(max_radius)
        ));
    }
    if max_simplex_dimension < 0 {
        return bad(format!(
            "max_simplex_dimension must be non-negative, got {max_simplex_dimension}"
        ));
    }
    let filtration = delaunay_cech::delaunay_cech_filtration(points, dim)?.filtration;
    ordered_bulk(filtration, max_radius, max_simplex_dimension as usize)
}

/// [`delaunay_cech_bulk`] (without the Čech checks) with opt-in flattening,
/// as [`alpha_bulk_flat`]: a projected cloud is built from its projected
/// points in dimension 2 (`[u, v]`) or 1 (`[t]`).
pub fn delaunay_cech_bulk_flat(
    points: &[f64],
    dimension: i32,
    max_radius: f64,
    max_simplex_dimension: i32,
    relative_projection_tolerance: Option<f64>,
) -> Result<(Bulk, Option<flatten::ProjectionInfo>), Error> {
    let plain = || delaunay_cech_bulk(points, dimension, max_radius, max_simplex_dimension, false);
    let Some(tolerance) = relative_projection_tolerance else {
        return Ok((plain()?, None));
    };
    flatten::check_tolerance(tolerance)?;
    if !(2..=3).contains(&dimension)
        || points.is_empty()
        || points.len() % dimension as usize != 0
        || points.iter().any(|x| !x.is_finite())
    {
        return Ok((plain()?, None));
    }
    let dim = dimension as usize;
    let n = points.len() / dim;
    let mut coords = memory_phase::capacity_repeat!(0.0f64, 4 * n, 4u64 * (n) as u64);
    for i in 0..n {
        coords[4 * i..4 * i + dim].copy_from_slice(&points[i * dim..(i + 1) * dim]);
    }
    match flatten::project(&coords, dim, tolerance) {
        Some(p) => Ok((
            delaunay_cech_bulk(
                &p.coords,
                p.rank as i32,
                max_radius,
                max_simplex_dimension,
                false,
            )?,
            Some(p.projection_info()),
        )),
        None => Ok((plain()?, None)),
    }
}

/// The persistence of the weighted alpha complex in one call, as the npm
/// package's `alphaPersistence(points, { weights, maxSquaredRadius,
/// relativeProjectionTolerance, coeff })`: the pairs through dimension 3 over
/// the prime field of order `coeff_field`, and the optional flattening
/// information. They are those of [`alpha_boundary_flat`] followed by
/// [`AlphaBoundary::into_diagram`], in the same order. For points that span
/// space they are read off the triangulation without that complex
/// (`diagram.rs`). For `complex: true` the npm wrapper instead uses
/// [`alpha_diagram_and_complex`].
///
/// `coords` holds `[x, y, z, weight]` per point (npm weights default to 0).
/// `max_squared_radius` is the squared cutoff (infinity by default in npm).
/// A non-positive value or NaN keeps every simplex here. `relative_projection_tolerance`
/// defaults to `None` and the npm coefficient defaults to 2. The wrapper
/// applies [`crate::min_persistence::keeps_pair`] to filter the pairs.
///
/// # Errors
///
/// Those of [`alpha_boundary_flat`] first, then those of
/// [`AlphaBoundary::into_diagram`], which checks the prime coefficient even
/// for an empty complex.
pub fn alpha_persistence(
    coords: &[f64],
    max_squared_radius: f64,
    relative_projection_tolerance: Option<f64>,
    coeff_field: i32,
) -> Result<(Vec<Pair>, Option<flatten::ProjectionInfo>), Error> {
    let limit = threshold(max_squared_radius);
    let (values, projection_info) = values(coords, relative_projection_tolerance)?;
    let pairs = match values {
        Values::OnCells(complex) => {
            validate_coefficient_field(coeff_field)?;
            complex.pairs(coeff_field as u32, limit)
        }
        Values::InTables(filtration) => boundary::ordered_boundary(filtration, limit, false)
            .and_then(|view| view.into_diagram(coeff_field))?
            .to_pairs(),
    };
    Ok((pairs, projection_info))
}

/// An alpha filtration.
enum Values {
    /// On the triangulation of points that span space.
    OnCells(diagram::Complex),
    /// Of points that do not, by simplex.
    InTables(Filtration),
}

/// The alpha filtration of `coords` with opt-in flattening, and what was done.
fn values(
    coords: &[f64],
    relative_projection_tolerance: Option<f64>,
) -> Result<(Values, Option<flatten::ProjectionInfo>), Error> {
    let projected = projected(coords, relative_projection_tolerance)?;
    let rows = projected.as_ref().map_or(coords, |(rows, _)| rows);
    check_rows(rows)?;
    let frame = weighted::checked_frame(rows)?;
    let mut complex = None;
    if frame.rank == 3 {
        let triangulation = linked_triangulation_3d(rows, weighted::IN_SPACE)?;
        complex = triangulation.and_then(|t| diagram::Complex::of(rows, t));
    }
    let values = match complex {
        Some(complex) => Values::OnCells(complex),
        // (Or a radius has left the range of doubles: the error is found here.)
        None => {
            let cells = weighted::alpha_in_frame(rows, frame);
            let filtration = cells.and_then(|cells| weighted::filtration_from_cells(rows, cells));
            Values::InTables(filtration?)
        }
    };
    Ok((values, projected.map(|(_, info)| info)))
}

#[cfg(test)]
mod projection_contracts {
    use super::*;
    #[test]
    fn validation_before_and_after_projection() {
        // Exact full rank. At zero tolerance none of the four
        // vertices can move. At squared radius 1 the entire
        // tetrahedron fits (squared circumradius 3/4).
        let points = [
            0., 0., 0., 0., 1., 0., 0., 0., 0., 1., 0., 0., 0., 0., 1., 0.,
        ];
        for tolerance in [None, Some(0.)] {
            let (bulk, report) = alpha_bulk_flat(&points, 1., tolerance).unwrap();
            assert!(report.is_none());
            assert_eq!(RankedView::new(&bulk).num_cells(), 15);
        }
        let (single, report) = alpha_bulk_flat(&points[..4], 1., Some(0.1)).unwrap();
        assert!(report.is_none());
        assert_eq!(RankedView::new(&single).num_cells(), 1);
        // One-dimensional input needs no projection. The adjacent
        // edge enters at radius one.
        let (line, report) = delaunay_cech_bulk_flat(&[0., 2.], 1, 1., 1, Some(0.1)).unwrap();
        assert!(report.is_none());
        assert_eq!(RankedView::new(&line).num_cells(), 3);
        let bad_weight = [0., 0., 0., -1.];
        for tol in [Some(0.1), None] {
            let error = alpha_bulk_flat(&bad_weight, 1., tol).err().unwrap();
            assert_eq!(
                error,
                Error::InvalidInput("Weight at point 0 must be non-negative, got -1.000000".into())
            );
            let err = delaunay_cech_bulk_flat(&[1.], 2, 1., 1, tol).err().unwrap();
            assert_eq!(
                err,
                Error::InvalidInput(
                    "Points length must be multiple of dimension, got 1 points with dimension 2"
                        .into()
                )
            );
        }
        let diamond = [-2., 0., 2., 0., 0., -1., 0., 1.];
        let bulk = |radius, tol| delaunay_cech_bulk_flat(&diamond, 2, radius, 2, Some(tol));
        assert_eq!(
            bulk(0., -1.).err().unwrap(),
            Error::InvalidInput(
                "relativeProjectionTolerance must be a finite non-negative number, got -1.000000"
                    .into()
            )
        );
        for tol in [0., 1.] {
            assert_eq!(
                bulk(0., tol).err().unwrap(),
                Error::InvalidInput("Max radius must be positive, got 0.000000".into())
            );
        }
        assert!(bulk(10., 0.).unwrap().1.is_none());
        // Covariance is diagonal. Orthogonal projection keeps x,
        // merging the last two points. Three vertices and two edges.
        let (projected, report) = bulk(10., 1.).unwrap();
        assert!(report.is_some());
        let view = RankedView::new(&projected);
        assert_eq!(view.num_cells(), 5);
        let mut row = vec![99];
        assert!(view.facets(0, &mut row).is_empty());
        for k in 3..5 {
            assert_eq!(view.dimension(k), 1);
            assert_eq!(view.value(k), 1.);
            assert_eq!(view.facets(k, &mut row).len(), 2);
        }
        assert_eq!(
            alpha_persistence(&[0.; 4], 1., None, 4).err().unwrap(),
            Error::InvalidInput("coefficient field must be a prime, got 4".into())
        );
    }
    #[test]
    fn projection_refuses_an_unrepresentable_coordinate() {
        // The long diagonal has norm sqrt(2)*MAX. Even centring at
        // zero cannot represent its projected endpoint as a double.
        let t = f64::MAX;
        let corners = [
            t,
            t,
            0.,
            0.,
            -t,
            -t,
            0.,
            0.,
            0.25 * t,
            -0.25 * t,
            0.,
            0.,
            -0.25 * t,
            0.25 * t,
            0.,
            0.,
        ];
        assert!(flatten::project(&corners, 2, 1.).is_none());
    }
}

#[test]
fn projected_alpha_contracts_keep_the_range_refusals() {
    // This flat but full-rank tetrahedron projects onto a plane with
    // noncoincident vertices. All positive squared distances on that
    // plane lie outside f64 at these two scales.
    for (scale, message) in [(2f64.powi(-600), UNDERFLOW), (2f64.powi(600), OVERFLOW)] {
        let rows = [
            0.,
            0.,
            0.,
            0.,
            scale,
            0.,
            0.,
            0.,
            0.,
            scale,
            0.,
            0.,
            scale,
            scale,
            scale / 1024.,
            0.,
        ];
        let projection = flatten::project(&rows, 3, 0.01).unwrap();
        assert_eq!(projection.rank, 2);
        assert_eq!(
            alpha_bulk_flat(&rows, f64::INFINITY, Some(0.01)).unwrap_err(),
            Error::InvalidInput(message.into())
        );
    }
}
