//! Two-parameter persistent homology over Z/2: minimal presentations,
//! bigraded Betti numbers, the Hilbert function, the fibered barcode, the
//! augmented arrangement, coarsening, and RIVET's input files.
//!
//! # The module
//!
//! A bifiltration is a cell complex whose cells each carry a grade `(x, y)`,
//! every facet's grade at most its coface's in both coordinates
//! ([`Bifiltration`]). The cells of grade `<= (x, y)` form a complex
//! `K(x, y)`, and `H_k(K(x, y); Z/2)` with the maps of the inclusions is the
//! persistence module `M`: a bigraded module over `Z/2[x, y]`. What is read
//! off it here is what RIVET reads off it ([32](https://topolab.ai/tda/docs/references/#lesnick-and-wright-2015)):
//!
//! * a minimal presentation ([`Presentation`]): generators and relations
//!   with their grades and the matrix of the relations in the generators,
//!   the smallest such. It is computed from a function-Rips bifiltration
//!   ([`function_rips_presentation_points`],
//!   [`function_rips_presentation_matrix`]), a degree-Rips bifiltration
//!   ([`degree_rips_presentation_points`],
//!   [`degree_rips_presentation_matrix`]), any bifiltered complex, one grade
//!   a cell ([`Bifiltration::minimal_presentation`]) or several
//!   ([`MulticriticalBifiltration::minimal_presentation`]), or a chain
//!   complex of free bigraded modules, RIVET's FIRep ([`Firep`],
//!   [`minimal_presentation`]);
//! * the bigraded Betti numbers ([`Presentation::betti`]): the grades of
//!   the generators, of the relations and of the relations among relations;
//! * the Hilbert function ([`Presentation::hilbert_function`]):
//!   `dim M(x, y)` on the grid of the grades;
//! * the fibered barcode ([`Presentation::slice`]): for a line of
//!   non-negative slope ([`Line`]), the barcode of `M` restricted to the
//!   line;
//! * the augmented arrangement ([`Arrangement`]): the lines cut into cells,
//!   each with a barcode template, so that the barcode along any line is
//!   read off its cell;
//! * coarsening onto RIVET's grid of bins ([`Presentation::coarsen_bins`]);
//! * RIVET's input files ([`parse_rivet_input`], [`rivet_presentation`]) and
//!   its built-in functions on a point cloud or a metric space
//!   ([`point_function_points`], [`point_function_matrix`]: ball density,
//!   Gaussian density, eccentricity).
//!
//! # Examples
//!
//! The function-Rips bifiltration of four corners of a unit square and its
//! centre, the centre with a larger function value: its Betti numbers and
//! Hilbert function, and its barcode along a vertical line.
//!
//! ```
//! use topolab_tda::two_parameter::{function_rips_presentation_points, Line};
//!
//! let points = [0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0, 0.5, 0.5];
//! let values = [0.0, 0.0, 0.0, 0.0, 1.0];
//! let p = function_rips_presentation_points(&points, 2, &values, f64::INFINITY, 1)?;
//!
//! // H1: the square's loop is created at (value 0, distance 1) and filled in
//! // at (1, 1), through the centre, and at (0, √2), by the diagonals.
//! let betti = p.betti();
//! assert_eq!(betti.b0, vec![[0.0, 1.0]]);
//! assert_eq!(betti.b1, vec![[1.0, 1.0], [0.0, 2f64.sqrt()]]);
//! let h = p.hilbert_function();
//! assert_eq!((h.xs, h.ys, h.values), (vec![0.0, 1.0], vec![1.0, 2f64.sqrt()], vec![1, 0, 0, 0]));
//!
//! // Up the line at value 0: the loop persists from distance 1 until √2.
//! let line = Line::from_angle([0.0, 0.0], 90.0)?;
//! assert_eq!(p.slice(&line), vec![[1.0, 2f64.sqrt()]]);
//! # Ok::<(), topolab_tda::Error>(())
//! ```
//!
//! Any bifiltered complex: a triangle whose edges are present at `(0, 0)`
//! and whose interior is present at `(1, 2)`.
//!
//! ```
//! use topolab_tda::two_parameter::Bifiltration;
//!
//! let mut grades = vec![[0.0, 0.0]; 6];
//! grades.push([1.0, 2.0]);
//! let b = Bifiltration::new(
//!     vec![0, 0, 0, 1, 1, 1, 2],             // three vertices, three edges, the triangle
//!     grades,
//!     vec![0, 0, 0, 0, 2, 4, 6, 9],          // CSR offsets of the facets
//!     vec![0, 1, 1, 2, 0, 2, 3, 4, 5],       // the facets, as cell indices
//! )?;
//! let p = b.minimal_presentation(1)?;
//! assert_eq!(p.generator_grades(), vec![[0.0, 0.0]]);
//! assert_eq!(p.relation_grades(), vec![[1.0, 2.0]]);
//! # Ok::<(), topolab_tda::Error>(())
//! ```
//!
//! A FIRep, RIVET's example: the boundary of a triangle at `(0, 0)`, filled
//! in at `(1, 0)` and at `(0, 1)`; the two relations have a relation of
//! their own at `(1, 1)`.
//!
//! ```
//! use topolab_tda::two_parameter::{minimal_presentation, Firep, GradedMatrix};
//!
//! let firep = Firep {
//!     high: GradedMatrix {
//!         grades: vec![[1.0, 0.0], [0.0, 1.0]],
//!         offsets: vec![0, 3, 6],
//!         rows: vec![0, 1, 2, 0, 1, 2],
//!     },
//!     low: GradedMatrix {
//!         grades: vec![[0.0, 0.0]; 3],
//!         offsets: vec![0, 2, 4, 6],
//!         rows: vec![1, 2, 0, 2, 0, 1],
//!     },
//!     low_rank: 3,
//! };
//! let betti = minimal_presentation(&firep)?.betti();
//! assert_eq!(betti.b0, vec![[0.0, 0.0]]);
//! assert_eq!(betti.b2, vec![[1.0, 1.0]]);
//! # Ok::<(), topolab_tda::Error>(())
//! ```
//!
//! Many lines: the augmented arrangement answers as [`Presentation::slice`],
//! and coarsening first makes it smaller.
//!
//! ```
//! use topolab_tda::two_parameter::{function_rips_presentation_points, Line};
//!
//! // Twelve points on a ring, with function values 0, 1, 2 in turn.
//! let ring = [
//!     [0.0, 2.0], [1.0, 1.7], [1.7, 1.0], [2.0, 0.0], [1.7, -1.0], [1.0, -1.7],
//!     [0.0, -2.0], [-1.0, -1.7], [-1.7, -1.0], [-2.0, 0.0], [-1.7, 1.0], [-1.0, 1.7],
//! ];
//! let points: Vec<f64> = ring.concat();
//! let values: Vec<f64> = (0..12).map(|i| (i % 3) as f64).collect();
//! let p = function_rips_presentation_points(&points, 2, &values, f64::INFINITY, 1)?;
//!
//! let lines = [
//!     Line::from_angle([0.0, 0.0], 30.0)?,
//!     Line::new([1.0, 0.0], [0.0, 1.0])?,
//!     Line::new([0.0, 2.0], [3.0, 1.0])?,
//! ];
//! let arrangement = p.arrangement()?;
//! for line in &lines {
//!     assert_eq!(arrangement.barcode(line), p.slice(line));
//! }
//!
//! // RIVET's --xbins 2 --ybins 2: every grade rounded up to a 2 x 2 grid.
//! let coarse = p.coarsen_bins(2, 2, None, None)?;
//! assert!(coarse.xs().len() <= 2 && coarse.ys().len() <= 2);
//! assert!(coarse.arrangement()?.stats().anchors <= arrangement.stats().anchors);
//! # Ok::<(), topolab_tda::Error>(())
//! ```
//!
//! The degree-Rips bifiltration needs no function: three points on a line,
//! at 0, 1 and 3. Its first coordinate is minus the degree.
//!
//! ```
//! use topolab_tda::two_parameter::{degree_rips_presentation_points, Line};
//!
//! let p = degree_rips_presentation_points(&[0.0, 1.0, 3.0], 1, f64::INFINITY, 0)?;
//! // Up the line x = 0 (no condition on the degree), H0 is the Rips module:
//! // three classes created at distance 0, two of them destroyed at
//! // distances 1 and 2.
//! let up = Line::from_angle([0.0, 0.0], 90.0)?;
//! assert_eq!(p.slice(&up), vec![[0.0, 1.0], [0.0, 2.0], [0.0, f64::INFINITY]]);
//! // At x = -1 a point is present once it has a neighbour: the points at 0
//! // and 1 from distance 1, the point at 3 from distance 2, when its edge to
//! // the point at 1 is present too. One class.
//! let left = Line::from_angle([-1.0, 0.0], 90.0)?;
//! assert_eq!(p.slice(&left), vec![[1.0, f64::INFINITY]]);
//! # Ok::<(), topolab_tda::Error>(())
//! ```
//!
//! A RIVET input file: see [`parse_rivet_input`] and [`rivet_presentation`].
//!
//! # Method
//!
//! The input is a chain complex of free bigraded modules
//! `C_{k+1} -> C_k -> C_{k-1}` ([`Firep`]; a bifiltration gives one per
//! degree). A basis of the kernel of the second map and a minimal set of
//! generators of the image of the first are found by the bigraded reduction
//! in [33](https://topolab.ai/tda/docs/references/#lesnick-and-wright-2022), with the lazy column queue in [29](https://topolab.ai/tda/docs/references/#kerber-and-rolle-2021).
//! The generators of the image written in the basis of the kernel are a
//! presentation; it is made minimal by cancelling every relation against a
//! generator of the same grade. The barcode on a line is the one-parameter
//! barcode of the presentation with every grade pushed onto the line
//! ([32](https://topolab.ai/tda/docs/references/#lesnick-and-wright-2015), section 3.2).
//!
//! Coefficients are Z/2. Grades must be finite. Cells with several minimal
//! grades ([`MulticriticalBifiltration`], [`degree_rips`]) are first
//! replaced by a chain complex of free modules with the same homology.

mod arrangement;
mod bit_tree;
mod coarsen;
mod cross;
mod functions;
mod grid;
mod multicritical;
mod presentation;
mod rips;
mod rivet;
mod slice;
#[cfg(test)]
mod tests;
mod vine;

pub use arrangement::{Arrangement, ArrangementStats};
pub use coarsen::uniform_grid;
pub use functions::{point_function_matrix, point_function_points, PointFunction};
pub use multicritical::{
    degree_rips, degree_rips_presentation_matrix, degree_rips_presentation_points,
    MulticriticalBifiltration,
};
pub use presentation::{minimal_presentation, Betti, HilbertFunction, Presentation};
pub use rips::{
    function_rips_matrix, function_rips_points, function_rips_presentation_matrix,
    function_rips_presentation_points,
};
pub use rivet::{
    parse_rivet_input, rivet_presentation, RivetBifiltration, RivetData, RivetDatatype, RivetError,
    RivetFlag, RivetInput,
};
pub use slice::Line;

use crate::complex::Complex;
use crate::Error;

/// A matrix over Z/2 whose columns carry grades: column `j` has grade
/// `grades[j]` and its non-zero rows are
/// `rows[offsets[j]..offsets[j + 1]]` (distinct, any order).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct GradedMatrix {
    /// The grade `[x, y]` of each column.
    pub grades: Vec<[f64; 2]>,
    /// CSR offsets, one more than the columns.
    pub offsets: Vec<u32>,
    /// Row indices.
    pub rows: Vec<u32>,
}

impl GradedMatrix {
    /// Number of columns.
    pub fn len(&self) -> usize {
        self.grades.len()
    }

    /// Whether the matrix has no column.
    pub fn is_empty(&self) -> bool {
        self.grades.is_empty()
    }

    /// The rows of column `j`.
    pub fn column(&self, j: usize) -> &[u32] {
        &self.rows[self.offsets[j] as usize..self.offsets[j + 1] as usize]
    }

    fn check(&self, what: &str, rows: usize) -> Result<(), Error> {
        let n = self.grades.len();
        if self.offsets.len() != n + 1 || self.offsets[0] != 0 {
            return Err(Error::InvalidInput(format!(
                "{what}: offsets must start at 0 and have one entry more than the {n} columns"
            )));
        }
        if self.offsets.windows(2).any(|w| w[1] < w[0])
            || self.offsets[n] as usize != self.rows.len()
        {
            return Err(Error::InvalidInput(format!(
                "{what}: offsets must be non-decreasing and end at the number of rows listed"
            )));
        }
        if let Some(j) = self
            .grades
            .iter()
            .position(|g| !g[0].is_finite() || !g[1].is_finite())
        {
            return Err(Error::InvalidInput(format!(
                "{what}: the grade of column {j} is not finite"
            )));
        }
        if let Some(&r) = self.rows.iter().find(|&&r| r as usize >= rows) {
            return Err(Error::InvalidInput(format!(
                "{what}: row {r} is out of range ({rows} rows)"
            )));
        }
        Ok(())
    }
}

/// A chain complex of free bigraded modules `C_hi -> C_mid -> C_lo` over
/// Z/2, the input RIVET calls a FIRep: `high` has one column per generator
/// of `C_hi`, its rows the generators of `C_mid`; `low` has one column per
/// generator of `C_mid` (so `low.grades` are the grades of `C_mid`), its rows
/// the `low_rank` generators of `C_lo`, whose grades are not needed. The
/// composition must be zero, and every row of a column of `high` must have a
/// grade at most the column's. The module presented is the homology at
/// `C_mid`.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Firep {
    /// `C_hi -> C_mid`.
    pub high: GradedMatrix,
    /// `C_mid -> C_lo`.
    pub low: GradedMatrix,
    /// Number of generators of `C_lo`.
    pub low_rank: usize,
}

/// A bifiltered cell complex: cell `k` has dimension `dims[k]`, grade
/// `grades[k]` and facets `facets[offsets[k]..offsets[k + 1]]` (cell
/// indices; none for a cell of dimension 0). Any cell order.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Bifiltration {
    dims: Vec<u8>,
    grades: Vec<[f64; 2]>,
    offsets: Vec<u32>,
    facets: Vec<u32>,
}

fn check_cell_count(n: usize) -> Result<(), Error> {
    #[cfg(test)]
    let n = crate::packed_tests::count("cells", n);
    if n >= u32::MAX as usize {
        return Err(Error::TooLarge(format!("bifiltration: {n} cells")));
    }
    Ok(())
}

impl Bifiltration {
    /// Checks and wraps the arrays: lengths, finite grades, facets one
    /// dimension down, distinct, each of grade at most the cell's in both
    /// coordinates.
    pub fn new(
        dims: Vec<u8>,
        grades: Vec<[f64; 2]>,
        offsets: Vec<u32>,
        facets: Vec<u32>,
    ) -> Result<Bifiltration, Error> {
        let n = dims.len();
        check_cell_count(n)?;
        if grades.len() != n || offsets.len() != n + 1 || offsets[0] != 0 {
            return Err(Error::InvalidInput(format!(
                "bifiltration: {n} dimensions need {n} grades and {} offsets starting at 0",
                n + 1
            )));
        }
        if offsets.windows(2).any(|w| w[1] < w[0]) || offsets[n] as usize != facets.len() {
            return Err(Error::InvalidInput(
                "bifiltration: offsets must be non-decreasing and end at the number of facets"
                    .into(),
            ));
        }
        let mut sorted: Vec<u32> = Vec::new();
        for k in 0..n {
            let g = grades[k];
            if !g[0].is_finite() || !g[1].is_finite() {
                return Err(Error::InvalidInput(format!(
                    "bifiltration: the grade of cell {k} is not finite"
                )));
            }
            let fs = &facets[offsets[k] as usize..offsets[k + 1] as usize];
            if dims[k] == 0 {
                if !fs.is_empty() {
                    return Err(Error::InvalidInput(format!(
                        "bifiltration: cell {k} of dimension 0 lists facets"
                    )));
                }
                continue;
            }
            for &f in fs {
                let fu = f as usize;
                if fu >= n || dims[fu] != dims[k] - 1 {
                    return Err(Error::InvalidInput(format!(
                        "bifiltration: cell {k} of dimension {} lists {f}, which is not a cell \
                         of dimension {}, as a facet",
                        dims[k],
                        dims[k] - 1
                    )));
                }
                let h = grades[fu];
                // Written so that a NaN (excluded above) would fail too.
                if !(h[0] <= g[0] && h[1] <= g[1]) {
                    return Err(Error::InvalidInput(format!(
                        "bifiltration: facet {f} of cell {k} has a larger grade than the cell"
                    )));
                }
            }
            sorted.clear();
            sorted.extend_from_slice(fs);
            sorted.sort_unstable();
            if sorted.windows(2).any(|w| w[0] == w[1]) {
                return Err(Error::InvalidInput(format!(
                    "bifiltration: cell {k} lists a facet more than once"
                )));
            }
        }
        Ok(Bifiltration {
            dims,
            grades,
            offsets,
            facets,
        })
    }

    /// A filtered simplicial complex with a second parameter: simplex `k` of
    /// the complex's order gets the grade `[x[k], value of k]`.
    pub fn from_complex(complex: &mut Complex, x: &[f64]) -> Result<Bifiltration, Error> {
        complex.prepare(false, true)?;
        let n = complex.len();
        if x.len() != n {
            return Err(Error::InvalidInput(format!(
                "bifiltration: {} first coordinates for {n} simplices",
                x.len()
            )));
        }
        let dims = complex.dims().to_vec();
        let grades: Vec<[f64; 2]> = x
            .iter()
            .zip(complex.values())
            .map(|(&a, &b)| [a, b])
            .collect();
        let mut offsets = Vec::with_capacity(n + 1);
        let mut facets = Vec::new();
        offsets.push(0u32);
        let src = complex.offsets();
        let all = complex.facets();
        for k in 0..n {
            if dims[k] > 0 {
                facets.extend_from_slice(&all[src[k] as usize..src[k + 1] as usize]);
            }
            offsets.push(facets.len() as u32);
        }
        Bifiltration::new(dims, grades, offsets, facets)
    }

    /// Number of cells.
    pub fn len(&self) -> usize {
        self.dims.len()
    }

    /// Whether there is no cell.
    pub fn is_empty(&self) -> bool {
        self.dims.is_empty()
    }

    /// Dimension of each cell.
    pub fn dims(&self) -> &[u8] {
        &self.dims
    }

    /// Grade `[x, y]` of each cell.
    pub fn grades(&self) -> &[[f64; 2]] {
        &self.grades
    }

    /// CSR offsets of the facets.
    pub fn offsets(&self) -> &[u32] {
        &self.offsets
    }

    /// Facets, as cell indices.
    pub fn facets(&self) -> &[u32] {
        &self.facets
    }

    /// The chain complex `C_{degree+1} -> C_degree -> C_{degree-1}`, the
    /// cells of each dimension in their order here.
    pub fn firep(&self, degree: u32) -> Firep {
        let n = self.len();
        // Position of each cell among the cells of its dimension.
        let mut local = vec![0u32; n];
        let mut counts = [0u32; 256];
        for (slot, &d) in local.iter_mut().zip(&self.dims) {
            *slot = counts[d as usize];
            counts[d as usize] += 1;
        }
        let matrix = |dim: u32, rows: bool| -> GradedMatrix {
            let mut m = GradedMatrix {
                offsets: vec![0],
                ..GradedMatrix::default()
            };
            for k in 0..n {
                if u32::from(self.dims[k]) != dim {
                    continue;
                }
                m.grades.push(self.grades[k]);
                if rows {
                    let fs = &self.facets[self.offsets[k] as usize..self.offsets[k + 1] as usize];
                    m.rows.extend(fs.iter().map(|&f| local[f as usize]));
                }
                m.offsets.push(m.rows.len() as u32);
            }
            m
        };
        Firep {
            // Dimensions are bytes. Saturation keeps an out-of-range
            // target outside that domain even for u32::MAX.
            high: matrix(degree.saturating_add(1), true),
            low: matrix(degree, degree > 0),
            low_rank: if degree == 0 || degree > 256 {
                0
            } else {
                counts[degree as usize - 1] as usize
            },
        }
    }

    /// The minimal presentation of `H_degree`.
    pub fn minimal_presentation(&self, degree: u32) -> Result<Presentation, Error> {
        minimal_presentation(&self.firep(degree))
    }
}

#[test]
fn presentation_contracts() {
    let mut complex = Complex::flag_from_edges(2, &[], 0).unwrap();
    assert!(
        matches!(Bifiltration::from_complex(&mut complex,&[0.]),Err(Error::InvalidInput(m)) if m.contains("2 simplices"))
    );
    assert!(
        matches!(check_cell_count(u32::MAX as usize),Err(Error::TooLarge(m)) if m.contains("bifiltration"))
    );
    let line = Line::new([1., 2.], [3., 4.]).unwrap();
    assert_eq!(line.at(5.), [4., 6.]);
    let relation = |g, r, offsets, rows| {
        Presentation::from_parts(vec![0., 1.], vec![0., 1.], g, r, offsets, rows)
    };
    assert!(
        matches!(relation(vec![],vec![(0,1),(1,0)],vec![0,0,0],vec![]),Err(Error::InvalidInput(m)) if m.contains("ordered"))
    );
    assert!(
        matches!(relation(vec![(0,0)],vec![(1,1)],vec![0,2],vec![0,0]),Err(Error::InvalidInput(m)) if m.contains("strictly increasing"))
    );
    assert!(
        matches!(relation(vec![(1,0)],vec![(0,1)],vec![0,1],vec![0]),Err(Error::InvalidInput(m)) if m.contains("larger grade"))
    );
    // A one-by-one identity followed by the identity has nonzero composite.
    let id = GradedMatrix {
        grades: vec![[0., 0.]],
        offsets: vec![0, 1],
        rows: vec![0],
    };
    let mut maps = Firep {
        high: id.clone(),
        low: id,
        low_rank: 1,
    };
    assert!(
        matches!(minimal_presentation(&maps),Err(Error::InvalidInput(m)) if m.contains("composition"))
    );
    maps.high.rows[0] = 1;
    assert_eq!(
        minimal_presentation(&maps).err(),
        Some(Error::InvalidInput(
            "high matrix: row 1 is out of range (1 rows)".into()
        ))
    );
}

#[cfg(all(test, target_pointer_width = "64"))]
#[test]
fn cell_count_contracts_refuse_reserved_index_before_reading_grades() {
    // Only the length is needed. Zero-filled storage allows demand paging.
    let n = u32::MAX as usize;
    assert_eq!(
        Bifiltration::new(vec![0; n], vec![], vec![], vec![]).unwrap_err(),
        Error::TooLarge(format!("bifiltration: {n} cells"))
    );
    assert_eq!(
        MulticriticalBifiltration::new(vec![0; n], vec![], vec![], vec![], vec![]).unwrap_err(),
        Error::TooLarge(format!("multicritical bifiltration: {n} cells"))
    );
}

#[cfg(test)]
mod degree_limit_contracts {
    use super::*;
    fn one_cell(d: u8) -> (Bifiltration, MulticriticalBifiltration) {
        let b = Bifiltration::new(vec![d], vec![[0., 0.]], vec![0, 0], vec![]).unwrap();
        let m =
            MulticriticalBifiltration::new(vec![d], vec![0, 1], vec![[0., 0.]], vec![0, 0], vec![])
                .unwrap();
        (b, m)
    }

    #[test]
    fn the_last_chain_group_is_still_the_target_in_the_next_degree() {
        let (b, m) = one_cell(u8::MAX);
        for c in [b.firep(256), m.firep(256)] {
            assert_eq!(c.low_rank, 1);
            assert!(c.low.grades.is_empty() && c.high.grades.is_empty());
        }
    }

    #[test]
    fn ordinary_degree_cannot_wrap_to_zero() {
        let (b, _) = one_cell(0);
        let c = b.firep(u32::MAX);
        assert_eq!(c.low_rank, 0);
        assert!(c.low.grades.is_empty() && c.high.grades.is_empty());
    }

    #[test]
    fn multicritical_degree_cannot_wrap_to_zero() {
        let (_, m) = one_cell(0);
        let c = m.firep(u32::MAX);
        assert_eq!(c.low_rank, 0);
        assert!(c.low.grades.is_empty() && c.high.grades.is_empty());
    }

    #[test]
    fn rips_presentations_have_no_generators_above_the_cell_dimensions() {
        let top = u32::MAX;
        for result in [
            function_rips_presentation_points(&[0.], 1, &[1.], 1., top),
            function_rips_presentation_matrix(&[0.], 1, &[1.], 1., top),
            degree_rips_presentation_points(&[0.], 1, 1., top),
            degree_rips_presentation_matrix(&[0.], 1, 1., top),
        ] {
            let p = result.unwrap();
            assert_eq!((p.num_generators(), p.num_relations()), (0, 0));
        }
    }

    #[test]
    fn sparse_degree_bounds_do_not_reject_a_star() {
        // At radius one the centre has degree k and the leaves degree
        // one. Even though the rectangle of possible grades is huge,
        // there are just 5k+1 entries before Pareto reduction.
        let k = 46_341u32;
        assert!(u64::from(2 * k + 1) * u64::from(k + 1) > u64::from(u32::MAX));
        let edges: Vec<_> = (1..=k).map(|v| (0, v, 1.)).collect();
        let mut c = Complex::flag_from_edges(k as usize + 1, &edges, 1).unwrap();
        let b = degree_rips(&mut c).unwrap();
        assert_eq!(b.len(), (2 * k + 1) as usize);
        assert_eq!(b.grades_of(0), &[[-f64::from(k), 1.], [0., 0.]]);
        for i in 1..=k as usize {
            assert_eq!(b.grades_of(i), &[[-1., 1.], [0., 0.]]);
            assert_eq!(b.grades_of(k as usize + i), &[[-1., 1.]]);
        }
    }
}
