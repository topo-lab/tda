//! Two-parameter persistent homology over Z/2: minimal presentations,
//! bigraded Betti numbers, the Hilbert function and the fibered barcode.
//!
//! # The module
//!
//! A bifiltration is a cell complex whose cells each carry a grade `(x, y)`,
//! every facet's grade at most its coface's in both coordinates
//! ([`Bifiltration`]). The cells of grade `<= (x, y)` form a complex
//! `K(x, y)`, and `H_k(K(x, y); Z/2)` with the maps of the inclusions is the
//! persistence module `M`: a bigraded module over `Z/2[x, y]`. What is read
//! off it here is what RIVET reads off it (Lesnick and Wright, "Interactive
//! visualization of 2-D persistence modules", arXiv:1512.00180):
//!
//! * a minimal presentation ([`minimal_presentation`]): generators and
//!   relations with their grades and the matrix of the relations in the
//!   generators, the smallest such;
//! * the bigraded Betti numbers ([`Presentation::betti`]): the grades of
//!   the generators, of the relations and of the relations among relations;
//! * the Hilbert function ([`Presentation::hilbert_function`]):
//!   `dim M(x, y)` on the grid of the grades;
//! * the fibered barcode ([`Presentation::slice`]): for a line of
//!   non-negative slope, the barcode of `M` restricted to the line.
//!
//! # Method
//!
//! The input is a chain complex of free bigraded modules
//! `C_{k+1} -> C_k -> C_{k-1}` ([`Firep`]; a bifiltration gives one per
//! degree). A basis of the kernel of the second map and a minimal set of
//! generators of the image of the first are found by the bigraded reduction
//! of Lesnick and Wright ("Computing minimal presentations and bigraded
//! Betti numbers of 2-parameter persistent homology", SIAM J. Appl. Algebra
//! Geom. 6, 2022), with the lazy column queue of Kerber and Rolle ("Fast
//! minimal presentations of bi-graded persistence modules", ALENEX 2021).
//! The generators of the image written in the basis of the kernel are a
//! presentation; it is made minimal by cancelling every relation against a
//! generator of the same grade. The barcode on a line is the one-parameter
//! barcode of the presentation with every grade pushed onto the line
//! (arXiv:1512.00180, section 3.2).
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
        if n >= u32::MAX as usize {
            return Err(Error::TooLarge(format!("bifiltration: {n} cells")));
        }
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
                if fu >= n || dims[fu] + 1 != dims[k] {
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
            high: matrix(degree + 1, true),
            low: matrix(degree, degree > 0),
            low_rank: if degree == 0 || degree > 255 {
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
