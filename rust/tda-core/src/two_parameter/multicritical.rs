//! Multicritical bifiltrations: cells that enter along a staircase rather
//! than at one grade, and the degree-Rips bifiltration.
//!
//! A cell with minimal grades `g_1, ..., g_m` (first coordinates increasing,
//! second decreasing) is present at `z` when some `g_i <= z`. The chains of
//! such a bifiltration are not free modules, so the complex is first replaced
//! by a chain complex of free modules with the same homology in one degree
//! `k`, the free implicit representation ([32](https://topolab.ai/tda/docs/references/#lesnick-and-wright-2015), section 5.2, the multi-critical case): one generator of the middle module per `k`-cell and grade;
//! in the high module, one relation per `k`-cell and pair of consecutive
//! grades, at their join, identifying the two copies, and one generator per
//! `(k + 1)`-cell and grade, whose boundary takes for each facet a copy
//! present at that grade; the low module needs no grades, so it has one
//! generator per `(k - 1)`-cell.

use super::{minimal_presentation, Firep, GradedMatrix, Presentation};
use crate::complex::Complex;
use crate::Error;

/// A bifiltered cell complex whose cells may have several minimal grades:
/// cell `k` has dimension `dims[k]`, the grades
/// `grades[grade_offsets[k]..grade_offsets[k + 1]]` and the facets
/// `facets[offsets[k]..offsets[k + 1]]`.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct MulticriticalBifiltration {
    dims: Vec<u8>,
    grade_offsets: Vec<u32>,
    grades: Vec<[f64; 2]>,
    offsets: Vec<u32>,
    facets: Vec<u32>,
}

/// The minimal elements of `grades`, by increasing first coordinate (and so
/// decreasing second).
fn staircase(grades: &mut Vec<[f64; 2]>) {
    grades.sort_unstable_by(|a, b| a[0].total_cmp(&b[0]).then(a[1].total_cmp(&b[1])));
    let mut kept = 0;
    for i in 0..grades.len() {
        if kept == 0 || grades[i][1] < grades[kept - 1][1] {
            grades[kept] = grades[i];
            kept += 1;
        }
    }
    grades.truncate(kept);
}

impl MulticriticalBifiltration {
    /// Checks and wraps the arrays. Each cell needs at least one grade, all
    /// finite; the grades of a cell are reduced to its minimal ones. A facet
    /// must be one dimension down and present wherever its cell is: below
    /// each grade of the cell it must have a grade of its own.
    pub fn new(
        dims: Vec<u8>,
        grade_offsets: Vec<u32>,
        grades: Vec<[f64; 2]>,
        offsets: Vec<u32>,
        facets: Vec<u32>,
    ) -> Result<MulticriticalBifiltration, Error> {
        let n = dims.len();
        let bad = |m: String| {
            Err(Error::InvalidInput(format!(
                "multicritical bifiltration: {m}"
            )))
        };
        if n >= u32::MAX as usize {
            return Err(Error::TooLarge(format!(
                "multicritical bifiltration: {n} cells"
            )));
        }
        for (what, o, len) in [
            ("grade offsets", &grade_offsets, grades.len()),
            ("offsets", &offsets, facets.len()),
        ] {
            if o.len() != n + 1
                || o[0] != 0
                || o.windows(2).any(|w| w[1] < w[0])
                || o[n] as usize != len
            {
                return bad(format!(
                    "{what} must have one entry more than the {n} cells, start at 0, not \
                     decrease and end at the length of their array"
                ));
            }
        }
        if grades
            .iter()
            .any(|g| !g[0].is_finite() || !g[1].is_finite())
        {
            return bad("a grade is not finite".into());
        }
        // Reduce every cell's grades to its staircase.
        let mut new_offsets = Vec::with_capacity(n + 1);
        let mut new_grades = Vec::with_capacity(grades.len());
        new_offsets.push(0u32);
        let mut scratch = Vec::new();
        for k in 0..n {
            scratch.clear();
            scratch.extend_from_slice(
                &grades[grade_offsets[k] as usize..grade_offsets[k + 1] as usize],
            );
            if scratch.is_empty() {
                return bad(format!("cell {k} has no grade"));
            }
            staircase(&mut scratch);
            new_grades.extend_from_slice(&scratch);
            new_offsets.push(new_grades.len() as u32);
        }
        let b = MulticriticalBifiltration {
            dims,
            grade_offsets: new_offsets,
            grades: new_grades,
            offsets,
            facets,
        };
        let mut sorted: Vec<u32> = Vec::new();
        for k in 0..n {
            let fs = b.facets_of(k);
            if b.dims[k] == 0 {
                if !fs.is_empty() {
                    return bad(format!("cell {k} of dimension 0 lists facets"));
                }
                continue;
            }
            for &f in fs {
                let fu = f as usize;
                if fu >= n || b.dims[fu] != b.dims[k] - 1 {
                    return bad(format!(
                        "cell {k} of dimension {} lists {f}, which is not a cell of dimension \
                         {}, as a facet",
                        b.dims[k],
                        b.dims[k] - 1
                    ));
                }
                if b.grades_of(k)
                    .iter()
                    .any(|&g| b.copy_below(fu, g).is_none())
                {
                    return bad(format!(
                        "facet {f} of cell {k} is absent at a grade of the cell"
                    ));
                }
            }
            sorted.clear();
            sorted.extend_from_slice(fs);
            sorted.sort_unstable();
            if sorted.windows(2).any(|w| w[0] == w[1]) {
                return bad(format!("cell {k} lists a facet more than once"));
            }
        }
        Ok(b)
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

    /// The minimal grades of cell `k`, first coordinates increasing.
    pub fn grades_of(&self, k: usize) -> &[[f64; 2]] {
        &self.grades[self.grade_offsets[k] as usize..self.grade_offsets[k + 1] as usize]
    }

    /// The facets of cell `k`.
    pub fn facets_of(&self, k: usize) -> &[u32] {
        &self.facets[self.offsets[k] as usize..self.offsets[k + 1] as usize]
    }

    /// The index, among the grades of cell `k`, of one that is `<= at`: the
    /// last whose first coordinate is, which has the smallest second.
    fn copy_below(&self, k: usize, at: [f64; 2]) -> Option<usize> {
        let gs = self.grades_of(k);
        let i = gs.partition_point(|g| g[0] <= at[0]);
        (i > 0 && gs[i - 1][1] <= at[1]).then(|| i - 1)
    }

    /// The chain complex of free modules with the homology of the
    /// bifiltration in `degree` (see the module documentation).
    pub fn firep(&self, degree: u32) -> Firep {
        let n = self.len();
        let empty = || GradedMatrix {
            offsets: vec![0],
            ..GradedMatrix::default()
        };
        let (mut high, mut low) = (empty(), empty());
        // Middle generators: the copies of the cells of dimension `degree`.
        let mut first_copy = vec![0u32; n];
        let mut low_index = vec![0u32; n];
        let mut low_rank = 0u32;
        for (slot, &d) in low_index.iter_mut().zip(&self.dims) {
            if degree > 0 && u32::from(d) + 1 == degree {
                *slot = low_rank;
                low_rank += 1;
            }
        }
        for (k, slot) in first_copy.iter_mut().enumerate() {
            if u32::from(self.dims[k]) != degree {
                continue;
            }
            *slot = low.len() as u32;
            for &g in self.grades_of(k) {
                low.grades.push(g);
                if degree > 0 {
                    low.rows
                        .extend(self.facets_of(k).iter().map(|&f| low_index[f as usize]));
                }
                low.offsets.push(low.rows.len() as u32);
            }
        }
        for k in 0..n {
            let d = u32::from(self.dims[k]);
            if d == degree {
                // Consecutive copies agree from their join on.
                let gs = self.grades_of(k);
                for i in 1..gs.len() {
                    high.grades.push([gs[i][0], gs[i - 1][1]]);
                    high.rows
                        .extend([first_copy[k] + i as u32 - 1, first_copy[k] + i as u32]);
                    high.offsets.push(high.rows.len() as u32);
                }
            } else if d == degree.saturating_add(1) {
                for &g in self.grades_of(k) {
                    high.grades.push(g);
                    for &f in self.facets_of(k) {
                        // Checked by `new`: the facet is present at `g`.
                        let copy = self.copy_below(f as usize, g).unwrap_or(0);
                        high.rows.push(first_copy[f as usize] + copy as u32);
                    }
                    high.offsets.push(high.rows.len() as u32);
                }
            }
        }
        Firep {
            high,
            low,
            low_rank: low_rank as usize,
        }
    }

    /// The minimal presentation of `H_degree`.
    pub fn minimal_presentation(&self, degree: u32) -> Result<Presentation, Error> {
        minimal_presentation(&self.firep(degree))
    }
}

// Blumberg and Lesnick, "Stability of 2-parameter persistent homology", Found. Comput. Math., 2022.
/// The degree-Rips bifiltration of a filtered flag complex (the default bifiltration of a point cloud in RIVET): at
/// `(-k, r)`, the Rips complex at scale `r` on the vertices with at least `k`
/// neighbours within `r`. The first coordinate is minus the degree, so that
/// the complex grows with both coordinates. A simplex of diameter `d` has
/// the grades `(-k, max(d, r_k))`, `r_k` the smallest scale at which all of
/// its vertices have degree `k`, for every `k` from 0.
///
/// `complex` is a Rips complex up to the wanted dimension
/// ([`Complex::flag_from_points`], [`Complex::flag_from_matrix`]); degrees
/// are counted among its edges, so a threshold on it bounds the degrees too.
/// Every simplex gets one grade per degree its vertices reach, so the size
/// is the number of simplices times the number of points: for small clouds.
pub fn degree_rips(complex: &mut Complex) -> Result<MulticriticalBifiltration, Error> {
    complex.prepare(true, true)?;
    let n = complex.len();
    let dims = complex.dims().to_vec();
    let values = complex.values();
    let src = complex.offsets();
    let vertices = complex.vertices();
    let all_facets = complex.facets();
    // Vertex ids to 0..: the vertices are the cells of dimension 0.
    let mut ids: Vec<i32> = (0..n)
        .filter(|&k| dims[k] == 0)
        .map(|k| vertices[src[k] as usize])
        .collect();
    ids.sort_unstable();
    // A Complex is closed, so every vertex is in the dimension-zero block.
    let mut slots = Vec::new();
    for k in 0..n {
        for &v in &vertices[src[k] as usize..src[k + 1] as usize] {
            let i = ids.binary_search(&v).expect("vertex of a closed complex");
            slots.push(i);
        }
    }
    let index = |k: usize| &slots[src[k] as usize..src[k + 1] as usize];
    // Sorted lengths of the edges at each vertex: lengths[v][j] is the scale
    // at which v has degree j + 1.
    let mut lengths: Vec<Vec<f64>> = vec![Vec::new(); ids.len()];
    for k in 0..n {
        if dims[k] == 1 {
            let vs = index(k);
            lengths[vs[0]].push(values[k]);
            lengths[vs[1]].push(values[k]);
        }
    }
    for l in &mut lengths {
        l.sort_unstable_by(f64::total_cmp);
    }
    // Check the number of raw grades before constructing a potentially
    // unindexable table. Each cell contributes degree zero through the
    // smallest degree among its vertices. Both factors are bounded by
    // the complex size plus one, so even the product fits in u64.
    let reach = |vs: &[usize]| vs.iter().map(|&v| lengths[v].len()).min().unwrap_or(0);
    let max_degree = lengths.iter().map(Vec::len).max().unwrap_or(0);
    if n as u64 * (1 + max_degree as u64) >= u64::from(u32::MAX) {
        let count: u64 = (0..n).map(|k| 1 + reach(index(k)) as u64).sum();
        if count >= u64::from(u32::MAX) {
            return Err(Error::TooLarge(
                "degree-Rips: 2^32 grades or more; use fewer points or a threshold".into(),
            ));
        }
    }
    let mut grade_offsets = Vec::with_capacity(n + 1);
    let mut grades = Vec::new();
    let mut offsets = Vec::with_capacity(n + 1);
    let mut facets = Vec::new();
    grade_offsets.push(0u32);
    offsets.push(0u32);
    for k in 0..n {
        let vs = index(k);
        let reach = reach(vs);
        grades.push([0.0, values[k]]);
        for degree in 1..=reach {
            let scale = vs
                .iter()
                .map(|&v| lengths[v][degree - 1])
                .fold(values[k], f64::max);
            grades.push([-(degree as f64), scale]);
        }
        grade_offsets.push(grades.len() as u32);
        if dims[k] > 0 {
            facets.extend_from_slice(&all_facets[src[k] as usize..src[k + 1] as usize]);
        }
        offsets.push(facets.len() as u32);
    }
    MulticriticalBifiltration::new(dims, grade_offsets, grades, offsets, facets)
}

/// The minimal presentation of `H_degree` of the degree-Rips bifiltration
/// of a point cloud (`points` row-major, `dim` coordinates per point), edges
/// up to `threshold`.
pub fn degree_rips_presentation_points(
    points: &[f64],
    dim: usize,
    threshold: f64,
    degree: u32,
) -> Result<Presentation, Error> {
    let mut complex =
        Complex::flag_from_points(points, dim, threshold, (degree as usize).saturating_add(1))?;
    degree_rips(&mut complex)?.minimal_presentation(degree)
}

/// The minimal presentation of `H_degree` of the degree-Rips bifiltration
/// of a dense row-major `n x n` distance matrix.
pub fn degree_rips_presentation_matrix(
    matrix: &[f64],
    n: usize,
    threshold: f64,
    degree: u32,
) -> Result<Presentation, Error> {
    let mut complex =
        Complex::flag_from_matrix(matrix, n, threshold, (degree as usize).saturating_add(1))?;
    degree_rips(&mut complex)?.minimal_presentation(degree)
}
